# tests/testthat/test-ipf_engine.R
library(testthat)

repo_root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
source(file.path(repo_root, "R", "mrp_engine.R"))
source(file.path(repo_root, "R", "ipf_engine.R"))
source(file.path(repo_root, "R", "england_data.R"))

hl_env <- load_healthliteracy_data(file.path(repo_root, "data", "healthliteracy_data.rda"))
seed   <- build_newham_joint_seed(hl_env)

test_that("build_newham_joint_seed builds a normalized 3,072-cell seed from mrp_data", {
  expect_equal(nrow(seed$grid), 3072L)
  expect_equal(length(seed$seed_w), 3072L)
  expect_equal(sum(seed$seed_w), 1, tolerance = 1e-8)
  expect_true(all(seed$seed_w > 0))
  expect_match(seed$source, "Newham Residents Survey")
})

test_that("ipf_rake_weights converges accurately to target marginals", {
  sp  <- standardize_profile_11(DEFAULT_PROFILE_ENGLAND)
  tgt <- profile_to_ipf_targets(sp)
  rk  <- ipf_rake_weights(seed$seed_w, seed$idx_list, tgt)

  expect_equal(sum(rk$weights), 1, tolerance = 1e-8)
  expect_lt(rk$max_error, 1e-5)
  expect_true(all(rk$weights >= 0))
})

test_that("predict_profile_ipf and compute_ame_ipf return consistent cell-level MRP outputs", {
  res_nh <- predict_profile_ipf(DEFAULT_PROFILE_NEWHAM, seed)
  res_en <- predict_profile_ipf(DEFAULT_PROFILE_ENGLAND, seed)

  expect_equal(res_nh$health_literacy, 55.6)
  expect_lt(res_en$health_literacy, res_nh$health_literacy)
  expect_gt(res_nh$hln_combined, max(res_nh$health_literacy, res_nh$numeracy))

  ame_hl  <- compute_ame_ipf(DEFAULT_PROFILE_NEWHAM, "Health Literacy", seed)
  ame_ict <- compute_ame_ipf(DEFAULT_PROFILE_NEWHAM, "ICT Literacy", seed)
  expect_equal(nrow(ame_hl), 12L)
  expect_lt(ame_hl$AME[grepl("Qualification", ame_hl$Variable)], -0.15)
  expect_gt(ame_ict$AME[grepl("Age: 45\\+", ame_ict$Variable)], 0.15)

  # Cell-level scatter reflects MRP equations (Qualification >=level 2 has lower P(Low HL))
  sc <- compute_cell_scatter_ipf(DEFAULT_PROFILE_NEWHAM, "Health Literacy", "qualification", seed)
  expect_equal(nrow(sc$means), 2L)
  expect_lt(
    sc$means$mean_prob[sc$means$Category == ">=level 2"],
    sc$means$mean_prob[sc$means$Category == "<=Level 1"]
  )
})

test_that("parse_uploaded_survey handles full CSV, partial CSV fallback, and invalid files", {
  # 1. Full 11-covariate template CSV
  tf_full <- tempfile(fileext = ".csv")
  on.exit(unlink(tf_full), add = TRUE)
  write.csv(generate_survey_template_df(35L), tf_full, row.names = FALSE)

  up_full <- parse_uploaded_survey(tf_full, fallback_profile = DEFAULT_PROFILE_ENGLAND, base_seed = seed)
  expect_true(up_full$ok)
  expect_equal(up_full$n_rows, 35L)
  expect_equal(length(up_full$detected_vars), 11L)
  expect_equal(length(up_full$fallback_vars), 0L)
  expect_equal(sum(up_full$local_seed$seed_w), 1, tolerance = 1e-8)

  # 2. Partial 4-column survey falls back to Census profile for remaining 7 covariates
  tf_part <- tempfile(fileext = ".csv")
  on.exit(unlink(tf_part), add = TRUE)
  part_df <- data.frame(
    gender        = rep(c("Female", "Male"), each = 10),
    age_band      = rep(c("16-44", "45+"), 10),
    education     = rep(c("Degree", "No qualifications"), each = 10),
    home_owner    = rep(c("Owned", "Private rented"), 10)
  )
  write.csv(part_df, tf_part, row.names = FALSE)

  up_part <- parse_uploaded_survey(tf_part, fallback_profile = DEFAULT_PROFILE_ENGLAND, base_seed = seed)
  expect_true(up_part$ok)
  expect_equal(length(up_part$detected_vars), 4L)
  expect_equal(length(up_part$fallback_vars), 7L)
  expect_equal(up_part$profile$pct_female, 50.0)
  expect_equal(up_part$profile$pct_english_lang, DEFAULT_PROFILE_ENGLAND$pct_english_lang)

  # 3. Graceful error on unsupported file extension
  tf_bad <- tempfile(fileext = ".json")
  on.exit(unlink(tf_bad), add = TRUE)
  writeLines("{}", tf_bad)
  up_bad <- parse_uploaded_survey(tf_bad, base_seed = seed)
  expect_false(up_bad$ok)
  expect_match(up_bad$error, "Unsupported file extension")
})
