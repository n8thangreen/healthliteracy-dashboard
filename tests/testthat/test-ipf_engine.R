# tests/testthat/test-ipf_engine.R
library(testthat)

repo_root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
source(file.path(repo_root, "R", "mrp_engine.R"))
source(file.path(repo_root, "R", "ipf_engine.R"))
source(file.path(repo_root, "R", "england_data.R"))

stan_bundle   <- load_stan_posterior(file.path(repo_root, "inst", "stan_posterior_draws.rds"))
default_profs <- load_default_profiles(file.path(repo_root, "inst", "england_la_covariates_2021.rds"))
hl_env        <- load_healthliteracy_data(file.path(repo_root, "data", "healthliteracy_data.rda"))
seed          <- build_newham_joint_seed(hl_env, stan_bundle = stan_bundle)

test_that("build_newham_joint_seed builds a normalized 3,072-cell seed with Stan cell matrices", {
  expect_equal(nrow(seed$grid), 3072L)
  expect_equal(length(seed$seed_w), 3072L)
  expect_equal(sum(seed$seed_w), 1, tolerance = 1e-8)
  expect_true(all(seed$seed_w > 0))
  expect_match(seed$source, "Newham Residents Survey")
  expect_equal(dim(seed$stan_cells[["Health Literacy"]]$cell_prob_mean), c(3072L, 10L))
  expect_equal(dim(seed$hln_prob_mean), c(3072L, 10L))
})

test_that("ipf_rake_weights converges accurately to target marginals", {
  sp  <- standardize_profile_11(default_profs$england)
  tgt <- profile_to_ipf_targets(sp)
  rk  <- ipf_rake_weights(seed$seed_w, seed$idx_list, tgt)

  expect_equal(sum(rk$weights), 1, tolerance = 1e-8)
  expect_lt(rk$max_error, 1e-5)
  expect_true(all(rk$weights >= 0))
})

test_that("predict_profile_ipf fast point_only matches full 250-draw Stan posterior means exactly", {
  res_nh      <- predict_profile_ipf(default_profs$newham,  seed, point_only = FALSE)
  res_nh_fast <- predict_profile_ipf(default_profs$newham,  seed, point_only = TRUE)
  res_en      <- predict_profile_ipf(default_profs$england, seed, point_only = FALSE)

  expect_equal(res_nh_fast$health_literacy, res_nh$health_literacy)
  expect_equal(res_nh_fast$hln_combined,    res_nh$hln_combined)
  expect_equal(res_nh_fast$numeracy,        res_nh$numeracy)
  expect_equal(res_nh_fast$ict_literacy,    res_nh$ict_literacy)

  expect_lt(res_en$health_literacy, res_nh$health_literacy)
  expect_gt(res_nh$hln_combined, max(res_nh$health_literacy, res_nh$numeracy))
  expect_true(res_nh$cri$health_literacy[1] < res_nh$health_literacy &&
              res_nh$health_literacy < res_nh$cri$health_literacy[2])

  ame_hl  <- compute_ame_ipf(default_profs$newham, "Health Literacy", seed)
  ame_ict <- compute_ame_ipf(default_profs$newham, "ICT Literacy",    seed)
  expect_equal(nrow(ame_hl), 12L)
  expect_true(is.matrix(attr(ame_hl, "ate_draws")))
  expect_lt(ame_hl$AME[grepl("Qualification", ame_hl$Variable)], -0.15)
  expect_gt(ame_ict$AME[grepl("Age: 45\\+", ame_ict$Variable)], 0.15)

  # Cell-level scatter reflects MRP equations (Qualification >=level 2 has lower P(Low HL))
  sc <- compute_cell_scatter_ipf(default_profs$newham, "Health Literacy", "qualification", seed)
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

  up_full <- parse_uploaded_survey(tf_full, fallback_profile = default_profs$england, base_seed = seed)
  expect_true(up_full$ok)
  expect_equal(up_full$n_rows, 35L)
  expect_equal(length(up_full$detected_vars), 11L)
  expect_equal(length(up_full$fallback_vars), 0L)
  expect_equal(sum(up_full$local_seed$seed_w), 1, tolerance = 1e-8)

  # 2. Partial 4-column survey falls back to Census profile for remaining 7 covariates
  tf_part <- tempfile(fileext = ".csv")
  on.exit(unlink(tf_part), add = TRUE)
  part_df <- data.frame(
    gender     = rep(c("Female", "Male"), each = 10),
    age_band   = rep(c("16-44", "45+"), 10),
    education  = rep(c("Degree", "No qualifications"), each = 10),
    home_owner = rep(c("Owned", "Private rented"), 10)
  )
  write.csv(part_df, tf_part, row.names = FALSE)

  up_part <- parse_uploaded_survey(tf_part, fallback_profile = default_profs$england, base_seed = seed)
  expect_true(up_part$ok)
  expect_equal(length(up_part$detected_vars), 4L)
  expect_equal(length(up_part$fallback_vars), 7L)
  expect_equal(up_part$profile$pct_female, 50.0)
  expect_equal(up_part$profile$pct_english_lang, default_profs$england$pct_english_lang)

  # 3. Graceful error on unsupported file extension
  tf_bad <- tempfile(fileext = ".json")
  on.exit(unlink(tf_bad), add = TRUE)
  writeLines("{}", tf_bad)
  up_bad <- parse_uploaded_survey(tf_bad, base_seed = seed)
  expect_false(up_bad$ok)
  expect_match(up_bad$error, "Unsupported file extension")
})
