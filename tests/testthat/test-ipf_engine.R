# tests/testthat/test-ipf_engine.R
library(testthat)

repo_root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
source(file.path(repo_root, "R", "mrp_engine.R"))
source(file.path(repo_root, "R", "ipf_engine.R"))
source(file.path(repo_root, "R", "england_data.R"))

stan_bundle   <- load_stan_posterior(file.path(repo_root, "inst", "stan_posterior_draws.rds"))
default_profs <- load_default_profiles(file.path(repo_root, "inst", "england_la_covariates_2021.rds"))
hl_env        <- load_healthliteracy_data(file.path(repo_root, "data", "healthliteracy_data.rda"))
seed          <- build_newham_joint_seed(hl_env, stan_bundle = stan_bundle, precompute_point_grid = TRUE)

test_that("build_newham_joint_seed builds a 3,072-cell seed with both SfL 2011 and PIAAC 2023 Stan matrices", {
  expect_equal(nrow(seed$grid), 3072L)
  expect_equal(length(seed$seed_w), 3072L)
  expect_equal(sum(seed$seed_w), 1, tolerance = 1e-8)
  expect_true(all(seed$seed_w > 0))
  expect_match(seed$source, "Newham Residents Survey")
  expect_equal(dim(seed$stan_cells[["Health Literacy"]]$cell_prob_mean), c(3072L, 11L))
  expect_equal(dim(seed$hln_prob_mean), c(3072L, 11L))
  expect_false(is.null(seed$piaac_cells))
  expect_equal(length(seed$piaac_cells[["Health Literacy"]]$cell_prob_mean), 3072L)
  expect_equal(length(seed$piaac_hln_prob_mean), 3072L)
})

test_that("ipf_rake_weights and compute_independent_cell_weights hit exact target marginals", {
  sp  <- standardize_profile_11(default_profs$england)
  tgt <- profile_to_ipf_targets(sp)

  rk <- ipf_rake_weights(seed$seed_w, seed$idx_list, tgt)
  expect_equal(sum(rk$weights), 1, tolerance = 1e-8)
  expect_lt(rk$max_error, 1e-5)
  expect_true(all(rk$weights >= 0))

  w_ind <- compute_independent_cell_weights(tgt, seed$idx_list)
  expect_equal(sum(w_ind), 1, tolerance = 1e-10)
  expect_true(all(w_ind >= 0))
  # Verify exact marginal recovery for Independent cell weights
  for (v in names(tgt)) {
    idx <- seed$idx_list[[v]]
    got <- vapply(seq_along(tgt[[v]]), function(k) sum(w_ind[idx == k]), numeric(1))
    expect_equal(got, tgt[[v]], tolerance = 1e-8)
  }
})

test_that("predict_profile_ipf matches point_only, supports SfL & PIAAC, and eliminates Independent ICT bias", {
  res_nh      <- predict_profile_ipf(default_profs$newham,  seed, point_only = FALSE, survey = "sfl", corr_mode = "ipf")
  res_nh_fast <- predict_profile_ipf(default_profs$newham,  seed, point_only = TRUE,  survey = "sfl", corr_mode = "ipf")
  res_en_ipf  <- predict_profile_ipf(default_profs$england, seed, point_only = FALSE, survey = "sfl", corr_mode = "ipf")
  res_en_ind  <- predict_profile_ipf(default_profs$england, seed, point_only = FALSE, survey = "sfl", corr_mode = "independent")

  expect_equal(res_nh_fast$health_literacy, res_nh$health_literacy)
  expect_equal(res_nh_fast$hln_combined,    res_nh$hln_combined)
  expect_equal(res_nh_fast$numeracy,        res_nh$numeracy)
  expect_equal(res_nh_fast$ict_literacy,    res_nh$ict_literacy)

  expect_lt(res_en_ipf$health_literacy, res_nh$health_literacy)
  expect_gt(res_nh$hln_combined, max(res_nh$health_literacy, res_nh$numeracy))
  expect_true(res_nh$cri$health_literacy[1] < res_nh$health_literacy &&
              res_nh$health_literacy < res_nh$cri$health_literacy[2])

  # Cell-level Independent mode gives realistic Low ICT (~8-12%, not 4% Jensen plug-in artifact)
  expect_true(res_en_ind$ict_literacy >= 6.5 && res_en_ind$ict_literacy <= 13.0)

  # PIAAC 2023 predictions work in both point_only and full Stan draw modes
  res_p      <- predict_profile_ipf(default_profs$newham, seed, point_only = FALSE, survey = "piaac", corr_mode = "ipf")
  res_p_fast <- predict_profile_ipf(default_profs$newham, seed, point_only = TRUE,  survey = "piaac", corr_mode = "ipf")
  expect_equal(res_p_fast$health_literacy, res_p$health_literacy)
  expect_equal(res_p_fast$hln_combined,    res_p$hln_combined)
  expect_true(is.na(res_p$ict_literacy))
  expect_true(res_p$cri$health_literacy[1] < res_p$health_literacy &&
              res_p$health_literacy < res_p$cri$health_literacy[2])
})

test_that("compute_ame_ipf supports SfL 2011, PIAAC 2023, and subgroup-stratified live MRP-ATEs", {
  ame_hl    <- compute_ame_ipf(default_profs$newham, "Health Literacy", seed, survey = "sfl", corr_mode = "ipf")
  ame_ict   <- compute_ame_ipf(default_profs$newham, "ICT Literacy",    seed, survey = "sfl", corr_mode = "ipf")
  ame_piaac <- compute_ame_ipf(default_profs$newham, "Health Literacy", seed, survey = "piaac", corr_mode = "ipf")
  ame_strat <- compute_ame_ipf(default_profs$newham, "Health Literacy", seed, survey = "sfl", stratum_var = "sex")

  expect_equal(nrow(ame_hl), 12L)
  expect_equal(nrow(ame_piaac), 6L)
  expect_true(is.matrix(attr(ame_hl, "ate_draws")))
  expect_equal(nrow(attr(ame_hl, "ate_draws")), 400L)
  expect_lt(ame_hl$AME[grepl("Qualification", ame_hl$Variable)], -0.15)
  expect_lt(ame_piaac$AME[grepl("Qualification", ame_piaac$Variable)], -0.15)
  expect_gt(ame_ict$AME[grepl("Age: 45\\+", ame_ict$Variable)], 0.12)

  # Subgroup-stratified MRP-ATE returns both Sex strata and excludes Sex contrast
  expect_true("Stratum" %in% names(ame_strat))
  expect_equal(sort(unique(ame_strat$Stratum)), c("Sex = Female", "Sex = Male"))
  expect_false(any(grepl("^Sex:", ame_strat$Variable)))

  # Cell-level scatter reflects MRP equations
  sc <- compute_cell_scatter_ipf(default_profs$newham, "Health Literacy", "qualification", seed)
  expect_equal(nrow(sc$means), 2L)
  expect_lt(
    sc$means$mean_prob[sc$means$Category == ">=level 2"],
    sc$means$mean_prob[sc$means$Category == "<=Level 1"]
  )
})

test_that("PIE/PAR equals Local Share x ATT and produces strongly area-specific SUCRA rankings", {
  cov <- readRDS(file.path(repo_root, "inst", "england_la_covariates_2021.rds"))
  sp  <- load_england_spatial_data(
    rds_path   = file.path(repo_root, "inst", "england_lad_2021_simplified.rds"),
    cov_path   = file.path(repo_root, "inst", "england_la_covariates_2021.rds"),
    cache_path = file.path(repo_root, "inst", "england_la_mrp_cache_2021.rds")
  )
  las <- sp$las

  prof_nh <- extract_la_profile(las[las$la_name == "Newham", ])
  prof_ht <- extract_la_profile(las[las$la_name == "Hart", ])
  prof_cw <- extract_la_profile(las[las$la_name == "Cornwall", ])
  prof_lv <- extract_la_profile(las[las$la_name == "Liverpool", ])

  pie_nh <- compute_ame_ipf(prof_nh, "Health Literacy", seed, estimand = "pie")
  att_nh <- compute_ame_ipf(prof_nh, "Health Literacy", seed, estimand = "att")
  pie_ht <- compute_ame_ipf(prof_ht, "Health Literacy", seed, estimand = "pie")
  pie_cw <- compute_ame_ipf(prof_cw, "Health Literacy", seed, estimand = "pie")
  pie_lv <- compute_ame_ipf(prof_lv, "Health Literacy", seed, estimand = "pie")

  # Exact identity: PIE == (Eligible_Share_Pct / 100) * ATT (within rounding tolerance)
  expect_equal(pie_nh$AME, round((pie_nh$Eligible_Share_Pct / 100) * att_nh$AME, 3), tolerance = 0.005)

  rk_nh <- compute_rankogram_and_sucra(pie_nh, max_rank = 4L)$summary
  rk_ht <- compute_rankogram_and_sucra(pie_ht, max_rank = 4L)$summary
  rk_cw <- compute_rankogram_and_sucra(pie_cw, max_rank = 4L)$summary
  rk_lv <- compute_rankogram_and_sucra(pie_lv, max_rank = 4L)$summary

  expect_true("Eligible_Share_Pct" %in% names(rk_nh))

  # English First Language SUCRA is high in Newham (>70%) and much lower in Cornwall (<25%) & Hart (<45%)
  eng_nh <- rk_nh$SUCRA_pct[grepl("English", rk_nh$Term)]
  eng_cw <- rk_cw$SUCRA_pct[grepl("English", rk_cw$Term)]
  eng_ht <- rk_ht$SUCRA_pct[grepl("English", rk_ht$Term)]
  expect_gt(eng_nh, 70)
  expect_lt(eng_cw, 25)
  expect_lt(eng_ht, 45)
  expect_gt(eng_nh - eng_ht, 35)

  # IMD Deprivation PIE is 0 in Decile-10 Hart and large in Liverpool/Newham
  imd_ht <- pie_ht$AME[grepl("IMD", pie_ht$Variable)]
  imd_lv <- pie_lv$AME[grepl("IMD", pie_lv$Variable)]
  expect_equal(imd_ht, 0)
  expect_lt(imd_lv, -0.07)

  # Modifiable-only filter removes Sex, Age, Ethnicity, UK Born
  pie_mod <- compute_ame_ipf(prof_nh, "Health Literacy", seed, estimand = "pie", modifiable_only = TRUE)
  expect_true(all(pie_mod$Modifiable))
  expect_false(any(grepl("Sex|Age|Ethnicity|UK Born", pie_mod$Variable)))
})

test_that("recode_survey_column has zero template mismatches and handles edge cases cleanly", {
  # 1. Exact round-trip on the app's own 200-row downloadable template (0 mismatches!)
  tpl <- generate_survey_template_df(200L)
  for (v in names(IPF_VAR_LEVELS)) {
    rec <- recode_survey_column(tpl[[v]], v)
    expect_equal(as.character(rec), as.character(tpl[[v]]), info = paste("Mismatch in", v))
  }

  # 2. Specific regression tests for qualification, age, and currency-formatted gross_income
  expect_equal(
    recode_survey_column(c("<=Level 1", "Level 1", "No qualifications", "0", ">=level 2", "Degree", "1"), "qualification"),
    c("<=Level 1", "<=Level 1", "<=Level 1", "<=Level 1", ">=level 2", ">=level 2", ">=level 2")
  )
  expect_equal(
    recode_survey_column(c("<45", "under 45", "16-44", "32", ">=45", "45+", "55-64", "60"), "age"),
    c("16-44", "16-44", "16-44", "16-44", ">=45", ">=45", ">=45", ">=45")
  )
  expect_equal(
    recode_survey_column(c("£8,500", "<10000", "£24,000", ">=10000", "Prefer not to say"), "gross_income"),
    c("<10000", "<10000", ">=10000", ">=10000", "other")
  )
})

test_that("parse_uploaded_survey handles full CSV, partial CSV fallback, and invalid files", {
  tf_full <- tempfile(fileext = ".csv")
  on.exit(unlink(tf_full), add = TRUE)
  tpl_df <- generate_survey_template_df(60L)
  write.csv(tpl_df, tf_full, row.names = FALSE)

  up_full <- parse_uploaded_survey(tf_full, fallback_profile = default_profs$england, base_seed = seed)
  expect_true(up_full$ok)
  expect_equal(up_full$n_rows, 60L)
  expect_equal(up_full$n_complete_seed, 60L)
  expect_true(up_full$seed_used_uploaded)
  expect_equal(length(up_full$detected_vars), 11L)
  expect_equal(length(up_full$fallback_vars), 0L)
  # Qualification high share must match template (~60-70%), NOT 100%!
  expect_true(up_full$profile$pct_qual_high > 40 && up_full$profile$pct_qual_high < 85)
  expect_equal(sum(up_full$local_seed$seed_w), 1, tolerance = 1e-8)

  # Partial 4-column survey falls back to Census profile for remaining 7 covariates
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
  expect_equal(up_part$profile$pct_qual_high, 50.0)
  expect_equal(up_part$profile$pct_english_lang, default_profs$england$pct_english_lang)

  # Graceful error on unsupported file extension
  tf_bad <- tempfile(fileext = ".json")
  on.exit(unlink(tf_bad), add = TRUE)
  writeLines("{}", tf_bad)
  up_bad <- parse_uploaded_survey(tf_bad, base_seed = seed)
  expect_false(up_bad$ok)
  expect_match(up_bad$error, "Unsupported file extension")
})
