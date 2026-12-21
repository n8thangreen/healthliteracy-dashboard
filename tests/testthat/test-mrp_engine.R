# tests/testthat/test-mrp_engine.R
library(testthat)

repo_root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
source(file.path(repo_root, "R", "mrp_engine.R"))
source(file.path(repo_root, "R", "england_data.R"))

test_that("normalize_weights safely handles zero, negative, and unnormalized vectors", {
  w1 <- normalize_weights(c(20, 30, 50))
  expect_equal(sum(w1), 1)
  expect_equal(w1, c(0.2, 0.3, 0.5))

  w_zero <- normalize_weights(c(0, 0, 0), default = c(1, 2, 1))
  expect_equal(sum(w_zero), 1)
  expect_equal(w_zero, c(0.25, 0.5, 0.25))
  expect_true(all(is.finite(w_zero)))
})

test_that("compute_hln_union satisfies union probability bounds", {
  u <- compute_hln_union(0.43, 0.49)
  expect_gt(u, 0.49)
  expect_lt(u, 0.43 + 0.49)
  expect_true(u >= 0.55 && u <= 0.65)
})

test_that("predict_profile_11 follows % LOW polarity and matches Newham study baseline", {
  base_nh <- predict_profile_11(DEFAULT_PROFILE_NEWHAM)
  base_en <- predict_profile_11(DEFAULT_PROFILE_ENGLAND)

  # Newham baseline P(Low Literacy) matches ame_data (~55.6%); England has lower % low literacy
  expect_equal(base_nh$health_literacy, 55.6)
  expect_lt(base_en$health_literacy, base_nh$health_literacy)
  expect_lt(base_en$hln_combined, base_nh$hln_combined)
  expect_gt(base_nh$hln_combined, max(base_nh$health_literacy, base_nh$numeracy))

  # Raising English first language and qualification REDUCES % low Health Literacy
  p_eng <- DEFAULT_PROFILE_NEWHAM
  p_eng$pct_english_lang <- 95
  expect_lt(predict_profile_11(p_eng)$health_literacy, base_nh$health_literacy)

  p_qual <- DEFAULT_PROFILE_NEWHAM
  p_qual$pct_qual_high <- 90
  expect_lt(predict_profile_11(p_qual)$health_literacy, base_nh$health_literacy)

  # Zero-sum multi-category weights fall back safely without NaN
  p_zero <- DEFAULT_PROFILE_NEWHAM
  p_zero$job_pct    <- c(0, 0, 0, 0)
  p_zero$income_pct <- c(0, 0, 0)
  res_z <- predict_profile_11(p_zero)
  expect_true(is.finite(res_z$health_literacy))
  expect_true(is.finite(res_z$hln_combined))
  expect_true(is.finite(res_z$ict_literacy))
  expect_true(is.finite(res_z$numeracy))
})

test_that("compute_ame_11 matches BMC Public Health Table 2 signs & top determinants", {
  ame_hl  <- compute_ame_11(DEFAULT_PROFILE_NEWHAM, metric = "Health Literacy")
  ame_num <- compute_ame_11(DEFAULT_PROFILE_NEWHAM, metric = "Numeracy")
  ame_ict <- compute_ame_11(DEFAULT_PROFILE_NEWHAM, metric = "ICT Literacy")

  expect_equal(nrow(ame_hl), 12L)
  expect_true(all(ame_hl$Lower < ame_hl$AME & ame_hl$AME < ame_hl$Upper))

  # Qualification >=Level 2 reduces P(Low) across all 3 outcomes (negative AME)
  expect_lt(ame_hl$AME[grepl("Qualification", ame_hl$Variable)],  -0.15)
  expect_lt(ame_num$AME[grepl("Qualification", ame_num$Variable)], -0.10)
  expect_lt(ame_ict$AME[grepl("Qualification", ame_ict$Variable)], -0.10)

  # Age 45+ is the #1 positive determinant of Low ICT Literacy (Table 2: +0.212)
  top_ict <- ame_ict$Variable[which.max(abs(ame_ict$AME))]
  expect_match(top_ict, "Age: 45\\+")
  expect_gt(ame_ict$AME[grepl("Age: 45\\+", ame_ict$Variable)], 0.15)

  # English language strongly reduces Low Literacy but is near zero for ICT (Table 2)
  expect_lt(ame_hl$AME[grepl("English", ame_hl$Variable)], -0.14)
  expect_lt(abs(ame_ict$AME[grepl("English", ame_ict$Variable)]), 0.05)

  # Male sex improves (reduces Low) Numeracy (Table 2: -0.083)
  expect_lt(ame_num$AME[grepl("Sex: Male", ame_num$Variable)], -0.05)
})

test_that("simulate_intervention reduces % LOW health literacy monotonically", {
  base <- list(health_literacy = 55.6, ict_literacy = 45.5, numeracy = 60.5)

  sim_low  <- simulate_intervention(base, target_subgroup = "low_edu", intervention_type = "health_comm", effect_size = 0.20)
  sim_mid  <- simulate_intervention(base, target_subgroup = "low_edu", intervention_type = "health_comm", effect_size = 0.35)
  sim_high <- simulate_intervention(base, target_subgroup = "low_edu", intervention_type = "health_comm", effect_size = 0.60)

  # Beneficial interventions REDUCE P(Low) -> negative ATE & positive reduction_pp
  expect_lt(sim_mid$gains$health_literacy, -1.0)
  expect_gt(sim_mid$reductions$health_literacy, 1.0)
  expect_lt(sim_mid$post_intervention$health_literacy, base$health_literacy)
  expect_lt(sim_mid$ite_gains$health_literacy, sim_mid$gains$health_literacy)

  # Monotonicity in effect_size
  expect_lt(sim_low$reductions$health_literacy, sim_mid$reductions$health_literacy)
  expect_lt(sim_mid$reductions$health_literacy, sim_high$reductions$health_literacy)
  expect_gte(sim_high$post_intervention$health_literacy, 0)
})

test_that("RDA study summarizers exclude empty Newham IMD 7-9 cells and rank all terms", {
  env <- load_healthliteracy_data(file.path(repo_root, "data", "healthliteracy_data.rda"))

  overall <- summarise_rda_ame(env, "Overall")
  expect_gt(nrow(overall), 10)
  expect_false(any(grepl("IMD Deprivation: [789]$", overall$Variable)))
  expect_true(all(overall$Lower <= overall$AME & overall$AME <= overall$Upper))

  strat_age <- summarise_rda_ame(env, "age")
  expect_gt(nrow(strat_age), 10)

  sc <- summarise_rda_scatter(env, "qualification")
  expect_gt(nrow(sc$draws), 20)
  expect_equal(nrow(sc$means), 2L)

  sucra <- summarise_rda_sucra(env, max_rank = 6)
  expect_false(any(grepl("IMD Deprivation: [789]$", sucra$Term)))
  expect_true(all(sucra$CumProb >= 0 & sucra$CumProb <= 1.0001))
  # Age >=45 is top determinant in ICT strat_ame_data once empty IMD 7-9 are excluded
  top_term <- sucra$Term[which.max(sucra$SUCRA_pct)]
  expect_match(top_term, "Age Group: >=45")
})

test_that("compute_rankogram_and_sucra calculates exact SUCRA & E[rank] live from MRP-ATEs", {
  lit_ame <- compute_ame_11(DEFAULT_PROFILE_NEWHAM, "Health Literacy")
  ict_ame <- compute_ame_11(DEFAULT_PROFILE_NEWHAM, "ICT Literacy")

  rk_lit <- compute_rankogram_and_sucra(lit_ame, max_rank = 4L)
  expect_equal(nrow(rk_lit$summary), 12L)
  expect_match(rk_lit$summary$Term[1], "Qualification")
  expect_match(rk_lit$summary$Term[2], "English")
  expect_true(all(rk_lit$curves$Rank <= 4L))
  expect_true(all(rk_lit$curves$CumProb >= 0 & rk_lit$curves$CumProb <= 1))
  expect_true(all(rk_lit$summary$SUCRA_pct >= 0 & rk_lit$summary$SUCRA_pct <= 100))

  rk_ict <- compute_rankogram_and_sucra(ict_ame, max_rank = 4L)
  expect_match(rk_ict$summary$Term[1], "Age: 45\\+")
})
