# tests/testthat/test-mrp_engine.R
library(testthat)

repo_root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
source(file.path(repo_root, "R", "mrp_engine.R"))
source(file.path(repo_root, "R", "england_data.R"))

stan_bundle   <- load_stan_posterior(file.path(repo_root, "inst", "stan_posterior_draws.rds"))
default_profs <- load_default_profiles(file.path(repo_root, "inst", "england_la_covariates_2021.rds"))

test_that("normalize_weights safely handles zero, negative, and unnormalized vectors", {
  w1 <- normalize_weights(c(20, 30, 50))
  expect_equal(sum(w1), 1)
  expect_equal(w1, c(0.2, 0.3, 0.5))

  w_zero <- normalize_weights(c(0, 0, 0), default = c(1, 2, 1))
  expect_equal(sum(w_zero), 1)
  expect_equal(w_zero, c(0.25, 0.5, 0.25))
  expect_true(all(is.finite(w_zero)))
})

test_that("compute_hln_union satisfies union probability bounds using empirical SfL rho", {
  expect_true(stan_bundle$empirical_rho > 0.40 && stan_bundle$empirical_rho < 0.50)
  u <- compute_hln_union(0.43, 0.49, rho = stan_bundle$empirical_rho)
  expect_gt(u, 0.49)
  expect_lt(u, 0.43 + 0.49)
  expect_true(u >= 0.55 && u <= 0.65)
})

test_that("predict_profile_11 evaluates real Stan MCMC posterior draws with valid 95% CrIs", {
  base_nh <- predict_profile_11(default_profs$newham, stan_bundle = stan_bundle)
  base_en <- predict_profile_11(default_profs$england, stan_bundle = stan_bundle)

  # Newham has higher % low literacy than England average; CrIs strictly bracket posterior mean
  expect_gt(base_nh$health_literacy, base_en$health_literacy)
  expect_gt(base_nh$hln_combined, base_en$hln_combined)
  expect_gt(base_nh$hln_combined, max(base_nh$health_literacy, base_nh$numeracy))
  expect_true(base_nh$cri$health_literacy[1] < base_nh$health_literacy &&
              base_nh$health_literacy < base_nh$cri$health_literacy[2])
  expect_equal(length(base_nh$draws$health_literacy), 250L)

  # Raising English first language and qualification REDUCES % low Health Literacy
  p_eng <- default_profs$newham
  p_eng$pct_english_lang <- 95
  expect_lt(predict_profile_11(p_eng, stan_bundle = stan_bundle)$health_literacy, base_nh$health_literacy)

  p_qual <- default_profs$newham
  p_qual$pct_qual_high <- 90
  expect_lt(predict_profile_11(p_qual, stan_bundle = stan_bundle)$health_literacy, base_nh$health_literacy)

  # Zero-sum multi-category weights fall back safely without NaN
  p_zero <- default_profs$newham
  p_zero$job_pct    <- c(0, 0, 0, 0)
  p_zero$income_pct <- c(0, 0, 0)
  res_z <- predict_profile_11(p_zero, stan_bundle = stan_bundle)
  expect_true(is.finite(res_z$health_literacy))
  expect_true(is.finite(res_z$hln_combined))
  expect_true(is.finite(res_z$ict_literacy))
  expect_true(is.finite(res_z$numeracy))
})

test_that("compute_ame_11 produces real Stan posterior AMEs matching BMC Public Health signs", {
  ame_hl  <- compute_ame_11(default_profs$newham, metric = "Health Literacy", stan_bundle = stan_bundle)
  ame_num <- compute_ame_11(default_profs$newham, metric = "Numeracy",        stan_bundle = stan_bundle)
  ame_ict <- compute_ame_11(default_profs$newham, metric = "ICT Literacy",    stan_bundle = stan_bundle)

  expect_equal(nrow(ame_hl), 12L)
  expect_true(all(ame_hl$Lower < ame_hl$AME & ame_hl$AME < ame_hl$Upper))
  expect_true(is.matrix(attr(ame_hl, "ate_draws")))
  expect_equal(nrow(attr(ame_hl, "ate_draws")), 250L)

  # Qualification >=Level 2 reduces P(Low) across all 3 outcomes (negative AME)
  expect_lt(ame_hl$AME[grepl("Qualification", ame_hl$Variable)],  -0.15)
  expect_lt(ame_num$AME[grepl("Qualification", ame_num$Variable)], -0.05)
  expect_lt(ame_ict$AME[grepl("Qualification", ame_ict$Variable)], -0.05)

  # Age 45+ is the #1 positive determinant of Low ICT Literacy
  top_ict <- ame_ict$Variable[which.max(abs(ame_ict$AME))]
  expect_match(top_ict, "Age: 45\\+")
  expect_gt(ame_ict$AME[grepl("Age: 45\\+", ame_ict$Variable)], 0.10)

  # English language strongly reduces Low Literacy but is near zero for ICT
  expect_lt(ame_hl$AME[grepl("English", ame_hl$Variable)], -0.10)
  expect_lt(abs(ame_ict$AME[grepl("English", ame_ict$Variable)]), 0.05)

  # Male sex improves (reduces Low) Numeracy
  expect_lt(ame_num$AME[grepl("Sex: Male", ame_num$Variable)], -0.03)
})

test_that("simulate_counterfactual_intervention reduces % LOW monotonically with valid Bayesian CrIs", {
  sim_20 <- simulate_counterfactual_intervention(default_profs$newham, "qual_uplift", 20, stan_bundle = stan_bundle)
  sim_50 <- simulate_counterfactual_intervention(default_profs$newham, "qual_uplift", 50, stan_bundle = stan_bundle)
  sim_80 <- simulate_counterfactual_intervention(default_profs$newham, "qual_uplift", 80, stan_bundle = stan_bundle)

  # Beneficial policy shifts REDUCE P(Low) -> negative ATE
  expect_lt(sim_50$ate$health_literacy, -2.0)
  expect_lt(sim_50$post_intervention$health_literacy, sim_50$baseline$health_literacy)
  expect_true(sim_50$ate_cri$health_literacy[1] <= sim_50$ate$health_literacy &&
              sim_50$ate$health_literacy <= sim_50$ate_cri$health_literacy[2])

  # Monotonicity in reach_pct
  expect_lt(sim_50$ate$health_literacy, sim_20$ate$health_literacy)
  expect_lt(sim_80$ate$health_literacy, sim_50$ate$health_literacy)

  # All 5 counterfactual policy levers execute cleanly
  for (lever in c("qual_uplift", "esol_english", "job_progression", "housing_deprivation", "combined_package")) {
    res <- simulate_counterfactual_intervention(default_profs$newham, lever, 30, stan_bundle = stan_bundle)
    expect_lt(res$ate$health_literacy, 0)
    expect_equal(nrow(res$domain_reductions), 4L)
  }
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
  top_term <- sucra$Term[which.max(sucra$SUCRA_pct)]
  expect_match(top_term, "Age Group: >=45")
})

test_that("compute_rankogram_and_sucra computes exact SUCRA & E[rank] directly from Stan draws", {
  lit_ame <- compute_ame_11(default_profs$newham, "Health Literacy", stan_bundle = stan_bundle)
  ict_ame <- compute_ame_11(default_profs$newham, "ICT Literacy",    stan_bundle = stan_bundle)

  rk_lit <- compute_rankogram_and_sucra(lit_ame, max_rank = 4L)
  expect_equal(nrow(rk_lit$summary), 12L)
  expect_true(any(grepl("Qualification|IMD|English", head(rk_lit$summary$Term, 3))))
  expect_true(all(rk_lit$curves$Rank <= 4L))
  expect_true(all(rk_lit$curves$CumProb >= 0 & rk_lit$curves$CumProb <= 1))
  expect_true(all(rk_lit$summary$SUCRA_pct >= 0 & rk_lit$summary$SUCRA_pct <= 100))

  rk_ict <- compute_rankogram_and_sucra(ict_ame, max_rank = 4L)
  expect_match(rk_ict$summary$Term[1], "Age: 45\\+")
})
