# tests/testthat/test-modules.R
library(testthat)
library(shiny)

repo_root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
source(file.path(repo_root, "R", "mrp_engine.R"))
source(file.path(repo_root, "R", "ipf_engine.R"))
source(file.path(repo_root, "R", "england_data.R"))
source(file.path(repo_root, "R", "theme.R"))
source(file.path(repo_root, "R", "mod_overview.R"))
source(file.path(repo_root, "R", "mod_map_rankings.R"))
source(file.path(repo_root, "R", "mod_custom_profile.R"))
source(file.path(repo_root, "R", "mod_stratified.R"))
source(file.path(repo_root, "R", "mod_simulator.R"))
source(file.path(repo_root, "R", "mod_methodology.R"))

stan_bundle   <- load_stan_posterior(file.path(repo_root, "inst", "stan_posterior_draws.rds"))
default_profs <- load_default_profiles(file.path(repo_root, "inst", "england_la_covariates_2021.rds"))
hl_data_env   <- load_healthliteracy_data(file.path(repo_root, "data", "healthliteracy_data.rda"))
newham_seed   <- build_newham_joint_seed(hl_data_env, stan_bundle = stan_bundle)
spatial_data  <- load_england_spatial_data(
  rds_path    = file.path(repo_root, "inst", "england_lad_2021_simplified.rds"),
  cov_path    = file.path(repo_root, "inst", "england_la_covariates_2021.rds"),
  cache_path  = file.path(repo_root, "inst", "england_la_mrp_cache_2021.rds"),
  joint_seed  = newham_seed,
  stan_bundle = stan_bundle
)
benchmarks <- get_national_benchmarks(file.path(repo_root, "inst", "benchmarks.csv"))

test_that("mod_custom_profile_server computes Stan MRP for SfL & PIAAC and loads Camden preset", {
  testServer(
    mod_custom_profile_server,
    args = list(
      las         = spatial_data$las,
      benchmarks  = benchmarks,
      newham_seed = newham_seed,
      stan_bundle = stan_bundle
    ),
    {
      nh <- default_profs$newham
      session$setInputs(
        survey_source    = "sfl",
        corr_mode        = "ipf",
        pct_female       = nh$pct_female,
        pct_age_45plus   = nh$pct_age_45plus,
        pct_white        = nh$pct_white,
        pct_uk_born      = nh$pct_uk_born,
        pct_english_lang = nh$pct_english_lang,
        pct_qual_high    = nh$pct_qual_high,
        pct_working      = nh$pct_working,
        job_higher       = unname(nh$job_pct["higher"]),
        job_interm       = unname(nh$job_pct["intermediate"]),
        job_lower        = unname(nh$job_pct["lower"]),
        job_other        = unname(nh$job_pct["other"]),
        pct_own_home     = nh$pct_own_home,
        inc_low          = unname(nh$income_pct["low"]),
        inc_high         = unname(nh$income_pct["high"]),
        inc_other        = unname(nh$income_pct["other"]),
        dep_decile       = nh$dep_decile
      )
      res_ipf <- session$returned$prediction()
      expect_true(res_ipf$health_literacy >= 45 && res_ipf$health_literacy <= 62)
      expect_match(output$seed_footer, "Cell-level IPF")
      expect_match(output$kpi_hln, "%$")
      expect_match(output$kpi_hl,  "%$")
      expect_match(output$kpi_num, "%$")
      expect_match(output$kpi_ict, "%$")
      expect_match(output$cri_hl,  "95% CrI:")
      expect_no_error(output$custom_dimensions_chart)
      expect_no_error(output$custom_profile_composition)

      # Switch to Cell-level Independent marginals
      session$setInputs(corr_mode = "independent")
      expect_match(output$seed_footer, "Independent MRP")
      expect_match(output$cri_hl, "95% CrI:")

      # Switch to OECD PIAAC 2023
      session$setInputs(survey_source = "piaac", corr_mode = "ipf")
      expect_equal(output$kpi_ict, "N/A")
      expect_match(output$seed_footer, "PIAAC 2023")
      expect_no_error(output$custom_dimensions_chart)

      # Trigger Camden council preset button
      session$setInputs(preset_la_select = "Camden", load_la_btn = 1)
      expect_match(output$seed_footer, "Camden")
    }
  )
})

test_that("mod_map_rankings_server updates KPIs, map, table, and plots for SfL & PIAAC", {
  testServer(mod_map_rankings_server, args = list(spatial_data = spatial_data, benchmarks = benchmarks), {
    session$setInputs(
      survey_source         = "sfl",
      selected_la           = "Newham",
      map_metric            = "hl_num_combined",
      corr_mode             = "ipf",
      map_type              = "choropleth",
      sub_tabs              = "rankings_chart",
      ranking_region_filter = "All England Regions",
      ranking_top_n         = "20"
    )
    expect_equal(output$kpi_hl_val, paste0(spatial_data$las$ipf_health_lit_pct[spatial_data$las$la_name == "Newham"], "%"))
    expect_match(output$kpi_hln_title, "Newham")
    expect_match(output$kpi_hln_diff, "England mean")
    expect_no_error(output$england_map)
    expect_no_error(output$la_benchmark_bar)
    expect_no_error(output$ordered_ranking_barchart)
    expect_no_error(output$la_table)

    # Toggle to independent marginals
    session$setInputs(corr_mode = "independent")
    expect_equal(output$kpi_hl_val, paste0(spatial_data$las$health_lit_pct[spatial_data$las$la_name == "Newham"], "%"))

    # Toggle to OECD PIAAC 2023
    session$setInputs(survey_source = "piaac", corr_mode = "ipf")
    expect_equal(
      output$kpi_hl_val,
      paste0(spatial_data$las_by_survey$piaac$ipf_health_lit_pct[spatial_data$las_by_survey$piaac$la_name == "Newham"], "%")
    )
    expect_match(output$kpi_third_title, "Numeracy")
    expect_no_error(output$la_benchmark_bar)
    expect_no_error(output$ordered_ranking_barchart)
    expect_no_error(output$la_table)
  })
})

test_that("mod_stratified_server works in SfL, PIAAC, subgroup-stratified, and raw RDA modes", {
  dummy_custom <- list(
    inputs      = reactive(default_profs$newham),
    prediction  = reactive(predict_profile_ipf(default_profs$newham, newham_seed)),
    active_seed = reactive(newham_seed)
  )

  testServer(
    mod_stratified_server,
    args = list(
      las            = spatial_data$las,
      hl_data_env    = hl_data_env,
      custom_profile = dummy_custom,
      newham_seed    = newham_seed,
      stan_bundle    = stan_bundle
    ),
    {
      # Live Stan MRP (SfL 2011) — default PIE / PAR estimand
      session$setInputs(
        data_source      = "mrp",
        estimand         = "pie",
        modifiable_only  = FALSE,
        survey_source    = "sfl",
        strat_la         = "Newham",
        strat_metric     = "Health Literacy",
        live_stratum_var = "Overall",
        corr_mode        = "ipf",
        mrp_scatter_cov  = "qualification",
        dyn_max_rank     = 4
      )
      expect_no_error(output$forest_plot)
      expect_no_error(output$scatter_plot)
      expect_no_error(output$sucra_plot)
      expect_no_error(output$sucra_table)

      # Switch across AME, ATT, and Modifiable-only filter
      session$setInputs(estimand = "ame", modifiable_only = TRUE)
      expect_no_error(output$forest_plot)
      expect_no_error(output$sucra_plot)
      expect_no_error(output$sucra_table)

      session$setInputs(estimand = "att", modifiable_only = FALSE)
      expect_no_error(output$forest_plot)
      expect_no_error(output$sucra_table)

      # Subgroup-stratified live PIE
      session$setInputs(estimand = "pie", live_stratum_var = "sex")
      expect_no_error(output$forest_plot)

      # All outcomes side-by-side
      session$setInputs(live_stratum_var = "Overall", strat_metric = "All")
      expect_no_error(output$forest_plot)

      # OECD PIAAC 2023 mode
      session$setInputs(survey_source = "piaac", strat_metric = "Health Literacy")
      expect_no_error(output$forest_plot)
      expect_no_error(output$sucra_plot)
      expect_no_error(output$scatter_plot)

      # Raw Stan ICT posterior draws (.rda) mode
      session$setInputs(
        data_source = "rda_ict",
        stratum_var = "Overall",
        scatter_cov = "qualification",
        sucra_top_k = 4
      )
      expect_no_error(output$forest_plot)
      expect_no_error(output$scatter_plot)
      expect_no_error(output$sucra_plot)
      expect_no_error(output$sucra_table)
    }
  )
})

test_that("mod_simulator_server produces counterfactual Stan ATE & ATT for SfL 2011 and PIAAC 2023", {
  dummy_custom <- list(
    inputs      = reactive(default_profs$newham),
    prediction  = reactive(predict_profile_ipf(default_profs$newham, newham_seed)),
    active_seed = reactive(newham_seed)
  )

  testServer(
    mod_simulator_server,
    args = list(
      las            = spatial_data$las,
      custom_profile = dummy_custom,
      newham_seed    = newham_seed,
      stan_bundle    = stan_bundle
    ),
    {
      session$setInputs(
        survey_source = "sfl",
        sim_la        = "Newham",
        sim_type      = "qual_uplift",
        sim_reach     = 30,
        corr_mode     = "ipf"
      )
      expect_match(output$post_hln, "%$")
      expect_match(output$post_hl,  "%$")
      expect_match(output$gain_hl,  "ATE: -[0-9]")
      expect_no_error(output$policy_summary_box)
      expect_no_error(output$sim_before_after_chart)
      expect_no_error(output$sim_domain_reductions)

      # Switch to PIAAC 2023 + Custom Profile Builder
      session$setInputs(
        survey_source = "piaac",
        sim_la        = "Custom Profile Builder",
        sim_type      = "combined_package",
        sim_reach     = 40,
        corr_mode     = "independent"
      )
      expect_equal(output$post_ict, "N/A")
      expect_match(output$gain_hl, "ATE: -[0-9]")
      expect_no_error(output$sim_domain_reductions)
    }
  )
})

test_that("UI renders clean bslib Bootstrap 5 HTML with UCL logo, diagnostics table, and collapsed accordions", {
  ui_html <- paste(
    as.character(mod_overview_ui("ov")),
    as.character(mod_map_rankings_ui("mr", spatial_data$las, benchmarks)),
    as.character(mod_custom_profile_ui("cp", spatial_data$las)),
    as.character(mod_stratified_ui("st", spatial_data$las, hl_data_env)),
    as.character(mod_simulator_ui("sm", spatial_data$las)),
    as.character(mod_methodology_ui("md", stan_bundle = stan_bundle)),
    collapse = "\n"
  )

  expect_true(grepl("ucl-logo-primary.svg", ui_html, fixed = TRUE))
  expect_true(grepl("bslib-value-box", ui_html, fixed = TRUE))
  expect_true(grepl("bslib-full-screen-enter", ui_html, fixed = TRUE))
  expect_true(grepl("Max R-hat", ui_html, fixed = TRUE))
  expect_true(grepl("OECD PIAAC 2023", ui_html, fixed = TRUE))

  cp_html <- as.character(mod_custom_profile_ui("cp", spatial_data$las))
  expect_false(grepl("accordion-collapse collapse show", cp_html, fixed = TRUE))
  expect_true(grepl("Load Any Council Baseline", cp_html, fixed = TRUE))
  expect_true(grepl("Upload Local Survey Data", cp_html, fixed = TRUE))
})
