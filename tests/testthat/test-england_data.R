# tests/testthat/test-england_data.R
library(testthat)

repo_root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
source(file.path(repo_root, "R", "mrp_engine.R"))
source(file.path(repo_root, "R", "ipf_engine.R"))
source(file.path(repo_root, "R", "england_data.R"))

test_that("load_england_spatial_data loads cached 309 LAs for both SfL 2011 and PIAAC 2023 in WGS84", {
  sp <- load_england_spatial_data(
    rds_path   = file.path(repo_root, "inst", "england_lad_2021_simplified.rds"),
    cov_path   = file.path(repo_root, "inst", "england_la_covariates_2021.rds"),
    cache_path = file.path(repo_root, "inst", "england_la_mrp_cache_2021.rds")
  )

  expect_type(sp, "list")
  expect_true(isTRUE(sp$from_cache))
  expect_true(all(c("las", "sf", "las_by_survey", "sf_by_survey") %in% names(sp)))
  expect_equal(nrow(sp$las), 309L)
  expect_equal(nrow(sp$sf), 309L)
  expect_equal(nrow(sp$las_by_survey$piaac), 309L)
  expect_s3_class(sp$sf, "sf")
  expect_true(all(sf::st_is_valid(sp$sf)))
  expect_equal(sf::st_crs(sp$sf)$epsg, 4326L)

  # Real ONS Regions (9 official English regions, zero NAs)
  expect_equal(sum(is.na(sp$las$region)), 0L)
  expect_equal(length(unique(sp$las$region)), 9L)

  # Realistic England-wide SfL 2011 Stan MCMC MRP distribution (both IPF and cell-level Independent!)
  expect_true(mean(sp$las$ipf_health_lit_pct) >= 36 && mean(sp$las$ipf_health_lit_pct) <= 47)
  expect_true(mean(sp$las$ipf_hl_num_combined) >= 54 && mean(sp$las$ipf_hl_num_combined) <= 66)
  # Cell-level Independent Low ICT eliminates Jensen's inequality bias (~8-11%, NOT ~4%)
  expect_true(mean(sp$las$it_lit_pct) >= 6.5 && mean(sp$las$it_lit_pct) <= 13.0)
  expect_true(mean(sp$las$ipf_it_lit_pct) >= 6.5 && mean(sp$las$ipf_it_lit_pct) <= 13.0)

  # Combined HLN is a proper union: always >= max(Low Lit, Low Num) for all 309 LAs
  expect_true(all(sp$las$hl_num_combined >= pmax(sp$las$health_lit_pct, sp$las$numeracy_pct) - 0.1))
  expect_true(all(sp$las$ipf_hl_num_combined >= pmax(sp$las$ipf_health_lit_pct, sp$las$ipf_numeracy_pct) - 0.1))
  expect_true(all(nzchar(sp$las$popup_text)))
  expect_true(all(nzchar(sp$las$ipf_popup_text)))

  # PIAAC 2023 309-LA table has valid Lit/Num/HLN and NA for ICT
  piaac_las <- sp$las_by_survey$piaac
  expect_true(all(is.finite(piaac_las$ipf_hl_num_combined)))
  expect_true(all(is.finite(piaac_las$ipf_health_lit_pct)))
  expect_true(all(is.finite(piaac_las$ipf_numeracy_pct)))
  expect_true(all(is.na(piaac_las$ipf_it_lit_pct)))
  expect_true(all(piaac_las$ipf_hl_num_combined >= pmax(piaac_las$ipf_health_lit_pct, piaac_las$ipf_numeracy_pct) - 0.1))
})

test_that("get_benchmark_for_metric reads distinct % LOW benchmarks from inst/benchmarks.csv", {
  bm <- get_national_benchmarks(file.path(repo_root, "inst", "benchmarks.csv"))

  hln <- get_benchmark_for_metric("hl_num_combined", bm)
  hl  <- get_benchmark_for_metric("health_lit_pct", bm)
  num <- get_benchmark_for_metric("numeracy_pct", bm)
  ict <- get_benchmark_for_metric("it_lit_pct", bm)

  expect_equal(hln$sfl, 59.9)
  expect_equal(hl$sfl,  43.4)
  expect_equal(num$sfl, 49.1)
  expect_equal(ict$sfl,  9.4)
  expect_equal(hln$geodata, 58.3)
  expect_equal(hl$geodata,  38.7)
  expect_true(is.finite(hln$piaac) && hln$piaac > hl$piaac)
  expect_true(is.na(ict$piaac))
  expect_gt(hln$sfl, hl$sfl)
  expect_gt(hln$sfl, num$sfl)
})

test_that("load_healthliteracy_data loads study objects", {
  env <- load_healthliteracy_data(file.path(repo_root, "data", "healthliteracy_data.rda"))
  expect_true(exists("ame_data", envir = env))
  expect_true(exists("strat_ame_data", envir = env))
  expect_true(exists("mrp_data", envir = env))
})
