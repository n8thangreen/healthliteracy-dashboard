# tests/testthat/test-england_data.R
library(testthat)

repo_root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
source(file.path(repo_root, "R", "mrp_engine.R"))
source(file.path(repo_root, "R", "england_data.R"))

test_that("load_england_spatial_data calculates all 309 real Census 2021 LAs via MRP in WGS84", {
  sp <- load_england_spatial_data(
    rds_path     = file.path(repo_root, "inst", "england_lad_2021_simplified.rds"),
    cov_path     = file.path(repo_root, "inst", "england_la_covariates_2021.rds"),
    geojson_path = file.path(repo_root, "inst", "england_lad.geojson")
  )

  expect_type(sp, "list")
  expect_true(all(c("las", "sf") %in% names(sp)))
  expect_equal(nrow(sp$las), 309L)
  expect_equal(nrow(sp$sf), 309L)
  expect_s3_class(sp$sf, "sf")
  expect_true(all(sf::st_is_valid(sp$sf)))
  expect_equal(sf::st_crs(sp$sf)$epsg, 4326L)

  # Real ONS Regions (9 official English regions, zero NAs)
  expect_equal(sum(is.na(sp$las$region)), 0L)
  expect_equal(length(unique(sp$las$region)), 9L)

  # Newham calculated directly from its real Census 2021 + IoD 2019 covariates via predict_profile_11
  newham <- sp$las[sp$las$la_name == "Newham", ]
  nh_mrp <- predict_profile_11(extract_la_profile(newham))
  expect_equal(newham$health_lit_pct,  nh_mrp$health_literacy)
  expect_equal(newham$hl_num_combined, nh_mrp$hln_combined)
  expect_equal(newham$numeracy_pct,    nh_mrp$numeracy)
  expect_equal(newham$it_lit_pct,      nh_mrp$ict_literacy)

  # Realistic England-wide SfL 2011 posterior MRP distribution aligned with GeoData (no copied values)
  expect_true(mean(sp$las$health_lit_pct) >= 34 && mean(sp$las$health_lit_pct) <= 44)
  expect_true(mean(sp$las$hl_num_combined) >= 48 && mean(sp$las$hl_num_combined) <= 62)

  # Combined HLN is a proper union: always >= max(Low Lit, Low Num) for all 309 LAs
  expect_true(all(sp$las$hl_num_combined >= pmax(sp$las$health_lit_pct, sp$las$numeracy_pct) - 0.1))
  expect_true(all(nzchar(sp$las$popup_text)))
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
  expect_gt(hln$sfl, hl$sfl)
  expect_gt(hln$sfl, num$sfl)
})

test_that("load_healthliteracy_data loads study objects", {
  env <- load_healthliteracy_data(file.path(repo_root, "data", "healthliteracy_data.rda"))
  expect_true(exists("ame_data", envir = env))
  expect_true(exists("strat_ame_data", envir = env))
  expect_true(exists("mrp_data", envir = env))
})
