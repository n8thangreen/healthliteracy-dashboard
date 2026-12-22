# data-raw/build_england_mrp_cache.R
# Precomputes the 309-LA startup MRP cache (inst/england_la_mrp_cache_2021.rds)
# for both Skills for Life 2011 and OECD PIAAC 2023 (IPF + exact cell-level Independent modes)
# so app cold starts take ~1s instead of ~8s.
#
# Run from repo root after updating inst/stan_posterior_draws.rds or inst/england_la_covariates_2021.rds:
#   & "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" data-raw/build_england_mrp_cache.R

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
})

source("R/mrp_engine.R")
source("R/ipf_engine.R")
source("R/england_data.R")

stan_bundle <- load_stan_posterior("inst/stan_posterior_draws.rds")
hl_data_env <- load_healthliteracy_data("data/healthliteracy_data.rda")
newham_seed <- build_newham_joint_seed(hl_data_env, stan_bundle = stan_bundle, precompute_point_grid = TRUE)
g           <- read_england_lad_sf("inst/england_lad_2021_simplified.rds")

message("Precomputing 309-LA table for Skills for Life 2011 (IPF + Cell-Level Independent)...")
la_sfl <- build_england_la_table(
  g,
  cov_path    = "inst/england_la_covariates_2021.rds",
  joint_seed  = newham_seed,
  stan_bundle = stan_bundle,
  survey      = "sfl"
)

message("Precomputing 309-LA table for OECD PIAAC 2023 (IPF + Cell-Level Independent)...")
la_piaac <- build_england_la_table(
  g,
  cov_path    = "inst/england_la_covariates_2021.rds",
  joint_seed  = newham_seed,
  stan_bundle = stan_bundle,
  survey      = "piaac"
)

cache_obj <- list(
  sfl      = la_sfl,
  piaac    = la_piaac,
  built_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
)

saveRDS(cache_obj, "inst/england_la_mrp_cache_2021.rds", compress = "xz")
message("Saved inst/england_la_mrp_cache_2021.rds (", file.size("inst/england_la_mrp_cache_2021.rds"), " bytes)")
