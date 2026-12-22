# Health Literacy Dashboard

Interactive R Shiny (`bslib` / Bootstrap 5) dashboard for the UCL, London Borough of Newham, and London Borough of Camden Health Literacy Knowledge Exchange project (KEIF).

This repository contains the modular Shiny application, real Bayesian Stan HMC/NUTS MRP/AME/ATE analytics engine (supporting both **ONS Skills for Life 2011** and **OECD PIAAC 2023**), vectorized 3,072-cell IPF post-stratification, simplified ONS December 2021 Local Authority boundaries, and local resident survey upload workflow. It draws inspiration from the University of Southampton's [Health Literacy Tool](https://www.geodata.soton.ac.uk/geodata/themes/GIS_and_spatial_analysis/?story_id=38).

Published on Posit Connect Cloud:
https://connect.posit.cloud/n8thangreen/content/019fd0ff-615a-db49-bc55-d668e5013902

## Architecture

- `app.R` — Lightweight `bslib::page_navbar()` shell wiring all 6 modules and loading static data once at startup
- `data-raw/build_england_census_2021.R` — Reproducible script downloading official ONS Census 2021 Topic Summaries (TS004, TS007A, TS008, TS021, TS024, TS054, TS062, TS066, TS067), MHCLG IoD 2019 File 10 (IMD & Income), ONS 2021 LAD-to-Region lookup, and ONS December 2021 LAD (BGC) boundaries into `inst/england_la_covariates_2021.rds` and `inst/england_lad_2021_simplified.rds`
- `data-raw/build_stan_posterior.R` — Reproducible offline Bayesian Stan HMC/NUTS pipeline (`rstanarm::stan_glm`, 4 chains, Kish effective-sample-size weights) fitting 4 **Skills for Life 2011** models (11 covariates: HLN, Literacy L2, Numeracy L1, ICT EL3) and 3 **OECD PIAAC 2023** models (6 observed covariates: HLN, Literacy L2, Numeracy L1), saving 400 thinned posterior draws per model + convergence diagnostics into `inst/stan_posterior_draws.rds` and weighted survey benchmarks into `inst/benchmarks.csv`
- `data-raw/build_england_mrp_cache.R` — Precomputes `inst/england_la_mrp_cache_2021.rds` for all 309 English Local Authorities across both SfL 2011 and PIAAC 2023 (IPF + exact cell-level Independent modes) for fast Posit Connect Cloud startup
- `R/ipf_engine.R` — Vectorized Deming–Stephan IPF raking + exact cell-level product-weight Independent MRP engine (3,072-cell grid), subgroup-stratified live MRP-ATEs, and anonymized local resident survey CSV/Excel upload parser & template generator
- `R/mrp_engine.R` — Bayesian Stan posterior prediction, MRP-ATE, Rankogram/SUCRA, and true counterfactual covariate-shift policy simulator (zero hardcoded slopes or magic multipliers)
- `R/england_data.R` — Loads ONS 2021 polygons, precomputed 309-LA MRP caches (with live fallback), and `inst/benchmarks.csv`
- `R/theme.R` — Shared Bootstrap 5 `ke_theme()`, brand palette, accessible `bsicons` tooltip/provenance badge helpers, and responsive Plotly wrapper
- `R/mod_overview.R` — Overview landing page with UCL & Newham branding, module launch cards, and national `% Low` benchmark overview
- `R/mod_map_rankings.R` — Interactive `leafletProxy()` England patchwork map (SfL 2011 & PIAAC 2023 toggle, selected-council highlight + zoom-to-selected, council KPI cards, ordered rankings, searchable `DT` table, and CSV download)
- `R/mod_custom_profile.R` — Custom 11-covariate profile builder with any-council Census 2021 baseline loader (e.g., Camden, Newham), SfL/PIAAC toggle, IPF/Independent toggle, and local survey CSV/XLSX upload
- `R/mod_stratified.R` — Live Stan MRP-ATE forest plots (overall or subgroup-stratified), Rankogram/SUCRA tables, and category scatter plots for SfL 2011 & PIAAC 2023, plus raw Newham ICT posterior draws (`data/healthliteracy_data.rda`)
- `R/mod_simulator.R` — Counterfactual covariate-shift policy simulator across 400 Stan HMC draws showing population ATE, implied ATT on reached residents, 95% CrIs, and downloadable CSV scenario briefs
- `R/mod_methodology.R` — MRP methodology, live Stan MCMC convergence diagnostics table (`R-hat`, Bulk ESS), data provenance notes, and downloadable project documents
- `tests/testthat/` — Automated unit tests and `shiny::testServer()` module tests

## Requirements

- R (>= 4.4)
- Runtime R packages: `shiny`, `bslib`, `bsicons`, `ggplot2`, `plotly`, `leaflet`, `dplyr`, `tidyr`, `sf`, `DT`, `readxl`
- Optional for testing / offline model refitting: `testthat`, `rstanarm`, `jsonlite`

Install runtime packages with:

```r
install.packages(c(
  "shiny", "bslib", "bsicons", "ggplot2", "plotly",
  "leaflet", "dplyr", "tidyr", "sf", "DT", "readxl", "testthat"
))
```

## Running the dashboard locally

Open this project in RStudio (or a terminal in the repo root) and run:

```r
shiny::runApp("app.R")
```

Run the automated test suite with:

```r
testthat::test_dir("tests/testthat")
```

## Data

- `inst/stan_posterior_draws.rds` contains 400 thinned Bayesian Stan HMC/NUTS posterior draws per outcome for SfL 2011 and PIAAC 2023 (zero Stan/C++ dependencies required at runtime on Posit Connect Cloud).
- `inst/england_la_covariates_2021.rds`, `inst/england_lad_2021_simplified.rds`, and `inst/england_la_mrp_cache_2021.rds` contain official ONS Census 2021 + MHCLG IoD 2019 covariates, simplified ONS December 2021 LAD polygons, and precomputed 309-LA MRP tables.
- `data/healthliteracy_data.rda` contains aggregated Bayesian MRP/AME posterior outputs from the UCL & Newham Council study (no personally identifying information).
