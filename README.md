# Health Literacy Dashboard

Interactive R Shiny (`bslib` / Bootstrap 5) dashboard for the UCL & London Borough of Newham Health Literacy Knowledge Exchange project (KEIF).

This repository contains the modular Shiny application, small-area MRP/AME/ATE analytics engine, simplified ONS Local Authority boundaries, and Bayesian study outputs used to explore health literacy, IT literacy, and numeracy across Newham and England. It draws inspiration from the University of Southampton's [Health Literacy Tool](https://www.geodata.soton.ac.uk/geodata/themes/GIS_and_spatial_analysis/?story_id=38).

Published on Posit Cloud Connect:
https://019fcd9f-16a8-15d0-4b1b-27cdca68c3c8.share.connect.posit.cloud/

## Architecture

- `app.R` — Lightweight `bslib::page_navbar()` shell wiring all modules and loading static data once at startup
- `data-raw/build_england_census_2021.R` — Reproducible script downloading official ONS Census 2021 Topic Summaries (TS004, TS007A, TS008, TS021, TS024, TS054, TS062, TS066, TS067), MHCLG IoD 2019 File 10 (IMD & Income), ONS 2021 LAD-to-Region lookup, and ONS December 2021 LAD (BGC) boundaries into `inst/england_la_covariates_2021.rds` and `inst/england_lad_2021_simplified.rds`
- `R/ipf_engine.R` — Vectorized Deming–Stephan Iterative Proportional Fitting (IPF) cell-level post-stratification engine (3,072-cell Newham survey correlation seed), plus anonymized local resident survey CSV/Excel upload parser & downloadable template
- `R/england_data.R` — Loads real ONS Census 2021 + IoD 2019 covariates for all 309 English Local Authorities and computes both IPF cell-level and independent-marginal MRP low-literacy prevalence
- `R/mrp_engine.R` — Unified 11-covariate logistic MRP/AME/ATE engine calibrated to Green & Hawkings (BMC Public Health) Table 2 on the `% Low` polarity scale, plus real posterior draw summarizers (`ame_data`, `strat_ame_data`)
- `R/theme.R` — Shared Bootstrap 5 `ke_theme()`, brand palette, accessible `bsicons` tooltip/provenance badge helpers, and responsive Plotly wrapper
- `R/mod_overview.R` — Overview landing page with module launch cards and national `% Low` benchmark overview
- `R/mod_map_rankings.R` — Interactive `leafletProxy()` England patchwork quilt map (diverging Green–Yellow–Red palette centered on England mean), council KPI cards, metric-matched ordered rankings, and searchable `DT` table for all 309 English Local Authorities
- `R/mod_custom_profile.R` — Custom demographic profile builder with flush sidebar accordions and live weight normalization feedback
- `R/mod_stratified.R` — Stratified AME forest plots, category scatter plots, and SUCRA ranking curves backed by real UCL/Newham Bayesian posterior draws (`data/healthliteracy_data.rda`) plus an illustrative England LA mode
- `R/mod_simulator.R` — What-If policy intervention simulator computing logit-scale Individual (ITE) and population Average Treatment Effects (ATE)
- `R/mod_methodology.R` — MRP methodology overview, data provenance notes, and downloadable project documentation
- `tests/testthat/` — Automated unit tests and `shiny::testServer()` module tests

## Screenshot

![Health Literacy Dashboard screenshot](images/screenshot.png)
*Health Literacy Knowledge Exchange Platform — interactive dashboard showing modules, background and benchmark charts.*

## Requirements

- R (>= 4.4)
- Required R packages: `shiny`, `bslib`, `bsicons`, `ggplot2`, `plotly`, `leaflet`, `dplyr`, `tidyr`, `sf`, `DT`, `readxl`
- Optional for testing: `testthat`

Install required packages with:

```r
install.packages(c(
  "shiny", "bslib", "bsicons", "ggplot2", "plotly",
  "leaflet", "dplyr", "tidyr", "sf", "DT", "testthat"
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

- `data/healthliteracy_data.rda` contains aggregated Bayesian MRP/AME posterior outputs from the UCL & Newham Council study (no personally identifying information).
- `inst/england_lad_simplified.rds` is a topology-preserving simplified cache derived from `inst/england_lad.geojson` for fast map rendering.

## Development & Contributing

Contributions, issues, and feature requests are welcome:

1. Fork the repository
2. Create a feature branch: `git checkout -b my-feature`
3. Make changes and add/update tests in `tests/testthat/`
4. Run `testthat::test_dir("tests/testthat")`
5. Commit, push, and open a pull request
