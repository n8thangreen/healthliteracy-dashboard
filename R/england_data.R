# R/england_data.R
# Official ONS 2021 Local Authority Boundaries + Real Census 2021 / IoD 2019 Covariates
# Supports both Skills for Life 2011 (11 covariates) and OECD PIAAC 2023 (6 observed covariates),
# computing both IPF Cell-Level MRP and Exact Cell-Level Independent MRP per LA,
# with fast startup loading from inst/england_la_mrp_cache_2021.rds.

library(dplyr)
library(sf)

#' Load health literacy study datasets (Newham/UCL Bayesian MRP outputs)
load_healthliteracy_data <- function(rda_path = "data/healthliteracy_data.rda") {
  data_env <- new.env(parent = emptyenv())
  if (file.exists(rda_path)) {
    load(rda_path, envir = data_env)
  }
  data_env
}

#' Read simplified ONS December 2021 English Local Authority polygons (309 LAs, WGS84)
read_england_lad_sf <- function(rds_path = "inst/england_lad_2021_simplified.rds") {
  if (!file.exists(rds_path)) {
    stop("Spatial LAD file not found at ", rds_path,
         ". Run data-raw/build_england_census_2021.R to generate it.")
  }
  readRDS(rds_path)
}

#' Format popup HTML vector comparing each LA against the England mean
build_la_popups <- function(la_name, region, hln, hl, num, ict, dep_decile, imd_score,
                            mode_label, survey = "sfl") {
  mean_hln <- round(mean(hln, na.rm = TRUE), 1)
  mean_hl  <- round(mean(hl,  na.rm = TRUE), 1)
  mean_num <- round(mean(num, na.rm = TRUE), 1)
  has_ict  <- !all(is.na(ict))
  mean_ict <- if (has_ict) round(mean(ict, na.rm = TRUE), 1) else NA_real_

  esc <- htmltools::htmlEscape
  fmt_diff <- function(val, ref) {
    d <- round(val - ref, 1)
    if (d > 0) paste0("<span style='color:#C0392B;'>+", d, " pp above mean (worse)</span>")
    else if (d < 0) paste0("<span style='color:#1E8449;'>", d, " pp below mean (better)</span>")
    else "<span style='color:#5D6D7E;'>at England mean</span>"
  }

  ict_line <- if (has_ict) {
    paste0("<div><b>Low ICT Literacy (EL3):</b> ", ict, "% <span style='color:#5D6D7E;'>(Mean: ", mean_ict, "%)</span></div>")
  } else {
    "<div style='color:#7F8C8D; font-size:0.85em;'><b>Low ICT Literacy:</b> Not measured in PIAAC 2023</div>"
  }

  paste0(
    "<div style='font-family: Inter, sans-serif; min-width: 245px;'>",
    "<h6 style='margin: 0 0 6px 0; color: #1B4F72; font-weight: 600;'>",
    esc(la_name), " <span style='font-weight:400; color:#5D6D7E;'>(", esc(region), ")</span></h6>",
    "<div style='font-size:0.85em; color:#5D6D7E; margin-bottom:4px;'>Estimated prevalence of <b>low</b> literacy (lower = better):</div>",
    "<div><b>Low HL &amp; Numeracy (HLN):</b> ", hln, "% <span style='color:#5D6D7E;'>(Mean: ", mean_hln, "%)</span></div>",
    "<div style='font-size:0.85em; margin-bottom:4px;'>", vapply(hln, fmt_diff, character(1), ref = mean_hln), "</div>",
    "<div><b>Low Health Literacy (L2):</b> ", hl, "% <span style='color:#5D6D7E;'>(Mean: ", mean_hl, "%)</span></div>",
    "<div><b>Low Numeracy (L1):</b> ", num, "% <span style='color:#5D6D7E;'>(Mean: ", mean_num, "%)</span></div>",
    ict_line,
    "<div style='margin-top:5px; padding-top:4px; border-top:1px solid #EAECEE; color:#5D6D7E; font-size:0.82em;'>",
    "IMD Decile: ", dep_decile, "/10 (Score ", imd_score, ") &middot; <em>", esc(mode_label), "</em>",
    "</div></div>"
  )
}

#' Compute MRP estimates for every English LA from real ONS Census 2021 + IoD 2019 covariates
#' for a chosen training survey ("sfl" or "piaac")
build_england_la_table <- function(g,
                                   cov_path = "inst/england_la_covariates_2021.rds",
                                   joint_seed = NULL,
                                   stan_bundle = NULL,
                                   survey = c("sfl", "piaac")) {
  survey <- match.arg(survey)
  if (!file.exists(cov_path)) {
    stop("Census 2021 + IMD 2019 covariate file not found at ", cov_path,
         ". Run data-raw/build_england_census_2021.R to generate it.")
  }

  cov_df   <- readRDS(cov_path)
  code_col <- if ("LAD21CD" %in% names(g)) "LAD21CD" else "LAD13CD"
  name_col <- if ("LAD21NM" %in% names(g)) "LAD21NM" else "LAD13NM"

  pts_wgs84 <- sf::st_geometry(g) |>
    sf::st_transform(27700) |>
    sf::st_point_on_surface() |>
    sf::st_transform(4326)
  coords_mat <- sf::st_coordinates(pts_wgs84)

  geo_meta <- data.frame(
    la_code  = as.character(g[[code_col]]),
    geo_name = as.character(g[[name_col]]),
    lat      = as.numeric(coords_mat[, 2]),
    lng      = as.numeric(coords_mat[, 1]),
    stringsAsFactors = FALSE
  )

  joined <- geo_meta |>
    left_join(cov_df, by = "la_code") |>
    mutate(la_name = ifelse(is.na(la_name), geo_name, la_name))

  n <- nrow(joined)
  low_hl  <- numeric(n)
  low_hln <- numeric(n)
  low_num <- numeric(n)
  low_ict <- numeric(n)

  use_ipf <- !is.null(joint_seed) && exists("predict_profile_ipf", mode = "function")
  ipf_hl  <- numeric(n)
  ipf_hln <- numeric(n)
  ipf_num <- numeric(n)
  ipf_ict <- numeric(n)

  for (i in seq_len(n)) {
    prof <- list(
      pct_female       = joined$pct_female[i],
      pct_age_45plus   = joined$pct_age_45plus[i],
      pct_white        = joined$pct_white[i],
      pct_uk_born      = joined$pct_uk_born[i],
      pct_english_lang = joined$pct_english_lang[i],
      pct_qual_high    = joined$pct_qual_high[i],
      pct_working      = joined$pct_working[i],
      job_pct = c(
        higher       = joined$job_higher[i],
        intermediate = joined$job_interm[i],
        lower        = joined$job_lower[i],
        other        = joined$job_other[i]
      ),
      income_pct = c(
        low   = joined$inc_low[i],
        high  = joined$inc_high[i],
        other = joined$inc_other[i]
      ),
      pct_own_home = joined$pct_own_home[i],
      dep_decile   = joined$dep_decile[i],
      imd_score    = joined$imd_score[i]
    )

    if (use_ipf) {
      # Cell-level Independent product weights (exact, zero Jensen bias, fast point_only)
      pred_ind   <- predict_profile_ipf(prof, joint_seed, point_only = TRUE, survey = survey, corr_mode = "independent")
      low_hl[i]  <- pred_ind$health_literacy
      low_hln[i] <- pred_ind$hln_combined
      low_num[i] <- pred_ind$numeracy
      low_ict[i] <- pred_ind$ict_literacy

      # Cell-level IPF raked weights using Newham correlation seed
      pred_ipf   <- predict_profile_ipf(prof, joint_seed, point_only = TRUE, survey = survey, corr_mode = "ipf")
      ipf_hl[i]  <- pred_ipf$health_literacy
      ipf_hln[i] <- pred_ipf$hln_combined
      ipf_num[i] <- pred_ipf$numeracy
      ipf_ict[i] <- pred_ipf$ict_literacy
    } else {
      pred <- predict_profile_11(prof, stan_bundle = stan_bundle, survey = survey, point_only = TRUE)
      low_hl[i]  <- pred$health_literacy
      low_hln[i] <- pred$hln_combined
      low_num[i] <- pred$numeracy
      low_ict[i] <- pred$ict_literacy
      ipf_hl[i]  <- low_hl[i]
      ipf_hln[i] <- low_hln[i]
      ipf_num[i] <- low_num[i]
      ipf_ict[i] <- low_ict[i]
    }
  }

  imd_rounded <- round(as.numeric(joined$imd_score), 1)
  survey_tag  <- if (identical(survey, "piaac")) "PIAAC 2023 Stan MCMC" else "SfL 2011 Stan MCMC"

  df <- data.frame(
    la_code             = joined$la_code,
    la_name             = joined$la_name,
    region              = joined$region,
    lat                 = joined$lat,
    lng                 = joined$lng,
    population          = as.numeric(joined$population),
    # Cell-level Independent-marginal MRP columns
    health_lit_pct      = low_hl,
    hl_num_combined     = low_hln,
    it_lit_pct          = low_ict,
    numeracy_pct        = low_num,
    # Cell-level IPF MRP columns (Newham NRS+LFS 3,072-cell correlation seed)
    ipf_health_lit_pct  = ipf_hl,
    ipf_hl_num_combined = ipf_hln,
    ipf_it_lit_pct      = ipf_ict,
    ipf_numeracy_pct    = ipf_num,
    deprivation_decile  = as.integer(joined$dep_decile),
    imd_score           = imd_rounded,
    pct_female          = joined$pct_female,
    pct_age_45plus      = joined$pct_age_45plus,
    pct_white           = joined$pct_white,
    pct_uk_born         = joined$pct_uk_born,
    pct_english_lang    = joined$pct_english_lang,
    pct_qual_high       = joined$pct_qual_high,
    pct_working         = joined$pct_working,
    job_higher          = joined$job_higher,
    job_interm          = joined$job_interm,
    job_lower           = joined$job_lower,
    job_other           = joined$job_other,
    pct_own_home        = joined$pct_own_home,
    inc_low             = joined$inc_low,
    inc_high            = joined$inc_high,
    inc_other           = joined$inc_other,
    survey_source       = rep(survey, n),
    profile_source      = rep("ONS Census 2021 + IoD 2019", n),
    stringsAsFactors    = FALSE
  )

  df$popup_text <- build_la_popups(
    df$la_name, df$region, df$hl_num_combined, df$health_lit_pct,
    df$numeracy_pct, df$it_lit_pct, df$deprivation_decile, df$imd_score,
    mode_label = paste0(survey_tag, " · Cell-Level Independent Marginals"),
    survey = survey
  )
  df$ipf_popup_text <- build_la_popups(
    df$la_name, df$region, df$ipf_hl_num_combined, df$ipf_health_lit_pct,
    df$ipf_numeracy_pct, df$ipf_it_lit_pct, df$deprivation_decile, df$imd_score,
    mode_label = paste0(survey_tag, " · IPF (Newham Correlation Seed)"),
    survey = survey
  )

  df
}

#' Helper: resolve metric column name for either "ipf" or "independent" mode
resolve_la_metric_col <- function(metric, corr_mode = "ipf") {
  if (identical(corr_mode, "ipf")) {
    paste0("ipf_", metric)
  } else {
    metric
  }
}

#' Extract a Local Authority's real 11-covariate profile list from `las` row
extract_la_profile <- function(la_row) {
  list(
    pct_female       = la_row$pct_female[1],
    pct_age_45plus   = la_row$pct_age_45plus[1],
    pct_white        = la_row$pct_white[1],
    pct_uk_born      = la_row$pct_uk_born[1],
    pct_english_lang = la_row$pct_english_lang[1],
    pct_qual_high    = la_row$pct_qual_high[1],
    pct_working      = la_row$pct_working[1],
    job_pct = c(
      higher       = la_row$job_higher[1],
      intermediate = la_row$job_interm[1],
      lower        = la_row$job_lower[1],
      other        = la_row$job_other[1]
    ),
    income_pct = c(
      low   = la_row$inc_low[1],
      high  = la_row$inc_high[1],
      other = la_row$inc_other[1]
    ),
    pct_own_home = la_row$pct_own_home[1],
    dep_decile   = la_row$deprivation_decile[1],
    imd_score    = la_row$imd_score[1]
  )
}

#' Load spatial polygons and precomputed (or live-computed) 309-LA MRP tables for SfL & PIAAC
load_england_spatial_data <- function(rds_path = "inst/england_lad_2021_simplified.rds",
                                      cov_path = "inst/england_la_covariates_2021.rds",
                                      cache_path = "inst/england_la_mrp_cache_2021.rds",
                                      joint_seed = NULL,
                                      stan_bundle = NULL,
                                      use_cache = TRUE) {
  g <- read_england_lad_sf(rds_path = rds_path)

  if (isTRUE(use_cache) && !is.null(cache_path) && file.exists(cache_path)) {
    cached <- readRDS(cache_path)
    if (is.list(cached) && all(c("sfl", "piaac") %in% names(cached)) &&
        nrow(cached$sfl) == nrow(g) && nrow(cached$piaac) == nrow(g)) {
      sf_sfl   <- sf::st_sf(cached$sfl,   geometry = sf::st_geometry(g))
      sf_piaac <- sf::st_sf(cached$piaac, geometry = sf::st_geometry(g))
      return(list(
        las           = cached$sfl,
        sf            = sf_sfl,
        las_by_survey = list(sfl = cached$sfl, piaac = cached$piaac),
        sf_by_survey  = list(sfl = sf_sfl,     piaac = sf_piaac),
        from_cache    = TRUE
      ))
    }
  }

  la_sfl <- build_england_la_table(
    g,
    cov_path    = cov_path,
    joint_seed  = joint_seed,
    stan_bundle = stan_bundle,
    survey      = "sfl"
  )
  la_piaac <- if (!is.null(stan_bundle$draws_piaac) || (!is.null(joint_seed) && !is.null(joint_seed$piaac_cells))) {
    build_england_la_table(
      g,
      cov_path    = cov_path,
      joint_seed  = joint_seed,
      stan_bundle = stan_bundle,
      survey      = "piaac"
    )
  } else {
    NULL
  }

  sf_sfl   <- sf::st_sf(la_sfl, geometry = sf::st_geometry(g))
  sf_piaac <- if (!is.null(la_piaac)) sf::st_sf(la_piaac, geometry = sf::st_geometry(g)) else NULL

  list(
    las           = la_sfl,
    sf            = sf_sfl,
    las_by_survey = list(sfl = la_sfl, piaac = la_piaac),
    sf_by_survey  = list(sfl = sf_sfl, piaac = sf_piaac),
    from_cache    = FALSE
  )
}

#' Backward-compatible wrapper: tabular data for all English Local Authorities
get_england_la_data <- function() {
  load_england_spatial_data()$las
}

#' Backward-compatible wrapper: sf polygon collection for all English Local Authorities
get_england_patchwork_sf <- function(la_df = NULL) {
  g <- read_england_lad_sf()
  if (is.null(la_df)) {
    la_df <- build_england_la_table(g)
  }
  sf::st_sf(la_df, geometry = sf::st_geometry(g))
}

#' National England benchmarks on the % LOW (below threshold) scale
#' Loaded directly from inst/benchmarks.csv (zero hardcoded numbers in R code)
get_national_benchmarks <- function(csv_path = NULL) {
  if (is.null(csv_path)) {
    csv_path <- if (file.exists("inst/benchmarks.csv")) {
      "inst/benchmarks.csv"
    } else {
      file.path("..", "..", "inst", "benchmarks.csv")
    }
  }
  if (!file.exists(csv_path)) {
    stop("Benchmarks CSV not found at ", csv_path,
         ". Run data-raw/build_stan_posterior.R to generate it.")
  }

  tbl <- read.csv(csv_path, stringsAsFactors = FALSE)

  row_to_bench <- function(survey_id) {
    r <- tbl[tbl$survey == survey_id, , drop = FALSE]
    if (nrow(r) == 0) r <- tbl[1, , drop = FALSE]
    list(
      health_literacy = as.numeric(r$health_literacy[1]),
      hl_num_combined = as.numeric(r$hl_num_combined[1]),
      ict_literacy    = as.numeric(r$ict_literacy[1]),
      it_literacy     = as.numeric(r$ict_literacy[1]),
      numeracy        = as.numeric(r$numeracy[1]),
      label           = as.character(r$label[1]),
      source          = as.character(r$source[1])
    )
  }

  list(
    sfl       = row_to_bench("sfl_2011"),
    geodata   = row_to_bench("geodata_2021"),
    piaac     = row_to_bench("piaac_2023"),
    raw_table = tbl
  )
}

#' Return SfL, GeoData, and PIAAC national % LOW benchmarks matching a selected map/ranking metric
get_benchmark_for_metric <- function(metric, benchmarks = get_national_benchmarks()) {
  switch(metric,
    "hl_num_combined" = list(
      sfl     = benchmarks$sfl$hl_num_combined,
      geodata = benchmarks$geodata$hl_num_combined,
      piaac   = benchmarks$piaac$hl_num_combined,
      label   = "Low Health Literacy & Numeracy — HLN (%)"
    ),
    "health_lit_pct" = list(
      sfl     = benchmarks$sfl$health_literacy,
      geodata = benchmarks$geodata$health_literacy,
      piaac   = benchmarks$piaac$health_literacy,
      label   = "Low Health Literacy — Below L2 (%)"
    ),
    "it_lit_pct" = list(
      sfl     = benchmarks$sfl$ict_literacy,
      geodata = benchmarks$geodata$ict_literacy,
      piaac   = benchmarks$piaac$ict_literacy,
      label   = "Low ICT Literacy — Below EL3 (%)"
    ),
    "numeracy_pct" = list(
      sfl     = benchmarks$sfl$numeracy,
      geodata = benchmarks$geodata$numeracy,
      piaac   = benchmarks$piaac$numeracy,
      label   = "Low Numeracy — Below L1 (%)"
    ),
    list(
      sfl     = benchmarks$sfl$hl_num_combined,
      geodata = benchmarks$geodata$hl_num_combined,
      piaac   = benchmarks$piaac$hl_num_combined,
      label   = "Low Health Literacy & Numeracy — HLN (%)"
    )
  )
}
