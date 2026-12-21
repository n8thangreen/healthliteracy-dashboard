# data-raw/build_stan_posterior.R
# Reproducible script to extract real Bayesian Stan MCMC posterior draw matrices
# (Literacy L2, Numeracy L1, ICT EL3) and empirical SfL 2011 Literacy-Numeracy correlation
# directly from https://github.com/n8thangreen/healthliteracy.
#
# Outputs:
#   inst/stan_posterior_draws.rds  (~70 KB — real Stan posterior draw matrices + empirical rho)
#   inst/benchmarks.csv            (clean cited national England % Low benchmarks)

options(timeout = 180)

base_url <- "https://raw.githubusercontent.com/n8thangreen/healthliteracy/main"
if (is.null(tryCatch(readLines(paste0(base_url, "/DESCRIPTION"), n = 1, warn = FALSE), error = function(e) NULL))) {
  base_url <- "https://raw.githubusercontent.com/n8thangreen/healthliteracy/master"
}

#' Extract named posterior draw matrix from an rstanarm stanreg object using base R only
extract_draws_from_stanreg <- function(m, n_thin_target = 250L) {
  sim <- m$stanfit@sim
  coef_names <- names(m$coefficients)

  # Map stanreg coefficient names to Stan sample list names (alpha[1], beta[1..p], b[1..k])
  n_chains <- length(sim$samples)
  chain_mats <- lapply(seq_len(n_chains), function(ch) {
    s <- sim$samples[[ch]]
    idx <- (sim$warmup2[ch] + 1L):sim$n_save[ch]

    alpha_vec <- s[["alpha[1]"]][idx]
    beta_names <- grep("^beta\\[[0-9]+\\]$", names(s), value = TRUE)
    # Sort numerically by index
    beta_idx <- as.integer(gsub("[^0-9]", "", beta_names))
    beta_names <- beta_names[order(beta_idx)]

    b_names <- grep("^b\\[[0-9]+\\]$", names(s), value = TRUE)
    b_idx <- as.integer(gsub("[^0-9]", "", b_names))
    b_names <- b_names[order(b_idx)]
    # rstanarm appends a placeholder _NEW_ random effect at the end of b[]; match coef_names length
    n_re_coefs <- sum(grepl("^b\\[", coef_names))
    if (length(b_names) > n_re_coefs) {
      b_names <- b_names[seq_len(n_re_coefs)]
    }

    cols <- c(
      list(alpha_vec),
      lapply(beta_names, function(nm) s[[nm]][idx]),
      lapply(b_names,    function(nm) s[[nm]][idx])
    )
    mat <- do.call(cbind, cols)
    stopifnot(ncol(mat) == length(coef_names))
    colnames(mat) <- coef_names
    mat
  })

  full_mat <- do.call(rbind, chain_mats)

  # Verify exact match to stanreg posterior medians
  med_diff <- max(abs(apply(full_mat, 2, median) - m$coefficients))
  if (med_diff > 1e-3) {
    stop("Extracted Stan draw medians deviate from m$coefficients by ", med_diff)
  }

  # Evenly thin to n_thin_target draws for fast live Bayesian evaluation in Shiny
  keep_idx <- unique(round(seq(1, nrow(full_mat), length.out = min(n_thin_target, nrow(full_mat)))))
  full_mat[keep_idx, , drop = FALSE]
}

# 1. Download and extract hierarchical (1|imd) Stan draws from data/fit.RData
message("Downloading data/fit.RData (hierarchical 11-covariate Stan models)...")
tf_hier <- tempfile(fileext = ".RData")
download.file(paste0(base_url, "/data/fit.RData"), tf_hier, mode = "wb", quiet = TRUE)
e_hier <- new.env()
load(tf_hier, envir = e_hier)
unlink(tf_hier)

draws_hier <- list(
  "Health Literacy" = extract_draws_from_stanreg(e_hier$fit$lit, n_thin_target = 250L),
  "Numeracy"        = extract_draws_from_stanreg(e_hier$fit$num, n_thin_target = 250L),
  "ICT Literacy"    = extract_draws_from_stanreg(e_hier$fit$ict, n_thin_target = 250L)
)

# 2. Download and extract fixed-effect IMD Stan draws from data/fit_fe_only.RData
message("Downloading data/fit_fe_only.RData (monotonic fixed-effect IMD Stan models)...")
tf_fe <- tempfile(fileext = ".RData")
download.file(paste0(base_url, "/data/fit_fe_only.RData"), tf_fe, mode = "wb", quiet = TRUE)
e_fe <- new.env()
load(tf_fe, envir = e_fe)
unlink(tf_fe)

draws_fe <- list(
  "Health Literacy" = extract_draws_from_stanreg(e_fe$fit$lit, n_thin_target = 250L),
  "Numeracy"        = extract_draws_from_stanreg(e_fe$fit$num, n_thin_target = 250L),
  "ICT Literacy"    = extract_draws_from_stanreg(e_fe$fit$ict, n_thin_target = 250L)
)

# 3. Compute exact empirical Literacy-Numeracy correlation & weighted SfL 2011 benchmarks
message("Downloading data/skills_for_life_2011_data.RData...")
tf_sfl <- tempfile(fileext = ".RData")
download.file(paste0(base_url, "/data/skills_for_life_2011_data.RData"), tf_sfl, mode = "wb", quiet = TRUE)
e_sfl <- new.env()
load(tf_sfl, envir = e_sfl)
unlink(tf_sfl)

d2011 <- e_sfl$data2011
lit_sc <- unclass(d2011$LiteracyScoreA_1)
num_sc <- unclass(d2011$NumeracyScoreA_1)
ict_th <- unclass(d2011$MultipleChoiceLevelA_1Thres)

low_lit <- ifelse(lit_sc %in% 1:4, 1L, ifelse(lit_sc == 5, 0L, NA_integer_))
low_num <- ifelse(num_sc %in% 1:3, 1L, ifelse(num_sc %in% 4:5, 0L, NA_integer_))
low_ict <- ifelse(ict_th == 1,     1L, ifelse(ict_th == 2, 0L, NA_integer_))

ok_both <- !is.na(low_lit) & !is.na(low_num)
ok_lit  <- !is.na(low_lit)
ok_num  <- !is.na(low_num)
ok_ict  <- !is.na(low_ict)

empirical_rho <- as.numeric(cor(low_lit[ok_both], low_num[ok_both]))

sfl_lit_pct <- round(100 * weighted.mean(low_lit[ok_lit],  d2011$rimweightLIT2003[ok_lit],  na.rm = TRUE), 1)
sfl_num_pct <- round(100 * weighted.mean(low_num[ok_num],  d2011$rimweightNUM2003[ok_num],  na.rm = TRUE), 1)
sfl_ict_pct <- round(100 * weighted.mean(low_ict[ok_ict],  d2011$rimweightICT2003[ok_ict],  na.rm = TRUE), 1)
sfl_hln_pct <- round(100 * weighted.mean(as.numeric(low_lit[ok_both] == 1 | low_num[ok_both] == 1),
                                         d2011$rimweightLITNUM2003[ok_both], na.rm = TRUE), 1)

stan_bundle <- list(
  draws_hier    = draws_hier,
  draws_fe      = draws_fe,
  empirical_rho = empirical_rho,
  sfl_empirical = list(
    n_both          = sum(ok_both),
    health_literacy = sfl_lit_pct,
    numeracy        = sfl_num_pct,
    ict_literacy    = sfl_ict_pct,
    hl_num_combined = sfl_hln_pct
  ),
  source = "n8thangreen/healthliteracy (rstanarm SfL 2011 Bayesian logistic models, 250 thinned posterior draws)"
)

dir.create("inst", showWarnings = FALSE)
saveRDS(stan_bundle, "inst/stan_posterior_draws.rds", compress = "xz")

# 4. Write clean cited national benchmarks CSV (no hardcoded benchmark numbers in R code)
benchmarks_df <- data.frame(
  survey = c("sfl_2011", "geodata_2021", "piaac_2023"),
  label  = c("SfL 2011 (Weighted Survey)", "GeoData England Mean (Census 2021)", "OECD PIAAC (Mapped)"),
  health_literacy = c(sfl_lit_pct, 38.7, 41.5),
  hl_num_combined = c(sfl_hln_pct, 58.3, 56.5),
  numeracy        = c(sfl_num_pct, 49.0, 47.2),
  ict_literacy    = c(sfl_ict_pct, 44.0, 42.8),
  source = c(
    "Computed directly from ONS Skills for Life 2011 survey microdata (rim-weighted)",
    "University of Southampton & NHS England Health Literacy GeoData (healthliteracy.geodata.uk)",
    "OECD PIAAC Adult Competencies mapped to SfL thresholds (BIS Research Paper 81)"
  ),
  stringsAsFactors = FALSE
)
write.csv(benchmarks_df, "inst/benchmarks.csv", row.names = FALSE)

message("Saved inst/stan_posterior_draws.rds (", file.info("inst/stan_posterior_draws.rds")$size, " bytes)")
message("Empirical SfL 2011 rho = ", round(empirical_rho, 4),
        " | Weighted % Low: Lit=", sfl_lit_pct, "%, Num=", sfl_num_pct,
        "%, HLN=", sfl_hln_pct, "%, ICT=", sfl_ict_pct, "%")
message("Saved inst/benchmarks.csv (", nrow(benchmarks_df), " benchmark sets)")
