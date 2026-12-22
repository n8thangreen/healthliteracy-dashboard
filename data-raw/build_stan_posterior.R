# data-raw/build_stan_posterior.R
# Reproducible Bayesian Stan MCMC pipeline: builds inst/stan_posterior_draws.rds and
# inst/benchmarks.csv directly from:
#   1. ONS Skills for Life 2011 microdata (data2011, n = 7,230; 11 covariates, 4 outcomes)
#   2. OECD PIAAC 2023 England microdata (data_PIAAC, n = 4,941; 6 observed covariates, 3 outcomes)
# hosted in https://github.com/n8thangreen/healthliteracy.
#
# All models are fitted via genuine Bayesian HMC/NUTS sampling in Stan (rstanarm::stan_glm)
# with Kish effective-sample-size survey weight scaling so posterior credible intervals
# properly reflect survey design effects. Only compact posterior draw matrices (400 draws
# per outcome) are saved into inst/stan_posterior_draws.rds so Posit Connect Cloud requires
# zero Stan/C++ dependencies at runtime.
#
# Key data-hygiene fixes applied over upstream clean_sfl_data_2011.R:
#   1. NumeracyScoreA_1 %in% 4:5  (upstream used `== 4:5`, recycling c(4,5))
#   2. NSSEC7 %in% 3:4            (upstream used `== 3:4`)
#   3. True 10-pt IMD score scale (IMDSCOREB4 coded as imd_score10 = IMDSCOREB4 - 0.5,
#                                  matching official MHCLG IoD 2019 LA `imd_score / 10`)
#
# Run from repo root:
#   & "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" data-raw/build_stan_posterior.R

suppressPackageStartupMessages({
  library(dplyr)
  library(rstanarm)
})

options(mc.cores = min(4L, max(1L, parallel::detectCores(logical = FALSE))))

base_url <- "https://raw.githubusercontent.com/n8thangreen/healthliteracy/main/data"
dl_rdata <- function(fname) {
  tf <- tempfile(fileext = ".RData")
  on.exit(unlink(tf), add = TRUE)
  message("Downloading ", fname, " ...")
  download.file(paste0(base_url, "/", fname), tf, mode = "wb", quiet = TRUE)
  e <- new.env(parent = emptyenv())
  load(tf, envir = e)
  e
}

w_mean_pct <- function(x, w) {
  ok <- !is.na(x) & is.finite(w) & w > 0
  round(100 * sum(x[ok] * w[ok]) / sum(w[ok]), 1)
}

# Fit a real Bayesian Stan MCMC logistic regression via rstanarm::stan_glm
# using Kish effective-sample-size weight normalization: w_kish = w * sum(w) / sum(w^2)
fit_stan_logistic <- function(df, y_col, w_col, rhs_formula, label,
                              n_draws_keep = 400L, chains = 4L, iter = 1200L,
                              warmup = 600L, seed = 2026L) {
  sub <- df[!is.na(df[[y_col]]) & is.finite(df[[w_col]]) & df[[w_col]] > 0, , drop = FALSE]
  sub$y <- as.integer(sub[[y_col]])
  w_raw <- as.numeric(sub[[w_col]])
  kish_neff <- (sum(w_raw)^2) / sum(w_raw^2)
  sub$w_kish <- w_raw * (kish_neff / sum(w_raw))

  message(sprintf(
    "Fitting Stan MCMC [%s]: n = %d (Kish n_eff = %.0f), %d chains x %d iter ...",
    label, nrow(sub), kish_neff, chains, iter
  ))

  fml <- update(rhs_formula, y ~ .)
  fit <- suppressWarnings(rstanarm::stan_glm(
    formula         = fml,
    data            = sub,
    family          = binomial(link = "logit"),
    weights         = w_kish,
    prior           = rstanarm::normal(0, 2.5, autoscale = TRUE),
    prior_intercept = rstanarm::normal(0, 5, autoscale = TRUE),
    chains          = chains,
    iter            = iter,
    warmup          = warmup,
    cores           = min(chains, getOption("mc.cores", 1L)),
    seed            = seed,
    refresh         = 0
  ))

  full_mat <- as.matrix(fit)
  # Keep exact regression coefficient columns only
  coef_names <- names(coef(fit))
  full_mat   <- full_mat[, coef_names, drop = FALSE]

  # Deterministic even thinning to n_draws_keep across all post-warmup HMC draws
  idx <- unique(round(seq(1, nrow(full_mat), length.out = min(n_draws_keep, nrow(full_mat)))))
  draws <- full_mat[idx, , drop = FALSE]
  colnames(draws) <- coef_names

  # Extract Stan convergence diagnostics
  smry     <- summary(fit)
  smry_fe  <- smry[coef_names, , drop = FALSE]
  max_rhat <- round(max(smry_fe[, "Rhat"], na.rm = TRUE), 4)
  min_neff <- round(min(smry_fe[, "n_eff"], na.rm = TRUE), 0)

  message(sprintf("  -> Done [%s]: kept %d draws | max Rhat = %.4f | min n_eff = %.0f",
                  label, nrow(draws), max_rhat, min_neff))

  list(
    draws     = draws,
    n         = nrow(sub),
    kish_neff = round(kish_neff, 1),
    max_rhat  = max_rhat,
    min_neff  = min_neff
  )
}

# ==============================================================================
# 1. Clean ONS Skills for Life 2011 Microdata (11 covariates, 4 outcomes)
# ==============================================================================
e_sfl   <- dl_rdata("skills_for_life_2011_data.RData")
raw_sfl <- e_sfl[[ls(e_sfl)[1]]]

dat_sfl <- raw_sfl |>
  transmute(
    workingstatus = factor(unclass(WORKINGSTATUS2), levels = c(0, 1), labels = c("No", "Yes")),
    gross_income  = factor(
      ifelse(unclass(GROSS_ANNUAL_INCOME_OLDBANDS) %in% 1:2, "<10000",
             ifelse(unclass(GROSS_ANNUAL_INCOME_OLDBANDS) %in% 3:6, ">=10000", "other")),
      levels = c("<10000", ">=10000", "other")
    ),
    uk_born       = factor(unclass(BUK), levels = c(2, 1), labels = c("No", "Yes")),
    sex           = factor(unclass(Sex1), levels = c(2, 1), labels = c("Female", "Male")),
    own_home      = factor(ifelse(unclass(QxTenu1) == 1, "Yes", "No"), levels = c("No", "Yes")),
    age           = factor(
      ifelse(unclass(AGE1NET) %in% 1:2, "16-44",
             ifelse(unclass(AGE1NET) == 3, ">=45", NA)),
      levels = c("16-44", ">=45")
    ),
    english_lang  = factor(unclass(Sesol), levels = c(2, 1), labels = c("No", "Yes")),
    ethnicity     = factor(unclass(ETHNICSIMPLE), levels = c(1, 2), labels = c("White", "BME")),
    qualification = factor(
      ifelse(unclass(HIQUAL) %in% 1:4, ">=level 2", "<=Level 1"),
      levels = c("<=Level 1", ">=level 2")
    ),
    job_status    = factor(
      ifelse(unclass(NSSEC7) %in% 1:2, "higher",
             ifelse(unclass(NSSEC7) %in% 3:4, "intermediate",
                    ifelse(unclass(NSSEC7) %in% 5:7, "lower", "other"))),
      levels = c("lower", "intermediate", "higher", "other")
    ),
    # Midpoint of each 10-point IMD score band in 10-pt units (0-9 -> 0.5, ..., 80+ -> 8.5)
    imd_score10   = as.numeric(unclass(IMDSCOREB4)) - 0.5,
    lit_low       = ifelse(unclass(LiteracyScoreA_1) == 5, 0L,
                           ifelse(unclass(LiteracyScoreA_1) %in% 1:4, 1L, NA_integer_)),
    num_low       = ifelse(unclass(NumeracyScoreA_1) %in% 4:5, 0L,
                           ifelse(unclass(NumeracyScoreA_1) %in% 1:3, 1L, NA_integer_)),
    ict_low       = ifelse(unclass(MultipleChoiceLevelA_1Thres) == 1, 1L,
                           ifelse(unclass(MultipleChoiceLevelA_1Thres) == 2, 0L, NA_integer_)),
    w_lit         = as.numeric(unclass(rimweightLIT2003)),
    w_num         = as.numeric(unclass(rimweightNUM2003)),
    w_ict         = as.numeric(unclass(rimweightICT2003)),
    w_litnum      = as.numeric(unclass(rimweightLITNUM2003))
  ) |>
  mutate(
    hln_low = ifelse(!is.na(lit_low) & !is.na(num_low),
                     as.integer(lit_low == 1L | num_low == 1L),
                     NA_integer_)
  ) |>
  filter(!is.na(age), !is.na(ethnicity), !is.na(imd_score10))

fml_sfl <- ~ sex + age + ethnicity + uk_born + english_lang + qualification +
             workingstatus + job_status + gross_income + own_home + imd_score10

sfl_lit <- fit_stan_logistic(dat_sfl, "lit_low", "w_lit",    fml_sfl, "SfL 2011 Literacy L2",  seed = 20261L)
sfl_num <- fit_stan_logistic(dat_sfl, "num_low", "w_num",    fml_sfl, "SfL 2011 Numeracy L1",  seed = 20262L)
sfl_ict <- fit_stan_logistic(dat_sfl, "ict_low", "w_ict",    fml_sfl, "SfL 2011 ICT EL3",      seed = 20263L)
sfl_hln <- fit_stan_logistic(dat_sfl, "hln_low", "w_litnum", fml_sfl, "SfL 2011 HLN Combined", seed = 20264L)

draws_sfl <- list(
  "Health Literacy" = sfl_lit$draws,
  "Numeracy"        = sfl_num$draws,
  "ICT Literacy"    = sfl_ict$draws,
  "HLN Combined"    = sfl_hln$draws
)

ok_sfl_both <- !is.na(dat_sfl$lit_low) & !is.na(dat_sfl$num_low)
emp_rho_sfl <- cor(dat_sfl$lit_low[ok_sfl_both], dat_sfl$num_low[ok_sfl_both])
sfl_lit_pct <- w_mean_pct(dat_sfl$lit_low, dat_sfl$w_lit)
sfl_num_pct <- w_mean_pct(dat_sfl$num_low, dat_sfl$w_num)
sfl_ict_pct <- w_mean_pct(dat_sfl$ict_low, dat_sfl$w_ict)
sfl_hln_pct <- w_mean_pct(dat_sfl$hln_low[ok_sfl_both], dat_sfl$w_litnum[ok_sfl_both])

# ==============================================================================
# 2. Clean OECD PIAAC 2023 England Microdata (6 directly observed covariates, 3 outcomes)
#    Matching upstream R/clean_PIAAC_data.R PVLIT/PVNUM -> NQF threshold definitions
# ==============================================================================
e_piaac   <- dl_rdata("data_PIAAC.RData")
raw_piaac <- e_piaac[[ls(e_piaac)[1]]]

pvlit_cols <- paste0("PVLIT", 1:10)
pvnum_cols <- paste0("PVNUM", 1:10)
pvlit_avg  <- rowMeans(as.matrix(raw_piaac[, pvlit_cols, drop = FALSE]), na.rm = FALSE)
pvnum_avg  <- rowMeans(as.matrix(raw_piaac[, pvnum_cols, drop = FALSE]), na.rm = FALSE)

dat_piaac <- data.frame(
  workingstatus = factor(
    ifelse(unclass(raw_piaac$C2_Q07_T) == 1, "Yes",
           ifelse(!is.na(unclass(raw_piaac$C2_Q07_T)), "No", NA_character_)),
    levels = c("No", "Yes")
  ),
  uk_born       = factor(unclass(raw_piaac$A2_Q03a), levels = c(2, 1), labels = c("No", "Yes")),
  sex           = factor(unclass(raw_piaac$A2_N02_T), levels = c(2, 1), labels = c("Female", "Male")),
  age           = factor(
    ifelse(unclass(raw_piaac$AGEG10LFS) %in% 1:3, "16-44",
           ifelse(unclass(raw_piaac$AGEG10LFS) %in% 4:5, ">=45", NA_character_)),
    levels = c("16-44", ">=45")
  ),
  english_lang  = factor(
    ifelse(unclass(raw_piaac$BORNLANG) %in% c(1, 3), "Yes",
           ifelse(unclass(raw_piaac$BORNLANG) %in% c(2, 4), "No", NA_character_)),
    levels = c("No", "Yes")
  ),
  qualification = factor(
    ifelse(unclass(raw_piaac$B2_Q01_TC1) %in% 1:3, "<=Level 1",
           ifelse(!is.na(unclass(raw_piaac$B2_Q01_TC1)) & unclass(raw_piaac$B2_Q01_TC1) >= 4, ">=level 2", NA_character_)),
    levels = c("<=Level 1", ">=level 2")
  ),
  # Following Rowlands / clean_PIAAC_data.R:
  # Literacy Level 2 and above (NQF) = PIAAC Level 3+ (PVLIT_AVG >= 276)
  # Numeracy Level 1 and above (NQF) = PIAAC Level 3+ (PVNUM_AVG >= 276)
  lit_low       = ifelse(is.na(pvlit_avg), NA_integer_, as.integer(pvlit_avg < 276)),
  num_low       = ifelse(is.na(pvnum_avg), NA_integer_, as.integer(pvnum_avg < 276)),
  w_piaac       = as.numeric(unclass(raw_piaac$SPFWT0)),
  stringsAsFactors = FALSE
) |>
  mutate(
    hln_low = ifelse(!is.na(lit_low) & !is.na(num_low),
                     as.integer(lit_low == 1L | num_low == 1L),
                     NA_integer_)
  ) |>
  filter(!is.na(sex), !is.na(age), !is.na(uk_born), !is.na(english_lang),
         !is.na(qualification), !is.na(workingstatus),
         is.finite(w_piaac), w_piaac > 0)

fml_piaac <- ~ sex + age + uk_born + english_lang + qualification + workingstatus

piaac_lit <- fit_stan_logistic(dat_piaac, "lit_low", "w_piaac", fml_piaac, "PIAAC 2023 Literacy L2",  seed = 20271L)
piaac_num <- fit_stan_logistic(dat_piaac, "num_low", "w_piaac", fml_piaac, "PIAAC 2023 Numeracy L1",  seed = 20272L)
piaac_hln <- fit_stan_logistic(dat_piaac, "hln_low", "w_piaac", fml_piaac, "PIAAC 2023 HLN Combined", seed = 20273L)

draws_piaac <- list(
  "Health Literacy" = piaac_lit$draws,
  "Numeracy"        = piaac_num$draws,
  "HLN Combined"    = piaac_hln$draws
)

ok_piaac_both <- !is.na(dat_piaac$lit_low) & !is.na(dat_piaac$num_low)
emp_rho_piaac <- cor(dat_piaac$lit_low[ok_piaac_both], dat_piaac$num_low[ok_piaac_both])
piaac_lit_pct <- w_mean_pct(dat_piaac$lit_low, dat_piaac$w_piaac)
piaac_num_pct <- w_mean_pct(dat_piaac$num_low, dat_piaac$w_piaac)
piaac_hln_pct <- w_mean_pct(dat_piaac$hln_low[ok_piaac_both], dat_piaac$w_piaac[ok_piaac_both])

# ==============================================================================
# 3. Empirical mapping from IMD decile (1..10) -> mean official IoD 2019 IMD score
# ==============================================================================
cov <- readRDS("inst/england_la_covariates_2021.rds")
dec_scores <- tapply(cov$imd_score, cov$dep_decile, mean, na.rm = TRUE)
decile_to_imd_score <- as.numeric(dec_scores[as.character(1:10)])
names(decile_to_imd_score) <- as.character(1:10)

cat(sprintf(
  "\nSfL 2011 Stan MCMC:   n_lit=%d (%.1f%%), n_num=%d (%.1f%%), n_ict=%d (%.1f%%), HLN=%.1f%%, rho=%.4f\n",
  sfl_lit$n, sfl_lit_pct, sfl_num$n, sfl_num_pct, sfl_ict$n, sfl_ict_pct, sfl_hln_pct, emp_rho_sfl
))
cat(sprintf(
  "PIAAC 2023 Stan MCMC: n_lit=%d (%.1f%%), n_num=%d (%.1f%%), HLN=%.1f%%, rho=%.4f\n",
  piaac_lit$n, piaac_lit_pct, piaac_num$n, piaac_num_pct, piaac_hln_pct, emp_rho_piaac
))

diagnostics <- list(
  sfl = list(
    "Health Literacy" = list(n = sfl_lit$n, kish_neff = sfl_lit$kish_neff, max_rhat = sfl_lit$max_rhat, min_neff = sfl_lit$min_neff),
    "Numeracy"        = list(n = sfl_num$n, kish_neff = sfl_num$kish_neff, max_rhat = sfl_num$max_rhat, min_neff = sfl_num$min_neff),
    "ICT Literacy"    = list(n = sfl_ict$n, kish_neff = sfl_ict$kish_neff, max_rhat = sfl_ict$max_rhat, min_neff = sfl_ict$min_neff),
    "HLN Combined"    = list(n = sfl_hln$n, kish_neff = sfl_hln$kish_neff, max_rhat = sfl_hln$max_rhat, min_neff = sfl_hln$min_neff)
  ),
  piaac = list(
    "Health Literacy" = list(n = piaac_lit$n, kish_neff = piaac_lit$kish_neff, max_rhat = piaac_lit$max_rhat, min_neff = piaac_lit$min_neff),
    "Numeracy"        = list(n = piaac_num$n, kish_neff = piaac_num$kish_neff, max_rhat = piaac_num$max_rhat, min_neff = piaac_num$min_neff),
    "HLN Combined"    = list(n = piaac_hln$n, kish_neff = piaac_hln$kish_neff, max_rhat = piaac_hln$max_rhat, min_neff = piaac_hln$min_neff)
  )
)

# Verify strict MCMC convergence across all 7 fitted Stan models
all_rhats <- unlist(lapply(diagnostics, function(s) lapply(s, `[[`, "max_rhat")))
cat("Max Rhat across all 7 Stan models:", max(all_rhats), "\n")
stopifnot(all(all_rhats < 1.05))

# ==============================================================================
# 4. Save Posterior Bundle & Benchmarks CSV
# ==============================================================================
dir.create("inst", showWarnings = FALSE)
stan_bundle <- list(
  draws_sfl           = draws_sfl,
  draws_piaac         = draws_piaac,
  decile_to_imd_score = decile_to_imd_score,
  empirical_rho       = round(emp_rho_sfl, 4),
  empirical_rho_piaac = round(emp_rho_piaac, 4),
  n_draws             = 400L,
  n_obs               = list(
    lit       = sfl_lit$n,
    num       = sfl_num$n,
    ict       = sfl_ict$n,
    hln       = sfl_hln$n,
    piaac_lit = piaac_lit$n,
    piaac_num = piaac_num$n,
    piaac_hln = piaac_hln$n
  ),
  diagnostics         = diagnostics,
  sfl_empirical       = list(
    health_literacy = sfl_lit_pct,
    numeracy        = sfl_num_pct,
    hln_combined    = sfl_hln_pct,
    ict_literacy    = sfl_ict_pct
  ),
  piaac_empirical     = list(
    health_literacy = piaac_lit_pct,
    numeracy        = piaac_num_pct,
    hln_combined    = piaac_hln_pct
  ),
  priors = list(
    coefficients = "Normal(0, 2.5, autoscale = TRUE)",
    intercept    = "Normal(0, 5.0, autoscale = TRUE)",
    sampler      = "Stan HMC/NUTS via rstanarm::stan_glm (4 chains x 1200 iter, 600 warmup, thinned to 400 draws)"
  ),
  source = paste0(
    "Real Bayesian Stan HMC/NUTS posterior draws (rstanarm::stan_glm, 4 chains, Kish-scaled weights) ",
    "fitted to ONS Skills for Life 2011 (11 covariates) and OECD PIAAC 2023 England (6 covariates)"
  ),
  built_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
)

saveRDS(stan_bundle, "inst/stan_posterior_draws.rds", compress = "xz")
cat("Saved inst/stan_posterior_draws.rds (", file.size("inst/stan_posterior_draws.rds"), " bytes)\n", sep = "")

bench_df <- data.frame(
  survey          = c("sfl_2011", "geodata_2021", "piaac_2023"),
  label           = c("SfL 2011 (Weighted Survey)", "GeoData England Mean (Census 2021)", "OECD PIAAC 2023 (Weighted Survey)"),
  health_literacy = c(sfl_lit_pct, 38.7, piaac_lit_pct),
  hl_num_combined = c(sfl_hln_pct, 58.3, piaac_hln_pct),
  numeracy        = c(sfl_num_pct, 49.0, piaac_num_pct),
  ict_literacy    = c(sfl_ict_pct, sfl_ict_pct, NA_real_),
  source          = c(
    "Computed directly from ONS Skills for Life 2011 survey microdata (rim-weighted)",
    "University of Southampton & NHS England Health Literacy GeoData (healthliteracy.geodata.uk); ICT from SfL 2011",
    "Computed directly from OECD PIAAC 2023 England microdata (SPFWT0-weighted, mapped to SfL L2/L1 thresholds; ICT not in PIAAC)"
  ),
  stringsAsFactors = FALSE
)
write.csv(bench_df, "inst/benchmarks.csv", row.names = FALSE)
cat("Saved inst/benchmarks.csv\n")
print(bench_df)
