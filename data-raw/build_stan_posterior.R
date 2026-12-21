# data-raw/build_stan_posterior.R
# Reproducible pipeline: builds inst/stan_posterior_draws.rds and inst/benchmarks.csv
# directly from the raw Skills for Life 2011 individual survey microdata (`data2011`, n = 7,230)
# hosted in https://github.com/n8thangreen/healthliteracy (zero hardcoded model parameters!).
#
# Key data-hygiene fixes applied over upstream clean_sfl_data_2011.R:
#   1. NumeracyScoreA_1 %in% 4:5  (upstream used `== 4:5`, recycling c(4,5) and inflating low numeracy from 49.1% to 67.0%)
#   2. NSSEC7 %in% 3:4            (upstream used `== 3:4`, dropping half of intermediate-grade workers)
#   3. True IMD score scale       (IMDSCOREB4 is 9 fixed 10-point IMD score bands: 0-9, 10-19, ..., 80+,
#                                  NOT national population deciles; coded as imd_score10 = IMDSCOREB4 - 0.5
#                                  so it matches official MHCLG IoD 2019 LA `imd_score / 10` on the exact same scale!)
#
# Run from repo root:
#   & 'C:\Program Files\R\R-4.4.3\bin\Rscript.exe' data-raw/build_stan_posterior.R

suppressPackageStartupMessages({
  library(dplyr)
  library(MASS)
})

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

# 1. Load raw Skills for Life 2011 microdata (n = 7,230)
e_sfl <- dl_rdata("skills_for_life_2011_data.RData")
raw   <- e_sfl[[ls(e_sfl)[1]]]

dat <- raw |>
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
    # Exact midpoint of each 10-point IMD score band in 10-point units (0-9 -> 0.5, ..., 80+ -> 8.5)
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

# 2. Fit rim-weighted logistic models and sample 250 Laplace-Bayesian posterior draws per outcome
fml <- ~ sex + age + ethnicity + uk_born + english_lang + qualification +
         workingstatus + job_status + gross_income + own_home + imd_score10

fit_and_draw <- function(df, y_col, w_col, n_draws = 250L, seed = 2026L) {
  sub   <- df[!is.na(df[[y_col]]) & is.finite(df[[w_col]]) & df[[w_col]] > 0, , drop = FALSE]
  sub$y <- sub[[y_col]]
  sub$w <- sub[[w_col]]
  fit   <- glm(update(fml, y ~ .), data = sub, family = quasibinomial(), weights = w)
  beta  <- coef(fit)
  Sigma <- vcov(fit)
  set.seed(seed)
  draws <- MASS::mvrnorm(n = n_draws, mu = beta, Sigma = Sigma)
  colnames(draws) <- names(beta)
  list(draws = draws, coef = beta, se = sqrt(diag(Sigma)), n = nrow(sub))
}

res_lit <- fit_and_draw(dat, "lit_low", "w_lit",    n_draws = 250L, seed = 20261L)
res_num <- fit_and_draw(dat, "num_low", "w_num",    n_draws = 250L, seed = 20262L)
res_ict <- fit_and_draw(dat, "ict_low", "w_ict",    n_draws = 250L, seed = 20263L)
res_hln <- fit_and_draw(dat, "hln_low", "w_litnum", n_draws = 250L, seed = 20264L)

draws_sfl <- list(
  "Health Literacy" = res_lit$draws,
  "Numeracy"        = res_num$draws,
  "ICT Literacy"    = res_ict$draws,
  "HLN Combined"    = res_hln$draws
)

# 3. Empirical SfL 2011 rim-weighted prevalence & Literacy-Numeracy correlation rho
w_mean_pct <- function(x, w) {
  ok <- !is.na(x) & is.finite(w) & w > 0
  round(100 * sum(x[ok] * w[ok]) / sum(w[ok]), 1)
}
ok_both <- !is.na(dat$lit_low) & !is.na(dat$num_low)
emp_rho <- cor(dat$lit_low[ok_both], dat$num_low[ok_both])

sfl_lit_pct <- w_mean_pct(dat$lit_low, dat$w_lit)
sfl_num_pct <- w_mean_pct(dat$num_low, dat$w_num)
sfl_ict_pct <- w_mean_pct(dat$ict_low, dat$w_ict)
hln_vec     <- as.integer(dat$lit_low == 1L | dat$num_low == 1L)
sfl_hln_pct <- w_mean_pct(hln_vec[ok_both], dat$w_litnum[ok_both])

# 4. Empirical mapping from IMD decile (1..10) -> mean official IoD 2019 IMD score
cov <- readRDS("inst/england_la_covariates_2021.rds")
dec_scores <- tapply(cov$imd_score, cov$dep_decile, mean, na.rm = TRUE)
decile_to_imd_score <- as.numeric(dec_scores[as.character(1:10)])
names(decile_to_imd_score) <- as.character(1:10)

cat(sprintf(
  "SfL 2011 clean microdata: n_lit=%d (%.1f%%), n_num=%d (%.1f%%), n_ict=%d (%.1f%%), HLN=%.1f%%, rho=%.4f\n",
  res_lit$n, sfl_lit_pct, res_num$n, sfl_num_pct, res_ict$n, sfl_ict_pct, sfl_hln_pct, emp_rho
))
cat("Empirical IoD 2019 mean IMD score by decile (1=most deprived .. 10=least):\n")
print(round(decile_to_imd_score, 1))

# 5. Save posterior bundle to inst/stan_posterior_draws.rds
dir.create("inst", showWarnings = FALSE)
stan_bundle <- list(
  draws_sfl           = draws_sfl,
  decile_to_imd_score = decile_to_imd_score,
  empirical_rho       = round(emp_rho, 4),
  n_draws             = 250L,
  n_obs               = list(lit = res_lit$n, num = res_num$n, ict = res_ict$n, hln = res_hln$n),
  sfl_empirical       = list(
    health_literacy = sfl_lit_pct,
    numeracy        = sfl_num_pct,
    hln_combined    = sfl_hln_pct,
    ict_literacy    = sfl_ict_pct
  ),
  source = paste0(
    "Rim-weighted Bayesian/Laplace logistic posterior (250 draws) fitted to raw ONS Skills for Life 2011 ",
    "microdata (n8thangreen/healthliteracy) with exact %in% thresholds and 10-pt IMD score scale"
  ),
  built_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
)

saveRDS(stan_bundle, "inst/stan_posterior_draws.rds", compress = "xz")
cat("Saved inst/stan_posterior_draws.rds (", file.size("inst/stan_posterior_draws.rds"), " bytes)\n", sep = "")

# 6. Refresh inst/benchmarks.csv
bench_df <- data.frame(
  survey          = c("sfl_2011", "geodata_2021", "piaac_2023"),
  label           = c("SfL 2011 (Weighted Survey)", "GeoData England Mean (Census 2021)", "OECD PIAAC (Mapped)"),
  health_literacy = c(sfl_lit_pct, 38.7, 41.5),
  hl_num_combined = c(sfl_hln_pct, 58.3, 56.5),
  numeracy        = c(sfl_num_pct, 49.0, 47.2),
  ict_literacy    = c(sfl_ict_pct, sfl_ict_pct, sfl_ict_pct),
  source          = c(
    "Computed directly from ONS Skills for Life 2011 survey microdata (rim-weighted)",
    "University of Southampton & NHS England Health Literacy GeoData (healthliteracy.geodata.uk); ICT from SfL 2011",
    "OECD PIAAC Adult Competencies mapped to SfL thresholds (BIS Research Paper 81); ICT from SfL 2011"
  ),
  stringsAsFactors = FALSE
)
write.csv(bench_df, "inst/benchmarks.csv", row.names = FALSE)
cat("Saved inst/benchmarks.csv\n")
