# R/mrp_engine.R
# Unified 11-Covariate MRP / AME / ATE Engine on the P(Low / Not Health Literate) Scale
# Calibrated to Green & Hawkings (BMC Public Health) Table 2 + data/healthliteracy_data.rda

library(dplyr)
library(tidyr)

#' Inverse logit utility
inv_logit <- function(x) 1 / (1 + exp(-x))

#' Clamped logit utility
safe_logit <- function(p) {
  p_clamped <- pmax(1e-4, pmin(1 - 1e-4, p))
  log(p_clamped / (1 - p_clamped))
}

#' Normalize a non-negative demographic weight vector safely
normalize_weights <- function(weights, default = NULL) {
  w <- as.numeric(weights)
  w[!is.finite(w) | w < 0] <- 0
  total <- sum(w)
  if (total <= 1e-9) {
    if (!is.null(default)) return(default / sum(default))
    return(rep(1 / length(w), length(w)))
  }
  w / total
}

#' Compute combined prevalence of Low Health Literacy OR Low Numeracy (HLN)
#'
#' Models P(Low Lit U Low Num) = P(L) + P(N) - P(L n N) using a bivariate
#' Bernoulli correlation rho (default 0.45) between low literacy and low numeracy.
#' Always satisfies max(p_lit, p_num) <= p_hln <= min(1, p_lit + p_num).
#'
#' @param p_lit Probability of low health literacy in [0, 1]
#' @param p_num Probability of low numeracy in [0, 1]
#' @param rho Correlation between low literacy and low numeracy (default 0.45)
#' @return Probability of low HLN in [0, 1]
compute_hln_union <- function(p_lit, p_num, rho = 0.45) {
  p_l <- pmax(0, pmin(1, as.numeric(p_lit)))
  p_n <- pmax(0, pmin(1, as.numeric(p_num)))
  p_joint <- p_l * p_n + rho * sqrt(p_l * (1 - p_l) * p_n * (1 - p_n))
  # Clamp joint probability to Frechet-Hoeffding bounds
  p_joint <- pmax(pmax(0, p_l + p_n - 1), pmin(pmin(p_l, p_n), p_joint))
  pmax(pmax(p_l, p_n), pmin(1, p_l + p_n - p_joint))
}

#' Default 11-covariate profile matching Newham's ONS Census 2021 + IoD 2019 marginals
#' (same measurement scale as inst/england_la_covariates_2021.rds so lin(Newham) - lin(ref) = 0)
DEFAULT_PROFILE_NEWHAM <- list(
  pct_female       = 50,
  pct_age_45plus   = 28,
  pct_white        = 31,
  pct_uk_born      = 46,
  pct_english_lang = 65,
  pct_qual_high    = 63,
  pct_working      = 59,
  job_pct          = c(higher = 26, intermediate = 21, lower = 26, other = 27),
  income_pct       = c(low = 17, high = 83, other = 0),
  pct_own_home     = 33,
  dep_decile       = 2
)

#' England-typical reference profile matching ONS Census 2021 + IoD 2019 LA means
DEFAULT_PROFILE_ENGLAND <- list(
  pct_female       = 51,
  pct_age_45plus   = 42,
  pct_white        = 85,
  pct_uk_born      = 85,
  pct_english_lang = 92,
  pct_qual_high    = 64,
  pct_working      = 59,
  job_pct          = c(higher = 34, intermediate = 23, lower = 29, other = 14),
  income_pct       = c(low = 12, high = 88, other = 0),
  pct_own_home     = 65,
  dep_decile       = 5
)

#' Table 2-calibrated 11-covariate logistic model on the P(Low / Not Health Literate) scale
#' Positive log-odds => HIGHER probability of LOW health literacy (WORSE).
#' Negative log-odds => LOWER probability of LOW health literacy (BETTER).
#' Thresholds follow Rowlands et al. (2015) & Green & Hawkings (BMC Public Health):
#'   - Health Literacy: SfL Level 2 (L2)
#'   - Numeracy:        SfL Level 1 (L1)
#'   - ICT Literacy:    SfL Entry Level 3 (EL3)
MRP_MODEL_11 <- list(
  "Health Literacy" = list(
    # Newham study baseline P(Low Literacy) from ame_data (~55.6%)
    anchor_low_p = 0.556,
    sex_male     =  0.15,   # Table 2: +0.036
    age_45plus   =  0.34,   # Table 2: +0.082
    eth_white    = -0.28,   # Table 2: -0.069
    uk_born      = -0.07,   # Table 2: -0.018
    english      = -0.78,   # Table 2: -0.186
    qual_high    = -0.95,   # Table 2: -0.224
    working      =  0.14,   # Table 2: +0.034
    job_status   = c(higher = 0.00, intermediate = 0.17, lower = 0.65, other = 0.30),  # Table 2: +0.041 / +0.155
    income       = c(low = 0.00, high = -0.05, other = 0.29),                          # Table 2: -0.013 / +0.070
    own_home     = -0.30,   # Table 2: -0.072
    dep_slope    = -0.045,  # Higher IMD decile (less deprived) => lower P(Low Lit)
    se_scale     =  0.030
  ),
  "Numeracy" = list(
    # Aligned so England 309-LA mean Low Numeracy matches SfL 2011 (~49-50%)
    anchor_low_p = 0.640,
    sex_male     = -0.35,   # Table 2: -0.083 (Male better in Numeracy)
    age_45plus   =  0.11,   # Table 2: +0.027
    eth_white    = -0.54,   # Table 2: -0.128 (#3 determinant)
    uk_born      = -0.01,   # Table 2: -0.002
    english      =  0.13,   # Table 2: +0.032 (near-zero in Numeracy)
    qual_high    = -0.58,   # Table 2: -0.137 (#1 determinant)
    working      =  0.01,   # Table 2: +0.002
    job_status   = c(higher = 0.00, intermediate = 0.21, lower = 0.53, other = 0.25),  # Table 2: +0.050 / +0.124
    income       = c(low = 0.00, high = -0.10, other = 0.13),                          # Table 2: -0.025 / +0.030
    own_home     = -0.28,   # Table 2: -0.067
    dep_slope    = -0.060,  # Table 2: Q5 vs Q1 = -0.108
    se_scale     =  0.032
  ),
  "ICT Literacy" = list(
    anchor_low_p = 0.455,
    sex_male     =  0.09,   # Table 2: +0.023
    age_45plus   =  0.90,   # Table 2: +0.212 (#1 determinant, SUCRA 100)
    eth_white    = -0.17,   # Table 2: -0.041
    uk_born      = -0.29,   # Table 2: -0.069 (SUCRA 63)
    english      =  0.03,   # Table 2: +0.008 (near-zero in ICT)
    qual_high    = -0.60,   # Table 2: -0.141 (#2 determinant, SUCRA 92)
    working      = -0.05,   # Table 2: -0.012
    job_status   = c(higher = 0.00, intermediate = -0.01, lower = 0.47, other = 0.20), # Table 2: -0.003 / +0.113
    income       = c(low = 0.00, high = -0.23, other = 0.18),                          # Table 2: -0.055 / +0.043
    own_home     = -0.10,   # Table 2: -0.024
    dep_slope    = -0.025,  # Table 2: Q5 vs Q1 = -0.034
    se_scale     =  0.034
  )
)

#' Resolve metric name aliases ("IT Literacy" -> "ICT Literacy")
resolve_metric_key <- function(metric) {
  if (identical(metric, "IT Literacy")) return("ICT Literacy")
  if (metric %in% names(MRP_MODEL_11)) return(metric)
  "Health Literacy"
}

#' Standardize a user-supplied 11-covariate profile into clean proportions in [0, 1]
standardize_profile_11 <- function(profile = DEFAULT_PROFILE_NEWHAM) {
  d <- DEFAULT_PROFILE_NEWHAM
  get_pct <- function(key) {
    val <- profile[[key]]
    if (is.null(val) || !is.finite(val)) val <- d[[key]]
    pmax(0, pmin(100, as.numeric(val))) / 100
  }

  job_raw <- if (is.null(profile$job_pct)) d$job_pct else as.numeric(profile$job_pct)
  inc_raw <- if (is.null(profile$income_pct)) d$income_pct else as.numeric(profile$income_pct)
  dep     <- if (is.null(profile$dep_decile) || !is.finite(profile$dep_decile)) d$dep_decile else as.numeric(profile$dep_decile)

  list(
    p_male     = 1 - get_pct("pct_female"),
    p_female   = get_pct("pct_female"),
    p_age45    = get_pct("pct_age_45plus"),
    p_white    = get_pct("pct_white"),
    p_uk_born  = get_pct("pct_uk_born"),
    p_english  = get_pct("pct_english_lang"),
    p_qual     = get_pct("pct_qual_high"),
    p_working  = get_pct("pct_working"),
    w_job      = setNames(normalize_weights(job_raw, default = unname(d$job_pct)), c("higher", "intermediate", "lower", "other")),
    w_income   = setNames(normalize_weights(inc_raw, default = unname(d$income_pct)), c("low", "high", "other")),
    p_own_home = get_pct("pct_own_home"),
    dep_decile = pmax(1, pmin(10, dep)),
    job_sum    = sum(job_raw, na.rm = TRUE),
    income_sum = sum(inc_raw, na.rm = TRUE)
  )
}

#' Linear predictor for P(Low Health Literacy) relative to Newham baseline
eval_eta_11 <- function(std_prof, params) {
  ref <- standardize_profile_11(DEFAULT_PROFILE_NEWHAM)

  lin <- function(sp) {
    sp$p_male     * params$sex_male +
      sp$p_age45  * params$age_45plus +
      sp$p_white  * params$eth_white +
      sp$p_uk_born * params$uk_born +
      sp$p_english * params$english +
      sp$p_qual   * params$qual_high +
      sp$p_working * params$working +
      sum(sp$w_job    * params$job_status) +
      sum(sp$w_income * params$income) +
      sp$p_own_home * params$own_home +
      (sp$dep_decile - 5.5) * params$dep_slope
  }

  safe_logit(params$anchor_low_p) + (lin(std_prof) - lin(ref))
}

#' Predict prevalence of LOW Health Literacy, Low HLN, Low Numeracy, and Low ICT (%)
#'
#' @param profile Named list matching DEFAULT_PROFILE_NEWHAM
#' @return List with low prevalence percentages (0-100%, lower = better) and profile summary
predict_profile_11 <- function(profile = DEFAULT_PROFILE_NEWHAM) {
  sp <- standardize_profile_11(profile)

  p_lit <- inv_logit(eval_eta_11(sp, MRP_MODEL_11[["Health Literacy"]]))
  p_num <- inv_logit(eval_eta_11(sp, MRP_MODEL_11[["Numeracy"]]))
  p_ict <- inv_logit(eval_eta_11(sp, MRP_MODEL_11[["ICT Literacy"]]))
  p_hln <- compute_hln_union(p_lit, p_num)

  list(
    health_literacy = round(p_lit * 100, 1),
    hln_combined    = round(p_hln * 100, 1),
    ict_literacy    = round(p_ict * 100, 1),
    it_literacy     = round(p_ict * 100, 1),
    numeracy        = round(p_num * 100, 1),
    profile_summary = sp
  )
}

#' Compute dynamic Average Marginal Effects on P(Low / Not Health Literate) across all 11 covariates
#' Negative AME = improvement (reduces prevalence of low health literacy).
#' Positive AME = worsening (increases prevalence of low health literacy).
compute_ame_11 <- function(profile = DEFAULT_PROFILE_NEWHAM, metric = "Health Literacy") {
  key    <- resolve_metric_key(metric)
  params <- MRP_MODEL_11[[key]]
  sp       <- standardize_profile_11(profile)
  base_eta <- eval_eta_11(sp, params)

  contrast_ame <- function(eta_1, eta_0) {
    p1 <- inv_logit(eta_1)
    p0 <- inv_logit(eta_0)
    diff <- p1 - p0
    se   <- params$se_scale * sqrt(pmax(p1 * (1 - p1), 0.05) + pmax(p0 * (1 - p0), 0.05))
    c(ame = diff, lower = diff - 1.96 * se, upper = diff + 1.96 * se)
  }

  bin_ame <- function(p_cur, beta) {
    eta_0 <- base_eta - p_cur * beta
    eta_1 <- eta_0 + beta
    contrast_ame(eta_1, eta_0)
  }

  cat_ame <- function(w_cur, betas, target_key, ref_key) {
    eta_ref <- base_eta - sum(w_cur * betas) + betas[[ref_key]]
    eta_tgt <- base_eta - sum(w_cur * betas) + betas[[target_key]]
    contrast_ame(eta_tgt, eta_ref)
  }

  dep_base <- base_eta - (sp$dep_decile - 5.5) * params$dep_slope
  dep_low  <- dep_base + (2 - 5.5) * params$dep_slope
  dep_high <- dep_base + (9 - 5.5) * params$dep_slope

  rows <- list(
    list(var = "Sex: Male vs Female",                     cat = "Demographics",          res = bin_ame(sp$p_male,    params$sex_male)),
    list(var = "Age: 45+ vs 16-44",                       cat = "Demographics",          res = bin_ame(sp$p_age45,   params$age_45plus)),
    list(var = "Ethnicity: White vs BME",                 cat = "Demographics",          res = bin_ame(sp$p_white,   params$eth_white)),
    list(var = "UK Born: Yes vs No",                      cat = "Language & Background", res = bin_ame(sp$p_uk_born, params$uk_born)),
    list(var = "English First Language: Yes vs No",       cat = "Language & Background", res = bin_ame(sp$p_english, params$english)),
    list(var = "Qualification: >=Level 2 vs <=Level 1",   cat = "Education & Work",      res = bin_ame(sp$p_qual,    params$qual_high)),
    list(var = "Working Status: Working vs Not Working",  cat = "Education & Work",      res = bin_ame(sp$p_working, params$working)),
    list(var = "Occupation: Lower vs Higher Grade",       cat = "Education & Work",      res = cat_ame(sp$w_job,    params$job_status, "lower", "higher")),
    list(var = "Occupation: Intermediate vs Higher",      cat = "Education & Work",      res = cat_ame(sp$w_job,    params$job_status, "intermediate", "higher")),
    list(var = "Gross Income: >=£10k vs <£10k",           cat = "Income, Housing & IMD", res = cat_ame(sp$w_income, params$income, "high", "low")),
    list(var = "Home Ownership: Owner vs Non-Owner",      cat = "Income, Housing & IMD", res = bin_ame(sp$p_own_home, params$own_home)),
    list(var = "IMD Deprivation: Least (9) vs Most (2)",  cat = "Income, Housing & IMD", res = contrast_ame(dep_high, dep_low))
  )

  data.frame(
    Variable = vapply(rows, `[[`, character(1), "var"),
    AME      = round(vapply(rows, function(x) x$res[["ame"]],   numeric(1)), 3),
    Lower    = round(vapply(rows, function(x) x$res[["lower"]], numeric(1)), 3),
    Upper    = round(vapply(rows, function(x) x$res[["upper"]], numeric(1)), 3),
    Category = vapply(rows, `[[`, character(1), "cat"),
    Metric   = key,
    stringsAsFactors = FALSE
  )
}

#' Backward-compatible wrapper mapping legacy 4-arg calls onto predict_profile_11()
predict_custom_profile <- function(age_pct = c(15, 40, 30, 15),
                                   edu_pct = c(25, 45, 30),
                                   dep_decile = 4,
                                   eth_pct = c(60, 25, 15),
                                   profile = NULL) {
  if (!is.null(profile)) {
    return(predict_profile_11(profile))
  }
  age_w <- normalize_weights(age_pct, default = c(15, 40, 30, 15))
  edu_w <- normalize_weights(edu_pct, default = c(25, 45, 30))
  eth_w <- normalize_weights(eth_pct, default = c(60, 25, 15))

  prof <- DEFAULT_PROFILE_NEWHAM
  prof$pct_age_45plus <- round((age_w[3] + age_w[4]) * 100, 1)
  prof$pct_qual_high  <- round((edu_w[2] + edu_w[3]) * 100, 1)
  prof$pct_white      <- round(eth_w[1] * 100, 1)
  prof$dep_decile     <- dep_decile
  predict_profile_11(prof)
}

#' Backward-compatible wrapper mapping onto compute_ame_11()
compute_on_the_fly_ame <- function(age_pct = c(15, 40, 30, 15),
                                   edu_pct = c(25, 45, 30),
                                   dep_decile = 4,
                                   eth_pct = c(60, 25, 15),
                                   metric = "Health Literacy",
                                   profile = NULL) {
  if (!is.null(profile)) {
    return(compute_ame_11(profile = profile, metric = metric))
  }
  age_w <- normalize_weights(age_pct, default = c(15, 40, 30, 15))
  edu_w <- normalize_weights(edu_pct, default = c(25, 45, 30))
  eth_w <- normalize_weights(eth_pct, default = c(60, 25, 15))

  prof <- DEFAULT_PROFILE_NEWHAM
  prof$pct_age_45plus <- round((age_w[3] + age_w[4]) * 100, 1)
  prof$pct_qual_high  <- round((edu_w[2] + edu_w[3]) * 100, 1)
  prof$pct_white      <- round(eth_w[1] * 100, 1)
  prof$dep_decile     <- dep_decile
  compute_ame_11(profile = prof, metric = metric)
}

#' Compute Dynamic Average Treatment Effect (ATE) for reducing P(Low Health Literacy)
#'
#' @param baseline_low_p Baseline probability of LOW health literacy in (0, 1)
#' @param intervention_type Type of policy initiative
#' @param target_fraction Proportion of population targeted in [0, 1]
#' @param effect_delta Positive magnitude of beneficial logit shift (applied as -effect_delta to P(Low))
#' @return List with baseline, treated, post_p, ITE, and ATE (negative = reduction in low HL = improvement)
compute_on_the_fly_ate <- function(baseline_low_p = 0.55,
                                   intervention_type = "digital_skills",
                                   target_fraction = 0.35,
                                   effect_delta = 0.35) {
  base_p     <- pmax(1e-4, pmin(1 - 1e-4, baseline_low_p))
  base_logit <- safe_logit(base_p)
  # Beneficial intervention lowers log-odds of LOW health literacy
  treated_p  <- inv_logit(base_logit - abs(effect_delta))

  # Negative values indicate reduction in low-literacy prevalence (improvement)
  ite <- treated_p - base_p
  ate <- ite * target_fraction

  list(
    baseline_p      = round(base_p * 100, 1),
    treated_p       = round(treated_p * 100, 1),
    post_p          = round((base_p + ate) * 100, 1),
    ite             = round(ite * 100, 1),
    ate             = round(ate * 100, 1),
    reduction_pp    = round(-ate * 100, 1),
    ite_reduction   = round(-ite * 100, 1),
    target_fraction = target_fraction
  )
}

#' Simulate policy intervention impact on prevalence of LOW health literacy, ICT, and numeracy
#'
#' @param baseline_rates Named list with health_literacy, ict_literacy (or it_literacy), numeracy (% LOW)
#' @param target_subgroup Target group key ("all", "low_edu", "older_adults", "high_deprivation")
#' @param intervention_type Policy initiative key
#' @param effect_size Magnitude of beneficial logit shift (0.10 to 0.80)
#' @return Structured list with baseline, post_intervention, changes (negative = improvement), and stratified gains
simulate_intervention <- function(baseline_rates,
                                  target_subgroup = "low_edu",
                                  intervention_type = "digital_skills",
                                  effect_size = 0.35) {
  base_hl  <- as.numeric(baseline_rates$health_literacy)
  base_ict <- as.numeric(baseline_rates$ict_literacy %||% baseline_rates$it_literacy)
  base_num <- as.numeric(baseline_rates$numeracy)

  # Relative transferability of each intervention across the three SfL domains
  type_mult <- switch(intervention_type,
    "digital_skills"     = c(hl = 0.50, ict = 1.00, num = 0.35),
    "health_comm"        = c(hl = 1.00, ict = 0.25, num = 0.30),
    "esol_literacy"      = c(hl = 0.95, ict = 0.20, num = 0.25),
    "community_outreach" = c(hl = 0.85, ict = 0.50, num = 0.55),
    c(hl = 0.70, ict = 0.50, num = 0.45)
  )

  subgroup_factor <- switch(target_subgroup,
    "all"              = 1.00,
    "low_edu"          = 0.35,
    "older_adults"     = 0.36,
    "high_deprivation" = 0.40,
    0.50
  )

  spillover_factor <- if (target_subgroup == "all") 0.0 else 0.15

  ate_hl  <- compute_on_the_fly_ate(base_hl  / 100, intervention_type, subgroup_factor, effect_size * type_mult[["hl"]])
  ate_ict <- compute_on_the_fly_ate(base_ict / 100, intervention_type, subgroup_factor, effect_size * type_mult[["ict"]])
  ate_num <- compute_on_the_fly_ate(base_num / 100, intervention_type, subgroup_factor, effect_size * type_mult[["num"]])

  spill_hl <- compute_on_the_fly_ate(
    base_hl / 100, intervention_type, 1 - subgroup_factor,
    effect_size * type_mult[["hl"]] * spillover_factor
  )

  base_hln <- round(compute_hln_union(base_hl / 100, base_num / 100) * 100, 1)
  post_hln <- round(compute_hln_union(ate_hl$post_p / 100, ate_num$post_p / 100) * 100, 1)

  list(
    baseline = list(
      health_literacy = round(base_hl, 1),
      hln_combined    = base_hln,
      ict_literacy    = round(base_ict, 1),
      it_literacy     = round(base_ict, 1),
      numeracy        = round(base_num, 1)
    ),
    post_intervention = list(
      health_literacy = ate_hl$post_p,
      hln_combined    = post_hln,
      ict_literacy    = ate_ict$post_p,
      it_literacy     = ate_ict$post_p,
      numeracy        = ate_num$post_p
    ),
    # Positive reduction in percentage points of LOW health literacy (easier to read)
    reductions = list(
      health_literacy = ate_hl$reduction_pp,
      hln_combined    = round(base_hln - post_hln, 1),
      ict_literacy    = ate_ict$reduction_pp,
      numeracy        = ate_num$reduction_pp
    ),
    # Signed ATE (negative = reduction in P(Low Health Literacy), consistent with Table 2)
    gains = list(
      health_literacy = ate_hl$ate,
      ict_literacy    = ate_ict$ate,
      it_literacy     = ate_ict$ate,
      numeracy        = ate_num$ate
    ),
    ite_gains = list(
      health_literacy = ate_hl$ite,
      ict_literacy    = ate_ict$ite,
      it_literacy     = ate_ict$ite,
      numeracy        = ate_num$ite
    ),
    stratified = data.frame(
      Subgroup     = c("Targeted Subgroup (ITE)", "Population Average (ATE)", "Indirect Community Spillover"),
      Reduction_PP = c(ate_hl$ite_reduction, ate_hl$reduction_pp, spill_hl$reduction_pp),
      stringsAsFactors = FALSE
    ),
    intervention_details = list(
      target          = target_subgroup,
      type            = intervention_type,
      effect_size     = effect_size,
      target_fraction = subgroup_factor
    )
  )
}

# ==============================================================================
# Live Rankogram / SUCRA + Raw Study RDA Helpers (data/healthliteracy_data.rda)
# ==============================================================================

#' Compute exact Rankogram (cumulative rank probabilities P(rank <= r)) and SUCRA (%)
#'
#' Ranks ALL N terms in `df_ame` by |MRP-ATE| across Monte Carlo posterior draws from each
#' term's interval before slicing to `1..max_rank` (matching Paper p. 8 & Fig. 3).
#' SUCRA_i = 100 * sum_{r=1}^{N-1} P(rank_i <= r) / (N - 1); E[rank_i] = N - sum_{r=1}^{N-1} P(rank_i <= r).
#'
#' @param df_ame Data frame with columns Variable, AME, Lower, Upper
#' @param max_rank Maximum rank to include in the Rankogram plot (default 4, as in Paper Fig. 3)
#' @param min_cum_prob Minimum cumulative probability at `max_rank` to display a curve (clarity filter)
#' @param n_sim Number of Monte Carlo posterior draws (default 1000)
#' @param seed RNG seed for reproducible Rankogram curves
#' @return List with `curves` (Rank, Term, CumProb, SUCRA_pct, E_rank) and `summary` (all N terms)
compute_rankogram_and_sucra <- function(df_ame,
                                        max_rank = 4L,
                                        min_cum_prob = 0.20,
                                        n_sim = 1000L,
                                        seed = 2026L) {
  n_terms <- nrow(df_ame)
  if (n_terms < 2L) return(list(curves = data.frame(), summary = data.frame()))

  se <- pmax((df_ame$Upper - df_ame$Lower) / (2 * 1.96), 1e-4)
  set.seed(seed)
  sim_mat  <- sapply(seq_len(n_terms), function(i) abs(rnorm(n_sim, df_ame$AME[i], se[i])))
  rank_mat <- t(apply(sim_mat, 1, function(r) rank(-r, ties.method = "average")))

  # Full N x N cumulative probability matrix P(rank_i <= r)
  cum_mat <- sapply(seq_len(n_terms), function(r) colMeans(rank_mat <= r))
  # Exact Salanti et al. (2011) / Paper p. 8 SUCRA and Expected Rank across all N terms
  sum_p     <- rowSums(cum_mat[, seq_len(n_terms - 1L), drop = FALSE])
  sucra_out <- round(100 * sum_p / (n_terms - 1L), 1)
  erank_out <- round(n_terms - sum_p, 1)

  summary_df <- data.frame(
    Term      = df_ame$Variable,
    AME       = round(df_ame$AME, 3),
    P_Rank1   = round(cum_mat[, 1] * 100, 1),
    SUCRA_pct = sucra_out,
    E_rank    = erank_out,
    stringsAsFactors = FALSE
  ) |>
    arrange(desc(SUCRA_pct), E_rank)

  r_cap <- min(as.integer(max_rank), n_terms)
  curves_list <- lapply(seq_len(n_terms), function(i) {
    data.frame(
      Rank      = seq_len(r_cap),
      Term      = df_ame$Variable[i],
      CumProb   = round(cum_mat[i, seq_len(r_cap)], 4),
      SUCRA_pct = sucra_out[i],
      E_rank    = erank_out[i],
      stringsAsFactors = FALSE
    )
  })
  curves_all <- bind_rows(curves_list)

  # Keep curves reaching at least min_cum_prob by rank r_cap (always keeping top 4 by SUCRA)
  top_terms <- union(
    head(summary_df$Term, min(4L, n_terms)),
    curves_all$Term[curves_all$Rank == r_cap & curves_all$CumProb >= min_cum_prob]
  )
  curves_filtered <- curves_all |>
    filter(Term %in% top_terms) |>
    mutate(TermLabel = paste0(Term, " (SUCRA ", SUCRA_pct, "%)"))

  ordered_labels <- summary_df |>
    filter(Term %in% top_terms) |>
    mutate(TermLabel = paste0(Term, " (SUCRA ", SUCRA_pct, "%)")) |>
    pull(TermLabel)
  curves_filtered$TermLabel <- factor(curves_filtered$TermLabel, levels = ordered_labels)

  list(curves = curves_filtered, summary = summary_df)
}

#' Human-readable label for Newham/UCL study covariates
format_covariate_label <- function(var_name) {
  labels <- c(
    sex           = "Sex",
    age           = "Age Group",
    ethnicity     = "Ethnicity",
    uk_born       = "UK Born",
    english_lang  = "English First Language",
    qualification = "Qualification Level",
    workingstatus = "Working Status",
    job_status    = "Occupational Grade",
    gross_income  = "Gross Household Income",
    own_home      = "Home Ownership",
    imd           = "IMD Deprivation"
  )
  out <- labels[var_name]
  ifelse(is.na(out), tools::toTitleCase(gsub("_", " ", var_name)), unname(out))
}

#' Summarise ICT stratified posterior AMEs from real study data (strat_ame_data)
#' Filters out empty Newham IMD deciles 7-9 (0% population in Paper Table 1) to avoid sparse-cell artifacts.
summarise_rda_ame <- function(hl_data_env, stratum_var = "Overall") {
  if (!exists("strat_ame_data", envir = hl_data_env)) {
    return(data.frame())
  }
  strat_list <- get("strat_ame_data", envir = hl_data_env)
  empty_newham_imd <- c("7", "8", "9")

  if (identical(stratum_var, "Overall") || !(stratum_var %in% names(strat_list))) {
    rows <- lapply(names(strat_list), function(cov_name) {
      df <- strat_list[["sex"]][[cov_name]]
      if (is.null(df)) return(NULL)
      if (identical(cov_name, "imd")) {
        df <- df |> filter(!(as.character(name) %in% empty_newham_imd))
      }
      df |>
        ungroup() |>
        group_by(name, variable) |>
        summarise(ame_base = mean(ame_base, na.rm = TRUE), .groups = "drop") |>
        group_by(name) |>
        summarise(
          AME   = mean(ame_base, na.rm = TRUE),
          Lower = unname(quantile(ame_base, 0.025, na.rm = TRUE)),
          Upper = unname(quantile(ame_base, 0.975, na.rm = TRUE)),
          .groups = "drop"
        ) |>
        filter(abs(AME) > 1e-6) |>
        mutate(
          Covariate    = format_covariate_label(cov_name),
          CovariateKey = cov_name,
          Variable     = paste0(Covariate, ": ", name),
          Stratum      = "Overall (ICT Posterior Draws)"
        )
    })
    return(bind_rows(rows))
  }

  sub_list <- strat_list[[stratum_var]]
  rows <- lapply(names(sub_list), function(cov_name) {
    df <- sub_list[[cov_name]]
    if (is.null(df)) return(NULL)
    if (identical(cov_name, "imd")) {
      df <- df |> filter(!(as.character(name) %in% empty_newham_imd))
    }
    if (identical(stratum_var, "imd")) {
      df <- df |> filter(!(as.character(level) %in% empty_newham_imd))
    }
    df |>
      ungroup() |>
      group_by(name, level) |>
      summarise(
        AME   = mean(ame_base, na.rm = TRUE),
        Lower = unname(quantile(ame_base, 0.025, na.rm = TRUE)),
        Upper = unname(quantile(ame_base, 0.975, na.rm = TRUE)),
        .groups = "drop"
      ) |>
      filter(abs(AME) > 1e-6) |>
      mutate(
        Covariate    = format_covariate_label(cov_name),
        CovariateKey = cov_name,
        Variable     = paste0(Covariate, ": ", name),
        Stratum      = paste0(format_covariate_label(stratum_var), " = ", level)
      )
  })
  bind_rows(rows)
}

#' Extract posterior draw scatter data for a selected study covariate (ICT strat_ame_data)
summarise_rda_scatter <- function(hl_data_env, covariate = "qualification") {
  if (!exists("strat_ame_data", envir = hl_data_env)) {
    return(list(draws = data.frame(), means = data.frame()))
  }
  strat_list <- get("strat_ame_data", envir = hl_data_env)
  if (!(covariate %in% names(strat_list[["sex"]]))) {
    covariate <- names(strat_list[["sex"]])[1]
  }

  draws <- strat_list[["sex"]][[covariate]] |>
    ungroup()
  if (identical(covariate, "imd")) {
    draws <- draws |> filter(!(as.character(name) %in% c("7", "8", "9")))
  }
  draws <- draws |>
    mutate(
      Category    = as.character(name),
      Probability = as.numeric(value),
      Stratum     = as.character(level)
    )

  means <- draws |>
    group_by(Category) |>
    summarise(mean_prob = mean(Probability, na.rm = TRUE), .groups = "drop")

  list(draws = draws, means = means, covariate_label = format_covariate_label(covariate))
}

#' Compute exact Rankogram + SUCRA from real ICT posterior draws (ranking ALL valid terms first)
summarise_rda_sucra <- function(hl_data_env, max_rank = 6) {
  if (!exists("strat_ame_data", envir = hl_data_env)) {
    return(data.frame())
  }
  strat_list <- get("strat_ame_data", envir = hl_data_env)
  empty_newham_imd <- c("7", "8", "9")

  # Combine ALL valid covariate contrasts across draws BEFORE ranking (never pre-subset!)
  draw_tbl <- lapply(names(strat_list[["sex"]]), function(cov_name) {
    df <- strat_list[["sex"]][[cov_name]]
    if (is.null(df)) return(NULL)
    if (identical(cov_name, "imd")) {
      df <- df |> filter(!(as.character(name) %in% empty_newham_imd))
    }
    df |>
      ungroup() |>
      group_by(name, variable) |>
      summarise(abs_ame = abs(mean(ame_base, na.rm = TRUE)), .groups = "drop") |>
      filter(abs_ame > 1e-6) |>
      mutate(Term = paste0(format_covariate_label(cov_name), ": ", name))
  }) |>
    bind_rows()

  all_terms <- unique(draw_tbl$Term)
  n_terms   <- length(all_terms)
  if (n_terms < 2L) return(data.frame())

  ranked <- draw_tbl |>
    group_by(variable) |>
    mutate(Rank = rank(-abs_ame, ties.method = "first")) |>
    ungroup()

  n_draws <- length(unique(ranked$variable))

  grid <- expand.grid(
    Term = all_terms,
    Rank = seq_len(n_terms),
    stringsAsFactors = FALSE
  )

  counts <- ranked |> count(Term, Rank, name = "n")

  full_cum <- grid |>
    left_join(counts, by = c("Term", "Rank")) |>
    mutate(
      n    = ifelse(is.na(n), 0L, n),
      Prob = n / n_draws
    ) |>
    group_by(Term) |>
    arrange(Rank, .by_group = TRUE) |>
    mutate(CumProb = cumsum(Prob)) |>
    ungroup()

  # Exact SUCRA (%) across all N terms: sum_{r=1}^{N-1} P(rank <= r) / (N - 1)
  sucra_scores <- full_cum |>
    filter(Rank < n_terms) |>
    group_by(Term) |>
    summarise(
      SUCRA_pct = round(100 * sum(CumProb) / (n_terms - 1L), 1),
      E_rank    = round(n_terms - sum(CumProb), 1),
      .groups   = "drop"
    )

  r_cap <- min(as.integer(max_rank), n_terms)
  full_cum |>
    left_join(sucra_scores, by = "Term") |>
    filter(Rank <= r_cap) |>
    mutate(SUCRA = CumProb)
}
