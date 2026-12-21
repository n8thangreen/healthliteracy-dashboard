# R/mrp_engine.R
# Bayesian Stan Posterior MRP / AME / Counterfactual Intervention Engine
# Zero hardcoded regression slopes, intercepts, SE scales, or simulator magic multipliers:
# all parameters load from inst/stan_posterior_draws.rds (n8thangreen/healthliteracy)
# and default profiles derive dynamically from inst/england_la_covariates_2021.rds.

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

#' Load real Bayesian Stan MCMC posterior draw bundle (250 draws x 3 SfL 2011 outcomes)
load_stan_posterior <- function(rds_path = "inst/stan_posterior_draws.rds") {
  if (!file.exists(rds_path)) {
    stop("Stan posterior draw bundle not found at ", rds_path,
         ". Run data-raw/build_stan_posterior.R to generate it.")
  }
  readRDS(rds_path)
}

#' Derive default Newham and England-mean 11-covariate profiles directly from Census 2021 RDS
load_default_profiles <- function(cov_path = "inst/england_la_covariates_2021.rds") {
  if (!file.exists(cov_path)) {
    stop("Census 2021 covariate table not found at ", cov_path,
         ". Run data-raw/build_england_census_2021.R to generate it.")
  }
  cov <- readRDS(cov_path)

  row_to_profile <- function(r) {
    list(
      pct_female       = round(as.numeric(r$pct_female[1]), 1),
      pct_age_45plus   = round(as.numeric(r$pct_age_45plus[1]), 1),
      pct_white        = round(as.numeric(r$pct_white[1]), 1),
      pct_uk_born      = round(as.numeric(r$pct_uk_born[1]), 1),
      pct_english_lang = round(as.numeric(r$pct_english_lang[1]), 1),
      pct_qual_high    = round(as.numeric(r$pct_qual_high[1]), 1),
      pct_working      = round(as.numeric(r$pct_working[1]), 1),
      job_pct = c(
        higher       = round(as.numeric(r$job_higher[1]), 1),
        intermediate = round(as.numeric(r$job_interm[1]), 1),
        lower        = round(as.numeric(r$job_lower[1]), 1),
        other        = round(as.numeric(r$job_other[1]), 1)
      ),
      income_pct = c(
        low   = round(as.numeric(r$inc_low[1]), 1),
        high  = round(as.numeric(r$inc_high[1]), 1),
        other = round(as.numeric(r$inc_other[1]), 1)
      ),
      pct_own_home = round(as.numeric(r$pct_own_home[1]), 1),
      dep_decile   = as.integer(round(as.numeric(r$dep_decile[1]))),
      imd_score    = round(as.numeric(r$imd_score[1]), 1)
    )
  }

  nh_row <- cov[cov$la_name == "Newham", , drop = FALSE]
  if (nrow(nh_row) == 0) nh_row <- cov[1, , drop = FALSE]

  # Population-weighted England means across all 309 English Local Authorities
  w_pop <- as.numeric(cov$population)
  w_pop <- w_pop / sum(w_pop, na.rm = TRUE)
  wmean <- function(col) sum(as.numeric(cov[[col]]) * w_pop, na.rm = TRUE)

  eng_row <- data.frame(
    pct_female       = wmean("pct_female"),
    pct_age_45plus   = wmean("pct_age_45plus"),
    pct_white        = wmean("pct_white"),
    pct_uk_born      = wmean("pct_uk_born"),
    pct_english_lang = wmean("pct_english_lang"),
    pct_qual_high    = wmean("pct_qual_high"),
    pct_working      = wmean("pct_working"),
    job_higher       = wmean("job_higher"),
    job_interm       = wmean("job_interm"),
    job_lower        = wmean("job_lower"),
    job_other        = wmean("job_other"),
    inc_low          = wmean("inc_low"),
    inc_high         = wmean("inc_high"),
    inc_other        = wmean("inc_other"),
    pct_own_home     = wmean("pct_own_home"),
    dep_decile       = wmean("dep_decile"),
    imd_score        = wmean("imd_score")
  )

  list(
    newham  = row_to_profile(nh_row),
    england = row_to_profile(eng_row)
  )
}

# Lazy-initialized package-level cache (populated automatically from inst/*.rds)
.MRP_CACHE <- new.env(parent = emptyenv())

get_stan_bundle <- function(rds_path = NULL) {
  if (!is.null(rds_path)) return(load_stan_posterior(rds_path))
  if (!exists("stan", envir = .MRP_CACHE)) {
    p <- if (file.exists("inst/stan_posterior_draws.rds")) {
      "inst/stan_posterior_draws.rds"
    } else {
      file.path("..", "..", "inst", "stan_posterior_draws.rds")
    }
    .MRP_CACHE$stan <- load_stan_posterior(p)
  }
  .MRP_CACHE$stan
}

get_default_profiles <- function(cov_path = NULL) {
  if (!is.null(cov_path)) return(load_default_profiles(cov_path))
  if (!exists("profiles", envir = .MRP_CACHE)) {
    p <- if (file.exists("inst/england_la_covariates_2021.rds")) {
      "inst/england_la_covariates_2021.rds"
    } else {
      file.path("..", "..", "inst", "england_la_covariates_2021.rds")
    }
    .MRP_CACHE$profiles <- load_default_profiles(p)
  }
  .MRP_CACHE$profiles
}

#' Compute combined prevalence of Low Health Literacy OR Low Numeracy (HLN)
#' Uses the empirical correlation rho measured directly from SfL 2011 (n = 4,652).
compute_hln_union <- function(p_lit, p_num, rho = NULL) {
  if (is.null(rho)) rho <- get_stan_bundle()$empirical_rho
  p_l <- pmax(0, pmin(1, as.numeric(p_lit)))
  p_n <- pmax(0, pmin(1, as.numeric(p_num)))
  p_joint <- p_l * p_n + rho * sqrt(p_l * (1 - p_l) * p_n * (1 - p_n))
  p_joint <- pmax(pmax(0, p_l + p_n - 1), pmin(pmin(p_l, p_n), p_joint))
  pmax(pmax(p_l, p_n), pmin(1, p_l + p_n - p_joint))
}

#' Resolve metric name aliases ("IT Literacy" -> "ICT Literacy")
resolve_metric_key <- function(metric) {
  if (identical(metric, "IT Literacy")) return("ICT Literacy")
  if (metric %in% c("Health Literacy", "Numeracy", "ICT Literacy")) return(metric)
  "Health Literacy"
}

#' Map IMD decile (1 = most deprived .. 10 = least deprived) to empirical IoD 2019 IMD score / 10
dep_decile_to_imd_score10 <- function(dep_decile, stan_bundle = NULL) {
  sb <- if (is.null(stan_bundle)) get_stan_bundle() else stan_bundle
  d  <- pmax(1, pmin(10, as.numeric(dep_decile)))
  scores <- as.numeric(sb$decile_to_imd_score)
  as.numeric(approx(x = 1:10, y = scores, xout = d, rule = 2)$y) / 10
}

#' Standardize a user-supplied 11-covariate profile into clean proportions in [0, 1]
standardize_profile_11 <- function(profile = NULL, stan_bundle = NULL) {
  d <- get_default_profiles()$newham
  if (is.null(profile)) profile <- d

  get_pct <- function(key) {
    val <- profile[[key]]
    if (is.null(val) || !is.finite(val)) val <- d[[key]]
    pmax(0, pmin(100, as.numeric(val))) / 100
  }

  job_raw <- if (is.null(profile$job_pct)) d$job_pct else as.numeric(profile$job_pct)
  inc_raw <- if (is.null(profile$income_pct)) d$income_pct else as.numeric(profile$income_pct)
  dep     <- if (is.null(profile$dep_decile) || !is.finite(profile$dep_decile)) d$dep_decile else as.numeric(profile$dep_decile)
  dep     <- pmax(1, pmin(10, dep))

  imd_score10 <- if (!is.null(profile$imd_score) && is.finite(profile$imd_score)) {
    pmax(0, pmin(85, as.numeric(profile$imd_score))) / 10
  } else {
    dep_decile_to_imd_score10(dep, stan_bundle = stan_bundle)
  }

  w_job_all <- setNames(
    normalize_weights(job_raw, default = unname(d$job_pct)),
    c("higher", "intermediate", "lower", "other")
  )

  list(
    p_male      = 1 - get_pct("pct_female"),
    p_female    = get_pct("pct_female"),
    p_age45     = get_pct("pct_age_45plus"),
    p_white     = get_pct("pct_white"),
    p_bme       = 1 - get_pct("pct_white"),
    p_uk_born   = get_pct("pct_uk_born"),
    p_english   = get_pct("pct_english_lang"),
    p_qual      = get_pct("pct_qual_high"),
    p_working   = get_pct("pct_working"),
    w_job       = w_job_all,
    w_income    = setNames(normalize_weights(inc_raw, default = unname(d$income_pct)), c("low", "high", "other")),
    p_own_home  = get_pct("pct_own_home"),
    dep_decile  = dep,
    imd_score10 = imd_score10,
    job_sum     = sum(job_raw, na.rm = TRUE),
    income_sum  = sum(inc_raw, na.rm = TRUE)
  )
}

#' Build a 1-row design vector matching the exact columns of SfL 2011 draws_sfl
profile_to_design_vec <- function(sp, col_names) {
  v <- numeric(length(col_names))
  names(v) <- col_names
  v["(Intercept)"]            <- 1
  v["sexMale"]                <- sp$p_male
  v["age>=45"]                <- sp$p_age45
  v["ethnicityBME"]           <- sp$p_bme
  v["uk_bornYes"]             <- sp$p_uk_born
  v["english_langYes"]        <- sp$p_english
  v["qualification>=level 2"] <- sp$p_qual
  v["workingstatusYes"]       <- sp$p_working
  v["job_statusintermediate"] <- sp$w_job[["intermediate"]]
  v["job_statushigher"]       <- sp$w_job[["higher"]]
  v["job_statusother"]        <- sp$w_job[["other"]]
  v["gross_income>=10000"]    <- sp$w_income[["high"]]
  v["gross_incomeother"]      <- sp$w_income[["other"]]
  v["own_homeYes"]            <- sp$p_own_home
  v["imd_score10"]            <- sp$imd_score10
  v
}

#' Predict prevalence of LOW Health Literacy, Low HLN, Low Numeracy, and Low ICT (%)
#' directly from 250 Bayesian/Laplace posterior draws fitted to rim-weighted SfL 2011 microdata
predict_profile_11 <- function(profile = NULL, stan_bundle = NULL) {
  sb <- if (is.null(stan_bundle)) get_stan_bundle() else stan_bundle
  sp <- standardize_profile_11(profile, stan_bundle = sb)

  eval_draws <- function(metric) {
    D <- sb$draws_sfl[[metric]]
    x <- profile_to_design_vec(sp, colnames(D))
    inv_logit(as.numeric(D %*% x))
  }

  p_lit <- eval_draws("Health Literacy")
  p_num <- eval_draws("Numeracy")
  p_ict <- eval_draws("ICT Literacy")
  p_hln <- if ("HLN Combined" %in% names(sb$draws_sfl)) {
    pmax(pmax(p_lit, p_num), eval_draws("HLN Combined"))
  } else {
    compute_hln_union(p_lit, p_num, rho = sb$empirical_rho)
  }

  q95 <- function(v) round(unname(quantile(v, c(0.025, 0.975))) * 100, 1)

  list(
    health_literacy = round(mean(p_lit) * 100, 1),
    hln_combined    = round(mean(p_hln) * 100, 1),
    ict_literacy    = round(mean(p_ict) * 100, 1),
    it_literacy     = round(mean(p_ict) * 100, 1),
    numeracy        = round(mean(p_num) * 100, 1),
    cri = list(
      health_literacy = q95(p_lit),
      hln_combined    = q95(p_hln),
      ict_literacy    = q95(p_ict),
      numeracy        = q95(p_num)
    ),
    draws = list(
      health_literacy = p_lit,
      hln_combined    = p_hln,
      ict_literacy    = p_ict,
      numeracy        = p_num
    ),
    profile_summary = sp
  )
}

#' Compute Bayesian posterior Average Marginal Effects across all 11 covariates
#' directly from 250 SfL 2011 posterior draws (zero hardcoded slopes or se_scale!)
compute_ame_11 <- function(profile = NULL, metric = "Health Literacy", stan_bundle = NULL) {
  sb  <- if (is.null(stan_bundle)) get_stan_bundle() else stan_bundle
  key <- resolve_metric_key(metric)
  D   <- sb$draws_sfl[[key]]
  cn  <- colnames(D)
  sp  <- standardize_profile_11(profile, stan_bundle = sb)
  x0  <- profile_to_design_vec(sp, cn)

  contrast_draws <- function(set_1, set_0) {
    x1 <- x0; x2 <- x0
    for (nm in names(set_1)) x1[nm] <- set_1[[nm]]
    for (nm in names(set_0)) x2[nm] <- set_0[[nm]]
    inv_logit(as.numeric(D %*% x1)) - inv_logit(as.numeric(D %*% x2))
  }

  s_least <- dep_decile_to_imd_score10(10, sb)
  s_most  <- dep_decile_to_imd_score10(1,  sb)

  spec <- list(
    list(var = "Sex: Male vs Female",                      cat = "Demographics",
         d = contrast_draws(list(sexMale = 1), list(sexMale = 0))),
    list(var = "Age: 45+ vs 16-44",                        cat = "Demographics",
         d = contrast_draws(list(`age>=45` = 1), list(`age>=45` = 0))),
    list(var = "Ethnicity: White vs BME",                  cat = "Demographics",
         d = contrast_draws(list(ethnicityBME = 0), list(ethnicityBME = 1))),
    list(var = "UK Born: Yes vs No",                       cat = "Language & Background",
         d = contrast_draws(list(uk_bornYes = 1), list(uk_bornYes = 0))),
    list(var = "English First Language: Yes vs No",        cat = "Language & Background",
         d = contrast_draws(list(english_langYes = 1), list(english_langYes = 0))),
    list(var = "Qualification: >=Level 2 vs <=Level 1",    cat = "Education & Work",
         d = contrast_draws(list(`qualification>=level 2` = 1), list(`qualification>=level 2` = 0))),
    list(var = "Working Status: Working vs Not Working",   cat = "Education & Work",
         d = contrast_draws(list(workingstatusYes = 1), list(workingstatusYes = 0))),
    list(var = "Occupation: Lower vs Higher Grade",        cat = "Education & Work",
         d = contrast_draws(list(job_statusintermediate = 0, job_statushigher = 0, job_statusother = 0),
                            list(job_statusintermediate = 0, job_statushigher = 1, job_statusother = 0))),
    list(var = "Occupation: Intermediate vs Higher",       cat = "Education & Work",
         d = contrast_draws(list(job_statusintermediate = 1, job_statushigher = 0, job_statusother = 0),
                            list(job_statusintermediate = 0, job_statushigher = 1, job_statusother = 0))),
    list(var = "Gross Income: >=£10k vs <£10k",            cat = "Income, Housing & IMD",
         d = contrast_draws(list(`gross_income>=10000` = 1, gross_incomeother = 0),
                            list(`gross_income>=10000` = 0, gross_incomeother = 0))),
    list(var = "Home Ownership: Owner vs Non-Owner",       cat = "Income, Housing & IMD",
         d = contrast_draws(list(own_homeYes = 1), list(own_homeYes = 0))),
    list(var = "IMD Decile: Least (D10) vs Most (D1)",     cat = "Income, Housing & IMD",
         d = contrast_draws(list(imd_score10 = s_least), list(imd_score10 = s_most)))
  )

  ate_mat <- do.call(cbind, lapply(spec, `[[`, "d"))
  colnames(ate_mat) <- vapply(spec, `[[`, character(1), "var")

  out <- data.frame(
    Variable = colnames(ate_mat),
    AME      = round(colMeans(ate_mat), 3),
    Lower    = round(apply(ate_mat, 2, quantile, probs = 0.025), 3),
    Upper    = round(apply(ate_mat, 2, quantile, probs = 0.975), 3),
    Category = vapply(spec, `[[`, character(1), "cat"),
    Metric   = key,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  attr(out, "ate_draws") <- ate_mat
  out
}

#' Backward-compatible wrapper mapping legacy 4-arg calls onto predict_profile_11()
predict_custom_profile <- function(age_pct = c(15, 40, 30, 15),
                                   edu_pct = c(25, 45, 30),
                                   dep_decile = 4,
                                   eth_pct = c(60, 25, 15),
                                   profile = NULL) {
  if (!is.null(profile)) return(predict_profile_11(profile))
  age_w <- normalize_weights(age_pct, default = c(15, 40, 30, 15))
  edu_w <- normalize_weights(edu_pct, default = c(25, 45, 30))
  eth_w <- normalize_weights(eth_pct, default = c(60, 25, 15))

  prof <- get_default_profiles()$newham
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
  if (!is.null(profile)) return(compute_ame_11(profile = profile, metric = metric))
  age_w <- normalize_weights(age_pct, default = c(15, 40, 30, 15))
  edu_w <- normalize_weights(edu_pct, default = c(25, 45, 30))
  eth_w <- normalize_weights(eth_pct, default = c(60, 25, 15))

  prof <- get_default_profiles()$newham
  prof$pct_age_45plus <- round((age_w[3] + age_w[4]) * 100, 1)
  prof$pct_qual_high  <- round((edu_w[2] + edu_w[3]) * 100, 1)
  prof$pct_white      <- round(eth_w[1] * 100, 1)
  prof$dep_decile     <- dep_decile
  compute_ame_11(profile = prof, metric = metric)
}

#' True Counterfactual Covariate-Shift Policy Simulator (Zero Magic Multipliers!)
#'
#' Applies a transparent demographic/policy shift directly to `profile`'s real 11 covariates
#' and re-evaluates the exact Bayesian Stan MRP model (IPF cell-level or independent) across
#' all 250 posterior draws to obtain exact posterior mean ATE, treated ITE, and 95% CrIs.
#'
#' @param profile 11-covariate profile list (e.g. from extract_la_profile() or Custom Profile)
#' @param intervention_type Counterfactual policy lever:
#'   "qual_uplift", "esol_english", "job_progression", "housing_deprivation", or "combined_package"
#' @param reach_pct Percentage of eligible subgroup transitioned by the policy (5 to 100%)
#' @param seed_obj Optional IPF seed object (if provided, evaluates cell-level IPF MRP)
#' @param stan_bundle Optional Stan posterior bundle
#' @return Structured list with baseline, post_intervention, ate (negative = improvement),
#'         cri, eligible_share_pct, treated_share_pct, ite_hl, and counterfactual profile
simulate_counterfactual_intervention <- function(profile,
                                                 intervention_type = "qual_uplift",
                                                 reach_pct = 25,
                                                 seed_obj = NULL,
                                                 stan_bundle = NULL) {
  sb <- if (is.null(stan_bundle)) get_stan_bundle() else stan_bundle
  sp <- standardize_profile_11(profile)
  r  <- pmax(0, pmin(1, as.numeric(reach_pct) / 100))

  cf_prof <- profile
  eligible_frac <- 0
  policy_desc   <- ""

  if (identical(intervention_type, "qual_uplift")) {
    # Shift r of residents currently at <=Level 1 up to >=Level 2
    eligible_frac         <- 1 - sp$p_qual
    cf_prof$pct_qual_high <- round((sp$p_qual + r * eligible_frac) * 100, 2)
    policy_desc           <- sprintf("Move %.0f%% of <=Level 1 residents (%.1f%% of area) to >=Level 2", reach_pct, eligible_frac * 100)
  } else if (identical(intervention_type, "esol_english")) {
    # Shift r of non-English-first-language residents to English fluency
    eligible_frac            <- 1 - sp$p_english
    cf_prof$pct_english_lang <- round((sp$p_english + r * eligible_frac) * 100, 2)
    policy_desc              <- sprintf("Support %.0f%% of non-English-first-language residents (%.1f%% of area)", reach_pct, eligible_frac * 100)
  } else if (identical(intervention_type, "job_progression")) {
    # Shift r of lower-grade occupations into intermediate/higher grades (50/50 split)
    eligible_frac <- sp$w_job[["lower"]]
    shift_amt     <- r * eligible_frac
    new_job       <- sp$w_job
    new_job["lower"]        <- max(0, new_job["lower"] - shift_amt)
    new_job["intermediate"] <- new_job["intermediate"] + 0.5 * shift_amt
    new_job["higher"]       <- new_job["higher"]       + 0.5 * shift_amt
    cf_prof$job_pct         <- round(new_job * 100, 2)
    policy_desc             <- sprintf("Progress %.0f%% of lower-grade workers (%.1f%% of area) to intermediate/higher", reach_pct, eligible_frac * 100)
  } else if (identical(intervention_type, "housing_deprivation")) {
    # Shift r of non-homeowners to owner-occupied + reduce IMD score proportionally toward least-deprived England decile
    eligible_frac        <- 1 - sp$p_own_home
    cf_prof$pct_own_home <- round((sp$p_own_home + r * eligible_frac) * 100, 2)
    cf_prof$dep_decile   <- round(pmin(10, sp$dep_decile + r * (10 - sp$dep_decile)))
    s_min                <- dep_decile_to_imd_score10(10, sb) * 10
    cur_score            <- sp$imd_score10 * 10
    cf_prof$imd_score    <- round(pmax(s_min, cur_score - r * pmax(0, cur_score - s_min)), 1)
    policy_desc          <- sprintf("Improve tenure/IMD by %.0f%% of gap (IMD score %.1f -> %.1f)", reach_pct, cur_score, cf_prof$imd_score)
  } else {
    # Combined multi-component package: apply half of reach_pct across Qual, ESOL, and Job Progression
    r_half <- 0.5 * r
    e_q <- 1 - sp$p_qual
    e_e <- 1 - sp$p_english
    e_j <- sp$w_job[["lower"]]
    eligible_frac <- pmin(1, max(e_q, e_e, e_j))

    cf_prof$pct_qual_high    <- round((sp$p_qual    + r_half * e_q) * 100, 2)
    cf_prof$pct_english_lang <- round((sp$p_english + r_half * e_e) * 100, 2)
    new_job <- sp$w_job
    new_job["lower"]        <- max(0, new_job["lower"] - r_half * e_j)
    new_job["intermediate"] <- new_job["intermediate"] + 0.5 * r_half * e_j
    new_job["higher"]       <- new_job["higher"]       + 0.5 * r_half * e_j
    cf_prof$job_pct         <- round(new_job * 100, 2)
    policy_desc             <- sprintf("Combined Qual + ESOL + Skills package (%.0f%% reach per lever)", r_half * 100)
  }

  eval_fn <- function(prof) {
    if (!is.null(seed_obj) && exists("predict_profile_ipf", mode = "function")) {
      predict_profile_ipf(prof, seed_obj)
    } else {
      predict_profile_11(prof, stan_bundle = sb)
    }
  }

  base_res <- eval_fn(profile)
  post_res <- eval_fn(cf_prof)

  # Exact Bayesian posterior draw-by-draw ATE = post - baseline (negative = reduction in % low = improvement)
  d_hl  <- (post_res$draws$health_literacy - base_res$draws$health_literacy) * 100
  d_hln <- (post_res$draws$hln_combined    - base_res$draws$hln_combined)    * 100
  d_num <- (post_res$draws$numeracy        - base_res$draws$numeracy)        * 100
  d_ict <- (post_res$draws$ict_literacy    - base_res$draws$ict_literacy)    * 100

  treated_frac <- max(1e-6, eligible_frac * r)
  ite_hl_pp    <- if (eligible_frac * r > 1e-4) round(mean(d_hl) / treated_frac, 1) else 0
  ite_num_pp   <- if (eligible_frac * r > 1e-4) round(mean(d_num) / treated_frac, 1) else 0
  ite_ict_pp   <- if (eligible_frac * r > 1e-4) round(mean(d_ict) / treated_frac, 1) else 0

  q95 <- function(v) round(unname(quantile(v, c(0.025, 0.975))), 1)

  list(
    baseline = list(
      health_literacy = base_res$health_literacy,
      hln_combined    = base_res$hln_combined,
      numeracy        = base_res$numeracy,
      ict_literacy    = base_res$ict_literacy
    ),
    post_intervention = list(
      health_literacy = post_res$health_literacy,
      hln_combined    = post_res$hln_combined,
      numeracy        = post_res$numeracy,
      ict_literacy    = post_res$ict_literacy
    ),
    # Signed population ATE in percentage points (negative = reduction in low literacy = improvement)
    ate = list(
      health_literacy = round(mean(d_hl),  1),
      hln_combined    = round(mean(d_hln), 1),
      numeracy        = round(mean(d_num), 1),
      ict_literacy    = round(mean(d_ict), 1)
    ),
    ate_cri = list(
      health_literacy = q95(d_hl),
      hln_combined    = q95(d_hln),
      numeracy        = q95(d_num),
      ict_literacy    = q95(d_ict)
    ),
    # Implied Average Treatment Effect on the Treated (ATT / ITE) among reached individuals
    att = list(
      health_literacy = ite_hl_pp,
      numeracy        = ite_num_pp,
      ict_literacy    = ite_ict_pp
    ),
    domain_reductions = data.frame(
      Domain       = c("Low HLN (Combined)", "Low Literacy (L2)", "Low Numeracy (L1)", "Low ICT (EL3)"),
      Reduction_PP = c(round(-mean(d_hln), 1), round(-mean(d_hl), 1), round(-mean(d_num), 1), round(-mean(d_ict), 1)),
      Lower_PP     = c(round(-quantile(d_hln, 0.975), 1), round(-quantile(d_hl, 0.975), 1),
                       round(-quantile(d_num, 0.975), 1), round(-quantile(d_ict, 0.975), 1)),
      Upper_PP     = c(round(-quantile(d_hln, 0.025), 1), round(-quantile(d_hl, 0.025), 1),
                       round(-quantile(d_num, 0.025), 1), round(-quantile(d_ict, 0.025), 1)),
      stringsAsFactors = FALSE
    ),
    meta = list(
      policy_desc        = policy_desc,
      eligible_share_pct = round(eligible_frac * 100, 1),
      treated_share_pct  = round(eligible_frac * r * 100, 1),
      reach_pct          = reach_pct,
      counterfactual     = cf_prof
    )
  )
}

# ==============================================================================
# Live Bayesian Rankogram / SUCRA + Raw Study RDA Helpers
# ==============================================================================

#' Compute exact Rankogram P(rank <= r) and SUCRA (%) directly from real Stan MCMC draws
#' (falls back to normal draws only if `ate_draws` matrix attribute is absent)
compute_rankogram_and_sucra <- function(df_ame,
                                        max_rank = 4L,
                                        min_cum_prob = 0.20,
                                        n_sim = 1000L,
                                        seed = 2026L) {
  n_terms <- nrow(df_ame)
  if (n_terms < 2L) return(list(curves = data.frame(), summary = data.frame()))

  ate_draws <- attr(df_ame, "ate_draws")
  if (!is.null(ate_draws) && is.matrix(ate_draws) && ncol(ate_draws) == n_terms) {
    # Exact Bayesian MCMC ranking directly across real Stan posterior draws
    sim_mat <- abs(ate_draws)
  } else {
    se <- pmax((df_ame$Upper - df_ame$Lower) / (2 * 1.96), 1e-4)
    set.seed(seed)
    sim_mat <- sapply(seq_len(n_terms), function(i) abs(rnorm(n_sim, df_ame$AME[i], se[i])))
  }

  rank_mat <- t(apply(sim_mat, 1, function(r) rank(-r, ties.method = "average")))

  # Full N x N cumulative probability matrix P(rank_i <= r)
  cum_mat   <- unname(sapply(seq_len(n_terms), function(r) unname(colMeans(rank_mat <= r))))
  sum_p     <- unname(rowSums(cum_mat[, seq_len(n_terms - 1L), drop = FALSE]))
  sucra_out <- unname(round(100 * sum_p / (n_terms - 1L), 1))
  erank_out <- unname(round(n_terms - sum_p, 1))

  summary_df <- data.frame(
    Term      = as.character(df_ame$Variable),
    AME       = round(as.numeric(df_ame$AME), 3),
    P_Rank1   = round(as.numeric(cum_mat[, 1]) * 100, 1),
    SUCRA_pct = sucra_out,
    E_rank    = erank_out,
    stringsAsFactors = FALSE
  ) |>
    arrange(desc(SUCRA_pct), E_rank)
  rownames(summary_df) <- NULL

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
summarise_rda_ame <- function(hl_data_env, stratum_var = "Overall") {
  if (!exists("strat_ame_data", envir = hl_data_env)) return(data.frame())
  strat_list <- get("strat_ame_data", envir = hl_data_env)
  empty_newham_imd <- c("7", "8", "9")

  if (identical(stratum_var, "Overall") || !(stratum_var %in% names(strat_list))) {
    rows <- lapply(names(strat_list), function(cov_name) {
      df <- strat_list[["sex"]][[cov_name]]
      if (is.null(df)) return(NULL)
      if (identical(cov_name, "imd")) df <- df |> filter(!(as.character(name) %in% empty_newham_imd))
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
    if (identical(cov_name, "imd"))    df <- df |> filter(!(as.character(name)  %in% empty_newham_imd))
    if (identical(stratum_var, "imd")) df <- df |> filter(!(as.character(level) %in% empty_newham_imd))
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
  if (!exists("strat_ame_data", envir = hl_data_env)) return(list(draws = data.frame(), means = data.frame()))
  strat_list <- get("strat_ame_data", envir = hl_data_env)
  if (!(covariate %in% names(strat_list[["sex"]]))) covariate <- names(strat_list[["sex"]])[1]

  draws <- strat_list[["sex"]][[covariate]] |> ungroup()
  if (identical(covariate, "imd")) draws <- draws |> filter(!(as.character(name) %in% c("7", "8", "9")))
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
  if (!exists("strat_ame_data", envir = hl_data_env)) return(data.frame())
  strat_list <- get("strat_ame_data", envir = hl_data_env)
  empty_newham_imd <- c("7", "8", "9")

  draw_tbl <- lapply(names(strat_list[["sex"]]), function(cov_name) {
    df <- strat_list[["sex"]][[cov_name]]
    if (is.null(df)) return(NULL)
    if (identical(cov_name, "imd")) df <- df |> filter(!(as.character(name) %in% empty_newham_imd))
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
  grid    <- expand.grid(Term = all_terms, Rank = seq_len(n_terms), stringsAsFactors = FALSE)
  counts  <- ranked |> count(Term, Rank, name = "n")

  full_cum <- grid |>
    left_join(counts, by = c("Term", "Rank")) |>
    mutate(n = ifelse(is.na(n), 0L, n), Prob = n / n_draws) |>
    group_by(Term) |>
    arrange(Rank, .by_group = TRUE) |>
    mutate(CumProb = cumsum(Prob)) |>
    ungroup()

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
