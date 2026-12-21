# R/ipf_engine.R
# Vectorized Deming-Stephan IPF (Raking) Cell-Level Post-Stratification Engine
# + Anonymized Local Resident Survey Upload Parser & Template Generator

library(dplyr)

# Canonical 10 non-IMD covariate order & levels matching data/healthliteracy_data.rda (mrp_data)
IPF_NON_IMD_VARS <- c(
  "sex", "age", "ethnicity", "uk_born", "english_lang",
  "qualification", "workingstatus", "job_status", "gross_income", "own_home"
)

IPF_VAR_LEVELS <- list(
  sex           = c("Female", "Male"),
  age           = c("16-44", ">=45"),
  ethnicity     = c("White", "BME"),
  uk_born       = c("No", "Yes"),
  english_lang  = c("No", "Yes"),
  qualification = c("<=Level 1", ">=level 2"),
  workingstatus = c("No", "Yes"),
  job_status    = c("lower", "intermediate", "higher", "other"),
  gross_income  = c("<10000", ">=10000", "other"),
  own_home      = c("No", "Yes")
)

#' Build the 3,072-cell 10-way non-IMD joint seed object from healthliteracy_data.rda (mrp_data)
#'
#' Collapses the 15,360-cell mrp_data$lit table across IMD (since Newham has ~0 weight
#' in IMD quintiles 4-5) so the full 10-way within-person correlation structure from the
#' Newham Residents Survey + LFS can be raked cleanly onto any English Local Authority.
#'
#' @param hl_data_env Environment returned by load_healthliteracy_data()
#' @param smooth Small Laplace smoothing added to zero cells so IPF always converges
#' @return Seed list with `grid` (3072 rows), `seed_w`, `idx_list`, `eta_base` offsets, `source`
build_newham_joint_seed <- function(hl_data_env = NULL, smooth = 1e-6) {
  if (!is.null(hl_data_env) && exists("mrp_data", envir = hl_data_env)) {
    df <- get("mrp_data", envir = hl_data_env)$lit
    agg <- aggregate(product_p ~ ., data = df[, c(IPF_NON_IMD_VARS, "product_p")], FUN = sum)
    source_label <- "Newham Residents Survey + LFS (mrp_data, 3,072 cells)"
  } else {
    # Fallback uniform grid if rda is unavailable
    agg <- expand.grid(IPF_VAR_LEVELS, stringsAsFactors = TRUE)
    agg$product_p <- 1 / nrow(agg)
    source_label <- "Uniform Independence Seed (3,072 cells)"
  }

  # Enforce canonical factor levels and deterministic ordering
  for (v in IPF_NON_IMD_VARS) {
    agg[[v]] <- factor(as.character(agg[[v]]), levels = IPF_VAR_LEVELS[[v]])
  }
  ord <- do.call(order, agg[IPF_NON_IMD_VARS])
  agg <- agg[ord, , drop = FALSE]
  rownames(agg) <- NULL

  seed_w <- as.numeric(agg$product_p) + smooth
  seed_w <- seed_w / sum(seed_w)

  idx_list <- lapply(IPF_NON_IMD_VARS, function(v) as.integer(agg[[v]]))
  names(idx_list) <- IPF_NON_IMD_VARS

  # Pre-compute cell-level covariate linear terms (excluding intercept & dep_decile) for all 3 domains
  cell_lin <- lapply(names(MRP_MODEL_11), function(metric) {
    p <- MRP_MODEL_11[[metric]]
    (agg$sex == "Male") * p$sex_male +
      (agg$age == ">=45") * p$age_45plus +
      (agg$ethnicity == "White") * p$eth_white +
      (agg$uk_born == "Yes") * p$uk_born +
      (agg$english_lang == "Yes") * p$english +
      (agg$qualification == ">=level 2") * p$qual_high +
      (agg$workingstatus == "Yes") * p$working +
      unname(p$job_status[as.character(agg$job_status)]) +
      unname(p$income[c("<10000" = "low", ">=10000" = "high", "other" = "other")[as.character(agg$gross_income)]]) +
      (agg$own_home == "Yes") * p$own_home
  })
  names(cell_lin) <- names(MRP_MODEL_11)

  # Pre-compute intercept offsets so cell-level MRP at DEFAULT_PROFILE_NEWHAM matches anchor_low_p
  ref_sp <- standardize_profile_11(DEFAULT_PROFILE_NEWHAM)
  ref_targets <- profile_to_ipf_targets(ref_sp)
  ref_w <- ipf_rake_weights(seed_w, idx_list, ref_targets, max_iter = 20, tol = 1e-6)$weights

  intercept_offset <- lapply(names(MRP_MODEL_11), function(metric) {
    p <- MRP_MODEL_11[[metric]]
    dep_term <- (ref_sp$dep_decile - 5.5) * p$dep_slope
    # Solve for intercept b0 so sum(ref_w * inv_logit(b0 + cell_lin + dep_term)) == anchor_low_p
    f <- function(b0) sum(ref_w * inv_logit(b0 + cell_lin[[metric]] + dep_term)) - p$anchor_low_p
    uniroot(f, interval = c(-8, 8), tol = 1e-7)$root
  })
  names(intercept_offset) <- names(MRP_MODEL_11)

  list(
    grid             = agg[, IPF_NON_IMD_VARS, drop = FALSE],
    seed_w           = seed_w,
    idx_list         = idx_list,
    cell_lin         = cell_lin,
    intercept_offset = intercept_offset,
    source           = source_label
  )
}

#' Convert a standardized 11-covariate profile into target marginal vectors matching IPF_VAR_LEVELS
profile_to_ipf_targets <- function(std_prof) {
  list(
    sex           = c(std_prof$p_female, std_prof$p_male),
    age           = c(1 - std_prof$p_age45, std_prof$p_age45),
    ethnicity     = c(std_prof$p_white, 1 - std_prof$p_white),
    uk_born       = c(1 - std_prof$p_uk_born, std_prof$p_uk_born),
    english_lang  = c(1 - std_prof$p_english, std_prof$p_english),
    qualification = c(1 - std_prof$p_qual, std_prof$p_qual),
    workingstatus = c(1 - std_prof$p_working, std_prof$p_working),
    job_status    = unname(std_prof$w_job[c("lower", "intermediate", "higher", "other")]),
    gross_income  = unname(std_prof$w_income[c("low", "high", "other")]),
    own_home      = c(1 - std_prof$p_own_home, std_prof$p_own_home)
  )
}

#' Fast vectorized Deming-Stephan Iterative Proportional Fitting (IPF / raking)
#'
#' @param seed_w Numeric vector of positive initial cell weights (length 3072)
#' @param idx_list Named list of integer level indices per covariate
#' @param targets Named list of target marginal probability vectors summing to 1
#' @param max_iter Maximum IPF iterations
#' @param tol Convergence tolerance on max absolute marginal discrepancy
#' @return List with converged `weights`, `iterations`, and `max_error`
ipf_rake_weights <- function(seed_w, idx_list, targets, max_iter = 25L, tol = 1e-6) {
  w <- as.numeric(seed_w)
  w[!is.finite(w) | w < 0] <- 0
  if (sum(w) <= 0) w <- rep(1 / length(w), length(w)) else w <- w / sum(w)

  max_err <- Inf
  n_iter  <- 0L

  for (iter in seq_len(max_iter)) {
    n_iter  <- iter
    max_err <- 0

    for (v in names(targets)) {
      idx <- idx_list[[v]]
      tgt <- targets[[v]]
      k_n <- length(tgt)

      # Fast group sums via tabulate-like accumulation
      cur <- numeric(k_n)
      for (k in seq_len(k_n)) {
        cur[k] <- sum(w[idx == k])
      }

      err <- max(abs(cur - tgt))
      if (err > max_err) max_err <- err

      mult <- ifelse(cur > 1e-12, tgt / cur, 0)
      w <- w * mult[idx]
    }

    s <- sum(w)
    if (s > 0) w <- w / s
    if (max_err < tol) break
  }

  list(weights = w, iterations = n_iter, max_error = max_err)
}

#' Predict prevalence of LOW Health Literacy, HLN, Numeracy, and ICT using IPF cell-level MRP
#'
#' Evaluates true cell-level post-stratification sum_c(w*_c * inv_logit(eta_c)) across all 3,072
#' joint covariate cells after raking `seed_obj` to match `profile`'s 11 marginals.
predict_profile_ipf <- function(profile = DEFAULT_PROFILE_NEWHAM, seed_obj) {
  sp      <- standardize_profile_11(profile)
  targets <- profile_to_ipf_targets(sp)
  raked   <- ipf_rake_weights(seed_obj$seed_w, seed_obj$idx_list, targets)
  w       <- raked$weights

  eval_cells <- function(metric) {
    p   <- MRP_MODEL_11[[metric]]
    eta <- seed_obj$intercept_offset[[metric]] +
      seed_obj$cell_lin[[metric]] +
      (sp$dep_decile - 5.5) * p$dep_slope
    inv_logit(eta)
  }

  p_lit_c <- eval_cells("Health Literacy")
  p_num_c <- eval_cells("Numeracy")
  p_ict_c <- eval_cells("ICT Literacy")
  p_hln_c <- compute_hln_union(p_lit_c, p_num_c)

  list(
    health_literacy = round(sum(w * p_lit_c) * 100, 1),
    hln_combined    = round(sum(w * p_hln_c) * 100, 1),
    ict_literacy    = round(sum(w * p_ict_c) * 100, 1),
    it_literacy     = round(sum(w * p_ict_c) * 100, 1),
    numeracy        = round(sum(w * p_num_c) * 100, 1),
    profile_summary = sp,
    ipf_meta = list(
      iterations = raked$iterations,
      max_error  = raked$max_error,
      seed       = seed_obj$source
    )
  )
}

#' Compute true cell-level counterfactual MRP-ATEs across all 11 covariates via IPF weights
#'
#' Evaluates MRP-ATE_x = sum_c w*_c * [inv_logit(eta_c | T=1) - inv_logit(eta_c | T=0)].
compute_ame_ipf <- function(profile = DEFAULT_PROFILE_NEWHAM,
                            metric = "Health Literacy",
                            seed_obj) {
  key    <- resolve_metric_key(metric)
  p      <- MRP_MODEL_11[[key]]
  sp     <- standardize_profile_11(profile)
  raked  <- ipf_rake_weights(seed_obj$seed_w, seed_obj$idx_list, profile_to_ipf_targets(sp))
  w      <- raked$weights
  g      <- seed_obj$grid

  base_eta_c <- seed_obj$intercept_offset[[key]] +
    seed_obj$cell_lin[[key]] +
    (sp$dep_decile - 5.5) * p$dep_slope

  # Helper: shift a binary covariate across all 3,072 cells and integrate over w*_c
  cell_bin_ate <- function(is_one, beta) {
    eta_0 <- base_eta_c - ifelse(is_one, beta, 0)
    eta_1 <- eta_0 + beta
    p1 <- sum(w * inv_logit(eta_1))
    p0 <- sum(w * inv_logit(eta_0))
    diff <- p1 - p0
    se   <- p$se_scale * sqrt(pmax(p1 * (1 - p1), 0.05) + pmax(p0 * (1 - p0), 0.05))
    c(ame = diff, lower = diff - 1.96 * se, upper = diff + 1.96 * se)
  }

  # Helper: shift a multi-category covariate across all 3,072 cells
  cell_cat_ate <- function(cur_beta_vec, target_beta, ref_beta) {
    eta_ref <- base_eta_c - cur_beta_vec + ref_beta
    eta_tgt <- base_eta_c - cur_beta_vec + target_beta
    p1 <- sum(w * inv_logit(eta_tgt))
    p0 <- sum(w * inv_logit(eta_ref))
    diff <- p1 - p0
    se   <- p$se_scale * sqrt(pmax(p1 * (1 - p1), 0.05) + pmax(p0 * (1 - p0), 0.05))
    c(ame = diff, lower = diff - 1.96 * se, upper = diff + 1.96 * se)
  }

  job_cur <- unname(p$job_status[as.character(g$job_status)])
  inc_cur <- unname(p$income[c("<10000" = "low", ">=10000" = "high", "other" = "other")[as.character(g$gross_income)]])

  dep_base <- base_eta_c - (sp$dep_decile - 5.5) * p$dep_slope
  p_dep9   <- sum(w * inv_logit(dep_base + (9 - 5.5) * p$dep_slope))
  p_dep2   <- sum(w * inv_logit(dep_base + (2 - 5.5) * p$dep_slope))
  dep_diff <- p_dep9 - p_dep2
  dep_se   <- p$se_scale * sqrt(pmax(p_dep9 * (1 - p_dep9), 0.05) + pmax(p_dep2 * (1 - p_dep2), 0.05))

  rows <- list(
    list(var = "Sex: Male vs Female",                     cat = "Demographics",          res = cell_bin_ate(g$sex == "Male", p$sex_male)),
    list(var = "Age: 45+ vs 16-44",                       cat = "Demographics",          res = cell_bin_ate(g$age == ">=45", p$age_45plus)),
    list(var = "Ethnicity: White vs BME",                 cat = "Demographics",          res = cell_bin_ate(g$ethnicity == "White", p$eth_white)),
    list(var = "UK Born: Yes vs No",                      cat = "Language & Background", res = cell_bin_ate(g$uk_born == "Yes", p$uk_born)),
    list(var = "English First Language: Yes vs No",       cat = "Language & Background", res = cell_bin_ate(g$english_lang == "Yes", p$english)),
    list(var = "Qualification: >=Level 2 vs <=Level 1",   cat = "Education & Work",      res = cell_bin_ate(g$qualification == ">=level 2", p$qual_high)),
    list(var = "Working Status: Working vs Not Working",  cat = "Education & Work",      res = cell_bin_ate(g$workingstatus == "Yes", p$working)),
    list(var = "Occupation: Lower vs Higher Grade",       cat = "Education & Work",      res = cell_cat_ate(job_cur, p$job_status[["lower"]], p$job_status[["higher"]])),
    list(var = "Occupation: Intermediate vs Higher",      cat = "Education & Work",      res = cell_cat_ate(job_cur, p$job_status[["intermediate"]], p$job_status[["higher"]])),
    list(var = "Gross Income: >=£10k vs <£10k",           cat = "Income, Housing & IMD", res = cell_cat_ate(inc_cur, p$income[["high"]], p$income[["low"]])),
    list(var = "Home Ownership: Owner vs Non-Owner",      cat = "Income, Housing & IMD", res = cell_bin_ate(g$own_home == "Yes", p$own_home)),
    list(var = "IMD Deprivation: Least (9) vs Most (2)",  cat = "Income, Housing & IMD", res = c(ame = dep_diff, lower = dep_diff - 1.96 * dep_se, upper = dep_diff + 1.96 * dep_se))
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

#' Sample cell-level MRP probabilities across categories of any covariate from raked IPF weights
#'
#' Computes true cell-level P(Low Literacy) = inv_logit(eta_c) across the 3,072 raked cells,
#' draws a weighted sample of synthetic individuals per category, and computes exact weighted
#' category means so the scatter plot directly reflects the MRP model equations.
compute_cell_scatter_ipf <- function(profile = DEFAULT_PROFILE_NEWHAM,
                                     metric = "Health Literacy",
                                     covariate = "qualification",
                                     seed_obj,
                                     n_sample = 240L,
                                     seed = 42L) {
  key <- resolve_metric_key(metric)
  p   <- MRP_MODEL_11[[key]]
  if (!(covariate %in% IPF_NON_IMD_VARS)) covariate <- "qualification"

  sp    <- standardize_profile_11(profile)
  raked <- ipf_rake_weights(seed_obj$seed_w, seed_obj$idx_list, profile_to_ipf_targets(sp))
  w     <- raked$weights

  eta_c <- seed_obj$intercept_offset[[key]] +
    seed_obj$cell_lin[[key]] +
    (sp$dep_decile - 5.5) * p$dep_slope
  prob_c <- inv_logit(eta_c)
  cat_vec <- seed_obj$grid[[covariate]]

  # Exact post-stratified weighted mean per category level
  lvls <- levels(cat_vec)
  means_rows <- lapply(lvls, function(lv) {
    idx <- which(cat_vec == lv)
    w_k <- sum(w[idx])
    if (w_k <= 1e-9) return(NULL)
    data.frame(
      Category  = lv,
      mean_prob = sum(w[idx] * prob_c[idx]) / w_k,
      weight    = w_k,
      stringsAsFactors = FALSE
    )
  })
  means_df <- bind_rows(means_rows)
  means_df$Category <- factor(means_df$Category, levels = means_df$Category)

  # Weighted draw of synthetic cells reflecting the raked joint population distribution
  set.seed(seed)
  keep <- which(w > 0 & as.character(cat_vec) %in% as.character(means_df$Category))
  sampled_idx <- sample(keep, size = n_sample, replace = TRUE, prob = w[keep])
  draws_df <- data.frame(
    Category    = factor(as.character(cat_vec[sampled_idx]), levels = levels(means_df$Category)),
    Probability = prob_c[sampled_idx],
    stringsAsFactors = FALSE
  )

  list(
    draws           = draws_df,
    means           = means_df,
    covariate_label = format_covariate_label(covariate),
    metric          = key
  )
}

# ==============================================================================
# Local Resident Survey Upload Parser & Template Generator
# ==============================================================================

#' Generate a clean 30-row anonymized resident survey CSV template for download
generate_survey_template_df <- function(n = 30L) {
  set.seed(2025)
  data.frame(
    sex           = sample(c("Female", "Male"), n, replace = TRUE, prob = c(0.51, 0.49)),
    age           = sample(c("16-44", ">=45"), n, replace = TRUE, prob = c(0.60, 0.40)),
    ethnicity     = sample(c("White", "BME"), n, replace = TRUE, prob = c(0.35, 0.65)),
    uk_born       = sample(c("Yes", "No"), n, replace = TRUE, prob = c(0.50, 0.50)),
    english_lang  = sample(c("Yes", "No"), n, replace = TRUE, prob = c(0.68, 0.32)),
    qualification = sample(c(">=level 2", "<=Level 1"), n, replace = TRUE, prob = c(0.60, 0.40)),
    workingstatus = sample(c("Yes", "No"), n, replace = TRUE, prob = c(0.62, 0.38)),
    job_status    = sample(c("higher", "intermediate", "lower", "other"), n, replace = TRUE, prob = c(0.26, 0.21, 0.27, 0.26)),
    gross_income  = sample(c(">=10000", "<10000", "other"), n, replace = TRUE, prob = c(0.82, 0.16, 0.02)),
    own_home      = sample(c("Yes", "No"), n, replace = TRUE, prob = c(0.35, 0.65)),
    imd           = sample(1:5, n, replace = TRUE, prob = c(0.25, 0.45, 0.20, 0.08, 0.02)),
    weight        = round(runif(n, 0.7, 1.4), 2),
    stringsAsFactors = FALSE
  )
}

#' Normalize uploaded respondent-level values into canonical covariate categories
recode_survey_column <- function(vec, var_name) {
  x <- trimws(tolower(as.character(vec)))
  num_x <- suppressWarnings(as.numeric(x))

  switch(var_name,
    sex = dplyr::case_when(
      x %in% c("female", "f", "woman", "w") ~ "Female",
      x %in% c("male", "m", "man")          ~ "Male",
      TRUE ~ NA_character_
    ),
    age = dplyr::case_when(
      !is.na(num_x) & num_x >= 45 ~ ">=45",
      !is.na(num_x) & num_x <  45 ~ "16-44",
      grepl("45|50|55|60|65|older|>=45|45\\+", x) ~ ">=45",
      grepl("16|18|20|25|30|35|40|young|16-44|<45", x) ~ "16-44",
      TRUE ~ NA_character_
    ),
    ethnicity = dplyr::case_when(
      grepl("^white", x) ~ "White",
      x != "" & !is.na(x) ~ "BME",
      TRUE ~ NA_character_
    ),
    uk_born = dplyr::case_when(
      x %in% c("yes", "y", "1", "true", "uk", "united kingdom", "uk born") ~ "Yes",
      x %in% c("no", "n", "0", "false", "non-uk", "abroad", "other")      ~ "No",
      TRUE ~ NA_character_
    ),
    english_lang = dplyr::case_when(
      x %in% c("yes", "y", "1", "true", "english") ~ "Yes",
      x %in% c("no", "n", "0", "false", "other")   ~ "No",
      TRUE ~ NA_character_
    ),
    qualification = dplyr::case_when(
      grepl("level\\s*[234]|degree|higher|a-?level|gcse.*a-c|>=\\s*level\\s*2|high|yes|1", x) ~ ">=level 2",
      grepl("level\\s*[01]|no qual|entry|none|<=\\s*level\\s*1|low|no|0", x) ~ "<=Level 1",
      TRUE ~ NA_character_
    ),
    workingstatus = dplyr::case_when(
      x %in% c("yes", "y", "1", "true", "employed", "working", "in employment") ~ "Yes",
      x %in% c("no", "n", "0", "false", "unemployed", "inactive", "retired", "not working") ~ "No",
      TRUE ~ NA_character_
    ),
    job_status = dplyr::case_when(
      grepl("high|manager|prof", x)        ~ "higher",
      grepl("interm|small|own account", x) ~ "intermediate",
      grepl("low|routine|manual|superv", x) ~ "lower",
      x != "" & !is.na(x)                  ~ "other",
      TRUE ~ NA_character_
    ),
    gross_income = dplyr::case_when(
      !is.na(num_x) & num_x >= 10000 ~ ">=10000",
      !is.na(num_x) & num_x <  10000 ~ "<10000",
      grepl(">=\\s*10|high|above|10,?000\\+", x) ~ ">=10000",
      grepl("<\\s*10|low|below|under", x)       ~ "<10000",
      x != "" & !is.na(x)                       ~ "other",
      TRUE ~ NA_character_
    ),
    own_home = dplyr::case_when(
      x %in% c("yes", "y", "1", "true", "owned", "owner", "mortgage", "outright", "shared ownership") ~ "Yes",
      x %in% c("no", "n", "0", "false", "rent", "rented", "social rented", "private rented", "tenant") ~ "No",
      TRUE ~ NA_character_
    ),
    imd = {
      val <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", x)))
      ifelse(is.finite(val) & val >= 1 & val <= 10, val, NA_real_)
    },
    vec
  )
}

#' Parse an uploaded anonymized resident survey CSV/XLSX into a profile + local joint seed
#'
#' Automatically maps flexible column names, computes weighted marginals, fills any
#' missing covariates from `fallback_profile` (e.g., chosen LA's Census 2021 profile),
#' and builds a local joint correlation seed combining empirical co-occurrence on the
#' uploaded variables with `base_seed` on unobserved variables.
#'
#' @param file_path Path to uploaded .csv, .xlsx, or .xls file
#' @param fallback_profile 11-covariate profile list used to fill covariates absent in the upload
#' @param base_seed Seed object returned by build_newham_joint_seed()
#' @return List with `ok`, `error`, `n_rows`, `detected_vars`, `fallback_vars`, `profile`, `local_seed`
parse_uploaded_survey <- function(file_path,
                                  fallback_profile = DEFAULT_PROFILE_NEWHAM,
                                  base_seed = NULL) {
  if (is.null(file_path) || !file.exists(file_path)) {
    return(list(ok = FALSE, error = "Uploaded file could not be found."))
  }

  ext <- tolower(tools::file_ext(file_path))
  raw_df <- tryCatch({
    if (ext %in% c("xlsx", "xls")) {
      as.data.frame(readxl::read_excel(file_path), stringsAsFactors = FALSE)
    } else if (ext %in% c("csv", "txt")) {
      read.csv(file_path, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      stop("Unsupported file extension '.", ext, "'. Please upload a .csv or .xlsx file.")
    }
  }, error = function(e) e)

  if (inherits(raw_df, "error")) {
    return(list(ok = FALSE, error = paste("Could not read file:", raw_df$message)))
  }
  if (!is.data.frame(raw_df) || nrow(raw_df) < 5) {
    return(list(ok = FALSE, error = "Uploaded survey must contain at least 5 respondent rows."))
  }

  # Flexible column-name aliases
  aliases <- list(
    sex           = c("sex", "gender"),
    age           = c("age", "age_group", "age_band", "age_cat"),
    ethnicity     = c("ethnicity", "ethnic_group", "ethnic"),
    uk_born       = c("uk_born", "ukborn", "country_of_birth", "born_uk"),
    english_lang  = c("english_lang", "english_first_lang", "english", "main_language", "first_language"),
    qualification = c("qualification", "education", "qual_level", "highest_qualification"),
    workingstatus = c("workingstatus", "working_status", "working", "employed", "economic_activity"),
    job_status    = c("job_status", "occupation", "ns_sec", "nssec", "social_grade"),
    gross_income  = c("gross_income", "income", "household_income", "annual_income"),
    own_home      = c("own_home", "home_owner", "homeowner", "tenure"),
    imd           = c("imd", "imd_decile", "deprivation_decile", "imd_quintile")
  )

  norm_names <- tolower(gsub("[^a-z0-9]+", "_", trimws(names(raw_df))))
  find_col <- function(cand) {
    hit <- which(norm_names %in% cand)
    if (length(hit) > 0) hit[1] else NA_integer_
  }

  # Optional survey weight column
  wt_idx <- find_col(c("weight", "wt", "survey_weight", "pop_weight"))
  wt <- if (!is.na(wt_idx)) suppressWarnings(as.numeric(raw_df[[wt_idx]])) else rep(1, nrow(raw_df))
  wt[!is.finite(wt) | wt <= 0] <- 1

  recoded <- list()
  detected_vars <- character(0)
  for (v in names(aliases)) {
    idx <- find_col(aliases[[v]])
    if (!is.na(idx)) {
      vals <- recode_survey_column(raw_df[[idx]], v)
      if (sum(!is.na(vals)) >= 3) {
        recoded[[v]] <- vals
        detected_vars <- c(detected_vars, v)
      }
    }
  }

  if (length(detected_vars) == 0) {
    return(list(
      ok = FALSE,
      error = paste0(
        "No recognized demographic columns found. Download the CSV template to see supported names (",
        paste(names(aliases), collapse = ", "), ")."
      )
    ))
  }

  fallback_vars <- setdiff(names(aliases), detected_vars)
  prof <- fallback_profile

  w_share <- function(v, target) {
    vals <- recoded[[v]]
    ok <- !is.na(vals)
    round(100 * sum(wt[ok & vals == target]) / max(sum(wt[ok]), 1e-9), 1)
  }

  if ("sex"           %in% detected_vars) prof$pct_female       <- w_share("sex", "Female")
  if ("age"           %in% detected_vars) prof$pct_age_45plus   <- w_share("age", ">=45")
  if ("ethnicity"     %in% detected_vars) prof$pct_white        <- w_share("ethnicity", "White")
  if ("uk_born"       %in% detected_vars) prof$pct_uk_born      <- w_share("uk_born", "Yes")
  if ("english_lang"  %in% detected_vars) prof$pct_english_lang <- w_share("english_lang", "Yes")
  if ("qualification" %in% detected_vars) prof$pct_qual_high    <- w_share("qualification", ">=level 2")
  if ("workingstatus" %in% detected_vars) prof$pct_working      <- w_share("workingstatus", "Yes")
  if ("own_home"      %in% detected_vars) prof$pct_own_home     <- w_share("own_home", "Yes")

  if ("job_status" %in% detected_vars) {
    prof$job_pct <- c(
      higher       = w_share("job_status", "higher"),
      intermediate = w_share("job_status", "intermediate"),
      lower        = w_share("job_status", "lower"),
      other        = w_share("job_status", "other")
    )
  }
  if ("gross_income" %in% detected_vars) {
    prof$income_pct <- c(
      low   = w_share("gross_income", "<10000"),
      high  = w_share("gross_income", ">=10000"),
      other = w_share("gross_income", "other")
    )
  }
  if ("imd" %in% detected_vars) {
    vals <- recoded[["imd"]]
    ok <- !is.na(vals)
    mean_imd <- sum(wt[ok] * vals[ok]) / sum(wt[ok])
    # If values are 1-5 quintiles (max <= 5), map to 1-10 deciles cleanly
    if (max(vals[ok], na.rm = TRUE) <= 5) {
      prof$dep_decile <- round(pmax(1, pmin(10, (mean_imd - 0.5) * 2)))
    } else {
      prof$dep_decile <- round(pmax(1, pmin(10, mean_imd)))
    }
  }

  # Build a local joint seed blending empirical uploaded co-occurrence on detected non-IMD cols
  local_seed <- base_seed
  obs_non_imd <- intersect(detected_vars, IPF_NON_IMD_VARS)
  if (!is.null(base_seed) && length(obs_non_imd) >= 2) {
    sub_df <- as.data.frame(recoded[obs_non_imd], stringsAsFactors = FALSE)
    sub_df$wt <- wt
    sub_df <- sub_df[complete.cases(sub_df[, obs_non_imd, drop = FALSE]), , drop = FALSE]

    if (nrow(sub_df) >= 5) {
      emp <- aggregate(wt ~ ., data = sub_df, FUN = sum)
      names(emp)[ncol(emp)] <- "emp_w"
      emp$emp_w <- emp$emp_w / sum(emp$emp_w)

      # Reweight base_seed cells within each observed combination to match uploaded empirical joint
      g_chr <- base_seed$grid
      for (v in obs_non_imd) g_chr[[v]] <- as.character(g_chr[[v]])

      key_grid <- do.call(paste, c(g_chr[obs_non_imd], sep = "||"))
      key_emp  <- do.call(paste, c(emp[obs_non_imd], sep = "||"))

      base_group_sums <- tapply(base_seed$seed_w, key_grid, sum)
      emp_lookup <- setNames(emp$emp_w, key_emp)

      # Small smoothing retains support for rare cells while imposing the uploaded correlation structure
      emp_w_for_cell <- ifelse(key_grid %in% names(emp_lookup), emp_lookup[key_grid], 0)
      bg_for_cell    <- as.numeric(base_group_sums[key_grid])
      new_w <- ifelse(bg_for_cell > 0, base_seed$seed_w * (emp_w_for_cell + 1e-4) / bg_for_cell, 1e-6)
      new_w <- new_w / sum(new_w)

      local_seed <- base_seed
      local_seed$seed_w <- new_w
      local_seed$source <- sprintf(
        "Uploaded Local Survey (%d respondents, %d covariates + Census fallback)",
        nrow(raw_df), length(detected_vars)
      )
    }
  }

  list(
    ok            = TRUE,
    error         = NULL,
    n_rows        = nrow(raw_df),
    detected_vars = detected_vars,
    fallback_vars = fallback_vars,
    profile       = prof,
    local_seed    = local_seed
  )
}
