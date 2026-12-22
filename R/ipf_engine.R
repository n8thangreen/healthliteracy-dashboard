# R/ipf_engine.R
# Vectorized Deming-Stephan IPF (Raking) & Exact Cell-Level Independent MRP Engine
# Driven 100% by real Bayesian Stan HMC/NUTS posterior draws (inst/stan_posterior_draws.rds)
# Supports both Skills for Life 2011 (11 covariates, 4 outcomes) and OECD PIAAC 2023
# (6 directly observed covariates, 3 outcomes), plus local resident survey CSV/Excel upload.

library(dplyr)

IPF_NON_IMD_VARS <- c(
  "sex", "age", "ethnicity", "uk_born", "english_lang",
  "qualification", "workingstatus", "job_status", "gross_income", "own_home"
)

PIAAC_OBSERVED_VARS <- c(
  "sex", "age", "uk_born", "english_lang", "qualification", "workingstatus"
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

#' Build a design matrix matching the exact column names of either SfL 2011 or PIAAC 2023 draws
build_grid_design_matrix <- function(grid_df, stan_colnames) {
  n <- nrow(grid_df)
  X <- matrix(0, nrow = n, ncol = length(stan_colnames))
  colnames(X) <- stan_colnames

  set_col <- function(col_name, vals) {
    if (col_name %in% stan_colnames) X[, col_name] <<- vals
  }

  set_col("(Intercept)",            rep(1, n))
  set_col("sexMale",                as.numeric(grid_df$sex == "Male"))
  set_col("age>=45",                as.numeric(grid_df$age == ">=45"))
  set_col("ethnicityBME",           as.numeric(grid_df$ethnicity == "BME"))
  set_col("uk_bornYes",             as.numeric(grid_df$uk_born == "Yes"))
  set_col("english_langYes",        as.numeric(grid_df$english_lang == "Yes"))
  set_col("qualification>=level 2", as.numeric(grid_df$qualification == ">=level 2"))
  set_col("workingstatusYes",       as.numeric(grid_df$workingstatus == "Yes"))
  set_col("job_statusintermediate", as.numeric(grid_df$job_status == "intermediate"))
  set_col("job_statushigher",       as.numeric(grid_df$job_status == "higher"))
  set_col("job_statusother",        as.numeric(grid_df$job_status == "other"))
  set_col("gross_income>=10000",    as.numeric(grid_df$gross_income == ">=10000"))
  set_col("gross_incomeother",      as.numeric(grid_df$gross_income == "other"))
  set_col("own_homeYes",            as.numeric(grid_df$own_home == "Yes"))
  X
}

#' Compute exact cell-level independence product weights w_c = prod_k p_k(c_k) across all 3,072 cells
#' Eliminates Jensen's inequality bias compared to ecological plug-in inv_logit(beta' x_bar).
compute_independent_cell_weights <- function(targets, idx_list) {
  w <- rep(1, length(idx_list[[1]]))
  for (v in names(targets)) {
    w <- w * targets[[v]][idx_list[[v]]]
  }
  s <- sum(w)
  if (is.finite(s) && s > 0) w / s else rep(1 / length(w), length(w))
}

#' Build the 3,072-cell Newham joint seed + pre-computed Stan MCMC cell linear predictors
#' for both Skills for Life 2011 (11 covariates) and OECD PIAAC 2023 (6 observed covariates)
build_newham_joint_seed <- function(hl_data_env = NULL,
                                    stan_bundle = NULL,
                                    smooth = 1e-6,
                                    precompute_point_grid = FALSE) {
  sb <- if (is.null(stan_bundle)) get_stan_bundle() else stan_bundle

  if (!is.null(hl_data_env) && exists("mrp_data", envir = hl_data_env)) {
    df  <- get("mrp_data", envir = hl_data_env)$lit
    agg <- aggregate(product_p ~ ., data = df[, c(IPF_NON_IMD_VARS, "product_p")], FUN = sum)
    source_label <- "Newham Residents Survey + LFS (mrp_data, 3,072 cells)"
  } else {
    agg <- expand.grid(IPF_VAR_LEVELS, stringsAsFactors = TRUE)
    agg$product_p <- 1 / nrow(agg)
    source_label <- "Uniform Independence Seed (3,072 cells)"
  }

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

  grid_only <- agg[, IPF_NON_IMD_VARS, drop = FALSE]

  # 1. Pre-compute SfL 2011 3072 x S linear predictors + 11-knot IMD score grid (5..45 in 10-pt units)
  score10_grid <- seq(0.5, 4.5, by = 0.4)
  n_k <- length(score10_grid)

  stan_cells <- lapply(names(sb$draws_sfl), function(metric) {
    D       <- sb$draws_sfl[[metric]]
    X       <- build_grid_design_matrix(grid_only, colnames(D))
    fe_cols <- setdiff(colnames(D), "imd_score10")
    eta_fe  <- X[, fe_cols, drop = FALSE] %*% t(D[, fe_cols, drop = FALSE]) # 3072 x S
    b_imd   <- as.numeric(D[, "imd_score10"])                                # length S
    cell_prob_mean <- NULL
    if (isTRUE(precompute_point_grid)) {
      cell_prob_mean <- matrix(0, nrow = nrow(grid_only), ncol = n_k)
      for (k in seq_len(n_k)) {
        cell_prob_mean[, k] <- rowMeans(inv_logit(sweep(eta_fe, 2L, b_imd * score10_grid[k], "+")))
      }
    }
    list(
      eta_fe         = eta_fe,
      b_imd          = b_imd,
      cell_prob_mean = cell_prob_mean,
      draws          = D
    )
  })
  names(stan_cells) <- names(sb$draws_sfl)

  rho <- sb$empirical_rho
  hln_prob_mean <- NULL
  if (isTRUE(precompute_point_grid)) {
    hln_prob_mean <- matrix(0, nrow = nrow(grid_only), ncol = n_k)
    sc_lit <- stan_cells[["Health Literacy"]]
    sc_num <- stan_cells[["Numeracy"]]
    sc_hln <- stan_cells[["HLN Combined"]]
    for (k in seq_len(n_k)) {
      P_l <- inv_logit(sweep(sc_lit$eta_fe, 2L, sc_lit$b_imd * score10_grid[k], "+"))
      P_n <- inv_logit(sweep(sc_num$eta_fe, 2L, sc_num$b_imd * score10_grid[k], "+"))
      if (!is.null(sc_hln)) {
        P_u <- pmax(pmax(P_l, P_n), inv_logit(sweep(sc_hln$eta_fe, 2L, sc_hln$b_imd * score10_grid[k], "+")))
      } else {
        P_j <- P_l * P_n + rho * sqrt(P_l * (1 - P_l) * P_n * (1 - P_n))
        P_j <- pmax(pmax(0, P_l + P_n - 1), pmin(pmin(P_l, P_n), P_j))
        P_u <- pmax(pmax(P_l, P_n), pmin(1, P_l + P_n - P_j))
      }
      hln_prob_mean[, k] <- rowMeans(P_u)
    }
  }

  # 2. Pre-compute OECD PIAAC 2023 3072 x S linear predictors (no IMD term -> exact vector mean)
  piaac_cells <- NULL
  piaac_hln_prob_mean <- NULL
  if (!is.null(sb$draws_piaac)) {
    piaac_cells <- lapply(names(sb$draws_piaac), function(metric) {
      D      <- sb$draws_piaac[[metric]]
      X      <- build_grid_design_matrix(grid_only, colnames(D))
      eta_fe <- X %*% t(D) # 3072 x S
      list(
        eta_fe         = eta_fe,
        b_imd          = rep(0, nrow(D)),
        cell_prob_mean = rowMeans(inv_logit(eta_fe)),
        draws          = D
      )
    })
    names(piaac_cells) <- names(sb$draws_piaac)

    P_pl <- inv_logit(piaac_cells[["Health Literacy"]]$eta_fe)
    P_pn <- inv_logit(piaac_cells[["Numeracy"]]$eta_fe)
    if (!is.null(piaac_cells[["HLN Combined"]])) {
      P_pu <- pmax(pmax(P_pl, P_pn), inv_logit(piaac_cells[["HLN Combined"]]$eta_fe))
    } else {
      rho_p <- sb$empirical_rho_piaac %||% rho
      P_pj  <- P_pl * P_pn + rho_p * sqrt(P_pl * (1 - P_pl) * P_pn * (1 - P_pn))
      P_pj  <- pmax(pmax(0, P_pl + P_pn - 1), pmin(pmin(P_pl, P_pn), P_pj))
      P_pu  <- pmax(pmax(P_pl, P_pn), pmin(1, P_pl + P_pn - P_pj))
    }
    piaac_hln_prob_mean <- rowMeans(P_pu)
  }

  list(
    grid                = grid_only,
    seed_w              = seed_w,
    idx_list            = idx_list,
    stan_cells          = stan_cells,
    hln_prob_mean       = hln_prob_mean,
    piaac_cells         = piaac_cells,
    piaac_hln_prob_mean = piaac_hln_prob_mean,
    score10_grid        = score10_grid,
    decile_to_imd_score = sb$decile_to_imd_score,
    empirical_rho       = rho,
    empirical_rho_piaac = sb$empirical_rho_piaac %||% rho,
    source              = source_label
  )
}

#' Convert a standardized 11-covariate profile into target marginal vectors matching IPF_VAR_LEVELS
profile_to_ipf_targets <- function(std_prof) {
  list(
    sex           = c(std_prof$p_female, std_prof$p_male),
    age           = c(1 - std_prof$p_age45, std_prof$p_age45),
    ethnicity     = c(std_prof$p_white, std_prof$p_bme),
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

      cur <- numeric(k_n)
      for (k in seq_len(k_n)) cur[k] <- sum(w[idx == k])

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

#' Resolve cell weights for either "ipf" (Newham/uploaded correlation seed) or "independent" (product marginals)
resolve_cell_weights <- function(targets, seed_obj, corr_mode = "ipf") {
  if (identical(corr_mode, "independent")) {
    w <- compute_independent_cell_weights(targets, seed_obj$idx_list)
    return(list(
      weights    = w,
      iterations = 0L,
      max_error  = 0,
      seed       = "Independent Cell-Level Product Marginals (3,072 cells)"
    ))
  }
  rk <- ipf_rake_weights(seed_obj$seed_w, seed_obj$idx_list, targets)
  rk$seed <- seed_obj$source
  rk
}

#' Predict prevalence of LOW Health Literacy, HLN, Numeracy, and ICT using real Stan MCMC draws
#' Evaluates true cell-level Bayesian post-stratification sum_c(w_c * inv_logit(eta_{c,s}))
#' across all 3,072 cells and all 400 Stan HMC/NUTS draws for either "sfl" or "piaac",
#' under either "ipf" or exact cell-level "independent" weights.
predict_profile_ipf <- function(profile = NULL,
                                seed_obj,
                                point_only = FALSE,
                                survey = c("sfl", "piaac"),
                                corr_mode = c("ipf", "independent")) {
  survey    <- match.arg(survey)
  corr_mode <- match.arg(corr_mode)
  sp        <- standardize_profile_11(profile)
  targets   <- profile_to_ipf_targets(sp)
  wt_res    <- resolve_cell_weights(targets, seed_obj, corr_mode = corr_mode)
  w         <- wt_res$weights
  s10       <- sp$imd_score10

  # --- PIAAC 2023 path (6 directly observed covariates, 3 outcomes; ICT not in PIAAC) ---
  if (identical(survey, "piaac")) {
    if (is.null(seed_obj$piaac_cells)) {
      stop("PIAAC posterior draws not found in seed_obj. Rebuild inst/stan_posterior_draws.rds.")
    }
    pc <- seed_obj$piaac_cells

    if (isTRUE(point_only) && !is.null(seed_obj$piaac_hln_prob_mean)) {
      p_lit <- sum(w * pc[["Health Literacy"]]$cell_prob_mean)
      p_num <- sum(w * pc[["Numeracy"]]$cell_prob_mean)
      p_hln <- sum(w * seed_obj$piaac_hln_prob_mean)

      return(list(
        health_literacy = round(p_lit * 100, 1),
        hln_combined    = round(p_hln * 100, 1),
        ict_literacy    = NA_real_,
        it_literacy     = NA_real_,
        numeracy        = round(p_num * 100, 1),
        survey          = "piaac",
        profile_summary = sp,
        ipf_meta        = list(
          iterations = wt_res$iterations,
          max_error  = wt_res$max_error,
          seed       = wt_res$seed,
          corr_mode  = corr_mode
        )
      ))
    }

    P_lit <- inv_logit(pc[["Health Literacy"]]$eta_fe)
    P_num <- inv_logit(pc[["Numeracy"]]$eta_fe)
    d_lit <- as.numeric(crossprod(w, P_lit))
    d_num <- as.numeric(crossprod(w, P_num))

    if (!is.null(pc[["HLN Combined"]])) {
      P_hln <- pmax(pmax(P_lit, P_num), inv_logit(pc[["HLN Combined"]]$eta_fe))
    } else {
      rho_p   <- seed_obj$empirical_rho_piaac %||% seed_obj$empirical_rho
      P_joint <- P_lit * P_num + rho_p * sqrt(P_lit * (1 - P_lit) * P_num * (1 - P_num))
      P_joint <- pmax(pmax(0, P_lit + P_num - 1), pmin(pmin(P_lit, P_num), P_joint))
      P_hln   <- pmax(pmax(P_lit, P_num), pmin(1, P_lit + P_num - P_joint))
    }
    d_hln <- as.numeric(crossprod(w, P_hln))

    q95 <- function(v) round(unname(quantile(v, c(0.025, 0.975))) * 100, 1)

    return(list(
      health_literacy = round(mean(d_lit) * 100, 1),
      hln_combined    = round(mean(d_hln) * 100, 1),
      ict_literacy    = NA_real_,
      it_literacy     = NA_real_,
      numeracy        = round(mean(d_num) * 100, 1),
      survey          = "piaac",
      cri = list(
        health_literacy = q95(d_lit),
        hln_combined    = q95(d_hln),
        ict_literacy    = c(NA_real_, NA_real_),
        numeracy        = q95(d_num)
      ),
      draws = list(
        health_literacy = d_lit,
        hln_combined    = d_hln,
        ict_literacy    = NULL,
        numeracy        = d_num
      ),
      profile_summary = sp,
      ipf_meta = list(
        iterations = wt_res$iterations,
        max_error  = wt_res$max_error,
        seed       = wt_res$seed,
        corr_mode  = corr_mode
      )
    ))
  }

  # --- SfL 2011 path (11 covariates, 4 outcomes) ---
  if (isTRUE(point_only) && !is.null(seed_obj$hln_prob_mean) && !is.null(seed_obj$score10_grid)) {
    knots <- seed_obj$score10_grid
    if (s10 >= min(knots) && s10 <= max(knots)) {
      hi    <- which(knots >= s10)[1]
      lo    <- max(1L, hi - 1L)
      alpha <- if (hi == lo) 0 else (s10 - knots[lo]) / (knots[hi] - knots[lo])

      interp_dot <- function(mat) {
        p_lo <- sum(w * mat[, lo])
        p_hi <- sum(w * mat[, hi])
        (1 - alpha) * p_lo + alpha * p_hi
      }

      p_lit <- interp_dot(seed_obj$stan_cells[["Health Literacy"]]$cell_prob_mean)
      p_num <- interp_dot(seed_obj$stan_cells[["Numeracy"]]$cell_prob_mean)
      p_ict <- interp_dot(seed_obj$stan_cells[["ICT Literacy"]]$cell_prob_mean)
      p_hln <- interp_dot(seed_obj$hln_prob_mean)

      return(list(
        health_literacy = round(p_lit * 100, 1),
        hln_combined    = round(p_hln * 100, 1),
        ict_literacy    = round(p_ict * 100, 1),
        it_literacy     = round(p_ict * 100, 1),
        numeracy        = round(p_num * 100, 1),
        survey          = "sfl",
        profile_summary = sp,
        ipf_meta = list(
          iterations = wt_res$iterations,
          max_error  = wt_res$max_error,
          seed       = wt_res$seed,
          corr_mode  = corr_mode
        )
      ))
    }
  }

  eval_domain_draws <- function(metric) {
    sc  <- seed_obj$stan_cells[[metric]]
    eta <- sweep(sc$eta_fe, 2L, sc$b_imd * s10, "+")
    inv_logit(eta)
  }

  P_lit <- eval_domain_draws("Health Literacy")
  P_num <- eval_domain_draws("Numeracy")
  P_ict <- eval_domain_draws("ICT Literacy")

  d_lit <- as.numeric(crossprod(w, P_lit))
  d_num <- as.numeric(crossprod(w, P_num))
  d_ict <- as.numeric(crossprod(w, P_ict))

  if (!is.null(seed_obj$stan_cells[["HLN Combined"]])) {
    P_hln <- pmax(pmax(P_lit, P_num), eval_domain_draws("HLN Combined"))
  } else {
    rho     <- seed_obj$empirical_rho
    P_joint <- P_lit * P_num + rho * sqrt(P_lit * (1 - P_lit) * P_num * (1 - P_num))
    P_joint <- pmax(pmax(0, P_lit + P_num - 1), pmin(pmin(P_lit, P_num), P_joint))
    P_hln   <- pmax(pmax(P_lit, P_num), pmin(1, P_lit + P_num - P_joint))
  }
  d_hln <- as.numeric(crossprod(w, P_hln))

  q95 <- function(v) round(unname(quantile(v, c(0.025, 0.975))) * 100, 1)

  list(
    health_literacy = round(mean(d_lit) * 100, 1),
    hln_combined    = round(mean(d_hln) * 100, 1),
    ict_literacy    = round(mean(d_ict) * 100, 1),
    it_literacy     = round(mean(d_ict) * 100, 1),
    numeracy        = round(mean(d_num) * 100, 1),
    survey          = "sfl",
    cri = list(
      health_literacy = q95(d_lit),
      hln_combined    = q95(d_hln),
      ict_literacy    = q95(d_ict),
      numeracy        = q95(d_num)
    ),
    draws = list(
      health_literacy = d_lit,
      hln_combined    = d_hln,
      ict_literacy    = d_ict,
      numeracy        = d_num
    ),
    profile_summary = sp,
    ipf_meta = list(
      iterations = wt_res$iterations,
      max_error  = wt_res$max_error,
      seed       = wt_res$seed,
      corr_mode  = corr_mode
    )
  )
}

#' Internal helper: compute contrast draws for AME, PIE (Model-Based PAR), or ATT
#'   - "ame": Whole-population 1->0 counterfactual marginal effect (universal per-person risk)
#'   - "pie": Population Intervention Effect E[Y(a*)] - E[Y] = P(disadv) * ATT (local population impact)
#'   - "att": Average Treatment Effect on the Treated E[Y(a*) - Y | disadv] (per-person effect among eligible)
compute_contrast_spec <- function(w, sc, g, sp, seed_obj,
                                  survey = "sfl",
                                  estimand = c("ame", "pie", "att")) {
  estimand <- match.arg(estimand)
  D        <- sc$draws
  base_eta <- if (identical(survey, "piaac")) {
    sc$eta_fe
  } else {
    sweep(sc$eta_fe, 2L, sc$b_imd * sp$imd_score10, "+")
  }
  p_obs <- inv_logit(base_eta)

  bin_contrast <- function(cov_key, cat_lbl, modifiable, is_one, beta_col,
                           lbl_one, lbl_zero, ame_label, ame_flip = FALSE) {
    b_vec <- D[, beta_col]
    if (identical(estimand, "ame")) {
      eta_0  <- base_eta - outer(as.numeric(is_one), b_vec)
      eta_1  <- sweep(eta_0, 2L, b_vec, "+")
      diff_s <- as.numeric(crossprod(w, inv_logit(eta_1) - inv_logit(eta_0)))
      if (ame_flip) diff_s <- -diff_s
      share_disadv <- if (mean(b_vec) > 0) sum(w[is_one]) else sum(w[!is_one])
      return(list(var = ame_label, cov = cov_key, cat = cat_lbl,
                  modifiable = modifiable, share = share_disadv, d = diff_s))
    }

    # Orient PIE / ATT in the risk-reducing direction for this outcome
    cov_pretty <- format_covariate_label(cov_key)
    if (mean(b_vec) > 0) {
      # Level 1 is higher risk -> shift 1 -> 0
      idx <- which(is_one)
      lbl <- paste0(cov_pretty, ": ", lbl_one, " -> ", lbl_zero)
      sgn <- -1
    } else {
      # Level 0 is higher risk -> shift 0 -> 1
      idx <- which(!is_one)
      lbl <- paste0(cov_pretty, ": ", lbl_zero, " -> ", lbl_one)
      sgn <- +1
    }
    share <- sum(w[idx])
    if (length(idx) == 0 || share <= 1e-9) {
      d_out <- rep(0, nrow(D))
    } else {
      eta_adv <- sweep(base_eta[idx, , drop = FALSE], 2L, sgn * b_vec, "+")
      d_pie   <- as.numeric(crossprod(w[idx], inv_logit(eta_adv) - p_obs[idx, , drop = FALSE]))
      d_out   <- if (identical(estimand, "pie")) d_pie else (d_pie / share)
    }
    list(var = lbl, cov = cov_key, cat = cat_lbl,
         modifiable = modifiable, share = share, d = d_out)
  }

  if (identical(survey, "piaac")) {
    return(list(
      bin_contrast("sex",           "Demographics",          FALSE, g$sex == "Male",                  "sexMale",                "Male",       "Female",      "Sex: Male vs Female"),
      bin_contrast("age",           "Demographics",          FALSE, g$age == ">=45",                  "age>=45",                "45+",        "16-44",       "Age: 45+ vs 16-44"),
      bin_contrast("uk_born",       "Language & Background", FALSE, g$uk_born == "Yes",               "uk_bornYes",             "UK Born",    "Non-UK",      "UK Born: Yes vs No"),
      bin_contrast("english_lang",  "Language & Background", TRUE,  g$english_lang == "Yes",          "english_langYes",        "English",    "Non-English", "English First Language: Yes vs No"),
      bin_contrast("qualification", "Education & Work",      TRUE,  g$qualification == ">=level 2",   "qualification>=level 2", ">=Level 2",  "<=Level 1",   "Qualification: >=Level 2 vs <=Level 1"),
      bin_contrast("workingstatus", "Education & Work",      TRUE,  g$workingstatus == "Yes",         "workingstatusYes",       "Working",    "Not Working", "Working Status: Working vs Not Working")
    ))
  }

  # Multi-category occupation & income contrasts
  job_cur_int <- as.numeric(g$job_status == "intermediate")
  job_cur_hi  <- as.numeric(g$job_status == "higher")
  job_cur_oth <- as.numeric(g$job_status == "other")
  s_least     <- as.numeric(seed_obj$decile_to_imd_score[["10"]]) / 10
  s_most      <- as.numeric(seed_obj$decile_to_imd_score[["1"]])  / 10

  if (identical(estimand, "ame")) {
    eta_job_base <- base_eta -
      outer(job_cur_int, D[, "job_statusintermediate"]) -
      outer(job_cur_hi,  D[, "job_statushigher"]) -
      outer(job_cur_oth, D[, "job_statusother"])
    eta_job_low <- eta_job_base
    eta_job_int <- sweep(eta_job_base, 2L, D[, "job_statusintermediate"], "+")
    eta_job_hi  <- sweep(eta_job_base, 2L, D[, "job_statushigher"],       "+")

    inc_cur_hi  <- as.numeric(g$gross_income == ">=10000")
    inc_cur_oth <- as.numeric(g$gross_income == "other")
    eta_inc_low <- base_eta - outer(inc_cur_hi, D[, "gross_income>=10000"]) - outer(inc_cur_oth, D[, "gross_incomeother"])
    eta_inc_hi  <- sweep(eta_inc_low, 2L, D[, "gross_income>=10000"], "+")

    eta_imd_10 <- sweep(sc$eta_fe, 2L, sc$b_imd * s_least, "+")
    eta_imd_1  <- sweep(sc$eta_fe, 2L, sc$b_imd * s_most,  "+")

    job_lo_item <- list(
      var = "Occupation: Lower vs Higher Grade", cov = "job_status", cat = "Education & Work",
      modifiable = TRUE, share = sum(w[g$job_status == "lower"]),
      d = as.numeric(crossprod(w, inv_logit(eta_job_low) - inv_logit(eta_job_hi)))
    )
    job_int_item <- list(
      var = "Occupation: Intermediate vs Higher", cov = "job_status", cat = "Education & Work",
      modifiable = TRUE, share = sum(w[g$job_status == "intermediate"]),
      d = as.numeric(crossprod(w, inv_logit(eta_job_int) - inv_logit(eta_job_hi)))
    )
    inc_item <- list(
      var = "Gross Income: >=£10k vs <£10k", cov = "gross_income", cat = "Income, Housing & IMD",
      modifiable = TRUE, share = sum(w[g$gross_income == "<10000"]),
      d = as.numeric(crossprod(w, inv_logit(eta_inc_hi) - inv_logit(eta_inc_low)))
    )
    imd_item <- list(
      var = "IMD Decile: Least (D10) vs Most (D1)", cov = "imd", cat = "Income, Housing & IMD",
      modifiable = TRUE, share = 1.0,
      d = as.numeric(crossprod(w, inv_logit(eta_imd_10) - inv_logit(eta_imd_1)))
    )
  } else {
    # PIE / ATT: shift currently disadvantaged cells -> advantaged reference level
    idx_lo  <- which(g$job_status == "lower")
    sh_lo   <- sum(w[idx_lo])
    d_lo    <- if (length(idx_lo) == 0 || sh_lo <= 1e-9) rep(0, nrow(D)) else {
      dp <- as.numeric(crossprod(w[idx_lo], inv_logit(sweep(base_eta[idx_lo, , drop = FALSE], 2L, D[, "job_statushigher"], "+")) - p_obs[idx_lo, , drop = FALSE]))
      if (identical(estimand, "pie")) dp else (dp / sh_lo)
    }

    idx_int <- which(g$job_status == "intermediate")
    sh_int  <- sum(w[idx_int])
    d_int   <- if (length(idx_int) == 0 || sh_int <= 1e-9) rep(0, nrow(D)) else {
      dp <- as.numeric(crossprod(w[idx_int], inv_logit(sweep(base_eta[idx_int, , drop = FALSE], 2L, D[, "job_statushigher"] - D[, "job_statusintermediate"], "+")) - p_obs[idx_int, , drop = FALSE]))
      if (identical(estimand, "pie")) dp else (dp / sh_int)
    }

    idx_inc <- which(g$gross_income == "<10000")
    sh_inc  <- sum(w[idx_inc])
    d_inc   <- if (length(idx_inc) == 0 || sh_inc <= 1e-9) rep(0, nrow(D)) else {
      dp <- as.numeric(crossprod(w[idx_inc], inv_logit(sweep(base_eta[idx_inc, , drop = FALSE], 2L, D[, "gross_income>=10000"], "+")) - p_obs[idx_inc, , drop = FALSE]))
      if (identical(estimand, "pie")) dp else (dp / sh_inc)
    }

    # Area-specific IMD gap: shift from THIS LA's actual imd_score to Decile 10 benchmark (0 if already <= D10)
    imd_gap <- max(0, sp$imd_score10 - s_least)
    sh_imd  <- if (imd_gap > 1e-6) 1.0 else 0.0
    d_imd   <- if (imd_gap > 1e-6) {
      eta_imd_ref <- sweep(sc$eta_fe, 2L, sc$b_imd * min(sp$imd_score10, s_least), "+")
      as.numeric(crossprod(w, inv_logit(eta_imd_ref) - p_obs))
    } else {
      rep(0, nrow(D))
    }

    job_lo_item  <- list(var = "Occupation: Lower -> Higher",        cov = "job_status",   cat = "Education & Work",      modifiable = TRUE, share = sh_lo,  d = d_lo)
    job_int_item <- list(var = "Occupation: Intermediate -> Higher", cov = "job_status",   cat = "Education & Work",      modifiable = TRUE, share = sh_int, d = d_int)
    inc_item     <- list(var = "Gross Income: <£10k -> >=£10k",      cov = "gross_income", cat = "Income, Housing & IMD", modifiable = TRUE, share = sh_inc, d = d_inc)
    imd_item     <- list(var = "IMD Deprivation: LA -> Least (D10)", cov = "imd",          cat = "Income, Housing & IMD", modifiable = TRUE, share = sh_imd, d = d_imd)
  }

  list(
    bin_contrast("sex",           "Demographics",          FALSE, g$sex == "Male",                "sexMale",                "Male",       "Female",      "Sex: Male vs Female"),
    bin_contrast("age",           "Demographics",          FALSE, g$age == ">=45",                "age>=45",                "45+",        "16-44",       "Age: 45+ vs 16-44"),
    bin_contrast("ethnicity",     "Demographics",          FALSE, g$ethnicity == "BME",           "ethnicityBME",           "BME",        "White",       "Ethnicity: White vs BME", ame_flip = TRUE),
    bin_contrast("uk_born",       "Language & Background", FALSE, g$uk_born == "Yes",             "uk_bornYes",             "UK Born",    "Non-UK",      "UK Born: Yes vs No"),
    bin_contrast("english_lang",  "Language & Background", TRUE,  g$english_lang == "Yes",        "english_langYes",        "English",    "Non-English", "English First Language: Yes vs No"),
    bin_contrast("qualification", "Education & Work",      TRUE,  g$qualification == ">=level 2", "qualification>=level 2", ">=Level 2",  "<=Level 1",   "Qualification: >=Level 2 vs <=Level 1"),
    bin_contrast("workingstatus", "Education & Work",      TRUE,  g$workingstatus == "Yes",       "workingstatusYes",       "Working",    "Not Working", "Working Status: Working vs Not Working"),
    job_lo_item,
    job_int_item,
    inc_item,
    bin_contrast("own_home",      "Income, Housing & IMD", TRUE,  g$own_home == "Yes",            "own_homeYes",            "Owner",      "Non-Owner",   "Home Ownership: Owner vs Non-Owner"),
    imd_item
  )
}

#' Compute true cell-level Bayesian causal contrasts (AME, PIE/PAR, or ATT) across 400 Stan draws
#' Supports both SfL 2011 and PIAAC 2023, both IPF and cell-level Independent modes,
#' optional subgroup stratification (`stratum_var`), and optional modifiable-only filtering.
compute_ame_ipf <- function(profile = NULL,
                            metric = "Health Literacy",
                            seed_obj,
                            survey = c("sfl", "piaac"),
                            corr_mode = c("ipf", "independent"),
                            stratum_var = NULL,
                            estimand = c("ame", "pie", "att"),
                            modifiable_only = FALSE) {
  survey    <- match.arg(survey)
  corr_mode <- match.arg(corr_mode)
  estimand  <- match.arg(estimand)
  key       <- resolve_metric_key(metric)
  if (identical(survey, "piaac") && identical(key, "ICT Literacy")) {
    key <- "Health Literacy"
  }

  cell_list <- if (identical(survey, "piaac")) seed_obj$piaac_cells else seed_obj$stan_cells
  sc        <- cell_list[[key]]
  sp        <- standardize_profile_11(profile)
  wt_res    <- resolve_cell_weights(profile_to_ipf_targets(sp), seed_obj, corr_mode = corr_mode)
  w         <- wt_res$weights
  g         <- seed_obj$grid

  filter_spec <- function(spec_list) {
    if (isTRUE(modifiable_only)) {
      Filter(function(item) isTRUE(item$modifiable), spec_list)
    } else {
      spec_list
    }
  }

  # Optional subgroup-stratified live MRP contrasts
  if (!is.null(stratum_var) && !identical(stratum_var, "Overall") && (stratum_var %in% IPF_NON_IMD_VARS)) {
    lvls <- levels(g[[stratum_var]])
    rows <- lapply(lvls, function(lv) {
      mask  <- as.numeric(g[[stratum_var]] == lv)
      w_sub <- w * mask
      if (sum(w_sub) <= 1e-9) return(NULL)
      w_sub <- w_sub / sum(w_sub)
      spec  <- compute_contrast_spec(w_sub, sc, g, sp, seed_obj, survey = survey, estimand = estimand)
      spec  <- Filter(function(item) !identical(item$cov, stratum_var), spec)
      spec  <- filter_spec(spec)
      if (length(spec) == 0) return(NULL)
      ate_m <- do.call(cbind, lapply(spec, `[[`, "d"))
      data.frame(
        Variable           = vapply(spec, `[[`, character(1), "var"),
        AME                = round(colMeans(ate_m), 3),
        Lower              = round(apply(ate_m, 2, quantile, probs = 0.025), 3),
        Upper              = round(apply(ate_m, 2, quantile, probs = 0.975), 3),
        Eligible_Share_Pct = round(vapply(spec, `[[`, numeric(1), "share") * 100, 1),
        Modifiable         = vapply(spec, `[[`, logical(1), "modifiable"),
        Category           = vapply(spec, `[[`, character(1), "cat"),
        Stratum            = paste0(format_covariate_label(stratum_var), " = ", lv),
        Metric             = key,
        Survey             = survey,
        Estimand           = estimand,
        stringsAsFactors   = FALSE
      )
    })
    out <- bind_rows(rows)
    rownames(out) <- NULL
    return(out)
  }

  spec <- filter_spec(compute_contrast_spec(w, sc, g, sp, seed_obj, survey = survey, estimand = estimand))
  ate_mat <- do.call(cbind, lapply(spec, `[[`, "d"))
  colnames(ate_mat) <- vapply(spec, `[[`, character(1), "var")

  out <- data.frame(
    Variable           = colnames(ate_mat),
    AME                = round(colMeans(ate_mat), 3),
    Lower              = round(apply(ate_mat, 2, quantile, probs = 0.025), 3),
    Upper              = round(apply(ate_mat, 2, quantile, probs = 0.975), 3),
    Eligible_Share_Pct = round(vapply(spec, `[[`, numeric(1), "share") * 100, 1),
    Modifiable         = vapply(spec, `[[`, logical(1), "modifiable"),
    Category           = vapply(spec, `[[`, character(1), "cat"),
    Metric             = key,
    Survey             = survey,
    Estimand           = estimand,
    stringsAsFactors   = FALSE
  )
  rownames(out) <- NULL
  attr(out, "ate_draws") <- ate_mat
  out
}

#' Sample cell-level Bayesian MRP probabilities across categories of any covariate
compute_cell_scatter_ipf <- function(profile = NULL,
                                     metric = "Health Literacy",
                                     covariate = "qualification",
                                     seed_obj,
                                     survey = c("sfl", "piaac"),
                                     corr_mode = c("ipf", "independent"),
                                     n_sample = 240L,
                                     seed = 42L) {
  survey    <- match.arg(survey)
  corr_mode <- match.arg(corr_mode)
  key       <- resolve_metric_key(metric)
  if (identical(survey, "piaac") && identical(key, "ICT Literacy")) {
    key <- "Health Literacy"
  }

  allowed_covs <- if (identical(survey, "piaac")) PIAAC_OBSERVED_VARS else IPF_NON_IMD_VARS
  if (!(covariate %in% allowed_covs)) covariate <- "qualification"

  cell_list <- if (identical(survey, "piaac")) seed_obj$piaac_cells else seed_obj$stan_cells
  sc        <- cell_list[[key]]

  sp     <- standardize_profile_11(profile)
  wt_res <- resolve_cell_weights(profile_to_ipf_targets(sp), seed_obj, corr_mode = corr_mode)
  w      <- wt_res$weights

  eta_mat <- if (identical(survey, "piaac")) {
    sc$eta_fe
  } else {
    sweep(sc$eta_fe, 2L, sc$b_imd * sp$imd_score10, "+")
  }
  prob_c  <- rowMeans(inv_logit(eta_mat))
  cat_vec <- seed_obj$grid[[covariate]]

  lvls <- levels(cat_vec)
  means_rows <- lapply(lvls, function(lv) {
    idx <- which(cat_vec == lv)
    w_k <- sum(w[idx])
    if (w_k <= 1e-9) return(NULL)
    data.frame(Category = lv, mean_prob = sum(w[idx] * prob_c[idx]) / w_k, weight = w_k, stringsAsFactors = FALSE)
  })
  means_df <- bind_rows(means_rows)
  means_df$Category <- factor(means_df$Category, levels = means_df$Category)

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
    metric          = key,
    survey          = survey
  )
}

# ==============================================================================
# Local Resident Survey Upload Parser & Template Generator
# ==============================================================================

#' Generate a clean 30-row anonymized resident survey CSV template for download
generate_survey_template_df <- function(n = 30L) {
  d <- get_default_profiles()$newham
  set.seed(2025)
  data.frame(
    sex           = sample(c("Female", "Male"), n, replace = TRUE, prob = c(d$pct_female / 100, 1 - d$pct_female / 100)),
    age           = sample(c("16-44", ">=45"), n, replace = TRUE, prob = c(1 - d$pct_age_45plus / 100, d$pct_age_45plus / 100)),
    ethnicity     = sample(c("White", "BME"), n, replace = TRUE, prob = c(d$pct_white / 100, 1 - d$pct_white / 100)),
    uk_born       = sample(c("Yes", "No"), n, replace = TRUE, prob = c(d$pct_uk_born / 100, 1 - d$pct_uk_born / 100)),
    english_lang  = sample(c("Yes", "No"), n, replace = TRUE, prob = c(d$pct_english_lang / 100, 1 - d$pct_english_lang / 100)),
    qualification = sample(c(">=level 2", "<=Level 1"), n, replace = TRUE, prob = c(d$pct_qual_high / 100, 1 - d$pct_qual_high / 100)),
    workingstatus = sample(c("Yes", "No"), n, replace = TRUE, prob = c(d$pct_working / 100, 1 - d$pct_working / 100)),
    job_status    = sample(c("higher", "intermediate", "lower", "other"), n, replace = TRUE, prob = normalize_weights(d$job_pct)),
    gross_income  = sample(c("<10000", ">=10000", "other"), n, replace = TRUE, prob = normalize_weights(d$income_pct)),
    own_home      = sample(c("Yes", "No"), n, replace = TRUE, prob = c(d$pct_own_home / 100, 1 - d$pct_own_home / 100)),
    imd           = sample(1:5, n, replace = TRUE),
    weight        = round(runif(n, 0.7, 1.4), 2),
    stringsAsFactors = FALSE
  )
}

#' Normalize uploaded respondent-level values into canonical covariate categories
recode_survey_column <- function(vec, var_name) {
  x <- trimws(tolower(as.character(vec)))
  x[x %in% c("", "na", "n/a", "null")] <- NA_character_
  num_x <- suppressWarnings(as.numeric(x))
  # Currency-stripped numeric helper for gross_income (e.g. "£15,000" -> 15000)
  num_money <- suppressWarnings(as.numeric(gsub("[£$,\\s]", "", x)))

  switch(var_name,
    sex = dplyr::case_when(
      x %in% c("female", "f", "woman", "w") ~ "Female",
      x %in% c("male", "m", "man")          ~ "Male",
      TRUE ~ NA_character_
    ),
    age = dplyr::case_when(
      !is.na(num_x) & num_x >= 45 ~ ">=45",
      !is.na(num_x) & num_x <  45 ~ "16-44",
      # Check <45 / under 45 / 16-44 BEFORE 45+ so "<45" never matches "45"
      grepl("<\\s*45|under\\s*45|16-44|18-44|16-24|25-34|35-44|young", x) ~ "16-44",
      grepl(">=\\s*45|45\\+|45-54|55-64|65\\+|older|\\b(45|50|55|60|65)\\b", x) ~ ">=45",
      grepl("\\b(16|18|20|25|30|35|40)\\b", x) ~ "16-44",
      TRUE ~ NA_character_
    ),
    ethnicity = dplyr::case_when(
      grepl("^white", x) ~ "White",
      !is.na(x) ~ "BME",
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
      # Check <=Level 1 / Level 0-1 / No qualifications BEFORE >=level 2 (and anchor ^0$/^1$)
      grepl("<=\\s*level\\s*1|level\\s*[01]\\b|no qual|entry|none|\\blow\\b|^no$|^0$", x) ~ "<=Level 1",
      grepl(">=\\s*level\\s*2|level\\s*[2345678]|degree|higher|a-?level|gcse.*a-c|\\bhigh\\b|^yes$|^1$", x) ~ ">=level 2",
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
      !is.na(x)                            ~ "other",
      TRUE ~ NA_character_
    ),
    gross_income = dplyr::case_when(
      !is.na(num_money) & num_money >= 10000 ~ ">=10000",
      !is.na(num_money) & num_money <  10000 ~ "<10000",
      grepl("<\\s*£?\\s*10|under\\s*£?\\s*10|below\\s*£?\\s*10|\\blow\\b", x) ~ "<10000",
      grepl(">=\\s*£?\\s*10|£?\\s*10,?000\\+|above\\s*£?\\s*10|\\bhigh\\b", x) ~ ">=10000",
      !is.na(x) ~ "other",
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
parse_uploaded_survey <- function(file_path,
                                  fallback_profile = NULL,
                                  base_seed = NULL) {
  if (is.null(fallback_profile)) fallback_profile <- get_default_profiles()$newham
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
    if (max(vals[ok], na.rm = TRUE) <= 5) {
      prof$dep_decile <- round(pmax(1, pmin(10, (mean_imd - 0.5) * 2)))
    } else {
      prof$dep_decile <- round(pmax(1, pmin(10, mean_imd)))
    }
    prof$imd_score <- NULL # Re-derive from uploaded decile unless explicitly supplied
  }

  local_seed         <- base_seed
  n_complete_seed    <- 0L
  seed_used_uploaded <- FALSE
  obs_non_imd        <- intersect(detected_vars, IPF_NON_IMD_VARS)

  if (!is.null(base_seed) && length(obs_non_imd) >= 2) {
    sub_df <- as.data.frame(recoded[obs_non_imd], stringsAsFactors = FALSE)
    sub_df$wt <- wt
    sub_df <- sub_df[complete.cases(sub_df[, obs_non_imd, drop = FALSE]), , drop = FALSE]
    n_complete_seed <- nrow(sub_df)

    # Require >= 15 complete rows (or >= 5 when small demo upload) before replacing joint seed
    min_seed_rows <- if (nrow(raw_df) >= 50L) 20L else 5L
    if (n_complete_seed >= min_seed_rows) {
      emp <- aggregate(wt ~ ., data = sub_df, FUN = sum)
      names(emp)[ncol(emp)] <- "emp_w"
      emp$emp_w <- emp$emp_w / sum(emp$emp_w)

      g_chr <- base_seed$grid
      for (v in obs_non_imd) g_chr[[v]] <- as.character(g_chr[[v]])

      key_grid <- do.call(paste, c(g_chr[obs_non_imd], sep = "||"))
      key_emp  <- do.call(paste, c(emp[obs_non_imd], sep = "||"))

      base_group_sums <- tapply(base_seed$seed_w, key_grid, sum)
      emp_lookup      <- setNames(emp$emp_w, key_emp)

      emp_w_for_cell <- ifelse(key_grid %in% names(emp_lookup), emp_lookup[key_grid], 0)
      bg_for_cell    <- as.numeric(base_group_sums[key_grid])
      new_w <- ifelse(bg_for_cell > 0, base_seed$seed_w * (emp_w_for_cell + 1e-4) / bg_for_cell, 1e-6)
      new_w <- new_w / sum(new_w)

      local_seed        <- base_seed
      local_seed$seed_w <- new_w
      local_seed$source <- sprintf(
        "Uploaded Local Survey (%d rows, %d complete for correlation seed, %d covariates)",
        nrow(raw_df), n_complete_seed, length(detected_vars)
      )
      seed_used_uploaded <- TRUE
    }
  }

  list(
    ok                 = TRUE,
    error              = NULL,
    n_rows             = nrow(raw_df),
    n_complete_seed    = n_complete_seed,
    seed_used_uploaded = seed_used_uploaded,
    detected_vars      = detected_vars,
    fallback_vars      = fallback_vars,
    profile            = prof,
    local_seed         = local_seed
  )
}
