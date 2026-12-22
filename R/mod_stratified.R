# R/mod_stratified.R
# Stratified Data Explorer: Live Stan MCMC Causal Effects (PIE/PAR, AME, ATT),
# Subgroup-Stratified Forest Plots, Area-Specific Rankograms & SUCRA (%), Category Scatter,
# plus optional raw Stan ICT posterior draw explorer from data/healthliteracy_data.rda.

library(shiny)
library(bslib)
library(bsicons)
library(ggplot2)
library(plotly)
library(dplyr)

mod_stratified_ui <- function(id, las, hl_data_env) {
  ns <- NS(id)
  la_choices <- c("Use Custom Population Profile", sort(unique(las$la_name)))

  cov_keys    <- IPF_NON_IMD_VARS
  cov_choices <- setNames(cov_keys, vapply(cov_keys, format_covariate_label, character(1)))

  strat_by_keys    <- c("sex", "age", "ethnicity", "uk_born", "english_lang", "qualification", "workingstatus", "own_home")
  strat_by_choices <- c("Overall (Unstratified)" = "Overall",
                        setNames(strat_by_keys, vapply(strat_by_keys, format_covariate_label, character(1))))

  rda_keys <- if (exists("strat_ame_data", envir = hl_data_env)) {
    names(get("strat_ame_data", envir = hl_data_env))
  } else {
    cov_keys
  }
  rda_choices <- setNames(rda_keys, vapply(rda_keys, format_covariate_label, character(1)))

  layout_sidebar(
    fillable = TRUE,
    sidebar = sidebar(
      width = 350,
      title = "Stratified Explorer Controls",
      radioButtons(
        ns("data_source"),
        label = label_with_tooltip(
          "Computation Engine",
          "Live Stan MRP computes PIE/PAR, AME, ATT, Rankograms, SUCRA %, and Scatter Plots from 400 Stan HMC/NUTS draws for any LA. Raw Stan Draws inspects stored Newham ICT draws in healthliteracy_data.rda."
        ),
        choices = c(
          "Live Stan MRP (Any LA / Custom / Survey)" = "mrp",
          "Raw Stan Draws (Newham ICT — .rda file)"  = "rda_ict"
        ),
        selected = "mrp"
      ),
      hr(class = "my-2"),
      conditionalPanel(
        condition = sprintf("input['%s'] === 'mrp'", ns("data_source")),
        radioButtons(
          ns("estimand"),
          label = label_with_tooltip(
            "Causal Estimand",
            "PIE / PAR (Population Intervention Effect = Local Share x ATT; Hubbard & van der Laan 2008) measures actual local population impact and varies markedly across councils. AME (ATE) measures hypothetical whole-population 0->1 effect (stable across councils). ATT measures per-person effect among eligible residents."
          ),
          choices = c(
            "Population Impact — PIE / PAR (Share × ATT)" = "pie",
            "Per-Person Marginal Effect — AME (ATE)"      = "ame",
            "Eligible Subgroup Effect — ATT"              = "att"
          ),
          selected = "pie"
        ),
        checkboxInput(
          ns("modifiable_only"),
          label = "Modifiable Policy Factors Only",
          value = FALSE
        ),
        radioButtons(
          ns("survey_source"),
          label = label_with_tooltip(
            "Training Survey (Stan MCMC)",
            "SfL 2011 models 11 covariates across Literacy, Numeracy & ICT. OECD PIAAC 2023 models 6 directly observed covariates across Literacy & Numeracy."
          ),
          choices = c(
            "Skills for Life 2011 (11 covariates)" = "sfl",
            "OECD PIAAC 2023 (6 covariates)"       = "piaac"
          ),
          selected = "sfl"
        ),
        selectInput(
          ns("strat_la"),
          "Target Local Authority:",
          choices  = la_choices,
          selected = if ("Newham" %in% la_choices) "Newham" else la_choices[1]
        ),
        selectInput(
          ns("strat_metric"),
          "Literacy Outcome (SfL Threshold):",
          choices  = c(
            "Health Literacy (Below L2)"  = "Health Literacy",
            "Numeracy (Below L1)"         = "Numeracy",
            "ICT Literacy (Below EL3)"    = "ICT Literacy",
            "All Outcomes (Side-by-Side)" = "All"
          ),
          selected = "Health Literacy"
        ),
        selectInput(
          ns("live_stratum_var"),
          label = label_with_tooltip(
            "Stratify Live Effects By",
            "Select 'Overall' for LA-wide effects, or pick a demographic variable (e.g., Sex or Age Group) to compare subgroup-specific effects side-by-side."
          ),
          choices  = strat_by_choices,
          selected = "Overall"
        ),
        radioButtons(
          ns("corr_mode"),
          label = label_with_tooltip(
            "Covariate Joint Structure",
            "IPF evaluates exact cell-level effects over 3,072 raked cells using the Newham survey (or uploaded survey) correlation seed; Independent mode uses cell-level product weights."
          ),
          choices = c(
            "Use Newham survey correlation structure (IPF)" = "ipf",
            "Assume independent marginals (Cell-Level MRP)" = "independent"
          ),
          selected = "ipf"
        ),
        selectInput(
          ns("mrp_scatter_cov"),
          "Scatter Plot Covariate:",
          choices  = cov_choices,
          selected = "qualification"
        ),
        sliderInput(
          ns("dyn_max_rank"),
          "Ranks Shown on Rankogram (1..k):",
          min = 3, max = 8, value = 4, step = 1
        )
      ),
      conditionalPanel(
        condition = sprintf("input['%s'] === 'rda_ict'", ns("data_source")),
        selectInput(
          ns("stratum_var"),
          label = label_with_tooltip(
            "Stratify Stan ICT Draws By",
            "Inspect overall or stratified 20-draw Stan posterior ICT AMEs from data/healthliteracy_data.rda (empty Newham IMD deciles 7-9 excluded)."
          ),
          choices  = c("Overall (ICT Posterior Draws)" = "Overall", rda_choices),
          selected = "Overall"
        ),
        selectInput(
          ns("scatter_cov"),
          "Scatter Plot Covariate (ICT Draws):",
          choices  = rda_choices,
          selected = if ("qualification" %in% rda_keys) "qualification" else rda_keys[1]
        ),
        sliderInput(
          ns("sucra_top_k"),
          "Ranks Shown on Rankogram (1..k):",
          min = 3, max = 8, value = 4, step = 1
        )
      )
    ),

    navset_card_underline(
      id          = ns("strat_tabs"),
      full_screen = TRUE,
      title       = uiOutput(ns("card_title")),
      nav_panel(
        title = "Effect Forest Plot",
        icon  = bs_icon("distribute-horizontal"),
        card_body(
          fill  = FALSE,
          class = "py-2 text-muted small",
          textOutput(ns("forest_subtitle"), inline = TRUE)
        ),
        card_body(
          min_height = 440,
          plotlyOutput(ns("forest_plot"), height = "100%")
        )
      ),
      nav_panel(
        title = "Rankogram & SUCRA",
        icon  = bs_icon("graph-up-arrow"),
        card_body(
          fill  = FALSE,
          class = "py-2 text-muted small",
          textOutput(ns("sucra_subtitle"), inline = TRUE)
        ),
        card_body(
          min_height = 440,
          layout_columns(
            col_widths = breakpoints(md = c(12, 12), lg = c(7, 5)),
            plotlyOutput(ns("sucra_plot"), height = "100%"),
            div(
              style = "overflow-y: auto; max-height: 440px;",
              tags$h6(class = "fw-semibold mb-2", "SUCRA (%), Local Share & Expected Rank"),
              tableOutput(ns("sucra_table"))
            )
          )
        )
      ),
      nav_panel(
        title = "Category Scatter Plot",
        icon  = bs_icon("diagram-2"),
        card_body(
          fill  = FALSE,
          class = "py-2 text-muted small",
          textOutput(ns("scatter_subtitle"), inline = TRUE)
        ),
        card_body(
          min_height = 440,
          plotlyOutput(ns("scatter_plot"), height = "100%")
        )
      )
    )
  )
}

mod_stratified_server <- function(id, las, hl_data_env, custom_profile, newham_seed = NULL, stan_bundle = NULL) {
  moduleServer(id, function(input, output, session) {
    active_survey <- reactive({
      sv <- input$survey_source %||% "sfl"
      if (identical(sv, "piaac") && !is.null(newham_seed$piaac_cells)) "piaac" else "sfl"
    })

    active_estimand <- reactive({
      est <- input$estimand %||% "pie"
      if (est %in% c("pie", "ame", "att")) est else "pie"
    })

    estimand_short <- reactive({
      switch(active_estimand(),
        "pie" = "PIE / PAR",
        "att" = "ATT",
        "AME"
      )
    })

    observeEvent(input$survey_source, {
      sv    <- active_survey()
      cur_m <- isolate(input$strat_metric) %||% "Health Literacy"
      cur_c <- isolate(input$mrp_scatter_cov) %||% "qualification"

      if (identical(sv, "piaac")) {
        m_choices <- c(
          "Health Literacy (Below L2)"   = "Health Literacy",
          "Numeracy (Below L1)"          = "Numeracy",
          "Both Outcomes (Side-by-Side)" = "All"
        )
        c_choices <- setNames(PIAAC_OBSERVED_VARS, vapply(PIAAC_OBSERVED_VARS, format_covariate_label, character(1)))
      } else {
        m_choices <- c(
          "Health Literacy (Below L2)"  = "Health Literacy",
          "Numeracy (Below L1)"         = "Numeracy",
          "ICT Literacy (Below EL3)"    = "ICT Literacy",
          "All Outcomes (Side-by-Side)" = "All"
        )
        c_choices <- setNames(IPF_NON_IMD_VARS, vapply(IPF_NON_IMD_VARS, format_covariate_label, character(1)))
      }
      updateSelectInput(session, "strat_metric",    choices = m_choices, selected = if (cur_m %in% m_choices) cur_m else "Health Literacy")
      updateSelectInput(session, "mrp_scatter_cov", choices = c_choices, selected = if (cur_c %in% c_choices) cur_c else "qualification")
    }, ignoreInit = TRUE)

    mrp_target <- reactive({
      if (identical(input$strat_la, "Use Custom Population Profile")) {
        prof <- custom_profile$inputs()
        seed <- if (!is.null(custom_profile$active_seed)) custom_profile$active_seed() else newham_seed
      } else {
        la <- las[las$la_name == input$strat_la, , drop = FALSE]
        if (nrow(la) == 0) la <- las[1, , drop = FALSE]
        prof <- extract_la_profile(la)
        seed <- newham_seed
      }
      list(profile = prof, seed = seed)
    })

    compute_live_ame <- function(metric_key, stratum_var = NULL) {
      tgt      <- mrp_target()
      mode     <- input$corr_mode %||% "ipf"
      sv       <- active_survey()
      est      <- active_estimand()
      mod_only <- isTRUE(input$modifiable_only)

      if (!is.null(tgt$seed)) {
        compute_ame_ipf(
          profile         = tgt$profile,
          metric          = metric_key,
          seed_obj        = tgt$seed,
          survey          = sv,
          corr_mode       = mode,
          stratum_var     = stratum_var,
          estimand        = est,
          modifiable_only = mod_only
        )
      } else {
        compute_ame_11(
          profile         = tgt$profile,
          metric          = metric_key,
          stan_bundle     = stan_bundle,
          survey          = sv,
          stratum_var     = stratum_var,
          estimand        = est,
          modifiable_only = mod_only
        )
      }
    }

    live_ame_single <- reactive({
      m <- input$strat_metric %||% "Health Literacy"
      if (identical(m, "All")) m <- "Health Literacy"
      if (identical(active_survey(), "piaac") && identical(m, "ICT Literacy")) m <- "Health Literacy"
      compute_live_ame(m, stratum_var = NULL)
    })

    live_ame_stratified <- reactive({
      m  <- input$strat_metric %||% "Health Literacy"
      if (identical(m, "All")) m <- "Health Literacy"
      if (identical(active_survey(), "piaac") && identical(m, "ICT Literacy")) m <- "Health Literacy"
      st <- input$live_stratum_var %||% "Overall"
      compute_live_ame(m, stratum_var = st)
    })

    live_ame_all <- reactive({
      if (identical(active_survey(), "piaac")) {
        bind_rows(
          compute_live_ame("Health Literacy"),
          compute_live_ame("Numeracy")
        )
      } else {
        bind_rows(
          compute_live_ame("Health Literacy"),
          compute_live_ame("Numeracy"),
          compute_live_ame("ICT Literacy")
        )
      }
    })

    output$card_title <- renderUI({
      if (identical(input$data_source, "mrp")) {
        sv    <- active_survey()
        m_lbl <- if (identical(input$strat_metric, "All")) "All Outcomes" else (input$strat_metric %||% "Health Literacy")
        badge <- if (identical(sv, "piaac")) data_provenance_badge("piaac_mrp") else data_provenance_badge("census_mrp")
        tags$span(paste0("Live Stan ", estimand_short(), " & SUCRA — ", m_lbl), badge)
      } else {
        tags$span("Newham Raw Stan Posterior Draws (ICT)", data_provenance_badge("study"))
      }
    })

    output$forest_subtitle <- renderText({
      if (identical(input$data_source, "mrp")) {
        mode_txt <- if (identical(input$corr_mode %||% "ipf", "ipf")) "cell-level IPF MRP" else "cell-level independent MRP"
        sv_txt   <- if (identical(active_survey(), "piaac")) "PIAAC 2023" else "SfL 2011"
        st       <- input$live_stratum_var %||% "Overall"
        st_txt   <- if (!identical(st, "Overall")) paste0(" stratified by ", format_covariate_label(st)) else ""
        est_desc <- switch(active_estimand(),
          "pie" = "Population Intervention Effect (PIE / PAR = Local Share x ATT) — actual local population prevalence reduction if disadvantaged residents shifted to reference level",
          "att" = "Average Treatment Effect on the Treated (ATT) — per-person effect among residents currently in the disadvantaged subgroup",
          "Average Marginal Effect (AME / ATE) — universal per-person 0->1 contrast across the whole population"
        )
        paste0(est_desc, " (", mode_txt, ", ", sv_txt, ", ", input$strat_la, st_txt, "). Negative = improvement.")
      } else {
        "Raw 20-draw Stan posterior ICT AMEs from data/healthliteracy_data.rda (empty Newham IMD deciles 7-9 excluded). Negative = improvement."
      }
    })

    output$sucra_subtitle <- renderText({
      if (identical(input$data_source, "mrp")) {
        m_lbl <- if (identical(input$strat_metric, "All")) "Health Literacy (select an individual outcome to switch)" else input$strat_metric
        n_c   <- nrow(live_ame_single())
        paste0(
          "Rankogram P(Rank <= r) ranked across all ", n_c, " live ", estimand_short(),
          " contrasts by |effect|, with exact SUCRA (%) and E[rank] for ", m_lbl, " in ", input$strat_la, "."
        )
      } else {
        "Rankogram P(Rank <= r) and exact SUCRA (%) / E[rank] computed directly from the 20 raw Stan ICT posterior draws across all valid covariates."
      }
    })

    output$scatter_subtitle <- renderText({
      if (identical(input$data_source, "mrp")) {
        m_lbl <- if (identical(input$strat_metric, "All")) "Health Literacy" else input$strat_metric
        paste0("Cell-level P(Low ", m_lbl, ") weighted sample from the 3,072 MRP cells for ", input$strat_la, " with exact post-stratified category means (red).")
      } else {
        "Raw Bayesian posterior draws of P(Low ICT Literacy) from strat_ame_data with red markers and gradient line connecting category means."
      }
    })

    rankogram_res <- reactive({
      if (identical(input$data_source, "mrp")) {
        df_dyn <- live_ame_single()
        r_max  <- min(as.integer(input$dyn_max_rank %||% 4L), nrow(df_dyn))
        compute_rankogram_and_sucra(df_dyn, max_rank = r_max, min_cum_prob = 0.25)
      } else {
        r_max   <- input$sucra_top_k %||% 4L
        raw_suc <- summarise_rda_sucra(hl_data_env, max_rank = r_max)
        if (nrow(raw_suc) == 0) return(list(curves = data.frame(), summary = data.frame()))

        overall_ame <- summarise_rda_ame(hl_data_env, "Overall") |>
          select(Term = Variable, AME)
        sum_df <- raw_suc |>
          group_by(Term, SUCRA_pct, E_rank) |>
          summarise(P_Rank1 = round(100 * Prob[Rank == 1][1], 1), .groups = "drop") |>
          left_join(overall_ame, by = "Term") |>
          arrange(desc(SUCRA_pct), E_rank)

        top_terms <- union(
          head(sum_df$Term, min(4L, nrow(sum_df))),
          raw_suc$Term[raw_suc$Rank == max(raw_suc$Rank) & raw_suc$CumProb >= 0.25]
        )
        curves_df <- raw_suc |>
          filter(Term %in% top_terms) |>
          mutate(TermLabel = paste0(Term, " (SUCRA ", SUCRA_pct, "%)"))
        ord_lbl <- sum_df |>
          filter(Term %in% top_terms) |>
          mutate(TermLabel = paste0(Term, " (SUCRA ", SUCRA_pct, "%)")) |>
          pull(TermLabel)
        curves_df$TermLabel <- factor(curves_df$TermLabel, levels = ord_lbl)

        list(curves = curves_df, summary = sum_df)
      }
    })

    # 1. Forest Plot
    output$forest_plot <- renderPlotly({
      if (identical(input$data_source, "mrp")) {
        out_sel <- input$strat_metric %||% "Health Literacy"
        st_var  <- input$live_stratum_var %||% "Overall"
        est_lbl <- estimand_short()

        if (!identical(st_var, "Overall")) {
          df_st <- live_ame_stratified()
          req(nrow(df_st) > 0)
          ord_v <- df_st |> group_by(Variable) |> summarise(m = mean(AME), .groups = "drop") |> arrange(m) |> pull(Variable)
          df_st$Variable <- factor(df_st$Variable, levels = ord_v)

          p <- ggplot(df_st, aes(
            x      = Variable,
            y      = AME,
            colour = Stratum,
            text   = paste0(Variable, " (", Stratum, ")<br>", est_lbl, ": ", AME, " [", Lower, ", ", Upper, "]",
                            "<br>Subgroup Eligible Share: ", Eligible_Share_Pct, "%")
          )) +
            geom_hline(yintercept = 0, linetype = "dashed", color = KE_PALETTE$danger, linewidth = 0.8) +
            geom_linerange(aes(ymin = Lower, ymax = Upper), position = position_dodge(width = 0.55), linewidth = 0.95) +
            geom_point(position = position_dodge(width = 0.55), size = 2.8) +
            coord_flip() +
            scale_color_manual(values = c(KE_PALETTE$primary, KE_PALETTE$info, KE_PALETTE$success, KE_PALETTE$warning)) +
            labs(
              title = paste0("Subgroup-Stratified ", est_lbl, " (", df_st$Metric[1], ") by ", format_covariate_label(st_var), " — ", input$strat_la),
              x     = NULL,
              y     = paste0(est_lbl, ": Change in P(Low ", df_st$Metric[1], ") [Negative = Better]")
            ) +
            theme_ke(base_size = 10)

          return(style_plotly(p, tooltip = "text"))
        }

        if (identical(out_sel, "All")) {
          df_all <- live_ame_all()
          order_vars <- df_all |>
            group_by(Variable) |>
            summarise(m = mean(AME), .groups = "drop") |>
            arrange(m) |>
            pull(Variable)
          df_all$Variable <- factor(df_all$Variable, levels = rev(order_vars))
          m_lvls <- if (identical(active_survey(), "piaac")) c("Health Literacy", "Numeracy") else c("Health Literacy", "Numeracy", "ICT Literacy")
          df_all$Metric <- factor(df_all$Metric, levels = m_lvls)

          p <- ggplot(df_all, aes(
            x      = Variable,
            y      = AME,
            colour = Metric,
            text   = paste0(Variable, " (", Metric, ")<br>", est_lbl, ": ", AME, " [", Lower, ", ", Upper, "]",
                            "<br>Local Eligible Share: ", Eligible_Share_Pct, "%")
          )) +
            geom_hline(yintercept = 0, linetype = "dashed", color = KE_PALETTE$danger, linewidth = 0.8) +
            geom_linerange(aes(ymin = Lower, ymax = Upper), position = position_dodge(width = 0.65), linewidth = 0.9) +
            geom_point(position = position_dodge(width = 0.65), size = 2.6) +
            coord_flip() +
            scale_color_manual(values = c(
              "Health Literacy" = KE_PALETTE$success,
              "Numeracy"        = KE_PALETTE$info,
              "ICT Literacy"    = KE_PALETTE$danger
            )) +
            labs(
              title = paste0("Live Stan ", est_lbl, " Across Outcomes — ", input$strat_la),
              x     = NULL,
              y     = paste0(est_lbl, ": Change in P(Low Literacy) [Negative = Better]")
            ) +
            theme_ke(base_size = 10)

          style_plotly(p, tooltip = "text")
        } else {
          df_ame <- live_ame_single() |>
            mutate(Variable = factor(Variable, levels = Variable[order(AME)]))

          p <- ggplot(df_ame, aes(
            x      = Variable,
            y      = AME,
            colour = Category,
            text   = paste0(Variable, " (", Category, ")<br>", est_lbl, ": ", AME, " [", Lower, ", ", Upper, "]",
                            "<br>Local Eligible Share: ", Eligible_Share_Pct, "%")
          )) +
            geom_hline(yintercept = 0, linetype = "dashed", color = KE_PALETTE$danger, linewidth = 0.8) +
            geom_linerange(aes(ymin = Lower, ymax = Upper), linewidth = 0.9) +
            geom_point(size = 3.2) +
            coord_flip() +
            scale_color_manual(values = c(
              "Demographics"          = KE_PALETTE$primary,
              "Language & Background" = KE_PALETTE$secondary,
              "Education & Work"      = KE_PALETTE$info,
              "Income, Housing & IMD" = KE_PALETTE$success
            )) +
            labs(
              title = paste0("Live Stan ", est_lbl, ": Low ", df_ame$Metric[1], " — ", input$strat_la),
              x     = NULL,
              y     = paste0(est_lbl, ": Change in P(Low ", df_ame$Metric[1], ") [Negative = Better]")
            ) +
            theme_ke(base_size = 10)

          style_plotly(p, tooltip = "text")
        }
      } else {
        stratum <- input$stratum_var %||% "Overall"
        df_ame  <- summarise_rda_ame(hl_data_env, stratum_var = stratum)
        req(nrow(df_ame) > 0)

        df_ame <- df_ame |>
          mutate(Variable = factor(Variable, levels = unique(Variable[order(AME)])))

        p <- ggplot(df_ame, aes(
          x      = Variable,
          y      = AME,
          colour = if (identical(stratum, "Overall")) Covariate else Stratum,
          text   = paste0(Variable, " (", Stratum, ")<br>ICT AME: ", round(AME, 3),
                          " [", round(Lower, 3), ", ", round(Upper, 3), "]")
        )) +
          geom_hline(yintercept = 0, linetype = "dashed", color = KE_PALETTE$danger, linewidth = 0.8) +
          geom_linerange(aes(ymin = Lower, ymax = Upper), position = position_dodge(width = 0.55), linewidth = 1.0) +
          geom_point(position = position_dodge(width = 0.55), size = 2.8) +
          coord_flip() +
          labs(
            title = if (identical(stratum, "Overall")) {
              "Raw Stan Posterior Draws: Newham ICT MRP-ATE (95% CrI)"
            } else {
              paste("Raw Stan ICT Draws: AME Stratified by", format_covariate_label(stratum))
            },
            x = NULL,
            y = "Change in P(Low ICT Literacy) [Negative = Better]"
          ) +
          theme_ke(base_size = 10)

        style_plotly(p, tooltip = "text")
      }
    })

    # 2. Rankogram + SUCRA Table
    output$sucra_plot <- renderPlotly({
      rk <- rankogram_res()
      req(nrow(rk$curves) > 0)

      title_txt <- if (identical(input$data_source, "mrp")) {
        m_lbl <- if (identical(input$strat_metric, "All")) "Health Literacy" else input$strat_metric
        paste0("Live Stan ", estimand_short(), " Rankogram — ", m_lbl, " (", input$strat_la, ")")
      } else {
        "Raw Stan ICT Posterior Draws: Rankogram"
      }

      p <- ggplot(rk$curves, aes(
        x      = Rank,
        y      = CumProb,
        colour = TermLabel,
        group  = TermLabel,
        text   = paste0(Term, "<br>P(Rank <= ", Rank, "): ", round(CumProb * 100, 1),
                        "%<br>SUCRA: ", SUCRA_pct, "% | E[rank]: ", E_rank)
      )) +
        geom_line(linewidth = 1.1) +
        geom_point(size = 2.8) +
        scale_x_continuous(breaks = seq_len(max(rk$curves$Rank))) +
        ylim(0, 1.02) +
        labs(
          title = title_txt,
          x     = paste0("Rank r (1 = Largest |", if (identical(input$data_source, "mrp")) estimand_short() else "AME", "| Determinant)"),
          y     = "Cumulative Probability P(Rank <= r)"
        ) +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text")
    })

    output$sucra_table <- renderTable({
      rk <- rankogram_res()
      req(nrow(rk$summary) > 0)
      if ("Eligible_Share_Pct" %in% names(rk$summary) && identical(input$data_source, "mrp")) {
        est_col <- estimand_short()
        out <- rk$summary |>
          transmute(
            Determinant   = Term,
            `Share (%)`   = sprintf("%.1f%%", Eligible_Share_Pct),
            Effect        = sprintf("%+.3f", AME),
            `SUCRA (%)`   = SUCRA_pct,
            `E[rank]`     = E_rank
          )
        names(out)[3] <- est_col
        out
      } else {
        rk$summary |>
          transmute(
            Determinant = Term,
            `MRP-ATE`   = sprintf("%+.3f", AME),
            `SUCRA (%)` = SUCRA_pct,
            `E[rank]`   = E_rank
          )
      }
    }, striped = TRUE, hover = TRUE, bordered = FALSE, spacing = "xs", width = "100%")

    # 3. Category Scatter Plot
    output$scatter_plot <- renderPlotly({
      if (identical(input$data_source, "mrp")) {
        tgt    <- mrp_target()
        metric <- if (identical(input$strat_metric, "All")) "Health Literacy" else (input$strat_metric %||% "Health Literacy")
        cov_k  <- input$mrp_scatter_cov %||% "qualification"
        seed_o <- tgt$seed %||% newham_seed
        req(!is.null(seed_o))

        sc <- compute_cell_scatter_ipf(
          profile   = tgt$profile,
          metric    = metric,
          covariate = cov_k,
          seed_obj  = seed_o,
          survey    = active_survey(),
          corr_mode = input$corr_mode %||% "ipf"
        )
        req(nrow(sc$draws) > 0)

        draws <- sc$draws |>
          mutate(tooltip_txt = paste0(Category, "<br>Cell P(Low ", sc$metric, "): ", round(Probability, 3)))
        means <- sc$means

        p <- ggplot(draws, aes(x = Category, y = Probability, text = tooltip_txt)) +
          geom_jitter(width = 0.16, height = 0, alpha = 0.55, color = KE_PALETTE$primary, size = 2.0) +
          geom_line(data = means, aes(x = Category, y = mean_prob, group = 1),
                    color = KE_PALETTE$danger, linewidth = 1.0, inherit.aes = FALSE) +
          geom_point(data = means, aes(x = Category, y = mean_prob),
                     color = KE_PALETTE$danger, size = 4, inherit.aes = FALSE) +
          ylim(0, 1) +
          labs(
            title = paste0("MRP Cell-Level P(Low ", sc$metric, ") by ", sc$covariate_label, " (", input$strat_la, ")"),
            x     = sc$covariate_label,
            y     = paste0("P(Low ", sc$metric, ") [Lower = Better]")
          ) +
          theme_ke()

        style_plotly(p, tooltip = "text")
      } else {
        cov_key <- input$scatter_cov %||% "qualification"
        sc <- summarise_rda_scatter(hl_data_env, covariate = cov_key)
        req(nrow(sc$draws) > 0)

        draws <- sc$draws |>
          mutate(tooltip_txt = paste0(Category, " (", Stratum, ")<br>P(Low ICT): ", round(Probability, 3)))
        means <- sc$means |>
          mutate(Category = factor(Category, levels = unique(draws$Category))) |>
          arrange(Category)

        p <- ggplot(draws, aes(x = Category, y = Probability, text = tooltip_txt)) +
          geom_jitter(
            aes(colour = Stratum),
            width = 0.14, height = 0, alpha = 0.7, size = 2.2
          ) +
          geom_line(data = means, aes(x = Category, y = mean_prob, group = 1),
                    color = KE_PALETTE$danger, linewidth = 0.9, inherit.aes = FALSE) +
          geom_point(data = means, aes(x = Category, y = mean_prob),
                     color = KE_PALETTE$danger, size = 4, inherit.aes = FALSE) +
          scale_color_manual(values = c(KE_PALETTE$primary, KE_PALETTE$info, KE_PALETTE$success)) +
          labs(
            title = paste("Raw Stan ICT Posterior Draws by", sc$covariate_label),
            x     = sc$covariate_label,
            y     = "P(Low ICT Literacy)"
          ) +
          theme_ke()

        style_plotly(p, tooltip = "text")
      }
    })
  })
}
