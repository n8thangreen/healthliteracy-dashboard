# R/mod_stratified.R
# Stratified Data Explorer: 100% Live MRP-Calculated Forest Plots, Rankograms, SUCRA & Scatter
# Plus optional raw Stan ICT posterior draw explorer from data/healthliteracy_data.rda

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

  rda_keys <- if (exists("strat_ame_data", envir = hl_data_env)) {
    names(get("strat_ame_data", envir = hl_data_env))
  } else {
    cov_keys
  }
  rda_choices <- setNames(rda_keys, vapply(rda_keys, format_covariate_label, character(1)))

  layout_sidebar(
    fillable = TRUE,
    sidebar = sidebar(
      width = 335,
      title = "Stratified Explorer Controls",
      radioButtons(
        ns("data_source"),
        label = label_with_tooltip(
          "Computation Engine",
          "Live MRP calculates every Forest Plot, Rankogram, SUCRA %, and Scatter Plot directly from the MRP equations using real ONS Census 2021 + IoD 2019 (or uploaded survey) covariates. Raw Stan Draws inspects the stored ICT posterior draws in healthliteracy_data.rda."
        ),
        choices = c(
          "Live MRP Equations (Any LA / Custom / Survey)" = "mrp",
          "Raw Stan Draws (Newham ICT — .rda file)"       = "rda_ict"
        ),
        selected = "mrp"
      ),
      hr(),
      conditionalPanel(
        condition = sprintf("input['%s'] === 'mrp'", ns("data_source")),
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
            "Health Literacy (Below L2)"        = "Health Literacy",
            "Numeracy (Below L1)"               = "Numeracy",
            "ICT Literacy (Below EL3)"          = "ICT Literacy",
            "All Three Outcomes (Side-by-Side)" = "All"
          ),
          selected = "Health Literacy"
        ),
        radioButtons(
          ns("corr_mode"),
          label = label_with_tooltip(
            "Covariate Joint Structure",
            "IPF evaluates exact cell-level MRP-ATEs over all 3,072 raked cells using the Newham survey (or uploaded survey) correlation seed."
          ),
          choices = c(
            "Use Newham survey correlation structure (IPF)" = "ipf",
            "Assume independent marginals"                  = "independent"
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
        title = "MRP-ATE Forest Plot",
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
            col_widths = breakpoints(md = c(12, 12), lg = c(8, 4)),
            plotlyOutput(ns("sucra_plot"), height = "100%"),
            div(
              style = "overflow-y: auto; max-height: 440px;",
              tags$h6(class = "fw-semibold mb-2", "SUCRA (%) & Expected Rank"),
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
    # Active target profile & seed for Live MRP mode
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

    # Live MRP-ATE computation (supports single outcome or all 3 outcomes simultaneously)
    compute_live_ame <- function(metric_key) {
      tgt  <- mrp_target()
      mode <- input$corr_mode %||% "ipf"
      if (identical(mode, "ipf") && !is.null(tgt$seed)) {
        compute_ame_ipf(profile = tgt$profile, metric = metric_key, seed_obj = tgt$seed)
      } else {
        compute_ame_11(profile = tgt$profile, metric = metric_key, stan_bundle = stan_bundle)
      }
    }

    live_ame_single <- reactive({
      m <- input$strat_metric %||% "Health Literacy"
      if (identical(m, "All")) m <- "Health Literacy"
      compute_live_ame(m)
    })

    live_ame_all <- reactive({
      bind_rows(
        compute_live_ame("Health Literacy"),
        compute_live_ame("Numeracy"),
        compute_live_ame("ICT Literacy")
      )
    })

    output$card_title <- renderUI({
      if (identical(input$data_source, "mrp")) {
        m_lbl <- if (identical(input$strat_metric, "All")) "All Three Outcomes" else (input$strat_metric %||% "Health Literacy")
        tags$span(
          paste("Live MRP-ATE & SUCRA —", m_lbl),
          data_provenance_badge("census_mrp")
        )
      } else {
        tags$span("Newham Raw Stan Posterior Draws (ICT)", data_provenance_badge("study"))
      }
    })

    output$forest_subtitle <- renderText({
      if (identical(input$data_source, "mrp")) {
        mode_txt <- if (identical(input$corr_mode %||% "ipf", "ipf")) "cell-level IPF MRP" else "independent-marginal MRP"
        paste0(
          "Calculated live via ", mode_txt, " equations for ", input$strat_la,
          ". Negative MRP-ATE = improvement (lower P(Low Literacy)); Positive = worsening."
        )
      } else {
        "Raw 20-draw Stan posterior ICT AMEs from data/healthliteracy_data.rda (empty Newham IMD deciles 7-9 excluded). Negative = improvement."
      }
    })

    output$sucra_subtitle <- renderText({
      if (identical(input$data_source, "mrp")) {
        m_lbl <- if (identical(input$strat_metric, "All")) "Health Literacy (select an individual outcome to switch)" else input$strat_metric
        paste0("Rankogram P(Rank <= r) ranked across ALL 12 live MRP-ATE contrasts by |MRP-ATE|, with exact SUCRA (%) and E[rank] for ", m_lbl, " in ", input$strat_la, ".")
      } else {
        "Rankogram P(Rank <= r) and exact SUCRA (%) / E[rank] computed directly from the 20 raw Stan ICT posterior draws across all valid covariates."
      }
    })

    output$scatter_subtitle <- renderText({
      if (identical(input$data_source, "mrp")) {
        m_lbl <- if (identical(input$strat_metric, "All")) "Health Literacy" else input$strat_metric
        paste0("Cell-level P(Low ", m_lbl, ") weighted sample from the 3,072 raked MRP cells for ", input$strat_la, " with exact post-stratified category means (red).")
      } else {
        "Raw Bayesian posterior draws of P(Low ICT Literacy) from strat_ame_data with red markers and gradient line connecting category means."
      }
    })

    # Shared Rankogram + SUCRA reactive for both plot and table
    rankogram_res <- reactive({
      if (identical(input$data_source, "mrp")) {
        df_dyn <- live_ame_single()
        r_max  <- input$dyn_max_rank %||% 4L
        compute_rankogram_and_sucra(df_dyn, max_rank = r_max, min_cum_prob = 0.25)
      } else {
        r_max <- input$sucra_top_k %||% 4L
        raw_suc <- summarise_rda_sucra(hl_data_env, max_rank = r_max)
        if (nrow(raw_suc) == 0) return(list(curves = data.frame(), summary = data.frame()))

        # Build summary table across all valid terms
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

        if (identical(out_sel, "All")) {
          df_all <- live_ame_all()
          order_vars <- df_all |>
            filter(Metric == "Health Literacy") |>
            arrange(AME) |>
            pull(Variable)
          df_all$Variable <- factor(df_all$Variable, levels = rev(order_vars))
          df_all$Metric   <- factor(df_all$Metric, levels = c("Health Literacy", "Numeracy", "ICT Literacy"))

          p <- ggplot(df_all, aes(
            x      = Variable,
            y      = AME,
            colour = Metric,
            text   = paste0(Variable, " (", Metric, ")<br>MRP-ATE: ", AME, " [", Lower, ", ", Upper, "]")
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
              title = paste0("Live MRP-ATE Across All Three Outcomes — ", input$strat_la),
              x     = NULL,
              y     = "Change in P(Low Health Literacy) [Negative = Better]"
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
            text   = paste0(Variable, " (", Category, ")<br>MRP-ATE: ", AME, " [", Lower, ", ", Upper, "]")
          )) +
            geom_hline(yintercept = 0, linetype = "dashed", color = KE_PALETTE$danger, linewidth = 0.8) +
            geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.2, linewidth = 0.9) +
            geom_point(size = 3.2) +
            coord_flip() +
            scale_color_manual(values = c(
              "Demographics"          = KE_PALETTE$primary,
              "Language & Background" = KE_PALETTE$secondary,
              "Education & Work"      = KE_PALETTE$info,
              "Income, Housing & IMD" = KE_PALETTE$success
            )) +
            labs(
              title = paste0("Live MRP-ATE: Low ", out_sel, " — ", input$strat_la),
              x     = NULL,
              y     = paste0("Change in P(Low ", out_sel, ") [Negative = Better]")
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

    # 2. Rankogram (Cumulative Rank Probability Plot) + SUCRA Table
    output$sucra_plot <- renderPlotly({
      rk <- rankogram_res()
      req(nrow(rk$curves) > 0)

      title_txt <- if (identical(input$data_source, "mrp")) {
        m_lbl <- if (identical(input$strat_metric, "All")) "Health Literacy" else input$strat_metric
        paste0("Live MRP Rankogram — ", m_lbl, " (", input$strat_la, ")")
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
          x     = "Rank r (1 = Largest |MRP-ATE| Determinant across ALL Covariates)",
          y     = "Cumulative Probability P(Rank <= r)"
        ) +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text")
    })

    output$sucra_table <- renderTable({
      rk <- rankogram_res()
      req(nrow(rk$summary) > 0)
      rk$summary |>
        transmute(
          Determinant = Term,
          `MRP-ATE`   = sprintf("%+.3f", AME),
          `SUCRA (%)` = SUCRA_pct,
          `E[rank]`   = E_rank
        )
    }, striped = TRUE, hover = TRUE, bordered = FALSE, spacing = "xs", width = "100%")

    # 3. Category Scatter Plot (Live MRP raked cells OR raw Stan ICT draws)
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
          seed_obj  = seed_o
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
