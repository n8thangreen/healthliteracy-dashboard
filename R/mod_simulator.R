# R/mod_simulator.R
# Counterfactual Covariate-Shift Policy Intervention Simulator (Zero Magic Multipliers)
# Evaluates real policy shifts across 400 Bayesian Stan HMC/NUTS posterior draws
# for both SfL 2011 and OECD PIAAC 2023, displaying population ATE, reached ATT, and CSV brief export.

library(shiny)
library(bslib)
library(bsicons)
library(ggplot2)
library(plotly)

mod_simulator_ui <- function(id, las) {
  ns <- NS(id)
  la_choices <- c("Custom Profile Builder", sort(unique(las$la_name)))

  layout_sidebar(
    fillable = TRUE,
    sidebar = sidebar(
      width = 350,
      title = "Counterfactual Policy Controls",
      tags$p(
        class = "small text-muted mb-2",
        "Applies transparent shifts directly to the area's real covariates and re-evaluates all 400 Stan HMC/NUTS posterior draws — no hardcoded effect multipliers."
      ),
      radioButtons(
        ns("survey_source"),
        label = label_with_tooltip(
          "Training Survey (Stan MCMC)",
          "SfL 2011 supports all 5 levers across 4 outcomes. PIAAC 2023 supports Qualification Uplift, ESOL, and Combined Qual+ESOL across HLN, Literacy L2, and Numeracy L1."
        ),
        choices = c(
          "Skills for Life 2011 (11 covariates)" = "sfl",
          "OECD PIAAC 2023 (6 covariates)"       = "piaac"
        ),
        selected = "sfl"
      ),
      selectInput(
        ns("sim_la"),
        "Target Local Area:",
        choices  = la_choices,
        selected = if ("Newham" %in% la_choices) "Newham" else la_choices[1]
      ),
      selectInput(
        ns("sim_type"),
        label = label_with_tooltip(
          "Counterfactual Policy Lever",
          "Each policy shifts the actual Census 2021 / Custom Profile eligible subgroup share and propagates uncertainty through all 400 Stan HMC draws."
        ),
        choices = c(
          "Adult Qualification Uplift (<=L1 -> >=L2)" = "qual_uplift",
          "ESOL & English Language Support"           = "esol_english",
          "Occupational Skills Progression"           = "job_progression",
          "Housing & Area Deprivation Reduction"      = "housing_deprivation",
          "Multi-Component Strategy (Qual+ESOL+Jobs)" = "combined_package"
        ),
        selected = "qual_uplift"
      ),
      sliderInput(
        ns("sim_reach"),
        label = label_with_tooltip(
          "Eligible Subgroup Reached (%)",
          "Percentage of the area's eligible subgroup (e.g., residents with <=Level 1 qualifications or non-English first language) transitioned under the counterfactual scenario."
        ),
        min   = 5,
        max   = 100,
        value = 25,
        step  = 5,
        post  = "%"
      ),
      radioButtons(
        ns("corr_mode"),
        label = label_with_tooltip(
          "Covariate Joint Structure",
          "IPF evaluates counterfactual cell-level post-stratification over 3,072 raked cells using the Newham survey (or uploaded survey) correlation seed; Independent mode uses cell-level product weights."
        ),
        choices = c(
          "Use Newham survey correlation structure (IPF)" = "ipf",
          "Assume independent marginals (Cell-Level MRP)" = "independent"
        ),
        selected = "ipf"
      ),
      uiOutput(ns("policy_summary_box")),
      downloadButton(
        ns("download_sim_csv"),
        "Download Scenario Brief (CSV)",
        class = "btn-outline-primary btn-sm w-100 mt-2"
      )
    ),

    # Top KPI Value Boxes — all 4 % LOW outcomes with exact Bayesian ATE + 95% CrI
    layout_column_wrap(
      width = 1 / 4,
      fill  = FALSE,
      value_box(
        title    = "Post-Policy Low HLN",
        value    = textOutput(ns("post_hln"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("gain_hln"), inline = TRUE)),
        showcase = bs_icon("layers"),
        theme    = "primary"
      ),
      value_box(
        title    = "Post-Policy Low Literacy (L2)",
        value    = textOutput(ns("post_hl"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("gain_hl"), inline = TRUE)),
        showcase = bs_icon("arrow-down-circle"),
        theme    = "info"
      ),
      value_box(
        title    = "Post-Policy Low Numeracy (L1)",
        value    = textOutput(ns("post_num"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("gain_num"), inline = TRUE)),
        showcase = bs_icon("calculator"),
        theme    = "success"
      ),
      value_box(
        title    = "Post-Policy Low ICT (EL3)",
        value    = textOutput(ns("post_ict"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("gain_ict"), inline = TRUE)),
        showcase = bs_icon("laptop"),
        theme    = "secondary"
      )
    ),

    # Two full-screen comparison cards
    layout_columns(
      col_widths = breakpoints(md = c(12, 12), lg = c(6, 6)),
      card(
        full_screen = TRUE,
        min_height  = 360,
        card_header(
          "Baseline vs. Counterfactual % Low Prevalence (Lower = Better)",
          uiOutput(ns("sim_badge"), inline = TRUE)
        ),
        plotlyOutput(ns("sim_before_after_chart"), height = "100%")
      ),
      card(
        full_screen = TRUE,
        min_height  = 360,
        card_header(
          "Population Reduction in % Low Prevalence (with 95% CrI)",
          info_tooltip(
            "Positive bars show percentage-point reductions in low literacy (-ATE) computed draw-by-draw across 400 Stan HMC/NUTS posterior draws, with exact 2.5%–97.5% credible interval error bars.",
            title = "About Bayesian counterfactual reductions"
          )
        ),
        plotlyOutput(ns("sim_domain_reductions"), height = "100%")
      )
    )
  )
}

mod_simulator_server <- function(id, las, custom_profile, newham_seed = NULL, stan_bundle = NULL) {
  moduleServer(id, function(input, output, session) {
    active_survey <- reactive({
      sv <- input$survey_source %||% "sfl"
      if (identical(sv, "piaac") && !is.null(newham_seed$piaac_cells)) "piaac" else "sfl"
    })

    observeEvent(input$survey_source, {
      sv  <- active_survey()
      cur <- isolate(input$sim_type) %||% "qual_uplift"
      if (identical(sv, "piaac")) {
        choices <- c(
          "Adult Qualification Uplift (<=L1 -> >=L2)" = "qual_uplift",
          "ESOL & English Language Support"           = "esol_english",
          "Multi-Component Strategy (Qual + ESOL)"    = "combined_package"
        )
      } else {
        choices <- c(
          "Adult Qualification Uplift (<=L1 -> >=L2)" = "qual_uplift",
          "ESOL & English Language Support"           = "esol_english",
          "Occupational Skills Progression"           = "job_progression",
          "Housing & Area Deprivation Reduction"      = "housing_deprivation",
          "Multi-Component Strategy (Qual+ESOL+Jobs)" = "combined_package"
        )
      }
      updateSelectInput(session, "sim_type", choices = choices, selected = if (cur %in% choices) cur else "qual_uplift")
    }, ignoreInit = TRUE)

    sim_results <- reactive({
      req(input$sim_la, input$sim_type, input$sim_reach)

      if (identical(input$sim_la, "Custom Profile Builder")) {
        prof <- custom_profile$inputs()
        seed <- if (!is.null(custom_profile$active_seed)) custom_profile$active_seed() else newham_seed
      } else {
        la <- las[las$la_name == input$sim_la, , drop = FALSE]
        if (nrow(la) == 0) la <- las[1, , drop = FALSE]
        prof <- extract_la_profile(la)
        seed <- newham_seed
      }

      simulate_counterfactual_intervention(
        profile           = prof,
        intervention_type = input$sim_type,
        reach_pct         = input$sim_reach,
        seed_obj          = seed,
        stan_bundle       = stan_bundle,
        survey            = active_survey(),
        corr_mode         = input$corr_mode %||% "ipf"
      )
    })

    output$sim_badge <- renderUI({
      if (identical(active_survey(), "piaac")) data_provenance_badge("piaac_mrp") else data_provenance_badge("stan_mrp")
    })

    output$policy_summary_box <- renderUI({
      res <- sim_results()
      m   <- res$meta
      att_txt <- if (is.finite(res$att$health_literacy) && res$att$health_literacy != 0) {
        paste0("Implied ATT on reached residents (Lit L2): ", sprintf("%+.1f pp", res$att$health_literacy))
      } else {
        NULL
      }

      div(
        class = "alert alert-light border py-2 px-2 small mb-0 mt-2",
        tags$div(class = "fw-semibold mb-1", bs_icon("clipboard-check", class = "me-1"), "Active Counterfactual"),
        tags$div(m$policy_desc),
        tags$div(
          class = "text-muted mt-1",
          paste0("Eligible: ", m$eligible_share_pct, "% | Shifted: ", m$treated_share_pct, "% of local adults")
        ),
        if (!is.null(att_txt)) tags$div(class = "text-primary mt-1 fw-medium", att_txt),
        if (!is.null(m$policy_note)) tags$div(class = "text-muted mt-1 fst-italic", style = "font-size: 0.85em;", m$policy_note)
      )
    })

    fmt_ate <- function(ate_val, cri_vec) {
      if (is.na(ate_val) || any(is.na(cri_vec))) return("Not in PIAAC 2023")
      sign_str <- if (ate_val > 0) "+" else ""
      paste0("ATE: ", sign_str, ate_val, " pp [", cri_vec[1], ", ", cri_vec[2], "]")
    }

    output$post_hln <- renderText(paste0(sim_results()$post_intervention$hln_combined, "%"))
    output$post_hl  <- renderText(paste0(sim_results()$post_intervention$health_literacy, "%"))
    output$post_num <- renderText(paste0(sim_results()$post_intervention$numeracy, "%"))
    output$post_ict <- renderText({
      v <- sim_results()$post_intervention$ict_literacy
      if (is.na(v)) "N/A" else paste0(v, "%")
    })

    output$gain_hln <- renderText(fmt_ate(sim_results()$ate$hln_combined,    sim_results()$ate_cri$hln_combined))
    output$gain_hl  <- renderText(fmt_ate(sim_results()$ate$health_literacy, sim_results()$ate_cri$health_literacy))
    output$gain_num <- renderText(fmt_ate(sim_results()$ate$numeracy,        sim_results()$ate_cri$numeracy))
    output$gain_ict <- renderText(fmt_ate(sim_results()$ate$ict_literacy,    sim_results()$ate_cri$ict_literacy))

    output$sim_before_after_chart <- renderPlotly({
      res <- sim_results()
      sv  <- active_survey()
      if (identical(sv, "piaac")) {
        dims <- c("Low HLN\n(Combined)", "Low Literacy\n(L2)", "Low Numeracy\n(L1)")
        vals <- c(
          res$baseline$hln_combined, res$baseline$health_literacy, res$baseline$numeracy,
          res$post_intervention$hln_combined, res$post_intervention$health_literacy, res$post_intervention$numeracy
        )
      } else {
        dims <- c("Low HLN\n(Combined)", "Low Literacy\n(L2)", "Low Numeracy\n(L1)", "Low ICT\n(EL3)")
        vals <- c(
          res$baseline$hln_combined, res$baseline$health_literacy, res$baseline$numeracy, res$baseline$ict_literacy,
          res$post_intervention$hln_combined, res$post_intervention$health_literacy, res$post_intervention$numeracy, res$post_intervention$ict_literacy
        )
      }

      df <- data.frame(
        Dimension  = factor(rep(dims, 2), levels = dims),
        Status     = factor(rep(c("Baseline", "Counterfactual"), each = length(dims)), levels = c("Baseline", "Counterfactual")),
        Percentage = vals
      )

      p <- ggplot(df, aes(
        x    = Dimension,
        y    = Percentage,
        fill = Status,
        text = paste0(gsub("\n", " ", Dimension), " (", Status, "): ", Percentage, "%")
      )) +
        geom_col(position = position_dodge(width = 0.72), width = 0.65) +
        ylim(0, 100) +
        scale_fill_manual(values = c(
          "Baseline"       = KE_PALETTE$muted,
          "Counterfactual" = KE_PALETTE$success
        )) +
        labs(
          title = paste("Baseline vs. Counterfactual —", input$sim_la),
          x     = NULL,
          y     = "% Low Prevalence (Lower = Better)"
        ) +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text")
    })

    output$sim_domain_reductions <- renderPlotly({
      df <- sim_results()$domain_reductions
      df$Domain <- factor(df$Domain, levels = df$Domain)

      pal_all <- c(
        "Low HLN (Combined)" = KE_PALETTE$primary,
        "Low Literacy (L2)"  = KE_PALETTE$info,
        "Low Numeracy (L1)"  = KE_PALETTE$success,
        "Low ICT (EL3)"      = KE_PALETTE$secondary
      )

      p <- ggplot(df, aes(
        x    = Domain,
        y    = Reduction_PP,
        fill = Domain,
        text = paste0(
          Domain, "<br>Reduction: ", Reduction_PP, " pp",
          "<br>95% CrI: [", Lower_PP, ", ", Upper_PP, "] pp"
        )
      )) +
        geom_hline(yintercept = 0, linetype = "dashed", color = KE_PALETTE$muted, linewidth = 0.7) +
        geom_col(width = 0.58) +
        geom_errorbar(aes(ymin = Lower_PP, ymax = Upper_PP), width = 0.18, linewidth = 0.85, color = "#1C2833") +
        scale_fill_manual(values = pal_all[levels(df$Domain)]) +
        labs(
          title = "Population-Wide Reduction in % Low Prevalence (-ATE)",
          x     = NULL,
          y     = "Reduction (Percentage Points, 95% CrI)"
        ) +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text", show_legend = FALSE)
    })

    output$download_sim_csv <- downloadHandler(
      filename = function() {
        la_slug <- gsub("[^a-zA-Z0-9]+", "_", tolower(input$sim_la %||% "area"))
        paste0("policy_scenario_", la_slug, "_", input$sim_type, "_", active_survey(), "_", Sys.Date(), ".csv")
      },
      content = function(file) {
        res <- sim_results()
        doms <- res$domain_reductions
        out <- data.frame(
          Area                = input$sim_la,
          Training_Survey     = active_survey(),
          Joint_Structure     = input$corr_mode %||% "ipf",
          Policy_Lever        = input$sim_type,
          Policy_Description  = res$meta$policy_desc,
          Reach_Pct           = res$meta$reach_pct,
          Eligible_Share_Pct  = res$meta$eligible_share_pct,
          Shifted_Share_Pct   = res$meta$treated_share_pct,
          Domain              = doms$Domain,
          Baseline_Low_Pct    = c(res$baseline$hln_combined, res$baseline$health_literacy, res$baseline$numeracy,
                                  if (nrow(doms) == 4) res$baseline$ict_literacy else NULL),
          Post_Policy_Low_Pct = c(res$post_intervention$hln_combined, res$post_intervention$health_literacy, res$post_intervention$numeracy,
                                  if (nrow(doms) == 4) res$post_intervention$ict_literacy else NULL),
          Reduction_PP        = doms$Reduction_PP,
          CrI_Lower_PP        = doms$Lower_PP,
          CrI_Upper_PP        = doms$Upper_PP,
          stringsAsFactors    = FALSE
        )
        write.csv(out, file, row.names = FALSE)
      }
    )
  })
}
