# R/mod_simulator.R
# What-If Policy Intervention Simulator Module (Logit-Scale ATE on % LOW Health Literacy)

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
      width = 340,
      title = "Intervention Controls",
      selectInput(
        ns("sim_la"),
        "Target Local Area:",
        choices  = la_choices,
        selected = if ("Newham" %in% la_choices) "Newham" else la_choices[1]
      ),
      selectInput(
        ns("sim_subgroup"),
        label = label_with_tooltip(
          "Target Population Subgroup",
          "Share of the local population directly reached by the intervention (All = 100%, High Deprivation = 40%, Older Adults 45+ = 36%, Low Education = 35%)."
        ),
        choices = c(
          "All Residents (100% reach)"         = "all",
          "Low Education Groups (35% reach)"   = "low_edu",
          "Older Adults 45+ (36% reach)"       = "older_adults",
          "High Deprivation Areas (40% reach)" = "high_deprivation"
        ),
        selected = "low_edu"
      ),
      selectInput(
        ns("sim_type"),
        "Intervention Initiative:",
        choices = c(
          "Digital / ICT Skills Training"       = "digital_skills",
          "Health Communication Simplification" = "health_comm",
          "ESOL & Adult Literacy Classes"       = "esol_literacy",
          "Community Health Worker Outreach"    = "community_outreach"
        ),
        selected = "health_comm"
      ),
      sliderInput(
        ns("sim_effect"),
        label = label_with_tooltip(
          "Intervention Strength (Beneficial Delta Logit)",
          "Log-odds reduction in P(Low Health Literacy) among targeted residents. A 0.35 shift reduces a 55% low-literacy baseline by ~8.6 percentage points among treated individuals (ITE)."
        ),
        min   = 0.10,
        max   = 0.80,
        value = 0.35,
        step  = 0.05
      )
    ),

    # Top KPI Value Boxes — showing post-intervention % LOW and negative ATE/ITE reduction
    layout_column_wrap(
      width = 1 / 3,
      fill  = FALSE,
      value_box(
        title    = "Post-Intervention Low Literacy (L2)",
        value    = textOutput(ns("post_hl"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("gain_hl"), inline = TRUE)),
        showcase = bs_icon("arrow-down-circle"),
        theme    = "primary"
      ),
      value_box(
        title    = "Post-Intervention Low Numeracy (L1)",
        value    = textOutput(ns("post_num"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("gain_num"), inline = TRUE)),
        showcase = bs_icon("calculator"),
        theme    = "info"
      ),
      value_box(
        title    = "Post-Intervention Low ICT (EL3)",
        value    = textOutput(ns("post_ict"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("gain_ict"), inline = TRUE)),
        showcase = bs_icon("laptop"),
        theme    = "success"
      )
    ),

    # Two full-screen comparison cards
    layout_columns(
      col_widths = breakpoints(md = c(12, 12), lg = c(6, 6)),
      card(
        full_screen = TRUE,
        min_height  = 350,
        card_header(
          "Baseline vs. Post-Intervention % Low Prevalence (Lower = Better)",
          data_provenance_badge("illustrative")
        ),
        plotlyOutput(ns("sim_before_after_chart"), height = "100%")
      ),
      card(
        full_screen = TRUE,
        min_height  = 350,
        card_header(
          "Reduction in Low Health Literacy (Percentage Points)",
          info_tooltip(
            "ITE = reduction among directly treated residents; ATE = population-wide weighted reduction; Spillover = indirect community reduction.",
            title = "About ITE vs ATE"
          )
        ),
        plotlyOutput(ns("sim_stratified_benefit"), height = "100%")
      )
    )
  )
}

mod_simulator_server <- function(id, las, custom_profile) {
  moduleServer(id, function(input, output, session) {
    sim_results <- reactive({
      req(input$sim_la, input$sim_subgroup, input$sim_type, input$sim_effect)

      base <- if (identical(input$sim_la, "Custom Profile Builder")) {
        custom_profile$prediction()
      } else {
        la <- las[las$la_name == input$sim_la, , drop = FALSE]
        if (nrow(la) == 0) la <- las[1, , drop = FALSE]
        list(
          health_literacy = la$health_lit_pct[1],
          ict_literacy    = la$it_lit_pct[1],
          numeracy        = la$numeracy_pct[1]
        )
      }

      simulate_intervention(
        baseline_rates    = base,
        target_subgroup   = input$sim_subgroup,
        intervention_type = input$sim_type,
        effect_size       = input$sim_effect
      )
    })

    output$post_hl  <- renderText(paste0(sim_results()$post_intervention$health_literacy, "%"))
    output$post_num <- renderText(paste0(sim_results()$post_intervention$numeracy, "%"))
    output$post_ict <- renderText(paste0(sim_results()$post_intervention$ict_literacy, "%"))

    output$gain_hl  <- renderText({
      r <- sim_results()
      paste0("ATE: ", r$gains$health_literacy, " pp (Treated ITE: ", r$ite_gains$health_literacy, " pp)")
    })
    output$gain_num <- renderText({
      r <- sim_results()
      paste0("ATE: ", r$gains$numeracy, " pp (Treated ITE: ", r$ite_gains$numeracy, " pp)")
    })
    output$gain_ict <- renderText({
      r <- sim_results()
      paste0("ATE: ", r$gains$ict_literacy, " pp (Treated ITE: ", r$ite_gains$ict_literacy, " pp)")
    })

    output$sim_before_after_chart <- renderPlotly({
      res <- sim_results()
      dims <- c("Low HLN\n(Combined)", "Low Literacy\n(L2)", "Low Numeracy\n(L1)", "Low ICT\n(EL3)")
      df <- data.frame(
        Dimension = factor(rep(dims, 2), levels = dims),
        Status = factor(
          rep(c("Baseline", "Post-Intervention"), each = 4),
          levels = c("Baseline", "Post-Intervention")
        ),
        Percentage = c(
          res$baseline$hln_combined, res$baseline$health_literacy, res$baseline$numeracy, res$baseline$ict_literacy,
          res$post_intervention$hln_combined, res$post_intervention$health_literacy, res$post_intervention$numeracy, res$post_intervention$ict_literacy
        )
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
          "Baseline"          = KE_PALETTE$muted,
          "Post-Intervention" = KE_PALETTE$success
        )) +
        labs(
          title = paste("Baseline vs. Post-Intervention —", input$sim_la),
          x     = NULL,
          y     = "% Low Prevalence (Lower = Better)"
        ) +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text")
    })

    output$sim_stratified_benefit <- renderPlotly({
      res <- sim_results()
      df <- res$stratified
      df$Subgroup <- factor(df$Subgroup, levels = df$Subgroup)

      p <- ggplot(df, aes(
        x    = Subgroup,
        y    = Reduction_PP,
        fill = Subgroup,
        text = paste0(Subgroup, ": -", Reduction_PP, " percentage points of low literacy")
      )) +
        geom_col(width = 0.55) +
        scale_fill_manual(values = c(
          "Targeted Subgroup (ITE)"      = KE_PALETTE$primary,
          "Population Average (ATE)"     = KE_PALETTE$info,
          "Indirect Community Spillover" = KE_PALETTE$muted
        )) +
        labs(
          title = "Reduction in Low Health Literacy Prevalence",
          x     = NULL,
          y     = "Reduction (Percentage Points)"
        ) +
        theme_ke()

      style_plotly(p, tooltip = "text", show_legend = FALSE)
    })
  })
}
