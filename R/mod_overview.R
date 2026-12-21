# R/mod_overview.R
# Overview & Landing Page Module

library(shiny)
library(bslib)
library(bsicons)
library(ggplot2)
library(plotly)
library(tidyr)

mod_overview_ui <- function(id) {
  ns <- NS(id)

  tagList(
    # Hero Banner
    div(
      class = "ke-hero mb-3",
      div(
        class = "d-flex flex-wrap justify-content-between align-items-center gap-3",
        div(
          h2(class = "mb-2 fw-bold", style = "color: var(--bs-primary);",
             "Health Literacy Knowledge Exchange Platform"),
          p(class = "lead mb-0 text-body-secondary",
            "An interactive Bayesian Multilevel Regression & Post-Stratification (MRP) analytics platform modeling small-area health literacy, IT literacy, and numeracy across England and Newham.")
        ),
        div(
          class = "d-flex align-items-center gap-3 bg-white px-3 py-2 rounded border shadow-sm",
          tags$span(class = "fw-bold fs-5", style = "color: var(--bs-primary); letter-spacing: 0.04em;", "UCL"),
          tags$span(class = "text-muted", "|"),
          tags$img(
            src    = "newham-london-logo.png",
            alt    = "London Borough of Newham logo",
            height = "34px"
          )
        )
      )
    ),

    # Subtle 4-color accent divider
    div(
      class = "ke-accent-bar mb-3",
      tags$span(style = paste0("background:", KE_PALETTE$primary, ";")),
      tags$span(style = paste0("background:", KE_PALETTE$info, ";")),
      tags$span(style = paste0("background:", KE_PALETTE$success, ";")),
      tags$span(style = paste0("background:", KE_PALETTE$warning, ";"))
    ),

    # Interactive Platform Module Cards
    h5(class = "fw-semibold mb-2", "Interactive Platform Modules"),
    layout_column_wrap(
      width = "250px",
      fill  = FALSE,
      class = "mb-3",
      card(
        class = "ke-module-card",
        card_header(
          class = "fw-semibold",
          bs_icon("map", class = "me-2 text-primary"),
          "1. Spatial Patchwork Map"
        ),
        card_body(
          fillable = FALSE,
          p(class = "small text-body-secondary mb-3",
            "Explore interactive choropleth & bubble maps of MRP-estimated low health literacy across all 309 English councils (ONS Census 2021 + IoD 2019) with ordered rankings and searchable tables."),
          actionButton(
            ns("go_map"), "Explore Spatial Map",
            icon  = bs_icon("arrow-right"),
            class = "btn-primary btn-sm w-100"
          )
        )
      ),
      card(
        class = "ke-module-card",
        card_header(
          class = "fw-semibold",
          bs_icon("sliders", class = "me-2 text-info"),
          "2. Custom Profile Builder"
        ),
        card_body(
          fillable = FALSE,
          p(class = "small text-body-secondary mb-3",
            "Build custom local population profiles across all 11 study covariates (demographics, language, education, work, income, housing, and IMD) to estimate baseline literacy."),
          actionButton(
            ns("go_custom"), "Build Custom Profile",
            icon  = bs_icon("arrow-right"),
            class = "btn-info text-white btn-sm w-100"
          )
        )
      ),
      card(
        class = "ke-module-card",
        card_header(
          class = "fw-semibold",
          bs_icon("bar-chart-line", class = "me-2 text-success"),
          "3. Stratified Data Explorer"
        ),
        card_body(
          fillable = FALSE,
          p(class = "small text-body-secondary mb-3",
            "Inspect real UCL/Newham Bayesian posterior Average Marginal Effects (AME), category scatter plots, and SUCRA ranking curves across all 11 covariates."),
          actionButton(
            ns("go_stratified"), "Explore Stratified Data",
            icon  = bs_icon("arrow-right"),
            class = "btn-success btn-sm w-100"
          )
        )
      ),
      card(
        class = "ke-module-card",
        card_header(
          class = "fw-semibold",
          bs_icon("lightbulb", class = "me-2 text-warning"),
          "4. Policy Intervention Simulator"
        ),
        card_body(
          fillable = FALSE,
          p(class = "small text-body-secondary mb-3",
            "Run counterfactual policy simulations (qualification uplift, ESOL, skills progression, housing/IMD) directly across 250 real Bayesian Stan posterior draws with 95% credible intervals."),
          actionButton(
            ns("go_simulator"), "Simulate Interventions",
            icon  = bs_icon("arrow-right"),
            class = "btn-warning text-white btn-sm w-100"
          )
        )
      )
    ),

    # Background & National Benchmarks Overview
    layout_columns(
      col_widths = breakpoints(md = c(12, 12), lg = c(6, 6)),
      card(
        min_height = 320,
        card_header(
          bs_icon("journal-text", class = "me-2"),
          "Project Background & Key Findings"
        ),
        card_body(
          fillable = FALSE,
          p(strong("Knowledge Exchange Innovation Fund (KEIF)"), " — UCL & Newham Council Collaboration."),
          p("Health literacy is a critical social determinant of health. Lower health literacy is strongly associated with increased emergency hospital admissions, poorer self-management of chronic conditions, and widened health inequalities."),
          p("This platform translates hierarchical Bayesian MRP statistical models into an interactive decision-support tool so local authorities can examine demographic drivers and benchmark local health literacy needs."),
          tags$ul(
            class = "mb-0",
            tags$li(strong("Consistent Low-Literacy Scale: "), "All tabs report prevalence below Skills for Life thresholds (Literacy L2, Numeracy L1, ICT EL3, and combined HLN) — lower % means better health literacy, matching NHS England / Southampton GeoData and our BMC Public Health study."),
            tags$li(strong("Top Determinants (Newham Study): "), "Qualification level (>=Level 2) improves all three outcomes; English first language strongly drives Literacy, while Age >=45 is the #1 driver of low ICT literacy."),
            tags$li(strong("MRP Calculation: "), "All 309 English Local Authority map estimates (ONS 2021 LAD boundaries) are calculated via the 11-covariate MRP engine using real ONS Census 2021 + MHCLG IoD 2019 covariates, with Bayesian posterior draws powering the Stratified Explorer.")
          )
        )
      ),
      card(
        full_screen = TRUE,
        min_height  = 320,
        card_header(
          bs_icon("graph-up", class = "me-2"),
          "National Benchmarks Overview (% Low Prevalence)",
          info_tooltip(
            "National England benchmarks for % of adults BELOW health literacy thresholds (lower = better), from SfL 2011 / Rowlands et al. (2015) and OECD PIAAC.",
            title = "About national benchmarks"
          )
        ),
        plotlyOutput(ns("benchmarks_chart"))
      )
    )
  )
}

mod_overview_server <- function(id, benchmarks, parent_session, nav_id = "main_nav") {
  moduleServer(id, function(input, output, session) {
    observeEvent(input$go_map,        nav_select(nav_id, "map_rankings",   session = parent_session))
    observeEvent(input$go_custom,     nav_select(nav_id, "custom_profile", session = parent_session))
    observeEvent(input$go_stratified, nav_select(nav_id, "stratified",     session = parent_session))
    observeEvent(input$go_simulator,  nav_select(nav_id, "simulator",      session = parent_session))

    output$benchmarks_chart <- renderPlotly({
      dims <- c("Low HLN\n(Combined)", "Low Literacy\n(L2)", "Low Numeracy\n(L1)", "Low ICT\n(EL3)")
      df <- data.frame(
        Dimension = factor(rep(dims, 3), levels = dims),
        Survey = factor(
          rep(c("SfL 2011 (Weighted)", "GeoData England Mean", "PIAAC (Mapped)"), each = 4),
          levels = c("SfL 2011 (Weighted)", "GeoData England Mean", "PIAAC (Mapped)")
        ),
        Prevalence = c(
          benchmarks$sfl$hl_num_combined,
          benchmarks$sfl$health_literacy,
          benchmarks$sfl$numeracy,
          benchmarks$sfl$ict_literacy,
          benchmarks$geodata$hl_num_combined,
          benchmarks$geodata$health_literacy,
          benchmarks$geodata$numeracy,
          benchmarks$geodata$ict_literacy,
          benchmarks$piaac$hl_num_combined,
          benchmarks$piaac$health_literacy,
          benchmarks$piaac$numeracy,
          benchmarks$piaac$ict_literacy
        )
      )

      p <- ggplot(df, aes(
        x    = Dimension,
        y    = Prevalence,
        fill = Survey,
        text = paste0(Survey, " — ", gsub("\n", " ", Dimension), ": ", Prevalence, "%")
      )) +
        geom_col(position = position_dodge(width = 0.78), width = 0.70) +
        scale_fill_manual(values = c(
          "SfL 2011 (Weighted)"  = KE_PALETTE$primary,
          "GeoData England Mean" = KE_PALETTE$success,
          "PIAAC (Mapped)"       = KE_PALETTE$info
        )) +
        ylim(0, 100) +
        labs(title = "National % Low Health Literacy Benchmarks (Lower = Better)", x = NULL, y = "% Below Threshold") +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text")
    })
  })
}
