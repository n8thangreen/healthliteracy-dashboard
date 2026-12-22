# R/mod_map_rankings.R
# England Patchwork Map, Council Benchmarks, Ordered Rankings & Searchable Table
# Supports live toggles for Training Survey (SfL 2011 vs OECD PIAAC 2023) and
# Covariate Joint Structure (IPF vs Exact Cell-Level Independent), map highlighting & CSV export.

library(shiny)
library(bslib)
library(bsicons)
library(leaflet)
library(ggplot2)
library(plotly)
library(dplyr)
library(tidyr)
library(DT)

mod_map_rankings_ui <- function(id, las, benchmarks) {
  ns <- NS(id)
  la_choices     <- sort(unique(las$la_name))
  region_choices <- c("All England Regions", sort(unique(las$region)))
  n_las          <- nrow(las)

  layout_sidebar(
    fillable = TRUE,
    sidebar = sidebar(
      width = 335,
      title = "Dataset & Map Controls",
      radioButtons(
        ns("survey_source"),
        label = label_with_tooltip(
          "Training Survey (Stan MCMC)",
          "Compare Skills for Life 2011 (11 covariates, 4 outcomes incl. ICT EL3) against OECD PIAAC 2023 England (6 directly observed covariates, 3 outcomes: HLN, Literacy L2, Numeracy L1)."
        ),
        choices = c(
          "Skills for Life 2011 (11 covariates)" = "sfl",
          "OECD PIAAC 2023 (6 covariates)"       = "piaac"
        ),
        selected = "sfl"
      ),
      selectInput(
        ns("selected_la"),
        label = label_with_tooltip(
          "Select Local Authority",
          "Click any council on the map, pick one here, or click a table row to highlight it on the map and update KPIs, benchmarks, and rankings."
        ),
        choices  = la_choices,
        selected = if ("Newham" %in% la_choices) "Newham" else la_choices[1]
      ),
      selectInput(
        ns("map_metric"),
        label = label_with_tooltip(
          "Low Literacy Outcome",
          "All metrics show estimated prevalence (%) BELOW threshold (lower = better): HLN = Low Literacy OR Low Numeracy; Literacy = below L2; Numeracy = below L1; ICT = below EL3 (SfL 2011 only)."
        ),
        choices = c(
          "Low HL & Numeracy Combined (HLN)" = "hl_num_combined",
          "Low Health Literacy (Below L2)"   = "health_lit_pct",
          "Low Numeracy (Below L1)"          = "numeracy_pct",
          "Low ICT Literacy (Below EL3)"     = "it_lit_pct"
        ),
        selected = "hl_num_combined"
      ),
      radioButtons(
        ns("corr_mode"),
        label = label_with_tooltip(
          "Covariate Joint Structure",
          "IPF rakes the 3,072-cell Newham Residents Survey + LFS correlation structure onto each council's Census 2021 marginals. Independent mode uses exact cell-level product weights w_c = prod_k p_k across all 3,072 cells."
        ),
        choices = c(
          "Use Newham survey correlation structure (IPF)"  = "ipf",
          "Assume independent marginals (Cell-Level MRP)"  = "independent"
        ),
        selected = "ipf"
      ),
      radioButtons(
        ns("map_type"),
        "Map Display Layer:",
        choices = c(
          "Full Boundary Patchwork (Polygons)" = "choropleth",
          "Centroid Bubble Markers (Circles)"  = "bubbles"
        ),
        selected = "choropleth"
      ),
      accordion(
        open = FALSE,
        accordion_panel(
          title = "National Benchmarks (% Low)",
          icon  = bs_icon("award"),
          tags$ul(
            class = "ke-benchmark-list",
            tags$li(tags$span("SfL 2011 Low HLN"),       strong(paste0(benchmarks$sfl$hl_num_combined, "%"))),
            tags$li(tags$span("SfL 2011 Low Literacy"),  strong(paste0(benchmarks$sfl$health_literacy, "%"))),
            tags$li(tags$span("SfL 2011 Low Numeracy"),  strong(paste0(benchmarks$sfl$numeracy, "%"))),
            tags$li(tags$span("SfL 2011 Low ICT (EL3)"), strong(paste0(benchmarks$sfl$ict_literacy, "%"))),
            tags$li(tags$span("GeoData Low HLN Mean"),   strong(paste0(benchmarks$geodata$hl_num_combined, "%"))),
            tags$li(tags$span("PIAAC 2023 Low HLN"),     strong(paste0(benchmarks$piaac$hl_num_combined, "%"))),
            tags$li(tags$span("PIAAC 2023 Low Lit."),    strong(paste0(benchmarks$piaac$health_literacy, "%")))
          )
        )
      )
    ),

    navset_underline(
      id = ns("sub_tabs"),

      # Sub-tab 1: Patchwork Map & Selected Council Summary
      nav_panel(
        title = "Patchwork Map",
        value = "map_view",
        icon  = bs_icon("map"),
        layout_column_wrap(
          width = 1 / 3,
          fill  = FALSE,
          class = "mt-2",
          value_box(
            title    = textOutput(ns("kpi_hln_title"), inline = TRUE),
            value    = textOutput(ns("kpi_hln_val"), inline = TRUE),
            tags$span(class = "small", textOutput(ns("kpi_hln_diff"), inline = TRUE)),
            showcase = bs_icon("layers"),
            theme    = "primary"
          ),
          value_box(
            title    = "Low Health Literacy (Below L2)",
            value    = textOutput(ns("kpi_hl_val"), inline = TRUE),
            tags$span(class = "small", textOutput(ns("kpi_hl_diff"), inline = TRUE)),
            showcase = bs_icon("heart-pulse"),
            theme    = "info"
          ),
          value_box(
            title    = textOutput(ns("kpi_third_title"), inline = TRUE),
            value    = textOutput(ns("kpi_third_val"), inline = TRUE),
            tags$span(class = "small", textOutput(ns("kpi_third_diff"), inline = TRUE)),
            showcase = bs_icon("laptop"),
            theme    = "secondary"
          )
        ),
        layout_columns(
          col_widths = breakpoints(md = c(12, 12), lg = c(8, 4)),
          class      = "mt-2",
          card(
            full_screen = TRUE,
            min_height  = 460,
            card_header(
              uiOutput(ns("map_header_title"), inline = TRUE),
              toolbar(
                toolbar_input_button(
                  ns("zoom_selected"),
                  label = "Zoom to Selected",
                  icon  = bs_icon("crosshair")
                ),
                toolbar_divider(),
                toolbar_input_button(
                  ns("reset_zoom"),
                  label = "England Extent",
                  icon  = bs_icon("globe-europe-africa")
                ),
                toolbar_divider(),
                info_tooltip(
                  "Computed by Bayesian Stan MCMC MRP from official ONS Census 2021 Topic Summaries + MHCLG IoD 2019 covariates for all 309 English LAs. Green = below England mean (better); Red = above England mean (worse).",
                  title = "Map interpretation help"
                )
              )
            ),
            card_body(
              class = "p-0",
              leafletOutput(ns("england_map"), height = "100%")
            )
          ),
          card(
            full_screen = TRUE,
            min_height  = 460,
            card_header(
              textOutput(ns("la_bench_title"), inline = TRUE),
              info_tooltip(
                "Compares MRP-estimated prevalence of LOW literacy (lower = better) against SfL 2011 and OECD PIAAC 2023 national reference benchmarks.",
                title = "About benchmark comparison"
              )
            ),
            plotlyOutput(ns("la_benchmark_bar"), height = "100%"),
            card_footer(
              class = "text-muted small",
              textOutput(ns("la_meta_footer"), inline = TRUE)
            )
          )
        )
      ),

      # Sub-tab 2: Ordered Rankings Bar Chart
      nav_panel(
        title = "Ordered Rankings",
        value = "rankings_chart",
        icon  = bs_icon("sort-down"),
        card(
          full_screen = TRUE,
          min_height  = 540,
          class       = "mt-2",
          card_header(
            "Ordered Local Authority Rankings (Highest Low-Literacy Prevalence)",
            toolbar(
              toolbar_input_select(
                ns("ranking_region_filter"),
                label    = "Region",
                choices  = region_choices,
                selected = "All England Regions"
              ),
              toolbar_divider(),
              toolbar_input_select(
                ns("ranking_top_n"),
                label    = "Show Top",
                choices  = c("Top 20" = "20", "Top 35" = "35", "Top 50" = "50", "Top 75" = "75", "Top 100" = "100"),
                selected = "35"
              )
            )
          ),
          card_body(
            fill  = FALSE,
            class = "py-2 text-muted small",
            "Sorted from highest % low literacy (greatest need) to lowest. Dashed red line = SfL 2011 weighted benchmark; dotted blue line = PIAAC 2023 weighted benchmark."
          ),
          card_body(
            min_height = 460,
            plotlyOutput(ns("ordered_ranking_barchart"), height = "100%")
          )
        )
      ),

      # Sub-tab 3: Searchable Data Table for all English LAs + CSV Download
      nav_panel(
        title = paste0("All ", n_las, " Councils (Table)"),
        value = "rankings_table",
        icon  = bs_icon("table"),
        card(
          full_screen = TRUE,
          min_height  = 520,
          class       = "mt-2",
          card_header(
            uiOutput(ns("table_header_title"), inline = TRUE),
            downloadButton(
              ns("download_la_csv"),
              "Download CSV",
              class = "btn-outline-primary btn-sm"
            )
          ),
          DT::DTOutput(ns("la_table"))
        )
      )
    )
  )
}

mod_map_rankings_server <- function(id, spatial_data, benchmarks) {
  moduleServer(id, function(input, output, session) {
    active_survey <- reactive({
      sv <- input$survey_source %||% "sfl"
      if (identical(sv, "piaac") && !is.null(spatial_data$las_by_survey$piaac)) "piaac" else "sfl"
    })

    active_mode <- reactive({
      input$corr_mode %||% "ipf"
    })

    # Automatically hide/deselect ICT EL3 when switching to PIAAC 2023
    observeEvent(input$survey_source, {
      sv <- active_survey()
      cur <- isolate(input$map_metric) %||% "hl_num_combined"
      if (identical(sv, "piaac")) {
        choices <- c(
          "Low HL & Numeracy Combined (HLN)" = "hl_num_combined",
          "Low Health Literacy (Below L2)"   = "health_lit_pct",
          "Low Numeracy (Below L1)"          = "numeracy_pct"
        )
        sel <- if (cur %in% choices) cur else "hl_num_combined"
      } else {
        choices <- c(
          "Low HL & Numeracy Combined (HLN)" = "hl_num_combined",
          "Low Health Literacy (Below L2)"   = "health_lit_pct",
          "Low Numeracy (Below L1)"          = "numeracy_pct",
          "Low ICT Literacy (Below EL3)"     = "it_lit_pct"
        )
        sel <- if (cur %in% choices) cur else "hl_num_combined"
      }
      updateSelectInput(session, "map_metric", choices = choices, selected = sel)
    }, ignoreInit = TRUE)

    active_las <- reactive({
      sv <- active_survey()
      if (!is.null(spatial_data$las_by_survey[[sv]])) spatial_data$las_by_survey[[sv]] else spatial_data$las
    })

    active_sf <- reactive({
      sv <- active_survey()
      if (!is.null(spatial_data$sf_by_survey[[sv]])) spatial_data$sf_by_survey[[sv]] else spatial_data$sf
    })

    safe_metric <- reactive({
      m <- input$map_metric %||% "hl_num_combined"
      if (identical(active_survey(), "piaac") && identical(m, "it_lit_pct")) "hl_num_combined" else m
    })

    eng_means <- reactive({
      df <- active_las()
      m  <- active_mode()
      ict_v <- df[[resolve_la_metric_col("it_lit_pct", m)]]
      list(
        hl_num_combined = round(mean(df[[resolve_la_metric_col("hl_num_combined", m)]], na.rm = TRUE), 1),
        health_lit_pct  = round(mean(df[[resolve_la_metric_col("health_lit_pct",  m)]], na.rm = TRUE), 1),
        numeracy_pct    = round(mean(df[[resolve_la_metric_col("numeracy_pct",    m)]], na.rm = TRUE), 1),
        it_lit_pct      = if (all(is.na(ict_v))) NA_real_ else round(mean(ict_v, na.rm = TRUE), 1)
      )
    })

    selected_la_row <- reactive({
      req(input$selected_la)
      df  <- active_las()
      row <- df[df$la_name == input$selected_la, , drop = FALSE]
      if (nrow(row) == 0) row <- df[1, , drop = FALSE]
      row
    })

    output$map_header_title <- renderUI({
      sv    <- active_survey()
      n_las <- nrow(active_las())
      badge <- if (identical(sv, "piaac")) data_provenance_badge("piaac_mrp") else data_provenance_badge("census_mrp")
      tags$span(
        paste0("Estimated Prevalence of Low Health Literacy (", n_las, " English LAs)"),
        badge
      )
    })

    output$table_header_title <- renderUI({
      sv    <- active_survey()
      n_las <- nrow(active_las())
      badge <- if (identical(sv, "piaac")) data_provenance_badge("piaac_mrp") else data_provenance_badge("census_mrp")
      tags$span(
        paste0("Searchable Local Authority Table (", n_las, " English Councils)"),
        badge
      )
    })

    add_metric_layer <- function(map_obj, las_df, sf_df, metric, map_type, corr_mode = "ipf", survey = "sfl") {
      bench     <- get_benchmark_for_metric(metric, benchmarks)
      col_name  <- resolve_la_metric_col(metric, corr_mode)
      popup_col <- if (identical(corr_mode, "ipf")) "ipf_popup_text" else "popup_text"

      vals <- las_df[[col_name]]
      if (is.null(vals) || length(vals) == 0 || all(is.na(vals))) vals <- las_df[[resolve_la_metric_col("hl_num_combined", corr_mode)]]

      center_mean <- mean(vals, na.rm = TRUE)
      half_span   <- max(abs(vals - center_mean), na.rm = TRUE)
      if (!is.finite(half_span) || half_span < 1) half_span <- 15
      sym_domain  <- c(center_mean - half_span, center_mean + half_span)

      pal <- colorNumeric(
        palette  = "RdYlGn",
        domain   = sym_domain,
        na.color = "#CCCCCC",
        reverse  = TRUE
      )

      sv_tag   <- if (identical(survey, "piaac")) "PIAAC 2023" else "SfL 2011"
      mode_tag <- if (identical(corr_mode, "ipf")) "IPF" else "Indep. cells"
      legend_title <- paste0(
        bench$label,
        "<br><span style='font-weight:400;font-size:0.85em;'>Green = better &middot; Red = worse<br>England mean: ",
        round(center_mean, 1), "% (", sv_tag, " &middot; ", mode_tag, ")</span>"
      )

      if (identical(map_type, "choropleth")) {
        map_obj |>
          addPolygons(
            data             = sf_df,
            fillColor        = pal(vals),
            fillOpacity      = 0.80,
            weight           = 0.8,
            color            = "#FFFFFF",
            opacity          = 0.9,
            highlightOptions = highlightOptions(
              weight       = 2.5,
              color        = "#111111",
              fillOpacity  = 0.95,
              bringToFront = TRUE
            ),
            popup   = sf_df[[popup_col]],
            layerId = sf_df$la_name,
            group   = "base_layer"
          ) |>
          addLegend(
            position = "bottomright",
            pal      = pal,
            values   = vals,
            title    = legend_title,
            opacity  = 0.92
          )
      } else {
        map_obj |>
          addCircleMarkers(
            data        = las_df,
            lat         = ~lat,
            lng         = ~lng,
            radius      = ~pmax(4, sqrt(population) / 28),
            color       = pal(vals),
            fillColor   = pal(vals),
            fillOpacity = 0.82,
            stroke      = TRUE,
            weight      = 1.5,
            popup       = las_df[[popup_col]],
            layerId     = ~la_name,
            group       = "base_layer"
          ) |>
          addLegend(
            position = "bottomright",
            pal      = pal,
            values   = vals,
            title    = legend_title,
            opacity  = 0.92
          )
      }
    }

    add_selected_highlight <- function(map_obj, sf_df, la_name) {
      sel_sf <- sf_df[sf_df$la_name == la_name, , drop = FALSE]
      if (nrow(sel_sf) == 0) return(map_obj)
      map_obj |>
        clearGroup("selected_highlight") |>
        addPolylines(
          data    = sel_sf,
          color   = "#111111",
          weight  = 3.5,
          opacity = 0.95,
          group   = "selected_highlight"
        )
    }

    output$england_map <- renderLeaflet({
      init_metric <- isolate(safe_metric())
      init_type   <- isolate(input$map_type)      %||% "choropleth"
      init_mode   <- isolate(active_mode())
      init_sv     <- isolate(active_survey())
      init_la     <- isolate(input$selected_la)   %||% "Newham"
      las_df      <- isolate(active_las())
      sf_df       <- isolate(active_sf())

      leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
        addTiles() |>
        setView(lat = 52.8, lng = -1.5, zoom = 6) |>
        add_metric_layer(las_df, sf_df, metric = init_metric, map_type = init_type, corr_mode = init_mode, survey = init_sv) |>
        add_selected_highlight(sf_df, init_la)
    })

    # Smooth in-place updates via leafletProxy when survey, metric, layer, or correlation structure changes
    observeEvent(list(input$survey_source, input$map_metric, input$map_type, input$corr_mode), {
      metric   <- safe_metric()
      map_type <- input$map_type %||% "choropleth"
      mode     <- active_mode()
      sv       <- active_survey()
      las_df   <- active_las()
      sf_df    <- active_sf()

      leafletProxy("england_map", session = session) |>
        clearGroup("base_layer") |>
        clearControls() |>
        add_metric_layer(las_df, sf_df, metric = metric, map_type = map_type, corr_mode = mode, survey = sv) |>
        add_selected_highlight(sf_df, input$selected_la %||% "Newham")
    }, ignoreInit = TRUE)

    # Highlight selected LA outline whenever dropdown / click / table selection changes
    observeEvent(input$selected_la, {
      leafletProxy("england_map", session = session) |>
        add_selected_highlight(active_sf(), input$selected_la)
    }, ignoreInit = TRUE)

    observeEvent(input$zoom_selected, {
      la <- selected_la_row()
      leafletProxy("england_map", session = session) |>
        setView(lat = la$lat[1], lng = la$lng[1], zoom = 10)
    })

    observeEvent(input$reset_zoom, {
      leafletProxy("england_map", session = session) |>
        setView(lat = 52.8, lng = -1.5, zoom = 6)
    })

    observeEvent(input$england_map_shape_click, {
      click <- input$england_map_shape_click
      if (!is.null(click$id)) updateSelectInput(session, "selected_la", selected = click$id)
    })

    observeEvent(input$england_map_marker_click, {
      click <- input$england_map_marker_click
      if (!is.null(click$id)) updateSelectInput(session, "selected_la", selected = click$id)
    })

    fmt_vs_mean <- function(val, mean_val) {
      if (!is.finite(val) || !is.finite(mean_val)) return("Not measured in PIAAC 2023")
      d <- round(val - mean_val, 1)
      if (d > 0) paste0("+", d, " pp vs England mean (", mean_val, "%)")
      else paste0(d, " pp vs England mean (", mean_val, "%)")
    }

    la_val <- function(metric) {
      selected_la_row()[[resolve_la_metric_col(metric, active_mode())]]
    }

    output$kpi_hln_title <- renderText(paste("Low HLN Combined —", selected_la_row()$la_name))
    output$kpi_hln_val   <- renderText(paste0(la_val("hl_num_combined"), "%"))
    output$kpi_hln_diff  <- renderText(fmt_vs_mean(la_val("hl_num_combined"), eng_means()$hl_num_combined))

    output$kpi_hl_val    <- renderText(paste0(la_val("health_lit_pct"), "%"))
    output$kpi_hl_diff   <- renderText(fmt_vs_mean(la_val("health_lit_pct"), eng_means()$health_lit_pct))

    output$kpi_third_title <- renderText({
      if (identical(active_survey(), "piaac")) "Low Numeracy (Below L1)" else "Low ICT Literacy (Below EL3)"
    })
    output$kpi_third_val <- renderText({
      if (identical(active_survey(), "piaac")) paste0(la_val("numeracy_pct"), "%") else paste0(la_val("it_lit_pct"), "%")
    })
    output$kpi_third_diff <- renderText({
      if (identical(active_survey(), "piaac")) {
        fmt_vs_mean(la_val("numeracy_pct"), eng_means()$numeracy_pct)
      } else {
        fmt_vs_mean(la_val("it_lit_pct"), eng_means()$it_lit_pct)
      }
    })

    # Backward-compatible ICT aliases for tests
    output$kpi_ict_val  <- renderText(if (identical(active_survey(), "piaac")) "N/A" else paste0(la_val("it_lit_pct"), "%"))
    output$kpi_ict_diff <- renderText(fmt_vs_mean(la_val("it_lit_pct"), eng_means()$it_lit_pct))

    output$la_bench_title <- renderText(paste(selected_la_row()$la_name, "— % Low Literacy vs Benchmarks"))
    output$la_meta_footer <- renderText({
      la       <- selected_la_row()
      sv_txt   <- if (identical(active_survey(), "piaac")) "PIAAC 2023 Stan" else "SfL 2011 Stan"
      mode_txt <- if (identical(active_mode(), "ipf")) "IPF (Newham corr.)" else "Cell-level Independent"
      paste0("Region: ", la$region, " | IMD Decile: ", la$deprivation_decile, "/10 (Score ", la$imd_score, ") | ", sv_txt, " · ", mode_txt)
    })

    output$la_benchmark_bar <- renderPlotly({
      la <- selected_la_row()
      sv <- active_survey()
      source_levels <- c(la$la_name, "SfL 2011 National", "PIAAC 2023 National")

      if (identical(sv, "piaac")) {
        dims <- c("HLN Combined", "Literacy (L2)", "Numeracy (L1)")
        df <- data.frame(
          Source          = factor(source_levels, levels = source_levels),
          `HLN Combined`  = c(la_val("hl_num_combined"), benchmarks$sfl$hl_num_combined, benchmarks$piaac$hl_num_combined),
          `Literacy (L2)` = c(la_val("health_lit_pct"),  benchmarks$sfl$health_literacy, benchmarks$piaac$health_literacy),
          `Numeracy (L1)` = c(la_val("numeracy_pct"),    benchmarks$sfl$numeracy,        benchmarks$piaac$numeracy),
          check.names     = FALSE
        )
      } else {
        dims <- c("HLN Combined", "Literacy (L2)", "Numeracy (L1)", "ICT (EL3)")
        df <- data.frame(
          Source          = factor(source_levels, levels = source_levels),
          `HLN Combined`  = c(la_val("hl_num_combined"), benchmarks$sfl$hl_num_combined, benchmarks$piaac$hl_num_combined),
          `Literacy (L2)` = c(la_val("health_lit_pct"),  benchmarks$sfl$health_literacy, benchmarks$piaac$health_literacy),
          `Numeracy (L1)` = c(la_val("numeracy_pct"),    benchmarks$sfl$numeracy,        benchmarks$piaac$numeracy),
          `ICT (EL3)`     = c(la_val("it_lit_pct"),      benchmarks$sfl$ict_literacy,    benchmarks$piaac$ict_literacy),
          check.names     = FALSE
        )
      }

      df_long <- tidyr::pivot_longer(
        df,
        cols      = all_of(dims),
        names_to  = "Dimension",
        values_to = "Percentage"
      ) |>
        filter(is.finite(Percentage)) |>
        mutate(Dimension = factor(Dimension, levels = dims))

      color_map <- setNames(
        c(KE_PALETTE$primary, KE_PALETTE$muted, KE_PALETTE$info),
        source_levels
      )

      p <- ggplot(df_long, aes(
        x    = Dimension,
        y    = Percentage,
        fill = Source,
        text = paste0(Source, " — Low ", Dimension, ": ", Percentage, "%")
      )) +
        geom_col(position = position_dodge(width = 0.78), width = 0.72) +
        scale_fill_manual(values = color_map) +
        ylim(0, 100) +
        labs(x = NULL, y = "% Low Prevalence (Lower = Better)") +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text")
    })

    output$ordered_ranking_barchart <- renderPlotly({
      metric        <- safe_metric()
      col_name      <- resolve_la_metric_col(metric, active_mode())
      selected_name <- input$selected_la %||% "Newham"
      region_filter <- input$ranking_region_filter %||% "All England Regions"
      top_n         <- suppressWarnings(as.integer(input$ranking_top_n %||% "35"))
      if (is.na(top_n) || top_n < 5) top_n <- 35L

      bench <- get_benchmark_for_metric(metric, benchmarks)
      data  <- active_las()
      if (!identical(region_filter, "All England Regions")) {
        data <- data |> filter(region == region_filter)
      }

      data_sorted <- data |>
        mutate(Value = .data[[col_name]]) |>
        arrange(desc(Value)) |>
        head(top_n) |>
        mutate(
          la_name    = factor(la_name, levels = rev(la_name)),
          IsSelected = ifelse(as.character(la_name) == selected_name, "Selected Council", "Other Councils")
        )

      p <- ggplot(data_sorted, aes(
        x    = la_name,
        y    = Value,
        fill = IsSelected,
        text = paste0(la_name, " (", region, "): ", Value, "% low")
      )) +
        geom_col(width = 0.75) +
        coord_flip() +
        scale_fill_manual(values = c(
          "Selected Council" = KE_PALETTE$accent,
          "Other Councils"   = KE_PALETTE$primary
        )) +
        labs(
          title = paste0("Highest ", nrow(data_sorted), " Local Authorities — ", bench$label),
          x     = NULL,
          y     = bench$label
        ) +
        theme_ke(base_size = 10)

      if (is.finite(bench$sfl)) {
        p <- p + geom_hline(yintercept = bench$sfl, linetype = "dashed", color = KE_PALETTE$danger, linewidth = 0.9)
      }
      if (is.finite(bench$piaac)) {
        p <- p + geom_hline(yintercept = bench$piaac, linetype = "dotted", color = KE_PALETTE$info, linewidth = 0.9)
      }

      style_plotly(p, tooltip = "text")
    })

    ranked_table_df <- reactive({
      metric   <- safe_metric()
      m        <- active_mode()
      sv       <- active_survey()
      sort_col <- resolve_la_metric_col(metric, m)
      las_df   <- active_las()

      base_tbl <- las_df |>
        arrange(desc(.data[[sort_col]])) |>
        mutate(Rank = row_number())

      if (identical(sv, "piaac")) {
        base_tbl |>
          select(
            Rank,
            `LA Code`              = la_code,
            `Local Authority`      = la_name,
            Region                 = region,
            `Low HLN Combined (%)` = all_of(resolve_la_metric_col("hl_num_combined", m)),
            `Low Literacy L2 (%)`  = all_of(resolve_la_metric_col("health_lit_pct",  m)),
            `Low Numeracy L1 (%)`  = all_of(resolve_la_metric_col("numeracy_pct",    m)),
            `IMD Decile`           = deprivation_decile,
            `IMD Score`            = imd_score
          )
      } else {
        base_tbl |>
          select(
            Rank,
            `LA Code`              = la_code,
            `Local Authority`      = la_name,
            Region                 = region,
            `Low HLN Combined (%)` = all_of(resolve_la_metric_col("hl_num_combined", m)),
            `Low Literacy L2 (%)`  = all_of(resolve_la_metric_col("health_lit_pct",  m)),
            `Low Numeracy L1 (%)`  = all_of(resolve_la_metric_col("numeracy_pct",    m)),
            `Low ICT EL3 (%)`      = all_of(resolve_la_metric_col("it_lit_pct",      m)),
            `IMD Decile`           = deprivation_decile,
            `IMD Score`            = imd_score
          )
      }
    })

    output$la_table <- DT::renderDT({
      DT::datatable(
        ranked_table_df(),
        rownames      = FALSE,
        fillContainer = TRUE,
        selection     = "single",
        options       = list(
          pageLength = 15,
          scrollY    = "380px",
          dom        = "ftip"
        )
      )
    })

    output$download_la_csv <- downloadHandler(
      filename = function() {
        paste0("england_309_la_health_literacy_", active_survey(), "_", active_mode(), "_", Sys.Date(), ".csv")
      },
      content = function(file) {
        write.csv(ranked_table_df(), file, row.names = FALSE)
      }
    )

    observeEvent(input$la_table_rows_selected, {
      idx <- input$la_table_rows_selected
      if (length(idx) == 1) {
        tbl <- ranked_table_df()
        if (idx <= nrow(tbl)) {
          updateSelectInput(session, "selected_la", selected = tbl$`Local Authority`[idx])
        }
      }
    })
  })
}
