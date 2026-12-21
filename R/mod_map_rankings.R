# R/mod_map_rankings.R
# England Patchwork Map, Council Benchmarks, Ordered Rankings & Searchable Table
# Supports live toggle between Newham Survey Correlation Structure (IPF) and Independent Marginals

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
      width = 330,
      title = "Dataset & Map Controls",
      selectInput(
        ns("selected_la"),
        label = label_with_tooltip(
          "Select Local Authority",
          "Click any council on the map or pick one here to update KPI cards, benchmark comparisons, and ranking highlights."
        ),
        choices  = la_choices,
        selected = if ("Newham" %in% la_choices) "Newham" else la_choices[1]
      ),
      selectInput(
        ns("map_metric"),
        label = label_with_tooltip(
          "Low Literacy Outcome",
          "All metrics show estimated prevalence (%) BELOW the SfL health literacy threshold (lower = better): HLN = Low Literacy OR Low Numeracy combined; Literacy = below L2; Numeracy = below L1; ICT = below EL3."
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
          "IPF rakes the 3,072-cell Newham Residents Survey + LFS joint correlation structure onto each council's Census 2021 + IoD 2019 marginals for cell-level MRP. Independent mode evaluates aggregate LA marginals without importing Newham's correlations."
        ),
        choices = c(
          "Use Newham survey correlation structure (IPF)" = "ipf",
          "Assume independent marginals (Aggregate MRP)"  = "independent"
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
            tags$li(tags$span("GeoData Low Literacy"),   strong(paste0(benchmarks$geodata$health_literacy, "%"))),
            tags$li(tags$span("PIAAC Low Literacy"),     strong(paste0(benchmarks$piaac$health_literacy, "%")))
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
            title    = "Low ICT Literacy (Below EL3)",
            value    = textOutput(ns("kpi_ict_val"), inline = TRUE),
            tags$span(class = "small", textOutput(ns("kpi_ict_diff"), inline = TRUE)),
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
              tags$span(
                paste0("Estimated Prevalence of Low Health Literacy (", n_las, " English LAs)"),
                data_provenance_badge("census_mrp")
              ),
              toolbar(
                toolbar_input_button(
                  ns("reset_zoom"),
                  label = "England Extent",
                  icon  = bs_icon("globe-europe-africa")
                ),
                toolbar_divider(),
                info_tooltip(
                  "Computed directly by MRP from official ONS Census 2021 Topic Summaries + MHCLG IoD 2019 covariates for every English Local Authority. Green = below England mean (better); Red = above England mean (worse).",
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
                "Compares MRP-estimated prevalence of LOW literacy (lower = better) against SfL 2011 / Rowlands and PIAAC national reference benchmarks.",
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
            "Sorted from highest % low literacy (greatest need) to lowest. Dashed red line = SfL/Rowlands national benchmark; dotted blue line = PIAAC benchmark."
          ),
          card_body(
            min_height = 460,
            plotlyOutput(ns("ordered_ranking_barchart"), height = "100%")
          )
        )
      ),

      # Sub-tab 3: Searchable Data Table for all English LAs
      nav_panel(
        title = paste0("All ", n_las, " Councils (Table)"),
        value = "rankings_table",
        icon  = bs_icon("table"),
        card(
          full_screen = TRUE,
          min_height  = 520,
          class       = "mt-2",
          card_header(
            paste0("Searchable Local Authority Table — MRP % Low Literacy (", n_las, " English Councils)"),
            data_provenance_badge("census_mrp")
          ),
          DT::DTOutput(ns("la_table"))
        )
      )
    )
  )
}

mod_map_rankings_server <- function(id, spatial_data, benchmarks) {
  moduleServer(id, function(input, output, session) {
    las_df <- spatial_data$las
    sf_df  <- spatial_data$sf

    active_mode <- reactive({
      input$corr_mode %||% "ipf"
    })

    # Active England means for whichever correlation structure is selected
    eng_means <- reactive({
      m <- active_mode()
      list(
        hl_num_combined = round(mean(las_df[[resolve_la_metric_col("hl_num_combined", m)]], na.rm = TRUE), 1),
        health_lit_pct  = round(mean(las_df[[resolve_la_metric_col("health_lit_pct",  m)]], na.rm = TRUE), 1),
        numeracy_pct    = round(mean(las_df[[resolve_la_metric_col("numeracy_pct",    m)]], na.rm = TRUE), 1),
        it_lit_pct      = round(mean(las_df[[resolve_la_metric_col("it_lit_pct",      m)]], na.rm = TRUE), 1)
      )
    })

    selected_la_row <- reactive({
      req(input$selected_la)
      row <- las_df[las_df$la_name == input$selected_la, , drop = FALSE]
      if (nrow(row) == 0) row <- las_df[1, , drop = FALSE]
      row
    })

    add_metric_layer <- function(map_obj, metric, map_type, corr_mode = "ipf") {
      bench     <- get_benchmark_for_metric(metric, benchmarks)
      col_name  <- resolve_la_metric_col(metric, corr_mode)
      popup_col <- if (identical(corr_mode, "ipf")) "ipf_popup_text" else "popup_text"

      vals <- las_df[[col_name]]
      if (is.null(vals) || length(vals) == 0) vals <- las_df$hl_num_combined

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

      mode_tag <- if (identical(corr_mode, "ipf")) "IPF (Newham corr.)" else "Independent marginals"
      legend_title <- paste0(
        bench$label,
        "<br><span style='font-weight:400;font-size:0.85em;'>Green = better &middot; Red = worse<br>England mean: ",
        round(center_mean, 1), "% (", mode_tag, ")</span>"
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
            layerId = sf_df$la_name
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
            layerId     = ~la_name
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

    output$england_map <- renderLeaflet({
      init_metric <- isolate(input$map_metric) %||% "hl_num_combined"
      init_type   <- isolate(input$map_type)   %||% "choropleth"
      init_mode   <- isolate(input$corr_mode)  %||% "ipf"

      leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
        addTiles() |>
        setView(lat = 52.8, lng = -1.5, zoom = 6) |>
        add_metric_layer(metric = init_metric, map_type = init_type, corr_mode = init_mode)
    })

    # Smooth in-place updates via leafletProxy when metric, layer, or correlation structure changes
    observeEvent(list(input$map_metric, input$map_type, input$corr_mode), {
      metric   <- input$map_metric %||% "hl_num_combined"
      map_type <- input$map_type   %||% "choropleth"
      mode     <- input$corr_mode  %||% "ipf"

      leafletProxy("england_map", session = session) |>
        clearShapes() |>
        clearMarkers() |>
        clearControls() |>
        add_metric_layer(metric = metric, map_type = map_type, corr_mode = mode)
    }, ignoreInit = TRUE)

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

    output$kpi_ict_val   <- renderText(paste0(la_val("it_lit_pct"), "%"))
    output$kpi_ict_diff  <- renderText(fmt_vs_mean(la_val("it_lit_pct"), eng_means()$it_lit_pct))

    output$la_bench_title <- renderText(paste(selected_la_row()$la_name, "— % Low Literacy vs Benchmarks"))
    output$la_meta_footer <- renderText({
      la <- selected_la_row()
      mode_txt <- if (identical(active_mode(), "ipf")) "IPF (Newham survey corr.)" else "Independent marginals"
      paste0("Region: ", la$region, " | IMD Decile: ", la$deprivation_decile, "/10 | ", mode_txt)
    })

    output$la_benchmark_bar <- renderPlotly({
      la <- selected_la_row()
      source_levels <- c(la$la_name, "SfL National", "PIAAC National")

      df <- data.frame(
        Source = factor(source_levels, levels = source_levels),
        `HLN Combined`  = c(la_val("hl_num_combined"), benchmarks$sfl$hl_num_combined, benchmarks$piaac$hl_num_combined),
        `Literacy (L2)` = c(la_val("health_lit_pct"),  benchmarks$sfl$health_literacy, benchmarks$piaac$health_literacy),
        `Numeracy (L1)` = c(la_val("numeracy_pct"),    benchmarks$sfl$numeracy,        benchmarks$piaac$numeracy),
        `ICT (EL3)`     = c(la_val("it_lit_pct"),      benchmarks$sfl$ict_literacy,    benchmarks$piaac$ict_literacy),
        check.names     = FALSE
      )

      df_long <- tidyr::pivot_longer(
        df,
        cols      = c("HLN Combined", "Literacy (L2)", "Numeracy (L1)", "ICT (EL3)"),
        names_to  = "Dimension",
        values_to = "Percentage"
      ) |>
        mutate(Dimension = factor(Dimension, levels = c("HLN Combined", "Literacy (L2)", "Numeracy (L1)", "ICT (EL3)")))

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
      metric        <- input$map_metric %||% "hl_num_combined"
      col_name      <- resolve_la_metric_col(metric, active_mode())
      selected_name <- input$selected_la %||% "Newham"
      region_filter <- input$ranking_region_filter %||% "All England Regions"
      top_n         <- suppressWarnings(as.integer(input$ranking_top_n %||% "35"))
      if (is.na(top_n) || top_n < 5) top_n <- 35L

      bench <- get_benchmark_for_metric(metric, benchmarks)

      data <- las_df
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
        geom_hline(yintercept = bench$sfl,   linetype = "dashed", color = KE_PALETTE$danger, linewidth = 0.9) +
        geom_hline(yintercept = bench$piaac, linetype = "dotted", color = KE_PALETTE$info,   linewidth = 0.9) +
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

      style_plotly(p, tooltip = "text")
    })

    output$la_table <- DT::renderDT({
      metric   <- input$map_metric %||% "hl_num_combined"
      m        <- active_mode()
      sort_col <- resolve_la_metric_col(metric, m)

      tbl <- las_df |>
        arrange(desc(.data[[sort_col]])) |>
        mutate(Rank = row_number()) |>
        select(
          Rank,
          `Local Authority`      = la_name,
          Region                 = region,
          `Low HLN Combined (%)` = all_of(resolve_la_metric_col("hl_num_combined", m)),
          `Low Literacy L2 (%)`  = all_of(resolve_la_metric_col("health_lit_pct",  m)),
          `Low Numeracy L1 (%)`  = all_of(resolve_la_metric_col("numeracy_pct",    m)),
          `Low ICT EL3 (%)`      = all_of(resolve_la_metric_col("it_lit_pct",      m)),
          `IMD Decile`           = deprivation_decile
        )

      DT::datatable(
        tbl,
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

    observeEvent(input$la_table_rows_selected, {
      idx <- input$la_table_rows_selected
      if (length(idx) == 1) {
        sort_col <- resolve_la_metric_col(input$map_metric %||% "hl_num_combined", active_mode())
        ordered_names <- las_df |> arrange(desc(.data[[sort_col]])) |> pull(la_name)
        if (idx <= length(ordered_names)) {
          updateSelectInput(session, "selected_la", selected = ordered_names[idx])
        }
      }
    })
  })
}
