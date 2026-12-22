# R/mod_custom_profile.R
# Custom Local Population Profile Builder Module
# All 11 Study Covariates + Load Any Council Baseline (e.g., Camden) + Local Survey Upload
# + Training Survey Toggle (SfL 2011 vs OECD PIAAC 2023) + IPF / Cell-Level Independent Toggle

library(shiny)
library(bslib)
library(bsicons)
library(ggplot2)
library(plotly)

mod_custom_profile_ui <- function(id, las = NULL) {
  ns <- NS(id)
  d  <- get_default_profiles()$newham
  la_choices <- if (!is.null(las)) sort(unique(las$la_name)) else c("Newham")

  layout_sidebar(
    fillable = TRUE,
    sidebar = sidebar(
      width = 365,
      title = "Local Demographic Profile (11 Covariates)",
      tags$p(
        class = "small text-muted mb-2",
        "Load any English council, adjust covariates manually, or upload an anonymized local resident survey. Predictions report % LOW literacy (lower = better)."
      ),
      radioButtons(
        ns("survey_source"),
        label = label_with_tooltip(
          "Training Survey (Stan MCMC)",
          "SfL 2011 uses all 11 covariates and predicts all 4 outcomes. OECD PIAAC 2023 uses its 6 directly observed covariates (sex, age, UK born, English first language, qualification, working status) for HLN, Literacy L2, and Numeracy L1."
        ),
        choices = c(
          "Skills for Life 2011 (11 covariates)" = "sfl",
          "OECD PIAAC 2023 (6 covariates)"       = "piaac"
        ),
        selected = "sfl"
      ),
      radioButtons(
        ns("corr_mode"),
        label = label_with_tooltip(
          "Covariate Joint Structure",
          "IPF rakes the 3,072-cell Newham Residents Survey (or your uploaded survey) correlation structure to match your marginals. Independent mode uses exact cell-level product weights w_c = prod_k p_k across all 3,072 cells."
        ),
        choices = c(
          "Use Newham survey correlation structure (IPF)"  = "ipf",
          "Assume independent marginals (Cell-Level MRP)"  = "independent"
        ),
        selected = "ipf"
      ),
      # Quick Council Preset Loader (e.g., Camden, Newham, Birmingham)
      tags$div(
        class = "p-2 bg-body-tertiary rounded border mb-2",
        tags$div(class = "fw-semibold small mb-1", bs_icon("building", class = "me-1"), "Load Any Council Baseline (Census 2021)"),
        div(
          class = "d-flex gap-2 align-items-end",
          div(
            class = "flex-grow-1",
            selectInput(
              ns("preset_la_select"),
              label    = NULL,
              choices  = la_choices,
              selected = if ("Camden" %in% la_choices) "Camden" else la_choices[1],
              width    = "100%"
            )
          ),
          actionButton(
            ns("load_la_btn"),
            "Load",
            icon  = bs_icon("download"),
            class = "btn-primary btn-sm mb-3"
          )
        ),
        layout_column_wrap(
          width = 1 / 2,
          fill  = FALSE,
          gap   = "0.4rem",
          actionButton(
            ns("preset_newham"),
            "Newham",
            icon  = bs_icon("arrow-counterclockwise"),
            class = "btn-outline-primary btn-sm"
          ),
          actionButton(
            ns("preset_england"),
            "England Mean",
            icon  = bs_icon("geo-alt"),
            class = "btn-outline-secondary btn-sm"
          )
        )
      ),
      accordion(
        id       = ns("profile_acc"),
        open     = FALSE,
        multiple = TRUE,

        # 0. Upload Local Resident Survey Microdata (CSV / Excel)
        accordion_panel(
          title = "Upload Local Survey Data (CSV / Excel)",
          icon  = bs_icon("cloud-upload"),
          tags$p(
            class = "small text-muted mb-2",
            "Upload anonymized respondent-level survey microdata (e.g., a local Residents Survey). Missing covariates are filled from the fallback council's ONS Census 2021 + IoD 2019 marginals."
          ),
          selectInput(
            ns("fallback_la"),
            "Fallback LA (for missing columns):",
            choices  = la_choices,
            selected = if ("Newham" %in% la_choices) "Newham" else la_choices[1]
          ),
          fileInput(
            ns("survey_file"),
            "Anonymized Survey File (.csv / .xlsx):",
            accept      = c(".csv", ".xlsx", ".xls"),
            placeholder = "No file selected"
          ),
          downloadButton(
            ns("download_template"),
            "Download CSV Template",
            class = "btn-outline-secondary btn-sm w-100 mb-2"
          ),
          uiOutput(ns("upload_status")),
          tags$p(
            class = "small text-muted mb-0 mt-1",
            bs_icon("shield-lock", class = "me-1"),
            "Processed in-memory for this session only; never stored."
          )
        ),

        # 1. Demographics (sex, age, ethnicity)
        accordion_panel(
          title = "Demographics (Sex, Age, Ethnicity)",
          icon  = bs_icon("people"),
          sliderInput(ns("pct_female"),     "Female (%):",       0, 100, d$pct_female,     step = 1, post = "%"),
          sliderInput(ns("pct_age_45plus"), "Aged 45+ (%):",     0, 100, d$pct_age_45plus, step = 1, post = "%"),
          sliderInput(ns("pct_white"),      "White (% vs BME):", 0, 100, d$pct_white,      step = 1, post = "%")
        ),

        # 2. Language & Background (uk_born, english_lang)
        accordion_panel(
          title = "Language & Background",
          icon  = bs_icon("translate"),
          sliderInput(ns("pct_uk_born"),      "UK Born (%):",                0, 100, d$pct_uk_born,      step = 1, post = "%"),
          sliderInput(ns("pct_english_lang"), "English First Language (%):", 0, 100, d$pct_english_lang, step = 1, post = "%")
        ),

        # 3. Education & Employment (qualification, workingstatus, job_status)
        accordion_panel(
          title = "Education & Employment",
          icon  = bs_icon("mortarboard"),
          sliderInput(ns("pct_qual_high"), "Qualification >= Level 2 (%):", 0, 100, d$pct_qual_high, step = 1, post = "%"),
          sliderInput(ns("pct_working"),   "Currently Working (%):",        0, 100, d$pct_working,   step = 1, post = "%"),
          hr(class = "my-2"),
          tags$div(class = "fw-semibold small mb-1", "Occupational Grade (%)"),
          uiOutput(ns("job_sum_badge")),
          sliderInput(ns("job_higher"), "Higher Managerial / Prof:", 0, 100, unname(d$job_pct["higher"]),       step = 2, post = "%"),
          sliderInput(ns("job_interm"), "Intermediate:",             0, 100, unname(d$job_pct["intermediate"]), step = 2, post = "%"),
          sliderInput(ns("job_lower"),  "Lower / Routine:",          0, 100, unname(d$job_pct["lower"]),        step = 2, post = "%"),
          sliderInput(ns("job_other"),  "Other / Inactive:",         0, 100, unname(d$job_pct["other"]),        step = 2, post = "%")
        ),

        # 4. Income, Housing & Deprivation (own_home, gross_income, imd)
        accordion_panel(
          title = "Income, Housing & IMD",
          icon  = bs_icon("house-door"),
          sliderInput(ns("pct_own_home"), "Homeowner (%):", 0, 100, d$pct_own_home, step = 1, post = "%"),
          hr(class = "my-2"),
          tags$div(class = "fw-semibold small mb-1", "Gross Household Income (%)"),
          uiOutput(ns("income_sum_badge")),
          sliderInput(ns("inc_low"),   "< £10,000:",       0, 100, unname(d$income_pct["low"]),   step = 2, post = "%"),
          sliderInput(ns("inc_high"),  ">= £10,000:",      0, 100, unname(d$income_pct["high"]),  step = 2, post = "%"),
          sliderInput(ns("inc_other"), "Other / Refused:", 0, 100, unname(d$income_pct["other"]), step = 2, post = "%"),
          hr(class = "my-2"),
          sliderInput(
            ns("dep_decile"),
            label = label_with_tooltip(
              "IMD Deprivation Decile",
              "Index of Multiple Deprivation decile from 1 (most deprived 10% of England) to 10 (least deprived 10%). Loading a specific council also preserves its exact IoD 2019 IMD score."
            ),
            min = 1, max = 10, value = d$dep_decile, step = 1
          )
        )
      )
    ),

    # Top KPI Value Boxes — all 4 % LOW metrics with exact Bayesian 95% CrI
    layout_column_wrap(
      width = 1 / 4,
      fill  = FALSE,
      value_box(
        title    = "Low HL & Numeracy (HLN)",
        value    = textOutput(ns("kpi_hln"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("cri_hln"), inline = TRUE)),
        showcase = bs_icon("layers"),
        theme    = "primary"
      ),
      value_box(
        title    = "Low Literacy (Below L2)",
        value    = textOutput(ns("kpi_hl"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("cri_hl"), inline = TRUE)),
        showcase = bs_icon("clipboard2-pulse"),
        theme    = "info"
      ),
      value_box(
        title    = "Low Numeracy (Below L1)",
        value    = textOutput(ns("kpi_num"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("cri_num"), inline = TRUE)),
        showcase = bs_icon("calculator"),
        theme    = "success"
      ),
      value_box(
        title    = "Low ICT (Below EL3)",
        value    = textOutput(ns("kpi_ict"), inline = TRUE),
        tags$span(class = "small", textOutput(ns("cri_ict"), inline = TRUE)),
        showcase = bs_icon("laptop"),
        theme    = "secondary"
      )
    ),

    # Two responsive full-screen visualization cards
    layout_columns(
      col_widths = breakpoints(md = c(12, 12), lg = c(5, 7)),
      card(
        full_screen = TRUE,
        min_height  = 380,
        card_header(
          uiOutput(ns("pred_card_header"), inline = TRUE),
          info_tooltip(
            "Predictions evaluated directly across 400 real Bayesian Stan HMC/NUTS posterior draws. Switch between SfL 2011 (11 covariates) and OECD PIAAC 2023 (6 observed covariates), or toggle IPF vs Independent cell-level MRP.",
            title = "About Stan MRP predictions"
          )
        ),
        plotlyOutput(ns("custom_dimensions_chart"), height = "100%"),
        card_footer(
          class = "text-muted small",
          textOutput(ns("seed_footer"), inline = TRUE)
        )
      ),
      card(
        full_screen = TRUE,
        min_height  = 380,
        card_header(
          "11-Covariate Profile Composition",
          info_tooltip(
            "Displays active shares across all 11 study covariates (binary shares + normalized occupation/income shares and IMD decile). Under PIAAC 2023, the 6 directly observed covariates drive predictions.",
            title = "About profile composition"
          )
        ),
        plotlyOutput(ns("custom_profile_composition"), height = "100%")
      )
    )
  )
}

mod_custom_profile_server <- function(id, las = NULL, benchmarks, newham_seed = NULL, stan_bundle = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    default_profs  <- get_default_profiles()
    uploaded_state <- reactiveVal(NULL)
    # Track exact IMD score & preset label when a specific LA is loaded (cleared if user moves dep_decile)
    preset_meta <- reactiveVal(list(label = "Newham (Census 2021)", imd_score = default_profs$newham$imd_score, dep_decile = default_profs$newham$dep_decile))

    apply_preset <- function(p, label = "Custom Profile") {
      preset_meta(list(
        label      = label,
        imd_score  = p$imd_score,
        dep_decile = round(p$dep_decile)
      ))
      updateSliderInput(session, "pct_female",       value = round(p$pct_female))
      updateSliderInput(session, "pct_age_45plus",   value = round(p$pct_age_45plus))
      updateSliderInput(session, "pct_white",        value = round(p$pct_white))
      updateSliderInput(session, "pct_uk_born",      value = round(p$pct_uk_born))
      updateSliderInput(session, "pct_english_lang", value = round(p$pct_english_lang))
      updateSliderInput(session, "pct_qual_high",    value = round(p$pct_qual_high))
      updateSliderInput(session, "pct_working",      value = round(p$pct_working))
      updateSliderInput(session, "job_higher",       value = round(unname(p$job_pct["higher"])))
      updateSliderInput(session, "job_interm",       value = round(unname(p$job_pct["intermediate"])))
      updateSliderInput(session, "job_lower",        value = round(unname(p$job_pct["lower"])))
      updateSliderInput(session, "job_other",        value = round(unname(p$job_pct["other"])))
      updateSliderInput(session, "pct_own_home",     value = round(p$pct_own_home))
      updateSliderInput(session, "inc_low",          value = round(unname(p$income_pct["low"])))
      updateSliderInput(session, "inc_high",         value = round(unname(p$income_pct["high"])))
      updateSliderInput(session, "inc_other",        value = round(unname(p$income_pct["other"])))
      updateSliderInput(session, "dep_decile",       value = round(p$dep_decile))
    }

    observeEvent(input$load_la_btn, {
      req(!is.null(las), input$preset_la_select)
      row <- las[las$la_name == input$preset_la_select, , drop = FALSE]
      if (nrow(row) > 0) {
        uploaded_state(NULL)
        apply_preset(extract_la_profile(row), label = paste0(row$la_name[1], " (Census 2021)"))
      }
    })

    observeEvent(input$preset_newham, {
      uploaded_state(NULL)
      apply_preset(default_profs$newham, label = "Newham (Census 2021)")
    })

    observeEvent(input$preset_england, {
      uploaded_state(NULL)
      apply_preset(default_profs$england, label = "England Mean (Census 2021)")
    })

    output$download_template <- downloadHandler(
      filename = function() "local_resident_survey_template.csv",
      content  = function(file) {
        write.csv(generate_survey_template_df(30L), file, row.names = FALSE)
      }
    )

    observeEvent(input$survey_file, {
      req(input$survey_file$datapath)

      fallback_prof <- default_profs$newham
      if (!is.null(las) && !is.null(input$fallback_la)) {
        row <- las[las$la_name == input$fallback_la, , drop = FALSE]
        if (nrow(row) > 0) fallback_prof <- extract_la_profile(row)
      }

      parsed <- parse_uploaded_survey(
        file_path        = input$survey_file$datapath,
        fallback_profile = fallback_prof,
        base_seed        = newham_seed
      )
      uploaded_state(parsed)

      if (isTRUE(parsed$ok)) {
        apply_preset(parsed$profile, label = paste0("Uploaded Survey (n = ", parsed$n_rows, ")"))
      }
    })

    observeEvent(input$clear_upload, {
      uploaded_state(NULL)
      apply_preset(default_profs$newham, label = "Newham (Census 2021)")
    })

    output$upload_status <- renderUI({
      st <- uploaded_state()
      if (is.null(st)) return(NULL)

      if (!isTRUE(st$ok)) {
        return(div(class = "alert alert-danger py-2 px-2 small mb-1", bs_icon("exclamation-triangle", class = "me-1"), st$error))
      }

      fb_txt <- if (length(st$fallback_vars) > 0) {
        paste0(" Census fallback used for: ", paste(st$fallback_vars, collapse = ", "), ".")
      } else {
        " All 11 covariates supplied."
      }
      seed_txt <- if (isTRUE(st$seed_used_uploaded)) {
        paste0(" Empirical correlation seed built from ", st$n_complete_seed, " complete rows.")
      } else {
        paste0(" Complete rows (", st$n_complete_seed, ") below threshold — uploaded marginals applied with Newham correlation seed.")
      }

      tagList(
        div(
          class = "alert alert-success py-2 px-2 small mb-2",
          bs_icon("check-circle", class = "me-1"),
          strong(paste0("Loaded ", st$n_rows, " respondents")),
          paste0(" (", length(st$detected_vars), "/11 covariates).", fb_txt, seed_txt)
        ),
        actionButton(
          ns("clear_upload"),
          "Clear Uploaded Survey",
          icon  = bs_icon("x-circle"),
          class = "btn-outline-danger btn-sm w-100 mb-1"
        )
      )
    })

    active_survey <- reactive({
      sv <- input$survey_source %||% "sfl"
      if (identical(sv, "piaac") && !is.null(newham_seed$piaac_cells)) "piaac" else "sfl"
    })

    active_corr_mode <- reactive({
      input$corr_mode %||% "ipf"
    })

    profile_inputs <- reactive({
      d  <- default_profs$newham
      pm <- preset_meta()
      cur_dep <- input$dep_decile %||% d$dep_decile
      # Keep exact LA imd_score if decile hasn't been manually moved away from loaded preset
      exact_imd <- if (!is.null(pm$imd_score) && isTRUE(all.equal(as.numeric(cur_dep), as.numeric(pm$dep_decile)))) {
        pm$imd_score
      } else {
        NULL
      }

      list(
        pct_female       = input$pct_female       %||% d$pct_female,
        pct_age_45plus   = input$pct_age_45plus   %||% d$pct_age_45plus,
        pct_white        = input$pct_white        %||% d$pct_white,
        pct_uk_born      = input$pct_uk_born      %||% d$pct_uk_born,
        pct_english_lang = input$pct_english_lang %||% d$pct_english_lang,
        pct_qual_high    = input$pct_qual_high    %||% d$pct_qual_high,
        pct_working      = input$pct_working      %||% d$pct_working,
        job_pct = c(
          higher       = input$job_higher %||% unname(d$job_pct["higher"]),
          intermediate = input$job_interm %||% unname(d$job_pct["intermediate"]),
          lower        = input$job_lower  %||% unname(d$job_pct["lower"]),
          other        = input$job_other  %||% unname(d$job_pct["other"])
        ),
        income_pct = c(
          low   = input$inc_low   %||% unname(d$income_pct["low"]),
          high  = input$inc_high  %||% unname(d$income_pct["high"]),
          other = input$inc_other %||% unname(d$income_pct["other"])
        ),
        pct_own_home = input$pct_own_home %||% d$pct_own_home,
        dep_decile   = cur_dep,
        imd_score    = exact_imd
      )
    })

    active_seed <- reactive({
      st <- uploaded_state()
      if (!is.null(st) && isTRUE(st$ok) && !is.null(st$local_seed)) st$local_seed else newham_seed
    })

    custom_pred <- reactive({
      prof <- profile_inputs()
      seed <- active_seed()
      sv   <- active_survey()
      mode <- active_corr_mode()
      if (!is.null(seed)) {
        predict_profile_ipf(prof, seed, survey = sv, corr_mode = mode)
      } else {
        predict_profile_11(prof, stan_bundle = stan_bundle, survey = sv)
      }
    })

    sum_badge <- function(total, group_label) {
      if (isTRUE(all.equal(total, 100))) {
        tags$div(class = "small text-success mb-2", bs_icon("check-circle", class = "me-1"), paste0(group_label, " sum: 100%"))
      } else if (total <= 0) {
        tags$div(class = "small text-danger mb-2", bs_icon("exclamation-circle", class = "me-1"), paste0(group_label, " sum is 0% (using default weights)"))
      } else {
        tags$div(class = "small text-warning-emphasis mb-2", bs_icon("info-circle", class = "me-1"), paste0("Raw sum: ", total, "% (auto-normalized to 100%)"))
      }
    }

    output$job_sum_badge    <- renderUI(sum_badge(custom_pred()$profile_summary$job_sum, "Occupation"))
    output$income_sum_badge <- renderUI(sum_badge(custom_pred()$profile_summary$income_sum, "Income"))

    output$pred_card_header <- renderUI({
      sv <- active_survey()
      badge <- if (identical(sv, "piaac")) data_provenance_badge("piaac_mrp") else data_provenance_badge("census_mrp")
      tags$span("Predicted % Low Literacy (Lower = Better)", badge)
    })

    fmt_cri <- function(bounds) {
      if (is.null(bounds) || length(bounds) != 2 || any(is.na(bounds))) return("Not in PIAAC 2023")
      paste0("95% CrI: [", bounds[1], "%, ", bounds[2], "%]")
    }

    output$kpi_hln <- renderText(paste0(custom_pred()$hln_combined, "%"))
    output$kpi_hl  <- renderText(paste0(custom_pred()$health_literacy, "%"))
    output$kpi_num <- renderText(paste0(custom_pred()$numeracy, "%"))
    output$kpi_ict <- renderText({
      v <- custom_pred()$ict_literacy
      if (is.na(v)) "N/A" else paste0(v, "%")
    })

    output$cri_hln <- renderText(fmt_cri(custom_pred()$cri$hln_combined))
    output$cri_hl  <- renderText(fmt_cri(custom_pred()$cri$health_literacy))
    output$cri_num <- renderText(fmt_cri(custom_pred()$cri$numeracy))
    output$cri_ict <- renderText(fmt_cri(custom_pred()$cri$ict_literacy))

    output$seed_footer <- renderText({
      res    <- custom_pred()
      sv_txt <- if (identical(active_survey(), "piaac")) "PIAAC 2023 (6 observed covariates)" else "SfL 2011 (11 covariates)"
      pm     <- preset_meta()
      if (!is.null(res$ipf_meta) && identical(res$ipf_meta$corr_mode, "ipf")) {
        paste0(
          "Baseline: ", pm$label, " | ", sv_txt, " | Cell-level IPF MRP (",
          res$ipf_meta$iterations, " iters) · Seed: ", res$ipf_meta$seed
        )
      } else {
        paste0("Baseline: ", pm$label, " | ", sv_txt, " | Cell-level Independent MRP (3,072 product cells)")
      }
    })

    output$custom_dimensions_chart <- renderPlotly({
      res <- custom_pred()
      sv  <- active_survey()
      ref_bench <- if (identical(sv, "piaac")) benchmarks$piaac else benchmarks$sfl
      ref_lbl   <- if (identical(sv, "piaac")) "PIAAC 2023 England" else "SfL 2011 England"

      if (identical(sv, "piaac")) {
        dims <- c("Low HLN\n(Combined)", "Low Literacy\n(Below L2)", "Low Numeracy\n(Below L1)")
        df <- data.frame(
          Dimension  = factor(dims, levels = dims),
          Percentage = c(res$hln_combined, res$health_literacy, res$numeracy),
          RefBench   = c(ref_bench$hl_num_combined, ref_bench$health_literacy, ref_bench$numeracy)
        )
        pal_vals <- setNames(c(KE_PALETTE$primary, KE_PALETTE$info, KE_PALETTE$success), dims)
      } else {
        dims <- c("Low HLN\n(Combined)", "Low Literacy\n(Below L2)", "Low Numeracy\n(Below L1)", "Low ICT\n(Below EL3)")
        df <- data.frame(
          Dimension  = factor(dims, levels = dims),
          Percentage = c(res$hln_combined, res$health_literacy, res$numeracy, res$ict_literacy),
          RefBench   = c(ref_bench$hl_num_combined, ref_bench$health_literacy, ref_bench$numeracy, ref_bench$ict_literacy)
        )
        pal_vals <- setNames(c(KE_PALETTE$primary, KE_PALETTE$info, KE_PALETTE$success, KE_PALETTE$secondary), dims)
      }

      p <- ggplot(df, aes(
        x    = Dimension,
        y    = Percentage,
        fill = Dimension,
        text = paste0(gsub("\n", " ", Dimension), ": ", Percentage, "% (", ref_lbl, ": ", RefBench, "%)")
      )) +
        geom_col(width = 0.58) +
        geom_point(aes(y = RefBench), color = KE_PALETTE$danger, size = 3, shape = 18) +
        ylim(0, 100) +
        scale_fill_manual(values = pal_vals) +
        labs(
          title = paste0("% Low Prevalence (Red Diamonds = ", ref_lbl, ")"),
          x     = NULL,
          y     = "% Below Threshold (Lower = Better)"
        ) +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text", show_legend = FALSE)
    })

    output$custom_profile_composition <- renderPlotly({
      ps <- custom_pred()$profile_summary

      labels <- c(
        "Female (Sex)",
        "Aged 45+ (Age)",
        "White (Ethnicity)",
        "UK Born",
        "English First Language",
        "Qualification >= Level 2",
        "Currently Working",
        "Higher Occupation Grade",
        "Lower Occupation Grade",
        "Income >= £10,000",
        "Homeowner",
        "IMD Decile (x10 scale)"
      )

      vals <- round(c(
        ps$p_female * 100,
        ps$p_age45 * 100,
        ps$p_white * 100,
        ps$p_uk_born * 100,
        ps$p_english * 100,
        ps$p_qual * 100,
        ps$p_working * 100,
        ps$w_job[["higher"]] * 100,
        ps$w_job[["lower"]] * 100,
        ps$w_income[["high"]] * 100,
        ps$p_own_home * 100,
        ps$dep_decile * 10
      ), 1)

      cats <- c(
        rep("Demographics", 3),
        rep("Language & Background", 2),
        rep("Education & Work", 4),
        rep("Income, Housing & IMD", 3)
      )

      df <- data.frame(
        Covariate  = factor(labels, levels = rev(labels)),
        Percentage = vals,
        Group      = factor(cats, levels = c(
          "Demographics", "Language & Background", "Education & Work", "Income, Housing & IMD"
        ))
      )

      p <- ggplot(df, aes(
        x    = Covariate,
        y    = Percentage,
        fill = Group,
        text = ifelse(
          Covariate == "IMD Decile (x10 scale)",
          paste0("IMD Decile: ", ps$dep_decile, "/10 (Score: ", round(ps$imd_score10 * 10, 1), ")"),
          paste0(Covariate, ": ", Percentage, "%")
        )
      )) +
        geom_col(width = 0.72) +
        coord_flip() +
        ylim(0, 100) +
        scale_fill_manual(values = c(
          "Demographics"          = KE_PALETTE$primary,
          "Language & Background" = KE_PALETTE$secondary,
          "Education & Work"      = KE_PALETTE$info,
          "Income, Housing & IMD" = KE_PALETTE$success
        )) +
        labs(
          title = "Active Shares Across All 11 Covariates",
          x     = NULL,
          y     = "Share (%) / IMD x10"
        ) +
        theme_ke(base_size = 10)

      style_plotly(p, tooltip = "text")
    })

    list(
      prediction  = custom_pred,
      inputs      = profile_inputs,
      active_seed = active_seed,
      corr_mode   = active_corr_mode,
      survey      = active_survey
    )
  })
}
