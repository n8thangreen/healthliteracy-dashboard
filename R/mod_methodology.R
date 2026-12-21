# R/mod_methodology.R
# Methodology, Outcome Definitions, Data Provenance, and Project Documentation Module

library(shiny)
library(bslib)
library(bsicons)

mod_methodology_ui <- function(id) {
  ns <- NS(id)

  layout_columns(
    col_widths = breakpoints(sm = 12, lg = c(-1, 10, -1)),
    card(
      card_header(
        bs_icon("book", class = "me-2"),
        "Multilevel Regression and Post-Stratification (MRP) Methodology"
      ),
      card_body(
        fillable = FALSE,
        p("Multilevel Regression and Post-Stratification (MRP) combines hierarchical Bayesian logistic regression (fitted to the ONS Skills for Life 2011 survey) with local census and resident survey post-stratification weights to estimate small-area prevalence of ", strong("low health literacy"), "."),

        h5(class = "mt-3", "1. Outcome Definitions & Polarity (Consistent with Rowlands et al. 2015 & NHS England GeoData)"),
        p("Following Rowlands et al. (2015) and Green & Hawkings (BMC Public Health), all dashboard metrics express the ", strong("percentage of adults below the health literacy competency threshold"), " (lower % = better health literacy):"),
        tags$ul(
          tags$li(strong("Low Health Literacy: "), "Below Skills for Life ", tags$code("Level 2 (L2)"), "."),
          tags$li(strong("Low Numeracy: "), "Below Skills for Life ", tags$code("Level 1 (L1)"), "."),
          tags$li(strong("Low ICT Literacy: "), "Below Skills for Life ", tags$code("Entry Level 3 (EL3)"), "."),
          tags$li(strong("Low Health Literacy & Numeracy Combined (HLN): "), "Probability union ", tags$code("P(Low Lit U Low Num)"), " accounting for positive correlation between low literacy and low numeracy.")
        ),

        h5(class = "mt-3", "2. Logistic Multilevel Regression & Post-Stratification"),
        tags$pre(
          class = "bg-body-tertiary p-3 rounded border",
          tags$code("P(low_hl_i = 1) = logit^-1( beta_0 + sum_x beta_x[gamma_x[i]] + u_IMD[j] )\npi_mrp = sum_c ( w_c * pi_c )")
        ),
        p("where ", tags$code("w_c"), " is the population share of covariate cell ", tags$code("c"), " across the 11 socio-demographic covariates (sex, age, ethnicity, UK born, English first language, qualification, working status, occupational grade, gross income, home ownership, and IMD)."),

        h5(class = "mt-3", "3. Iterative Proportional Fitting (IPF) & Local Resident Survey Upload"),
        p("Because national Census tables publish marginal distributions per Local Authority rather than full 11-way individual microdata, the app supports ", strong("Deming–Stephan Iterative Proportional Fitting (raking)"), ". When ", tags$em("Use Newham survey correlation structure (IPF)"), " is selected, the 3,072-cell 10-way joint correlation structure from Newham's study data (", tags$code("mrp_data"), ") is raked onto each Local Authority's exact ONS Census 2021 + IoD 2019 marginals so cell-level post-stratification ", tags$code("sum_c w*_c * pi_c"), " and cell-level MRP-ATEs can be computed as-if individual-level data were observed."),
        p("Local authorities can also upload their own ", strong("anonymized resident survey"), " (CSV or Excel) in the Custom Profile Builder. The app extracts empirical weighted marginals and local covariate correlations, fills any missing columns from that LA's Census 2021 + IoD 2019 data, and runs IPF strictly in session memory without storing uploaded files."),

        h5(class = "mt-3", "4. Average Marginal Effects (MRP-ATE) & Counterfactual Policy Simulations"),
        p("Negative MRP-ATE values indicate an ", strong("improvement"), " (a reduction in the probability of low health literacy), and positive values indicate a worsening. All credible intervals, Rankograms, and SUCRA rankings are computed directly across 250 real Stan MCMC posterior draws — with zero hardcoded standard-error multipliers."),
        p("The Policy Intervention Simulator performs ", strong("true counterfactual covariate-shift MRP"), ": rather than applying arbitrary effect-size multipliers, it shifts the area's actual eligible subgroup share (e.g., residents with ", tags$code("<=Level 1"), " qualifications, non-English first language, lower-grade occupations, or housing/IMD deprivation) and re-evaluates all 250 Stan posterior draws to obtain exact population ATEs and 95% credible intervals."),

        hr(),

        h5("Data Provenance & Transparency (Zero Hardcoded Model Parameters)"),
        div(
          class = "alert alert-light border",
          tags$ul(
            class = "mb-0",
            tags$li(
              strong("Fitted SfL 2011 Posterior Draws ("), tags$code("inst/stan_posterior_draws.rds"), strong("): "),
              "250 posterior draws per outcome fitted directly to the rim-weighted ONS Skills for Life 2011 microdata (", tags$code("n = 5,818"), " Literacy L2; ", tags$code("n = 5,816"), " Numeracy L1; ", tags$code("n = 2,274"), " ICT EL3) from ", tags$code("n8thangreen/healthliteracy"), ", aligning ", tags$code("IMDSCOREB4"), " 10-point IMD score bands with official MHCLG IoD 2019 Local Authority IMD scores and using the empirical SfL Literacy–Numeracy correlation (", tags$code("rho = 0.4398"), ")."
            ),
            tags$li(
              strong("UCL / Newham Council Study Data ("), tags$code("data/healthliteracy_data.rda"), strong("): "),
              "Provides the 3,072-cell Newham Residents Survey + LFS covariate joint correlation seed (", tags$code("mrp_data"), ") for IPF raking and raw 20-draw Stan ICT posterior draws (", tags$code("strat_ame_data"), ")."
            ),
            tags$li(
              strong("England-Wide 309 Local Authority Map (ONS Census 2021 + IoD 2019): "),
              "Every Local Authority estimate is calculated directly by passing official ONS Census 2021 Topic Summaries (TS004, TS007A, TS008, TS021, TS024, TS054, TS062, TS066, TS067) and MHCLG English Indices of Deprivation 2019 (File 10 IMD & Income summaries, mapped onto ONS December 2021 LAD boundaries) through the real Stan MCMC MRP engine — never copying GeoData values."
            ),
            tags$li(
              strong("National Benchmarks ("), tags$code("inst/benchmarks.csv"), strong("): "),
              "External reference values loaded directly from CSV: rim-weighted Skills for Life 2011 microdata (Low Literacy 43.4%, Low Numeracy 49.1%, Low HLN 59.9%, Low ICT 9.4%), University of Southampton / NHS England GeoData England means, and mapped OECD PIAAC benchmarks."
            )
          )
        ),

        hr(),

        h5("Project Documentation & External Resources"),
        tags$ul(
          class = "ke-doc-list",
          tags$li(
            bs_icon("file-earmark-pdf", class = "me-1 text-danger"),
            tags$a(
              href   = "docs/Health_Literacy___BMC_Public_Health.pdf",
              target = "_blank",
              "Green & Hawkings — Estimating the Determinants of Health Literacy in Newham (BMC Public Health PDF)"
            )
          ),
          tags$li(
            bs_icon("file-earmark-word", class = "me-1 text-primary"),
            tags$a(
              href   = "docs/knowledge-exchange-application-2024.docx",
              target = "_blank",
              "UCL Knowledge Exchange Innovation Fund Application 2024 (DOCX)"
            )
          ),
          tags$li(
            bs_icon("box-arrow-up-right", class = "me-1 text-muted"),
            tags$a(
              href   = "https://healthliteracy.geodata.uk/",
              target = "_blank",
              rel    = "noopener noreferrer",
              "University of Southampton & NHS England Health Literacy GeoData Tool"
            )
          ),
          tags$li(
            bs_icon("box-arrow-up-right", class = "me-1 text-muted"),
            tags$a(
              href   = "https://www.oecd.org/en/about/programmes/piaac.html",
              target = "_blank",
              rel    = "noopener noreferrer",
              "OECD Programme for the International Assessment of Adult Competencies (PIAAC)"
            )
          ),
          tags$li(
            bs_icon("box-arrow-up-right", class = "me-1 text-muted"),
            tags$a(
              href   = "https://www.gov.uk/government/publications/2011-skills-for-life-survey",
              target = "_blank",
              rel    = "noopener noreferrer",
              "UK Department for Education — 2011 Skills for Life (SfL) Survey"
            )
          )
        )
      )
    )
  )
}

mod_methodology_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    # Static documentation module
  })
}
