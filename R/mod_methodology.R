# R/mod_methodology.R
# Methodology, Stan MCMC Diagnostics, Outcome Definitions, Data Provenance & Documentation

library(shiny)
library(bslib)
library(bsicons)

mod_methodology_ui <- function(id, stan_bundle = NULL) {
  ns <- NS(id)

  diag_rows <- NULL
  if (!is.null(stan_bundle) && !is.null(stan_bundle$diagnostics)) {
    fmt_diag_group <- function(grp, label) {
      if (is.null(grp)) return(NULL)
      lapply(names(grp), function(m) {
        d <- grp[[m]]
        tags$tr(
          tags$td(label),
          tags$td(m),
          tags$td(format(d$n, big.mark = ",")),
          tags$td(format(round(d$kish_neff), big.mark = ",")),
          tags$td(sprintf("%.4f", d$max_rhat)),
          tags$td(format(d$min_neff, big.mark = ","))
        )
      })
    }
    diag_rows <- c(
      fmt_diag_group(stan_bundle$diagnostics$sfl,   "SfL 2011 (11 covariates)"),
      fmt_diag_group(stan_bundle$diagnostics$piaac, "PIAAC 2023 (6 covariates)")
    )
  }

  layout_columns(
    col_widths = breakpoints(sm = 12, lg = c(-1, 10, -1)),
    card(
      card_header(
        bs_icon("book", class = "me-2"),
        "Multilevel Regression and Post-Stratification (MRP) Methodology"
      ),
      card_body(
        fillable = FALSE,
        p("Multilevel Regression and Post-Stratification (MRP) combines Bayesian Stan logistic regression (fitted to individual-level national survey microdata) with local Census and resident survey post-stratification weights to estimate small-area prevalence of ", strong("low health literacy"), "."),

        h5(class = "mt-3", "1. Outcome Definitions & Polarity (Consistent with Rowlands et al. 2015 & NHS England GeoData)"),
        p("Following Rowlands et al. (2015) and Green & Hawkings (BMC Public Health), all dashboard metrics express the ", strong("percentage of adults below the health literacy competency threshold"), " (lower % = better health literacy):"),
        tags$ul(
          tags$li(strong("Low Health Literacy: "), "Below Skills for Life ", tags$code("Level 2 (L2)"), " (mapped in PIAAC 2023 to ", tags$code("PVLIT < 276"), ")."),
          tags$li(strong("Low Numeracy: "), "Below Skills for Life ", tags$code("Level 1 (L1)"), " (mapped in PIAAC 2023 to ", tags$code("PVNUM < 276"), ")."),
          tags$li(strong("Low ICT Literacy: "), "Below Skills for Life ", tags$code("Entry Level 3 (EL3)"), " (measured in SfL 2011 only; not available in PIAAC 2023)."),
          tags$li(strong("Low Health Literacy & Numeracy Combined (HLN): "), "Fitted directly to the individual-level union indicator ", tags$code("I(Low Lit OR Low Num)"), " with posterior draws enforcing ", tags$code("P(HLN) >= max(P(Lit), P(Num))"), ".")
        ),

        h5(class = "mt-3", "2. Bayesian Stan Logistic Regression & Post-Stratification"),
        tags$pre(
          class = "bg-body-tertiary p-3 rounded border",
          tags$code(
            "SfL 2011 (11 covariates):   P(low_i = 1) = logit^-1( beta_0 + sum_{k=1..10} beta_k x_{ik} + beta_imd * imd_score10_i )\n",
            "PIAAC 2023 (6 covariates):  P(low_i = 1) = logit^-1( beta_0 + sum_{k=1..6}  beta_k x_{ik} )\n",
            "Cell-level post-stratification (draw s = 1..400):  pi_mrp^(s) = sum_{c=1..3072} w_c * pi_c^(s)"
          )
        ),
        p("All 7 outcome models (4 SfL 2011 + 3 PIAAC 2023) are fitted offline using real Bayesian Hamiltonian Monte Carlo (HMC/NUTS) via ", tags$code("rstanarm::stan_glm"), " (4 chains × 1,200 iterations, 600 warmup, weakly informative ", tags$code("Normal(0, 2.5)"), " autoscaled priors, and Kish effective-sample-size survey weight scaling). Compact thinned posterior draw matrices (400 draws per model) are stored in ", tags$code("inst/stan_posterior_draws.rds"), " for instant cloud inference."),

        if (!is.null(diag_rows)) {
          tagList(
            h6(class = "mt-3 fw-semibold", "Stan MCMC Convergence Diagnostics (inst/stan_posterior_draws.rds)"),
            tags$div(
              class = "table-responsive",
              tags$table(
                class = "table table-sm table-striped table-bordered small mb-3",
                tags$thead(
                  tags$tr(
                    tags$th("Training Survey"),
                    tags$th("Outcome"),
                    tags$th("Sample n"),
                    tags$th("Kish n_eff"),
                    tags$th("Max R-hat"),
                    tags$th("Min Bulk ESS")
                  )
                ),
                tags$tbody(diag_rows)
              )
            )
          )
        },

        h5(class = "mt-3", "3. Cell-Level IPF vs. Cell-Level Independent Marginals & Survey Upload"),
        p("Because ONS Census Topic Summaries publish marginal distributions per Local Authority rather than full 11-way microdata, the dashboard supports two exact 3,072-cell post-stratification weighting modes:"),
        tags$ul(
          tags$li(strong("Newham Survey Correlation Structure (IPF): "), "Uses Deming–Stephan Iterative Proportional Fitting to rake the 3,072-cell joint correlation seed from Newham's Residents Survey + LFS (", tags$code("mrp_data"), ") onto each council's Census 2021 + IoD 2019 marginals."),
          tags$li(strong("Independent Marginals (Cell-Level Product): "), "Constructs exact product-distribution cell weights ", tags$code("w_c = prod_k p_k(c_k)"), " over all 3,072 cells so every nonlinear logistic expectation is evaluated at the cell level — avoiding ecological plug-in (Jensen's inequality) distortion and cleanly isolating the effect of within-person covariate correlations."),
          tags$li(strong("Local Resident Survey Upload: "), "Councils can upload anonymized respondent-level CSV/Excel files in the Custom Profile Builder. Empirical marginals (and local correlation seeds when complete-case counts suffice) are extracted in session memory only, with Census 2021 fallback for any missing columns.")
        ),

        h5(class = "mt-3", "4. Causal Estimands (PIE / PAR, AME, ATT), Rankograms & Counterfactual Simulator"),
        p("Negative values always indicate an ", strong("improvement"), " (a reduction in the probability of low health literacy). In the Stratified Explorer, users can switch between three standard causal estimands computed across all 400 Stan MCMC posterior draws:"),
        tags$ul(
          tags$li(
            strong("Population Intervention Effect — PIE / Model-Based PAR (Default): "),
            tags$code("PIE = E[Y(a*)] - E[Y] = P(disadvantaged) * ATT"),
            " (Hubbard & van der Laan, 2008, ", tags$em("Biometrika"), "; Greenland & Drescher, 1993, ", tags$em("Biometrics"), "). Measures the expected local percentage-point prevalence reduction if residents currently in the disadvantaged subgroup shifted to the reference level (and for IMD, if the LA shifted from its observed IMD score to Decile 10). Because it weights individual effects by each council's actual eligible population share, PIE/PAR Rankograms and SUCRA rankings adapt strongly to local demographics."
          ),
          tags$li(
            strong("Average Marginal Effect — AME (ATE): "),
            "Hypothetical whole-population ", tags$code("0 -> 1"), " contrast. Because our logistic model is additive in covariates without area-by-covariate interaction slopes, unweighted AME rankings reflect universal individual-level risk magnitudes and remain stable across councils."
          ),
          tags$li(
            strong("Average Treatment Effect on the Treated — ATT: "),
            "Expected per-person reduction specifically among residents currently in the disadvantaged subgroup in the selected council."
          )
        ),
        p("The Policy Intervention Simulator generalizes PIE to ", strong("partial-reach counterfactual interventions"), " (shifting ", tags$code("r%"), " of the eligible subgroup and propagating uncertainty across all 400 Stan draws to report both population-wide ", strong("ATE"), " and ", strong("ATT"), " among reached residents)."),

        hr(),

        h5("Data Provenance & Methodological Caveats"),
        div(
          class = "alert alert-light border",
          tags$ul(
            class = "mb-0",
            tags$li(
              strong("Skills for Life 2011 vs. OECD PIAAC 2023: "),
              "SfL 2011 captures all 11 covariates and all 4 outcomes (including ICT EL3). PIAAC 2023 offers more recent English assessment data (", tags$code("n = 2,486"), " complete working-age respondents from ", tags$code("data_PIAAC"), ") across 6 directly observed covariates (", tags$code("sex, age, uk_born, english_lang, qualification, workingstatus"), ") and 3 outcomes (HLN, Literacy, Numeracy) without imputing unobserved socio-economic variables."
            ),
            tags$li(
              strong("England 309 Local Authorities (ONS Census 2021 + IoD 2019): "),
              "Computed from official ONS Census 2021 Topic Summaries (TS004, TS007A, TS008, TS021, TS024, TS054, TS062, TS066, TS067) and MHCLG IoD 2019 File 10 mapped onto ONS December 2021 LAD boundaries. Precomputed caches (", tags$code("inst/england_la_mrp_cache_2021.rds"), ") enable sub-second startup."
            ),
            tags$li(
              strong("Age Denominator Nuance: "),
              "SfL 2011 and PIAAC 2023 sample working-age adults (16–65), whereas published ONS Census 2021 Topic Summaries for economic activity (TS066), qualification (TS067), and NS-SeC (TS062) cover all residents aged 16+ (including 65+ retirees). In LAs with high retiree shares (e.g., coastal districts), lower overall employment rates can slightly raise estimated low-literacy prevalence via the non-working income category."
            ),
            tags$li(
              strong("UCL / Newham Council Study Data ("), tags$code("data/healthliteracy_data.rda"), strong("): "),
              "Provides the 3,072-cell Newham Residents Survey + LFS joint correlation seed (", tags$code("mrp_data"), ") and raw 20-draw Stan ICT posterior draws (", tags$code("strat_ame_data"), ")."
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
