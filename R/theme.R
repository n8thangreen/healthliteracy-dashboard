# R/theme.R
# Shared bslib Theme, Palette, Accessible Icon/Tooltip Helpers, and Plotly Styling

library(bslib)
library(bsicons)
library(ggplot2)
library(plotly)

#' Centralized brand & semantic color palette matching ke_theme()
KE_PALETTE <- list(
  primary   = "#1B4F72",
  secondary = "#4A235A",
  info      = "#2874A6",
  success   = "#1E8449",
  warning   = "#D68910",
  danger    = "#C0392B",
  muted     = "#5D6D7E",
  accent    = "#E74C3C",
  neutral   = "#7F8C8D"
)

#' Create the bslib Bootstrap 5 theme for the Health Literacy Dashboard
ke_theme <- function() {
  bs_theme(
    version      = 5,
    preset       = "flatly",
    primary      = KE_PALETTE$primary,
    secondary    = KE_PALETTE$secondary,
    success      = KE_PALETTE$success,
    info         = KE_PALETTE$info,
    warning      = KE_PALETTE$warning,
    danger       = KE_PALETTE$danger,
    base_font    = font_google("Inter"),
    heading_font = font_google("Inter")
  ) |>
    bs_add_rules("
      .navbar-brand {
        display: inline-flex;
        align-items: center;
        gap: 0.5rem;
        font-weight: 600;
        font-size: 1.02rem;
        white-space: nowrap;
      }
      .navbar .nav-link {
        white-space: nowrap;
        font-size: 0.92rem;
      }
      .ke-hero {
        background: linear-gradient(135deg, rgba($primary, 0.08), rgba($info, 0.04));
        border: 1px solid rgba($primary, 0.16);
        border-left: 5px solid $primary;
        border-radius: $border-radius-lg;
        padding: 1.5rem 1.75rem;
      }
      .ke-accent-bar {
        display: grid;
        grid-template-columns: repeat(4, 1fr);
        gap: 0.75rem;
        margin: 0.25rem 0;
      }
      .ke-accent-bar > span {
        height: 4px;
        border-radius: 2px;
      }
      .ke-module-card {
        transition: transform 0.15s ease, box-shadow 0.15s ease;
      }
      .ke-module-card:hover {
        transform: translateY(-2px);
        box-shadow: 0 0.5rem 1rem rgba(0, 0, 0, 0.08);
      }
      .ke-benchmark-list {
        list-style: none;
        padding-left: 0;
        margin-bottom: 0;
        font-size: 0.88rem;
      }
      .ke-benchmark-list li {
        display: flex;
        justify-content: space-between;
        padding: 0.3rem 0;
        border-bottom: 1px solid $border-color;
      }
      .ke-benchmark-list li:last-child {
        border-bottom: none;
      }
      .ke-doc-list li {
        margin-bottom: 0.45rem;
      }
    ")
}

#' Accessible contextual help tooltip using Bootstrap Icons
info_tooltip <- function(text, title = "More information") {
  bslib::tooltip(
    bsicons::bs_icon("info-circle", title = title, class = "text-muted ms-1"),
    text
  )
}

#' Input label with an inline accessible tooltip using bslib::toolbar()
label_with_tooltip <- function(label, tip, title = paste("About", label)) {
  bslib::toolbar(
    align = "left",
    gap   = "0.25rem",
    label,
    info_tooltip(tip, title = title)
  )
}

#' Concise data provenance badge with explanatory tooltip
#'
#' @param type "study", "census_mrp", "stan_mrp", "piaac_mrp", or "illustrative"
data_provenance_badge <- function(type = c("study", "census_mrp", "stan_mrp", "piaac_mrp", "illustrative")) {
  type <- match.arg(type)
  if (type == "study") {
    bslib::tooltip(
      tags$span(
        class = "badge rounded-pill text-bg-success ms-2 fw-normal",
        bsicons::bs_icon("check-circle", class = "me-1"),
        "UCL/Newham Study Data"
      ),
      "Computed directly from raw Stan MCMC posterior draws in data/healthliteracy_data.rda (UCL & Newham Council MRP study)."
    )
  } else if (type == "census_mrp") {
    bslib::tooltip(
      tags$span(
        class = "badge rounded-pill text-bg-info text-white ms-2 fw-normal",
        bsicons::bs_icon("database-check", class = "me-1"),
        "Stan MCMC (SfL 2011) · Census 2021"
      ),
      "Calculated from 400 Bayesian Stan HMC/NUTS posterior draws (rstanarm::stan_glm, 4 chains, SfL 2011 microdata) applied to official ONS Census 2021 + MHCLG IoD 2019 covariates per Local Authority."
    )
  } else if (type == "piaac_mrp") {
    bslib::tooltip(
      tags$span(
        class = "badge rounded-pill text-bg-secondary ms-2 fw-normal",
        bsicons::bs_icon("globe2", class = "me-1"),
        "Stan MCMC (PIAAC 2023) · 6 Covariates"
      ),
      "Calculated from 400 Bayesian Stan HMC/NUTS posterior draws (rstanarm::stan_glm, 4 chains) fitted to OECD PIAAC 2023 England microdata across its 6 directly observed covariates (ICT EL3 not in PIAAC)."
    )
  } else if (type == "stan_mrp") {
    bslib::tooltip(
      tags$span(
        class = "badge rounded-pill text-bg-primary ms-2 fw-normal",
        bsicons::bs_icon("cpu", class = "me-1"),
        "Stan Counterfactual MRP (400 HMC Draws)"
      ),
      "Computed draw-by-draw across 400 real Bayesian Stan HMC/NUTS posterior draws via counterfactual shifts to real local covariates (zero hardcoded multipliers)."
    )
  } else {
    bslib::tooltip(
      tags$span(
        class = "badge rounded-pill text-bg-warning ms-2 fw-normal",
        bsicons::bs_icon("exclamation-triangle", class = "me-1"),
        "Illustrative Model"
      ),
      "Interactive policy simulation model."
    )
  }
}

#' Clean shared ggplot2 theme consistent with ke_theme()
theme_ke <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size, base_family = "Inter") +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(face = "bold", color = KE_PALETTE$primary, size = base_size + 1),
      axis.title       = ggplot2::element_text(color = "#2C3E50"),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position  = "bottom",
      legend.title     = ggplot2::element_blank()
    )
}

#' Convert a ggplot object to a clean, responsive plotly widget
style_plotly <- function(p, tooltip = "all", show_legend = TRUE) {
  pl <- plotly::ggplotly(p, tooltip = tooltip) |>
    plotly::layout(
      font   = list(family = "Inter, sans-serif", size = 12),
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.22),
      showlegend = show_legend,
      margin = list(t = 40, r = 15, b = 45, l = 50)
    ) |>
    plotly::config(
      displaylogo = FALSE,
      modeBarButtonsToRemove = c(
        "lasso2d", "select2d", "autoScale2d",
        "hoverClosestCartesian", "hoverCompareCartesian"
      )
    )
  pl
}
