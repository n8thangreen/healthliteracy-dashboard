# app.R
# Health Literacy Knowledge Exchange Web Application
# UCL & London Borough of Newham — Knowledge Exchange Innovation Fund (KEIF)

library(shiny)
library(bslib)
library(bsicons)
library(ggplot2)
library(plotly)
library(leaflet)
library(dplyr)
library(tidyr)
library(sf)
library(DT)
library(readxl)

# Explicitly source helpers and modules (mrp_engine + ipf_engine before england_data)
source("R/mrp_engine.R")
source("R/ipf_engine.R")
source("R/england_data.R")
source("R/theme.R")
source("R/mod_overview.R")
source("R/mod_map_rankings.R")
source("R/mod_custom_profile.R")
source("R/mod_stratified.R")
source("R/mod_simulator.R")
source("R/mod_methodology.R")

# Serve project documentation PDFs/DOCX locally via /docs/*
if (dir.exists("inst/docs")) {
  shiny::addResourcePath("docs", normalizePath("inst/docs", winslash = "/"))
}

# Load real Stan MCMC posterior draws (SfL 2011 + PIAAC 2023), 3,072-cell seed, & cached 309-LA data ONCE
stan_bundle  <- load_stan_posterior()
hl_data_env  <- load_healthliteracy_data()
newham_seed  <- build_newham_joint_seed(hl_data_env, stan_bundle = stan_bundle)
spatial_data <- load_england_spatial_data(joint_seed = newham_seed, stan_bundle = stan_bundle)
benchmarks   <- get_national_benchmarks()

ui <- page_navbar(
  id             = "main_nav",
  window_title   = "Health Literacy Knowledge Exchange Tool",
  theme          = ke_theme(),
  navbar_options = navbar_options(collapsible = TRUE),
  fillable       = c("map_rankings", "custom_profile", "stratified", "simulator"),
  title = tags$span(
    class = "d-inline-flex align-items-center gap-2",
    tags$img(
      src    = "ucl-logo-primary.svg",
      alt    = "UCL logo",
      height = "24px",
      style  = "border-radius: 3px; background: #fff; padding: 2px 5px;"
    ),
    tags$img(
      src    = "newham-london-logo.png",
      alt    = "Newham London logo",
      height = "24px",
      style  = "border-radius: 3px; background: #fff; padding: 1px 4px;"
    ),
    tags$span("Health Literacy KE Tool")
  ),

  nav_panel(
    title = "Overview",
    value = "overview",
    icon  = bs_icon("house"),
    class = "bslib-page-dashboard",
    mod_overview_ui("overview")
  ),

  nav_panel(
    title = "Map & Rankings",
    value = "map_rankings",
    icon  = bs_icon("map"),
    class = "bslib-page-dashboard",
    mod_map_rankings_ui("map_rankings", las = spatial_data$las, benchmarks = benchmarks)
  ),

  nav_panel(
    title = "Custom Profile",
    value = "custom_profile",
    icon  = bs_icon("sliders"),
    class = "bslib-page-dashboard",
    mod_custom_profile_ui("custom_profile", las = spatial_data$las)
  ),

  nav_panel(
    title = "Stratified Explorer",
    value = "stratified",
    icon  = bs_icon("bar-chart-line"),
    class = "bslib-page-dashboard",
    mod_stratified_ui("stratified", las = spatial_data$las, hl_data_env = hl_data_env)
  ),

  nav_panel(
    title = "Simulator",
    value = "simulator",
    icon  = bs_icon("lightbulb"),
    class = "bslib-page-dashboard",
    mod_simulator_ui("simulator", las = spatial_data$las)
  ),

  nav_panel(
    title = "Methodology",
    value = "methodology",
    icon  = bs_icon("book"),
    mod_methodology_ui("methodology", stan_bundle = stan_bundle)
  )
)

server <- function(input, output, session) {
  mod_overview_server("overview", benchmarks = benchmarks, parent_session = session, nav_id = "main_nav")
  mod_map_rankings_server("map_rankings", spatial_data = spatial_data, benchmarks = benchmarks)
  custom_profile <- mod_custom_profile_server(
    "custom_profile",
    las         = spatial_data$las,
    benchmarks  = benchmarks,
    newham_seed = newham_seed,
    stan_bundle = stan_bundle
  )
  mod_stratified_server(
    "stratified",
    las            = spatial_data$las,
    hl_data_env    = hl_data_env,
    custom_profile = custom_profile,
    newham_seed    = newham_seed,
    stan_bundle    = stan_bundle
  )
  mod_simulator_server(
    "simulator",
    las            = spatial_data$las,
    custom_profile = custom_profile,
    newham_seed    = newham_seed,
    stan_bundle    = stan_bundle
  )
  mod_methodology_server("methodology")
}

shinyApp(ui = ui, server = server)
