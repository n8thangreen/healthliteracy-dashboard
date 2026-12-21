# data-raw/build_england_census_2021.R
# Reproducible script to download and assemble REAL England Local Authority covariates
# from ONS Census 2021 (Nomis), MHCLG English Indices of Deprivation 2019 (File 10),
# ONS 2021 LAD-to-Region Lookup, and ONS December 2021 LAD (BGC) Boundaries.
#
# Outputs:
#   inst/england_la_covariates_2021.rds   (309 English LAs, all 11 MRP covariates + Region + Pop)
#   inst/england_lad_2021_simplified.rds  (309 English LAD 2021 polygons, WGS84, simplified)

library(dplyr)
library(readxl)
library(jsonlite)
library(sf)

options(timeout = 180)

# Helper: download Nomis Census 2021 Topic Summary ZIP and read LTLA CSV (England E* codes only)
read_nomis_ts <- function(ts_code) {
  url <- sprintf("https://www.nomisweb.co.uk/output/census/2021/census2021-%s.zip", ts_code)
  tf  <- tempfile(fileext = ".zip")
  on.exit(unlink(tf), add = TRUE)

  message("Downloading Nomis Census 2021 ", toupper(ts_code), "...")
  download.file(url, tf, mode = "wb", quiet = TRUE)
  zf <- unzip(tf, list = TRUE)$Name
  # Note: TS004 has an upstream Nomis filename typo ("llta.csv" instead of "ltla.csv")
  ltla_file <- grep("(ltla|llta)\\.csv$", zf, value = TRUE)[1]
  if (is.na(ltla_file)) stop("Could not find LTLA CSV in ", url)

  df <- read.csv(unz(tf, ltla_file), check.names = FALSE, stringsAsFactors = FALSE)
  df <- df[grepl("^E", df[["geography code"]]), , drop = FALSE]
  df
}

# 1. Download all 9 Census 2021 Topic Summaries for England (309 LAs)
ts008 <- read_nomis_ts("ts008")  # Sex
ts007 <- read_nomis_ts("ts007a") # Age (5-year bands)
ts021 <- read_nomis_ts("ts021")  # Ethnic group
ts004 <- read_nomis_ts("ts004")  # Country of birth
ts024 <- read_nomis_ts("ts024")  # Main language
ts067 <- read_nomis_ts("ts067")  # Highest qualification
ts066 <- read_nomis_ts("ts066")  # Economic activity status
ts062 <- read_nomis_ts("ts062")  # NS-SeC (Occupational grade)
ts054 <- read_nomis_ts("ts054")  # Household tenure

# Helper to safely match a column by regex
col_val <- function(df, pattern) {
  hits <- grep(pattern, names(df), value = TRUE)
  if (length(hits) == 0) stop("Column pattern not found: ", pattern)
  as.numeric(df[[hits[1]]])
}

# Build per-LA covariates
df_sex <- data.frame(
  la_code    = ts008[["geography code"]],
  la_name    = ts008[["geography"]],
  population = col_val(ts008, "Sex: All persons"),
  pct_female = round(100 * col_val(ts008, "Sex: Female") / col_val(ts008, "Sex: All persons"), 2),
  stringsAsFactors = FALSE
)

# Working-age (15-64 band matching SfL 16-65 population): share aged 45-64
age_15_44 <- col_val(ts007, "Aged 15 to 19") + col_val(ts007, "Aged 20 to 24") +
  col_val(ts007, "Aged 25 to 29") + col_val(ts007, "Aged 30 to 34") +
  col_val(ts007, "Aged 35 to 39") + col_val(ts007, "Aged 40 to 44")
age_45_64 <- col_val(ts007, "Aged 45 to 49") + col_val(ts007, "Aged 50 to 54") +
  col_val(ts007, "Aged 55 to 59") + col_val(ts007, "Aged 60 to 64")
df_age <- data.frame(
  la_code        = ts007[["geography code"]],
  pct_age_45plus = round(100 * age_45_64 / (age_15_44 + age_45_64), 2),
  stringsAsFactors = FALSE
)

df_eth <- data.frame(
  la_code   = ts021[["geography code"]],
  pct_white = round(100 * col_val(ts021, "^Ethnic group: White$") / col_val(ts021, "Ethnic group: Total"), 2),
  stringsAsFactors = FALSE
)

df_ukb <- data.frame(
  la_code     = ts004[["geography code"]],
  pct_uk_born = round(100 * col_val(ts004, "Europe: United Kingdom") / col_val(ts004, "Country of birth: Total"), 2),
  stringsAsFactors = FALSE
)

df_eng <- data.frame(
  la_code          = ts024[["geography code"]],
  pct_english_lang = round(100 * col_val(ts024, "English \\(English or Welsh in Wales\\)") / col_val(ts024, "Main language \\(detailed\\): Total"), 2),
  stringsAsFactors = FALSE
)

# Qualification >= Level 2 (Level 2 + Level 3 + Level 4+) out of all residents aged 16+
q_tot  <- col_val(ts067, "Highest level of qualification: Total")
q_l2p  <- col_val(ts067, "Level 2 qualifications") +
  col_val(ts067, "Level 3 qualifications") +
  col_val(ts067, "Level 4 qualifications and above")
df_qual <- data.frame(
  la_code       = ts067[["geography code"]],
  pct_qual_high = round(100 * q_l2p / pmax(1, q_tot), 2),
  stringsAsFactors = FALSE
)

# Currently working (economically active in employment, including working students)
emp_tot <- col_val(ts066, "Economic activity status: Total")
emp_yes <- col_val(ts066, "excluding full-time students\\):In employment$") +
  col_val(ts066, "full-time student:In employment$")
df_work <- data.frame(
  la_code     = ts066[["geography code"]],
  pct_working = round(100 * emp_yes / emp_tot, 2),
  stringsAsFactors = FALSE
)

# Occupational grade (NS-SeC)
j_tot <- col_val(ts062, "NS-SEC\\): Total")
j_hi  <- col_val(ts062, "L1, L2 and L3") + col_val(ts062, "L4, L5 and L6")
j_int <- col_val(ts062, "L7 Intermediate") + col_val(ts062, "L8 and L9")
j_lo  <- col_val(ts062, "L10 and L11") + col_val(ts062, "L12 Semi-routine") + col_val(ts062, "L13 Routine")
j_oth <- col_val(ts062, "L14\\.1 and L14\\.2") + col_val(ts062, "L15 Full-time students")
df_job <- data.frame(
  la_code    = ts062[["geography code"]],
  job_higher = round(100 * j_hi  / j_tot, 2),
  job_interm = round(100 * j_int / j_tot, 2),
  job_lower  = round(100 * j_lo  / j_tot, 2),
  job_other  = round(100 * j_oth / j_tot, 2),
  stringsAsFactors = FALSE
)

# Home ownership (Owned + Shared ownership)
h_tot <- col_val(ts054, "Tenure of household: Total")
h_own <- col_val(ts054, "^Tenure of household: Owned$") + col_val(ts054, "^Tenure of household: Shared ownership$")
df_home <- data.frame(
  la_code      = ts054[["geography code"]],
  pct_own_home = round(100 * h_own / h_tot, 2),
  stringsAsFactors = FALSE
)

# 2. Download MHCLG IoD 2019 File 10 (IMD Average Score + Income Deprivation Average Score)
message("Downloading MHCLG IoD 2019 File 10...")
imd_url <- "https://assets.publishing.service.gov.uk/media/5d8b3cfbe5274a08be69aa91/File_10_-_IoD2019_Local_Authority_District_Summaries__lower-tier__.xlsx"
tf_imd  <- tempfile(fileext = ".xlsx")
download.file(imd_url, tf_imd, mode = "wb", quiet = TRUE)

imd_raw <- readxl::read_excel(tf_imd, sheet = "IMD")
inc_raw <- readxl::read_excel(tf_imd, sheet = "Income")
unlink(tf_imd)

# Map 2019 predecessor codes to 2021 unitary LAD codes (Buckinghamshire, North/West Northamptonshire)
map_2019_to_2021 <- function(codes) {
  dplyr::case_when(
    codes %in% c("E07000004", "E07000005", "E07000006", "E07000007") ~ "E06000060", # Buckinghamshire
    codes %in% c("E07000150", "E07000152", "E07000153", "E07000156") ~ "E06000061", # North Northamptonshire
    codes %in% c("E07000151", "E07000154", "E07000155")              ~ "E06000062", # West Northamptonshire
    TRUE ~ codes
  )
}

df_imd <- data.frame(
  la_code   = map_2019_to_2021(imd_raw[["Local Authority District code (2019)"]]),
  imd_score = as.numeric(imd_raw[["IMD - Average score"]]),
  stringsAsFactors = FALSE
) |>
  group_by(la_code) |>
  summarise(imd_score = mean(imd_score, na.rm = TRUE), .groups = "drop") |>
  # Decile 1 = highest IMD score (most deprived); Decile 10 = lowest IMD score (least deprived)
  mutate(dep_decile = as.integer(dplyr::ntile(-imd_score, 10)))

df_inc <- data.frame(
  la_code      = map_2019_to_2021(inc_raw[["Local Authority District code (2019)"]]),
  inc_dep_rate = as.numeric(inc_raw[["Income - Average score"]]),
  stringsAsFactors = FALSE
) |>
  group_by(la_code) |>
  summarise(inc_dep_rate = mean(inc_dep_rate, na.rm = TRUE), .groups = "drop") |>
  mutate(
    # Official IoD income deprivation proportion (~4% to ~25%) used as real low-income share
    inc_low   = round(pmax(2, pmin(35, inc_dep_rate * 100)), 2),
    inc_high  = round(100 - inc_low, 2),
    inc_other = 0
  )

# 3. Download ONS Official LAD21 -> Region Lookup
message("Downloading ONS 2021 LAD-to-Region Lookup...")
rgn_url <- "https://services1.arcgis.com/ESMARspQHYMw9BZ9/arcgis/rest/services/LAD21_RGN21_EN_LU_e39114ca0d934551b012bba304cdd11f/FeatureServer/0/query?where=1%3D1&outFields=LAD21CD,RGN21NM&resultRecordCount=1000&f=json"
rgn_json <- jsonlite::fromJSON(rgn_url)
df_rgn <- data.frame(
  la_code = rgn_json$features$attributes$LAD21CD,
  region  = rgn_json$features$attributes$RGN21NM,
  stringsAsFactors = FALSE
) |>
  distinct(la_code, .keep_all = TRUE)

# 4. Join all real tables into one 309-LA covariate dataset
cov_2021 <- df_sex |>
  left_join(df_rgn,  by = "la_code") |>
  left_join(df_age,  by = "la_code") |>
  left_join(df_eth,  by = "la_code") |>
  left_join(df_ukb,  by = "la_code") |>
  left_join(df_eng,  by = "la_code") |>
  left_join(df_qual, by = "la_code") |>
  left_join(df_work, by = "la_code") |>
  left_join(df_job,  by = "la_code") |>
  left_join(df_home, by = "la_code") |>
  left_join(df_imd,  by = "la_code") |>
  left_join(df_inc,  by = "la_code") |>
  mutate(
    # Align with SfL 2011 GROSS_ANNUAL_INCOME_OLDBANDS (asked of employed/self-employed;
    # non-working adults are coded "other" in SfL 2011)
    inc_other = round(pmax(0, 100 - pct_working), 2),
    inc_low   = round(pmin(pct_working, pmax(2, pmin(35, inc_dep_rate * 100))), 2),
    inc_high  = round(pmax(0, 100 - inc_other - inc_low), 2)
  )

stopifnot(nrow(cov_2021) == 309L)
stopifnot(sum(is.na(cov_2021$dep_decile)) == 0L)
stopifnot(sum(is.na(cov_2021$region)) == 0L)

# 5. Download ONS December 2021 English LAD BGC Polygons and simplify cleanly
message("Downloading ONS December 2021 England LAD (BGC) boundaries...")
geo_url <- "https://services1.arcgis.com/ESMARspQHYMw9BZ9/arcgis/rest/services/Local_Authority_Districts_December_2021_UK_BGC_2022/FeatureServer/0/query?where=LAD21CD%20LIKE%20%27E%25%27&outFields=LAD21CD,LAD21NM&outSR=4326&f=geojson"
g21 <- sf::read_sf(geo_url) |>
  sf::st_transform(27700) |>
  sf::st_simplify(dTolerance = 250, preserveTopology = TRUE) |>
  sf::st_transform(4326) |>
  sf::st_make_valid()

stopifnot(nrow(g21) == 309L)
stopifnot(all(sf::st_is_valid(g21)))

dir.create("inst", showWarnings = FALSE)
saveRDS(cov_2021, "inst/england_la_covariates_2021.rds", compress = "xz")
saveRDS(g21,      "inst/england_lad_2021_simplified.rds", compress = "xz")

message("Saved inst/england_la_covariates_2021.rds (", nrow(cov_2021), " English LAs, ",
        file.info("inst/england_la_covariates_2021.rds")$size, " bytes)")
message("Saved inst/england_lad_2021_simplified.rds (", nrow(g21), " polygons, ",
        file.info("inst/england_lad_2021_simplified.rds")$size, " bytes)")
