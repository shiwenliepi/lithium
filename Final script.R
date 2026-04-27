#====================================================
# MASTER SCRIPT
# Lithium battery waste / infrastructure and drinking water PFAS + lithium
# Final outputs:
#   Table 1  = descriptives (gtsummary + csv/html)
#   Table 2  = primary model results
#   Figure 1 = coefficient plot
#   Figure 2 = PFAS + Lithium maps with Hawaiʻi inset
#   Supp Table 1 = sensitivity analyses
#====================================================

#-----------------------------
# 0. Packages
#-----------------------------
required_pkgs <- c(
  "dplyr", "tidyr", "readr", "readxl", "stringr", "janitor", "purrr",
  "ggplot2", "broom", "tidycensus", "sf", "tigris", "forcats", "scales",
  "patchwork", "gtsummary", "gt", "grid"
)

to_install <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(stringr)
library(janitor)
library(purrr)
library(ggplot2)
library(broom)
library(tidycensus)
library(sf)
library(tigris)
library(forcats)
library(scales)
library(patchwork)
library(gtsummary)
library(gt)
library(grid)

options(tigris_use_cache = TRUE)

#-----------------------------
# 1. File paths
#-----------------------------
ucmr5_file    <- "/Users/shiwenli/Library/CloudStorage/Dropbox-UH/Shiwen (Sherlock) Li/PFAS Descriptives/UCMR5_All.txt"
zip_file      <- "/Users/shiwenli/Library/CloudStorage/Dropbox-UH/Shiwen (Sherlock) Li/PFAS Descriptives/UCMR5_ZIPCodes.txt"
naatbatt_file <- "naatbatt-database-31march2026.xlsx"
ruca_file     <- "RUCA-codes-2020-zipcode.csv"

br_files <- c(
  "BR_REPORTING_2023_0.csv",
  "BR_REPORTING_2023_1.csv"
)

output_dir <- "battery_waste_and_infrastructure_outputs_final"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

#-----------------------------
# 2. Helper functions
#-----------------------------
fmt_p <- function(x) {
  case_when(
    is.na(x) ~ NA_character_,
    x < 0.001 ~ "<0.001",
    TRUE ~ format(round(x, 3), nsmall = 3)
  )
}

sig_label <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "NS"
  )
}

save_model_summary <- function(model, filename) {
  capture.output(summary(model), file = file.path(output_dir, filename))
}

make_formula <- function(outcome, exposure, covars) {
  as.formula(paste(outcome, "~", exposure, "+", paste(covars, collapse = " + ")))
}

tidy_term <- function(model, term_name, analysis, exposure_metric, outcome, estimate_type = "Beta") {
  out <- broom::tidy(model) %>%
    filter(term == term_name) %>%
    mutate(
      conf.low = estimate - 1.96 * std.error,
      conf.high = estimate + 1.96 * std.error
    )
  
  if (estimate_type == "IRR") {
    out <- out %>%
      mutate(
        estimate = exp(estimate),
        conf.low = exp(conf.low),
        conf.high = exp(conf.high)
      )
  }
  
  out %>%
    transmute(
      analysis = analysis,
      exposure_metric = exposure_metric,
      outcome = outcome,
      estimate_type = estimate_type,
      estimate,
      conf.low,
      conf.high,
      p.value
    )
}

theme_pub <- function() {
  theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 11),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      axis.text.y = element_text(size = 10.5),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.title = element_text(face = "bold")
    )
}

theme_map_pub <- function() {
  theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_blank(),
      axis.title = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = 9)
    )
}

#====================================================
# 3. Read and clean UCMR5
#====================================================
ucmr5_all <- read_tsv(ucmr5_file, show_col_types = FALSE, progress = FALSE) %>%
  clean_names()

ucmr5_zip <- read_tsv(zip_file, show_col_types = FALSE, progress = FALSE) %>%
  clean_names()

ucmr5_all_clean <- ucmr5_all %>%
  mutate(
    pwsid = trimws(as.character(pwsid)),
    collection_date = as.Date(collection_date, format = "%m/%d/%Y"),
    contaminant = str_squish(as.character(contaminant)),
    analytical_results_sign = str_squish(as.character(analytical_results_sign)),
    analytical_result_value = as.numeric(analytical_result_value),
    mrl = as.numeric(mrl),
    result_ng_l = analytical_result_value * 1000,
    result_final_ng_l = case_when(
      analytical_results_sign == "=" ~ result_ng_l,
      analytical_results_sign == "<" ~ 0,
      TRUE ~ NA_real_
    ),
    detected = case_when(
      analytical_results_sign == "=" ~ 1L,
      analytical_results_sign == "<" ~ 0L,
      TRUE ~ NA_integer_
    )
  )

ucmr5_zip_clean <- ucmr5_zip %>%
  mutate(
    pwsid = trimws(as.character(pwsid)),
    zipcode = str_pad(trimws(as.character(zipcode)), width = 5, side = "left", pad = "0")
  ) %>%
  distinct(pwsid, zipcode)

#====================================================
# 4. ZIP-level lithium and PFAS outcomes
#====================================================
ucmr5_pws_contam <- ucmr5_all_clean %>%
  group_by(pwsid, pws_name, state, contaminant) %>%
  summarise(
    n_samples = n(),
    n_detect = sum(detected == 1, na.rm = TRUE),
    mean_result_ng_l = mean(result_final_ng_l, na.rm = TRUE),
    median_result_ng_l = median(result_final_ng_l, na.rm = TRUE),
    max_result_ng_l = max(result_final_ng_l, na.rm = TRUE),
    .groups = "drop"
  )

ucmr5_pws_contam_zip <- ucmr5_pws_contam %>%
  left_join(ucmr5_zip_clean, by = "pwsid", relationship = "many-to-many")

ucmr5_zip_contam <- ucmr5_pws_contam_zip %>%
  group_by(zipcode, contaminant) %>%
  summarise(
    n_pws = n_distinct(pwsid),
    mean_of_pws_means_ng_l = mean(mean_result_ng_l, na.rm = TRUE),
    median_of_pws_means_ng_l = median(mean_result_ng_l, na.rm = TRUE),
    max_of_pws_max_ng_l = max(max_result_ng_l, na.rm = TRUE),
    .groups = "drop"
  )

zip_lithium <- ucmr5_zip_contam %>%
  filter(str_to_lower(contaminant) == "lithium") %>%
  transmute(
    zipcode,
    lithium_n_pws = n_pws,
    lithium_mean_ng_l = mean_of_pws_means_ng_l,
    lithium_median_ng_l = median_of_pws_means_ng_l,
    lithium_max_ng_l = max_of_pws_max_ng_l,
    lithium_detect_any = as.integer(lithium_max_ng_l > 0)
  )

zip_pfas_long <- ucmr5_zip_contam %>%
  filter(str_to_lower(contaminant) != "lithium") %>%
  transmute(
    zipcode,
    contaminant,
    pfas_n_pws = n_pws,
    pfas_mean_ng_l = mean_of_pws_means_ng_l,
    pfas_median_ng_l = median_of_pws_means_ng_l,
    pfas_max_ng_l = max_of_pws_max_ng_l,
    pfas_detect_any = as.integer(pfas_max_ng_l > 0)
  )

zip_pfas_overall <- zip_pfas_long %>%
  group_by(zipcode) %>%
  summarise(
    pfas_n_analytes_measured = n_distinct(contaminant),
    pfas_n_analytes_detected = sum(pfas_detect_any == 1, na.rm = TRUE),
    pfas_detect_any = as.integer(pfas_n_analytes_detected > 0),
    pfas_sum_mean_ng_l = sum(pfas_mean_ng_l, na.rm = TRUE),
    pfas_sum_max_ng_l = sum(pfas_max_ng_l, na.rm = TRUE),
    pfas_max_any_ng_l = max(pfas_max_ng_l, na.rm = TRUE),
    .groups = "drop"
  )

zip_outcomes <- zip_lithium %>%
  full_join(zip_pfas_overall, by = "zipcode") %>%
  mutate(
    across(
      c(
        lithium_n_pws, lithium_mean_ng_l, lithium_median_ng_l, lithium_max_ng_l,
        lithium_detect_any, pfas_n_analytes_measured, pfas_n_analytes_detected,
        pfas_detect_any, pfas_sum_mean_ng_l, pfas_sum_max_ng_l, pfas_max_any_ng_l
      ),
      ~ coalesce(., 0)
    )
  )

zip_state_map <- ucmr5_pws_contam_zip %>%
  distinct(zipcode, pwsid, state) %>%
  count(zipcode, state, name = "n_pws_in_state") %>%
  group_by(zipcode) %>%
  slice_max(order_by = n_pws_in_state, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(zipcode, state)

zip_outcomes <- zip_outcomes %>%
  left_join(zip_state_map, by = "zipcode")

#====================================================
# 5. NAATBatt facilities
#====================================================
target_sheets <- c(
  "Raw Materials",
  "Battery Grade Materials",
  "Other Battery Components & Mat.",
  "Electrode & Cell Manufacturing",
  "Module-Pack Manufacturing",
  "Recycling-Repurposing",
  "Equipment",
  "R&D",
  "Services & Consulting",
  "Modeling & Software",
  "Distributors"
)

read_naatbatt_sheet <- function(sheet_name, file_path) {
  read_excel(file_path, sheet = sheet_name, col_types = "text") %>%
    clean_names() %>%
    mutate(source_sheet = sheet_name)
}

naatbatt_all <- map_dfr(target_sheets, ~ read_naatbatt_sheet(.x, naatbatt_file))

naatbatt_all_clean <- naatbatt_all %>%
  mutate(across(where(is.character), str_squish)) %>%
  mutate(
    facility_zip = str_extract(facility_zip, "\\d{5}"),
    facility_country = str_to_lower(facility_country),
    company = na_if(company, ""),
    facility_name = na_if(facility_name, ""),
    product = na_if(product, ""),
    product_facility_type = na_if(product_facility_type, ""),
    supply_chain_segment = na_if(supply_chain_segment, "")
  ) %>%
  filter(!is.na(facility_zip)) %>%
  filter(facility_country %in% c("us", "usa", "united states", "united states of america")) %>%
  mutate(
    latitude_raw = str_to_upper(as.character(latitude)),
    longitude_raw = str_to_upper(as.character(longitude)),
    latitude_num = parse_number(latitude_raw),
    longitude_num = parse_number(longitude_raw),
    latitude = case_when(
      str_detect(latitude_raw, "S") ~ -abs(latitude_num),
      str_detect(latitude_raw, "N") ~ abs(latitude_num),
      TRUE ~ latitude_num
    ),
    longitude = case_when(
      str_detect(longitude_raw, "W") ~ -abs(longitude_num),
      str_detect(longitude_raw, "E") ~ abs(longitude_num),
      TRUE ~ longitude_num
    ),
    latitude = if_else(latitude >= 18 & latitude <= 72, latitude, NA_real_),
    longitude = if_else(longitude >= -180 & longitude <= -60, longitude, NA_real_),
    facility_workforce = suppressWarnings(parse_number(facility_workforce)),
    production_capacity = suppressWarnings(parse_number(production_capacity)),
    capacity = suppressWarnings(parse_number(capacity)),
    lithium_related = as.integer(
      str_detect(str_to_lower(coalesce(product, "")), "lithium") |
        str_detect(str_to_lower(coalesce(product_facility_type, "")), "lithium") |
        str_detect(str_to_lower(coalesce(supply_chain_segment, "")), "lithium")
    ),
    battery_manufacturing_related = as.integer(
      source_sheet %in% c(
        "Battery Grade Materials",
        "Electrode & Cell Manufacturing",
        "Module-Pack Manufacturing",
        "Recycling-Repurposing"
      )
    ),
    upstream_materials_related = as.integer(
      source_sheet %in% c(
        "Raw Materials",
        "Battery Grade Materials",
        "Other Battery Components & Mat."
      )
    ),
    recycling_related = as.integer(source_sheet == "Recycling-Repurposing")
  )

naatbatt_facility_unique <- naatbatt_all_clean %>%
  distinct(
    company, facility_name, facility_address, facility_city,
    facility_state_or_province, facility_zip, source_sheet,
    .keep_all = TRUE
  )

zip_infrastructure <- naatbatt_facility_unique %>%
  group_by(facility_zip) %>%
  summarise(
    n_battery_facilities = n(),
    n_companies = n_distinct(company),
    n_lithium_related_facilities = sum(lithium_related, na.rm = TRUE),
    n_manufacturing_related_facilities = sum(battery_manufacturing_related, na.rm = TRUE),
    n_upstream_related_facilities = sum(upstream_materials_related, na.rm = TRUE),
    n_recycling_related_facilities = sum(recycling_related, na.rm = TRUE),
    has_any_battery_facility = as.integer(n_battery_facilities > 0),
    .groups = "drop"
  ) %>%
  rename(zipcode = facility_zip)

#====================================================
# 6. Hazardous waste
#====================================================
br_all <- map_dfr(
  br_files,
  ~ read_csv(.x, show_col_types = FALSE) %>% clean_names()
) %>%
  mutate(
    location_zip = str_extract(as.character(location_zip), "\\d{5}"),
    handler_id = str_squish(as.character(handler_id)),
    receiver_id = str_squish(as.character(receiver_id)),
    description = str_squish(as.character(description)),
    form_code = str_squish(as.character(form_code)),
    management_method = str_squish(as.character(management_method)),
    management_category = str_squish(as.character(management_category)),
    generation_tons = as.numeric(generation_tons),
    managed_tons = as.numeric(managed_tons),
    shipped_tons = as.numeric(shipped_tons),
    received_tons = as.numeric(received_tons),
    desc_upper = str_to_upper(coalesce(description, ""))
  )

br_lithium_waste <- br_all %>%
  mutate(
    lithium_battery_flag =
      str_detect(
        desc_upper,
        paste(
          c(
            "LITHIUM ION BATTER(Y|IES)",
            "LI[- ]?ION BATTER(Y|IES)",
            "LITHIUM METAL BATTER(Y|IES)",
            "WASTE LITHIUM ION BATTER(Y|IES)",
            "WASTE LITHIUM METAL BATTER(Y|IES)",
            "LITHIUM ION BATTER(Y|IES) CONTAINED IN EQUIPMENT",
            "LITHIUM ION BATTER(Y|IES) PACKED WITH EQUIPMENT",
            "LITHIUM METAL BATTER(Y|IES) CONTAINED IN EQUIPMENT",
            "LITHIUM METAL BATTER(Y|IES) PACKED WITH EQUIPMENT",
            "DAMAGED LITHIUM ION BATTER(Y|IES)",
            "DAMAGED/DEFECTIVE LITHIUM ION BATTER(Y|IES)",
            "DAMAGED/LEAKING LITHIUM ION BATTER(Y|IES)",
            "DAMAGED LITHIUM METAL BATTER(Y|IES)",
            "DAMAGED/DEFECTIVE LITHIUM METAL BATTER(Y|IES)",
            "LEAKING/BROKEN/DAMAGED LITHIUM METAL BATTER(Y|IES)",
            "BROKEN LITHIUM ION BATTER(Y|IES)",
            "BROKEN LITHIUM METAL BATTER(Y|IES)"
          ),
          collapse = "|"
        )
      ) &
      !str_detect(
        desc_upper,
        paste(
          c(
            "ELECTROLYTE", "CATHODE POWDER", "ACETONITRILE", "LITHIUM SALTS",
            "PACEMAKER", "E-CIGARETTE", "NICOTINE", "OTHER INORGANIC SOLIDS",
            "LITHIUM ALUMINUM HYDRIDE", "LAB PACK"
          ),
          collapse = "|"
        )
      )
  )

qc_lithium_desc <- br_lithium_waste %>%
  filter(lithium_battery_flag) %>%
  count(description, form_code, management_method, management_category, sort = TRUE)

write_csv(qc_lithium_desc, file.path(output_dir, "qc_lithium_battery_waste_descriptions.csv"))

zip_waste <- br_lithium_waste %>%
  filter(lithium_battery_flag, !is.na(location_zip)) %>%
  group_by(location_zip) %>%
  summarise(
    lithium_battery_waste_n_records = n(),
    lithium_battery_waste_n_handlers = n_distinct(handler_id[!is.na(handler_id)]),
    lithium_battery_waste_n_receivers = n_distinct(receiver_id[!is.na(receiver_id)]),
    lithium_battery_waste_generation_tons = sum(generation_tons, na.rm = TRUE),
    lithium_battery_waste_managed_tons = sum(managed_tons, na.rm = TRUE),
    lithium_battery_waste_shipped_tons = sum(shipped_tons, na.rm = TRUE),
    lithium_battery_waste_received_tons = sum(received_tons, na.rm = TRUE),
    lithium_battery_waste_has_any = 1L,
    .groups = "drop"
  ) %>%
  rename(zipcode = location_zip)

#====================================================
# 7. Merge analytic data
#====================================================
zip_analysis <- zip_outcomes %>%
  left_join(zip_infrastructure, by = "zipcode") %>%
  left_join(zip_waste, by = "zipcode") %>%
  mutate(
    across(
      c(
        n_battery_facilities, n_companies, n_lithium_related_facilities,
        n_manufacturing_related_facilities, n_upstream_related_facilities,
        n_recycling_related_facilities, has_any_battery_facility,
        lithium_battery_waste_n_records, lithium_battery_waste_n_handlers,
        lithium_battery_waste_n_receivers, lithium_battery_waste_generation_tons,
        lithium_battery_waste_managed_tons, lithium_battery_waste_shipped_tons,
        lithium_battery_waste_received_tons, lithium_battery_waste_has_any
      ),
      ~ coalesce(., 0)
    )
  )

#====================================================
# 8. ACS and RUCA
#====================================================
acs_year <- 2023
acs_vars <- c(
  total_population      = "B01003_001",
  median_income         = "B19013_001",
  poverty_numerator     = "B17001_002",
  poverty_denominator   = "B17001_001",
  nh_white              = "B03002_003",
  nh_black              = "B03002_004",
  hispanic              = "B03002_012",
  nh_asian              = "B03002_006",
  edu_total_25plus      = "B15003_001",
  edu_bachelor          = "B15003_022",
  edu_master            = "B15003_023",
  edu_professional      = "B15003_024",
  edu_doctorate         = "B15003_025",
  age_under5            = "B01001_003",
  age_5_9               = "B01001_004",
  age_10_14             = "B01001_005",
  age_15_17             = "B01001_006",
  age_under5_f          = "B01001_027",
  age_5_9_f             = "B01001_028",
  age_10_14_f           = "B01001_029",
  age_15_17_f           = "B01001_030",
  age_65_66             = "B01001_020",
  age_67_69             = "B01001_021",
  age_70_74             = "B01001_022",
  age_75_79             = "B01001_023",
  age_80_84             = "B01001_024",
  age_85plus            = "B01001_025",
  age_65_66_f           = "B01001_044",
  age_67_69_f           = "B01001_045",
  age_70_74_f           = "B01001_046",
  age_75_79_f           = "B01001_047",
  age_80_84_f           = "B01001_048",
  age_85plus_f          = "B01001_049"
)

acs_zcta_long <- get_acs(
  geography = "zcta",
  variables = acs_vars,
  year = acs_year,
  survey = "acs5",
  output = "tidy",
  geometry = FALSE
)

acs_covars <- acs_zcta_long %>%
  select(GEOID, variable, estimate) %>%
  pivot_wider(names_from = variable, values_from = estimate) %>%
  rename(zipcode = GEOID) %>%
  mutate(
    pct_poverty = if_else(poverty_denominator > 0, poverty_numerator / poverty_denominator, NA_real_),
    n_bachelors_plus = edu_bachelor + edu_master + edu_professional + edu_doctorate,
    pct_bachelors = if_else(edu_total_25plus > 0, n_bachelors_plus / edu_total_25plus, NA_real_),
    pct_nh_white = if_else(total_population > 0, nh_white / total_population, NA_real_),
    pct_nh_black = if_else(total_population > 0, nh_black / total_population, NA_real_),
    pct_hispanic = if_else(total_population > 0, hispanic / total_population, NA_real_),
    pct_nh_asian = if_else(total_population > 0, nh_asian / total_population, NA_real_),
    n_under18 = age_under5 + age_5_9 + age_10_14 + age_15_17 +
      age_under5_f + age_5_9_f + age_10_14_f + age_15_17_f,
    pct_under18 = if_else(total_population > 0, n_under18 / total_population, NA_real_),
    n_65plus = age_65_66 + age_67_69 + age_70_74 + age_75_79 + age_80_84 + age_85plus +
      age_65_66_f + age_67_69_f + age_70_74_f + age_75_79_f + age_80_84_f + age_85plus_f,
    pct_65plus = if_else(total_population > 0, n_65plus / total_population, NA_real_)
  ) %>%
  select(
    zipcode, total_population, median_income, pct_poverty, pct_bachelors,
    pct_nh_white, pct_nh_black, pct_hispanic, pct_nh_asian,
    pct_under18, pct_65plus
  )

zcta_shapes_area <- tigris::zctas(year = 2020, cb = TRUE) %>%
  st_transform(5070) %>%
  mutate(area_sqkm = as.numeric(st_area(geometry)) / 1e6) %>%
  st_drop_geometry() %>%
  transmute(zipcode = ZCTA5CE20, area_sqkm)

acs_covars <- acs_covars %>%
  left_join(zcta_shapes_area, by = "zipcode") %>%
  mutate(pop_density_sqkm = if_else(area_sqkm > 0, total_population / area_sqkm, NA_real_))

ruca_covars <- read_csv(ruca_file, show_col_types = FALSE) %>%
  clean_names() %>%
  mutate(
    zipcode = str_pad(str_extract(as.character(zip_code), "\\d{5}"), 5, pad = "0"),
    primary_ruca = as.numeric(primary_ruca)
  ) %>%
  transmute(
    zipcode,
    ruca_cat = case_when(
      is.na(primary_ruca) ~ NA_character_,
      primary_ruca == 1 ~ "Metropolitan core",
      primary_ruca > 1 & primary_ruca < 4 ~ "Metropolitan",
      primary_ruca >= 4 & primary_ruca < 7 ~ "Micropolitan",
      primary_ruca >= 7 ~ "Small town / Rural",
      TRUE ~ "Other"
    )
  ) %>%
  distinct(zipcode, .keep_all = TRUE)

analysis_dat <- zip_analysis %>%
  left_join(acs_covars, by = "zipcode") %>%
  left_join(ruca_covars, by = "zipcode") %>%
  filter(!is.na(state)) %>%
  mutate(
    log_population = log1p(total_population),
    log_pop_density_sqkm = log1p(pop_density_sqkm),
    log_n_linked_pws = log1p(lithium_n_pws),
    log_battery_infrastructure_count = log1p(n_battery_facilities),
    log_lithium_battery_waste_shipped_tons = log1p(lithium_battery_waste_shipped_tons),
    log_haz_waste_receiver_count = log1p(lithium_battery_waste_n_receivers),
    ruca_cat = factor(
      ruca_cat,
      levels = c("Metropolitan core", "Metropolitan", "Micropolitan", "Small town / Rural", "Other")
    )
  )

analysis_cc <- analysis_dat %>%
  filter(
    !is.na(log_population),
    !is.na(median_income),
    !is.na(pct_poverty),
    !is.na(pct_bachelors),
    !is.na(pct_nh_black),
    !is.na(pct_hispanic),
    !is.na(pct_nh_asian),
    !is.na(pct_under18),
    !is.na(pct_65plus),
    !is.na(lithium_n_pws)
  )

base_covars <- c(
  "factor(state)",
  "log_population",
  "median_income",
  "pct_poverty",
  "pct_bachelors",
  "pct_nh_black",
  "pct_hispanic",
  "pct_nh_asian",
  "pct_under18",
  "pct_65plus",
  "log_n_linked_pws"
)

if (any(!is.na(analysis_cc$log_pop_density_sqkm))) base_covars <- c(base_covars, "log_pop_density_sqkm")
if (any(!is.na(analysis_cc$ruca_cat))) base_covars <- c(base_covars, "ruca_cat")

#====================================================
# 9. Models
#====================================================
# Primary
model_waste_lithium_presence_primary <- lm(
  make_formula("log1p(lithium_mean_ng_l)", "lithium_battery_waste_has_any", base_covars),
  data = analysis_cc
)
model_waste_lithium_tons_primary <- lm(
  make_formula("log1p(lithium_mean_ng_l)", "log_lithium_battery_waste_shipped_tons", base_covars),
  data = analysis_cc
)
model_waste_pfas_presence_primary <- lm(
  make_formula("log1p(pfas_sum_mean_ng_l)", "lithium_battery_waste_has_any", base_covars),
  data = analysis_cc
)
model_waste_pfas_tons_primary <- lm(
  make_formula("log1p(pfas_sum_mean_ng_l)", "log_lithium_battery_waste_shipped_tons", base_covars),
  data = analysis_cc
)
model_waste_pfas_count_tons_primary <- glm(
  make_formula("pfas_n_analytes_detected", "log_lithium_battery_waste_shipped_tons", base_covars),
  data = analysis_cc,
  family = quasipoisson()
)

model_infra_lithium_presence_primary <- lm(
  make_formula("log1p(lithium_mean_ng_l)", "has_any_battery_facility", base_covars),
  data = analysis_cc
)
model_infra_lithium_count_primary <- lm(
  make_formula("log1p(lithium_mean_ng_l)", "log_battery_infrastructure_count", base_covars),
  data = analysis_cc
)
model_infra_pfas_presence_primary <- lm(
  make_formula("log1p(pfas_sum_mean_ng_l)", "has_any_battery_facility", base_covars),
  data = analysis_cc
)
model_infra_pfas_count_primary <- lm(
  make_formula("log1p(pfas_sum_mean_ng_l)", "log_battery_infrastructure_count", base_covars),
  data = analysis_cc
)
model_infra_pfas_detect_count_primary <- glm(
  make_formula("pfas_n_analytes_detected", "log_battery_infrastructure_count", base_covars),
  data = analysis_cc,
  family = quasipoisson()
)

# Sensitivity
waste_sens_covars <- c(base_covars, "log_battery_infrastructure_count")
infra_sens_covars <- c(base_covars, "log_haz_waste_receiver_count")

model_waste_lithium_presence_sens <- lm(
  make_formula("log1p(lithium_mean_ng_l)", "lithium_battery_waste_has_any", waste_sens_covars),
  data = analysis_cc
)
model_waste_lithium_tons_sens <- lm(
  make_formula("log1p(lithium_mean_ng_l)", "log_lithium_battery_waste_shipped_tons", waste_sens_covars),
  data = analysis_cc
)
model_waste_pfas_presence_sens <- lm(
  make_formula("log1p(pfas_sum_mean_ng_l)", "lithium_battery_waste_has_any", waste_sens_covars),
  data = analysis_cc
)
model_waste_pfas_tons_sens <- lm(
  make_formula("log1p(pfas_sum_mean_ng_l)", "log_lithium_battery_waste_shipped_tons", waste_sens_covars),
  data = analysis_cc
)
model_waste_pfas_count_tons_sens <- glm(
  make_formula("pfas_n_analytes_detected", "log_lithium_battery_waste_shipped_tons", waste_sens_covars),
  data = analysis_cc,
  family = quasipoisson()
)

model_infra_lithium_presence_sens <- lm(
  make_formula("log1p(lithium_mean_ng_l)", "has_any_battery_facility", infra_sens_covars),
  data = analysis_cc
)
model_infra_lithium_count_sens <- lm(
  make_formula("log1p(lithium_mean_ng_l)", "log_battery_infrastructure_count", infra_sens_covars),
  data = analysis_cc
)
model_infra_pfas_presence_sens <- lm(
  make_formula("log1p(pfas_sum_mean_ng_l)", "has_any_battery_facility", infra_sens_covars),
  data = analysis_cc
)
model_infra_pfas_count_sens <- lm(
  make_formula("log1p(pfas_sum_mean_ng_l)", "log_battery_infrastructure_count", infra_sens_covars),
  data = analysis_cc
)
model_infra_pfas_detect_count_sens <- glm(
  make_formula("pfas_n_analytes_detected", "log_battery_infrastructure_count", infra_sens_covars),
  data = analysis_cc,
  family = quasipoisson()
)

#====================================================
# 10. Table 1 (gtsummary)
#====================================================
table1_dat <- analysis_cc %>%
  mutate(
    waste_group = factor(lithium_battery_waste_has_any, levels = c(0, 1), labels = c("No", "Yes")),
    facility_group = factor(has_any_battery_facility, levels = c(0, 1), labels = c("No", "Yes")),
    lithium_detect_any = factor(lithium_detect_any, levels = c(0, 1), labels = c("No", "Yes")),
    pfas_detect_any = factor(pfas_detect_any, levels = c(0, 1), labels = c("No", "Yes"))
  )

table1_vars <- c(
  "lithium_mean_ng_l",
  "pfas_sum_mean_ng_l",
  "pfas_n_analytes_detected",
  "lithium_detect_any",
  "pfas_detect_any",
  "total_population",
  "median_income",
  "pct_poverty",
  "pct_bachelors",
  "pct_nh_black",
  "pct_hispanic",
  "pct_nh_asian",
  "pct_under18",
  "pct_65plus",
  "lithium_n_pws"
)
if ("pop_density_sqkm" %in% names(table1_dat) && any(!is.na(table1_dat$pop_density_sqkm))) table1_vars <- c(table1_vars, "pop_density_sqkm")
if ("ruca_cat" %in% names(table1_dat) && any(!is.na(table1_dat$ruca_cat))) table1_vars <- c(table1_vars, "ruca_cat")

tbl_waste <- table1_dat %>%
  select(waste_group, all_of(table1_vars)) %>%
  tbl_summary(
    by = waste_group,
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    type = list(
      all_continuous() ~ "continuous",
      all_categorical() ~ "categorical"
    ),
    value = list(
      lithium_detect_any ~ "Yes",
      pfas_detect_any ~ "Yes"
    ),
    digits = list(
      all_continuous() ~ 2,
      all_categorical() ~ c(0, 1)
    ),
    label = list(
      lithium_mean_ng_l ~ "Lithium mean, ng/L",
      pfas_sum_mean_ng_l ~ "Summed PFAS, ng/L",
      pfas_n_analytes_detected ~ "Detected PFAS analytes",
      lithium_detect_any ~ "Lithium detected",
      pfas_detect_any ~ "PFAS detected",
      total_population ~ "Population",
      median_income ~ "Median household income",
      pct_poverty ~ "Poverty proportion",
      pct_bachelors ~ "Bachelor's degree or higher",
      pct_nh_black ~ "Non-Hispanic Black proportion",
      pct_hispanic ~ "Hispanic proportion",
      pct_nh_asian ~ "Non-Hispanic Asian proportion",
      pct_under18 ~ "Population under 18",
      pct_65plus ~ "Population 65 or older",
      lithium_n_pws ~ "Linked public water systems",
      pop_density_sqkm ~ "Population density, per km²",
      ruca_cat ~ "RUCA category"
    ),
    missing = "no"
  ) %>%
  add_n() %>%
  modify_header(label ~ "**Characteristic**") %>%
  modify_spanning_header(all_stat_cols() ~ "**Lithium battery waste activity**")

tbl_facility <- table1_dat %>%
  select(facility_group, all_of(table1_vars)) %>%
  tbl_summary(
    by = facility_group,
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    type = list(
      all_continuous() ~ "continuous",
      all_categorical() ~ "categorical"
    ),
    value = list(
      lithium_detect_any ~ "Yes",
      pfas_detect_any ~ "Yes"
    ),
    digits = list(
      all_continuous() ~ 2,
      all_categorical() ~ c(0, 1)
    ),
    label = list(
      lithium_mean_ng_l ~ "Lithium mean, ng/L",
      pfas_sum_mean_ng_l ~ "Summed PFAS, ng/L",
      pfas_n_analytes_detected ~ "Detected PFAS analytes",
      lithium_detect_any ~ "Lithium detected",
      pfas_detect_any ~ "PFAS detected",
      total_population ~ "Population",
      median_income ~ "Median household income",
      pct_poverty ~ "Poverty proportion",
      pct_bachelors ~ "Bachelor's degree or higher",
      pct_nh_black ~ "Non-Hispanic Black proportion",
      pct_hispanic ~ "Hispanic proportion",
      pct_nh_asian ~ "Non-Hispanic Asian proportion",
      pct_under18 ~ "Population under 18",
      pct_65plus ~ "Population 65 or older",
      lithium_n_pws ~ "Linked public water systems",
      pop_density_sqkm ~ "Population density, per km²",
      ruca_cat ~ "RUCA category"
    ),
    missing = "no"
  ) %>%
  add_n() %>%
  modify_header(label ~ "**Characteristic**") %>%
  modify_spanning_header(all_stat_cols() ~ "**Lithium battery facility presence**")

table1_gtsummary <- tbl_merge(tbls = list(tbl_waste, tbl_facility)) %>%
  modify_caption("**Table 1. ZIP-code characteristics by lithium battery waste activity and battery facility presence**") %>%
  bold_labels()

gtsave(as_gt(table1_gtsummary), file.path(output_dir, "Table1_gtsummary_full.html"))

table1_csv <- table1_gtsummary$table_body %>%
  select(label, stat_1_1, stat_1_2, stat_2_1, stat_2_2) %>%
  rename(
    Characteristic = label,
    `Waste: No` = stat_1_1,
    `Waste: Yes` = stat_1_2,
    `Facility: No` = stat_2_1,
    `Facility: Yes` = stat_2_2
  )

write_csv(table1_csv, file.path(output_dir, "Table1_gtsummary_full.csv"))

#====================================================
# 11. Table 2 and Supplemental Table 1
#====================================================
table2_primary <- bind_rows(
  tidy_term(model_waste_lithium_presence_primary, "lithium_battery_waste_has_any", "Waste", "Presence (Yes vs No)", "Lithium mean concentration", "Beta"),
  tidy_term(model_waste_lithium_tons_primary, "log_lithium_battery_waste_shipped_tons", "Waste", "Shipped tons (log1p)", "Lithium mean concentration", "Beta"),
  tidy_term(model_waste_pfas_presence_primary, "lithium_battery_waste_has_any", "Waste", "Presence (Yes vs No)", "Summed PFAS concentration", "Beta"),
  tidy_term(model_waste_pfas_tons_primary, "log_lithium_battery_waste_shipped_tons", "Waste", "Shipped tons (log1p)", "Summed PFAS concentration", "Beta"),
  tidy_term(model_waste_pfas_count_tons_primary, "log_lithium_battery_waste_shipped_tons", "Waste", "Shipped tons (log1p)", "Detected PFAS analyte count", "IRR"),
  tidy_term(model_infra_lithium_presence_primary, "has_any_battery_facility", "Facility", "Presence (Yes vs No)", "Lithium mean concentration", "Beta"),
  tidy_term(model_infra_lithium_count_primary, "log_battery_infrastructure_count", "Facility", "Facility count (log1p)", "Lithium mean concentration", "Beta"),
  tidy_term(model_infra_pfas_presence_primary, "has_any_battery_facility", "Facility", "Presence (Yes vs No)", "Summed PFAS concentration", "Beta"),
  tidy_term(model_infra_pfas_count_primary, "log_battery_infrastructure_count", "Facility", "Facility count (log1p)", "Summed PFAS concentration", "Beta"),
  tidy_term(model_infra_pfas_detect_count_primary, "log_battery_infrastructure_count", "Facility", "Facility count (log1p)", "Detected PFAS analyte count", "IRR")
) %>%
  mutate(
    Result = case_when(
      estimate_type == "IRR" ~ paste0(round(estimate, 2), " (", round(conf.low, 2), ", ", round(conf.high, 2), ")"),
      TRUE ~ paste0(round(estimate, 3), " (", round(conf.low, 3), ", ", round(conf.high, 3), ")")
    ),
    `P value` = fmt_p(p.value)
  ) %>%
  select(
    Analysis = analysis,
    `Exposure metric` = exposure_metric,
    Outcome = outcome,
    `Estimate type` = estimate_type,
    Result,
    `P value`
  )

write_csv(table2_primary, file.path(output_dir, "Table2_primary_models.csv"))

supp_table1 <- bind_rows(
  tidy_term(model_waste_lithium_presence_sens, "lithium_battery_waste_has_any", "Waste sensitivity", "Presence (Yes vs No)", "Lithium mean concentration", "Beta"),
  tidy_term(model_waste_lithium_tons_sens, "log_lithium_battery_waste_shipped_tons", "Waste sensitivity", "Shipped tons (log1p)", "Lithium mean concentration", "Beta"),
  tidy_term(model_waste_pfas_presence_sens, "lithium_battery_waste_has_any", "Waste sensitivity", "Presence (Yes vs No)", "Summed PFAS concentration", "Beta"),
  tidy_term(model_waste_pfas_tons_sens, "log_lithium_battery_waste_shipped_tons", "Waste sensitivity", "Shipped tons (log1p)", "Summed PFAS concentration", "Beta"),
  tidy_term(model_waste_pfas_count_tons_sens, "log_lithium_battery_waste_shipped_tons", "Waste sensitivity", "Shipped tons (log1p)", "Detected PFAS analyte count", "IRR"),
  tidy_term(model_infra_lithium_presence_sens, "has_any_battery_facility", "Facility sensitivity", "Presence (Yes vs No)", "Lithium mean concentration", "Beta"),
  tidy_term(model_infra_lithium_count_sens, "log_battery_infrastructure_count", "Facility sensitivity", "Facility count (log1p)", "Lithium mean concentration", "Beta"),
  tidy_term(model_infra_pfas_presence_sens, "has_any_battery_facility", "Facility sensitivity", "Presence (Yes vs No)", "Summed PFAS concentration", "Beta"),
  tidy_term(model_infra_pfas_count_sens, "log_battery_infrastructure_count", "Facility sensitivity", "Facility count (log1p)", "Summed PFAS concentration", "Beta"),
  tidy_term(model_infra_pfas_detect_count_sens, "log_battery_infrastructure_count", "Facility sensitivity", "Facility count (log1p)", "Detected PFAS analyte count", "IRR")
) %>%
  mutate(
    Result = case_when(
      estimate_type == "IRR" ~ paste0(round(estimate, 2), " (", round(conf.low, 2), ", ", round(conf.high, 2), ")"),
      TRUE ~ paste0(round(estimate, 3), " (", round(conf.low, 3), ", ", round(conf.high, 3), ")")
    ),
    `P value` = fmt_p(p.value)
  ) %>%
  select(
    Analysis = analysis,
    `Exposure metric` = exposure_metric,
    Outcome = outcome,
    `Estimate type` = estimate_type,
    Result,
    `P value`
  )

write_csv(supp_table1, file.path(output_dir, "Supplemental_Table1_sensitivity_models.csv"))

#====================================================
# 12. Figure 1
#====================================================
fig1_dat <- bind_rows(
  tidy_term(model_waste_lithium_presence_primary, "lithium_battery_waste_has_any", "Waste", "Presence", "Lithium mean concentration", "Beta"),
  tidy_term(model_waste_pfas_presence_primary, "lithium_battery_waste_has_any", "Waste", "Presence", "Summed PFAS concentration", "Beta"),
  tidy_term(model_infra_lithium_presence_primary, "has_any_battery_facility", "Facility", "Presence", "Lithium mean concentration", "Beta"),
  tidy_term(model_infra_pfas_presence_primary, "has_any_battery_facility", "Facility", "Presence", "Summed PFAS concentration", "Beta"),
  tidy_term(model_waste_lithium_tons_primary, "log_lithium_battery_waste_shipped_tons", "Waste", "Shipped tons", "Lithium mean concentration", "Beta"),
  tidy_term(model_waste_pfas_tons_primary, "log_lithium_battery_waste_shipped_tons", "Waste", "Shipped tons", "Summed PFAS concentration", "Beta"),
  tidy_term(model_infra_lithium_count_primary, "log_battery_infrastructure_count", "Facility", "Facility count", "Lithium mean concentration", "Beta"),
  tidy_term(model_infra_pfas_count_primary, "log_battery_infrastructure_count", "Facility", "Facility count", "Summed PFAS concentration", "Beta")
) %>%
  mutate(
    label = paste0(analysis, "\n", exposure_metric, "\n", outcome),
    sig = sig_label(p.value),
    annot = paste0(
      "β=", format(round(estimate, 3), nsmall = 3),
      " (", format(round(conf.low, 3), nsmall = 3), ", ",
      format(round(conf.high, 3), nsmall = 3), ")",
      "\np=", fmt_p(p.value), " ", sig
    )
  ) %>%
  mutate(label = fct_rev(factor(label)))

x_rng <- range(c(fig1_dat$conf.low, fig1_dat$conf.high), na.rm = TRUE)
x_pad <- 0.22 * diff(x_rng)
annot_x <- max(fig1_dat$conf.high, na.rm = TRUE) + x_pad

figure1 <- ggplot(fig1_dat, aes(x = estimate, y = label)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.5, color = "grey40") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.18, linewidth = 0.7) +
  geom_point(aes(shape = sig != "NS"), size = 3) +
  geom_text(aes(x = annot_x, label = annot), hjust = 0, size = 3.1, lineheight = 1) +
  scale_shape_manual(values = c(1, 16), guide = "none") +
  coord_cartesian(
    xlim = c(min(fig1_dat$conf.low, na.rm = TRUE) - 0.05, annot_x + x_pad * 1.6),
    clip = "off"
  ) +
  labs(
    x = "Regression coefficient (95% CI)",
    y = NULL,
    caption = "* p<0.05, ** p<0.01, *** p<0.001; NS = not significant"
  ) +
  theme_pub() +
  theme(
    axis.text.y = element_text(size = 10, lineheight = 0.95),
    plot.margin = margin(5.5, 145, 5.5, 5.5)
  )

ggsave(
  file.path(output_dir, "Figure1_coefficient_plot.png"),
  figure1,
  width = 12,
  height = 7.5,
  dpi = 300
)

#====================================================
# 13. Figure 2
#====================================================
map_dat <- analysis_dat %>%
  mutate(zipcode = str_pad(as.character(zipcode), 5, pad = "0")) %>%
  select(
    zipcode, state, lithium_mean_ng_l, pfas_sum_mean_ng_l,
    pfas_n_analytes_detected, lithium_battery_waste_has_any,
    has_any_battery_facility
  ) %>%
  distinct(zipcode, .keep_all = TRUE)

zcta_sf <- tigris::zctas(year = 2020, cb = TRUE) %>%
  st_as_sf() %>%
  mutate(zipcode = str_pad(as.character(ZCTA5CE20), 5, pad = "0")) %>%
  select(zipcode, geometry)

map_sf <- zcta_sf %>%
  inner_join(map_dat, by = "zipcode") %>%
  st_make_valid() %>%
  filter(!st_is_empty(geometry)) %>%
  st_transform(4326)

facility_pts <- naatbatt_facility_unique %>%
  filter(!is.na(longitude), !is.na(latitude)) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) %>%
  st_make_valid() %>%
  filter(!st_is_empty(geometry))

waste_sf <- map_sf %>%
  filter(lithium_battery_waste_has_any == 1)

map_mainland <- map_sf %>% filter(state != "HI")
map_hawaii   <- map_sf %>% filter(state == "HI")

waste_mainland <- waste_sf %>% filter(state != "HI")
waste_hawaii   <- waste_sf %>% filter(state == "HI")

facility_mainland <- facility_pts %>%
  filter(longitude >= -125, longitude <= -66, latitude >= 24, latitude <= 50)

facility_hawaii <- facility_pts %>%
  filter(longitude >= -161, longitude <= -154, latitude >= 18, latitude <= 23)

pfas_cap <- as.numeric(quantile(map_sf$pfas_sum_mean_ng_l, 0.99, na.rm = TRUE))
lithium_cap <- as.numeric(quantile(map_sf$lithium_mean_ng_l, 0.99, na.rm = TRUE))

make_inset_map <- function(fill_var, fill_title, fill_cap, panel_title) {
  p_main <- ggplot() +
    geom_sf(data = map_mainland, aes(fill = .data[[fill_var]]), color = "grey85", linewidth = 0.08) +
    geom_sf(data = waste_mainland, fill = NA, color = "black", linewidth = 0.6) +
    geom_sf(data = facility_mainland, shape = 21, size = 1.2, stroke = 0.15,
            fill = "dodgerblue3", color = "white", alpha = 0.9) +
    scale_fill_gradient(
      low = "grey92", high = "darkred", na.value = "grey97",
      limits = c(0, fill_cap), oob = scales::squish, name = fill_title
    ) +
    coord_sf(xlim = c(-125, -66), ylim = c(24, 50), expand = FALSE) +
    labs(title = panel_title) +
    theme_map_pub() +
    theme(legend.position = "right", plot.margin = margin(8, 8, 8, 8))
  
  p_hi <- ggplot() +
    geom_sf(data = map_hawaii, aes(fill = .data[[fill_var]]), color = "grey85", linewidth = 0.12) +
    geom_sf(data = waste_hawaii, fill = NA, color = "black", linewidth = 0.4) +
    geom_sf(data = facility_hawaii, shape = 21, size = 1.2, stroke = 0.15,
            fill = "dodgerblue3", color = "white", alpha = 0.9) +
    scale_fill_gradient(
      low = "grey92", high = "darkred", na.value = "grey97",
      limits = c(0, fill_cap), oob = scales::squish, guide = "none"
    ) +
    coord_sf(xlim = c(-161, -154), ylim = c(18, 23), expand = FALSE) +
    theme_bw(base_size = 8) +
    theme(
      axis.title = element_blank(),
      axis.text = element_text(size = 4),
      axis.ticks = element_line(linewidth = 0.25),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      plot.margin = margin(2, 2, 2, 2)
    )
  
  p_main +
    inset_element(
      p_hi,
      left = 0.04, bottom = 0.06,
      right = 0.24, top = 0.28,
      align_to = "panel"
    )
}

panel_a <- make_inset_map("pfas_sum_mean_ng_l", "Summed PFAS\n(ng/L)", pfas_cap, "A. PFAS concentration")
panel_b <- make_inset_map("lithium_mean_ng_l", "Lithium\n(ng/L)", lithium_cap, "B. Lithium concentration")

figure2_final <- panel_a / panel_b +
  plot_layout(guides = "collect", heights = c(1, 1)) &
  theme(
    legend.position = "right",
    legend.key.height = unit(0.7, "cm"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9)
  )

figure2_final <- figure2_final +
  plot_annotation(
    title = "",
    subtitle = "",
    caption = "ZIP polygons are filled by concentration; black outlines indicate ZIPs with lithium battery waste activity; blue points indicate battery facilities"
  )

ggsave(
  file.path(output_dir, "Figure2_final_combined_PFAS_Lithium_inset.png"),
  figure2_final,
  width = 12,
  height = 12,
  dpi = 300
)

#====================================================
# 14. Save model summaries
#====================================================
save_model_summary(model_waste_lithium_presence_primary, "summary_waste_lithium_presence_primary.txt")
save_model_summary(model_waste_lithium_tons_primary, "summary_waste_lithium_tons_primary.txt")
save_model_summary(model_waste_pfas_presence_primary, "summary_waste_pfas_presence_primary.txt")
save_model_summary(model_waste_pfas_tons_primary, "summary_waste_pfas_tons_primary.txt")
save_model_summary(model_waste_pfas_count_tons_primary, "summary_waste_pfas_count_tons_primary.txt")

save_model_summary(model_infra_lithium_presence_primary, "summary_infra_lithium_presence_primary.txt")
save_model_summary(model_infra_lithium_count_primary, "summary_infra_lithium_count_primary.txt")
save_model_summary(model_infra_pfas_presence_primary, "summary_infra_pfas_presence_primary.txt")
save_model_summary(model_infra_pfas_count_primary, "summary_infra_pfas_count_primary.txt")
save_model_summary(model_infra_pfas_detect_count_primary, "summary_infra_pfas_detect_count_primary.txt")

save_model_summary(model_waste_lithium_presence_sens, "summary_waste_lithium_presence_sensitivity.txt")
save_model_summary(model_waste_lithium_tons_sens, "summary_waste_lithium_tons_sensitivity.txt")
save_model_summary(model_waste_pfas_presence_sens, "summary_waste_pfas_presence_sensitivity.txt")
save_model_summary(model_waste_pfas_tons_sens, "summary_waste_pfas_tons_sensitivity.txt")
save_model_summary(model_waste_pfas_count_tons_sens, "summary_waste_pfas_count_sensitivity.txt")

save_model_summary(model_infra_lithium_presence_sens, "summary_infra_lithium_presence_sensitivity.txt")
save_model_summary(model_infra_lithium_count_sens, "summary_infra_lithium_count_sensitivity.txt")
save_model_summary(model_infra_pfas_presence_sens, "summary_infra_pfas_presence_sensitivity.txt")
save_model_summary(model_infra_pfas_count_sens, "summary_infra_pfas_count_sensitivity.txt")
save_model_summary(model_infra_pfas_detect_count_sens, "summary_infra_pfas_count_sensitivity.txt")

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))