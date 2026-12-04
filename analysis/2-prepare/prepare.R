# _________________________________________________
# Purpose:
# Prepare one cohort extract for vaccination coverage and burden analyses
# _________________________________________________

# Preliminaries ----

# Import libraries
library("tidyverse")
library("dtplyr")
library("lubridate")
library("arrow")
library("here")
library("glue")

# Import custom functions
source(here("analysis", "0-lib", "design.R"))

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  cohort_id <- "rsv_2023_24"
} else {
  cohort_id <- args[[1]]
}

cohort_info <- cohort_info |>
  filter(cohort_id == .env$cohort_id)

cohort_id_value <- cohort_info$cohort_id[[1]]
target_value <- cohort_info$target[[1]]
cohort_value <- cohort_info$cohort[[1]]
cohort_start_date_value <- cohort_info$cohort_start_date[[1]]
cohort_end_date_value <- cohort_info$cohort_end_date[[1]]
cohort_end_days_value <- cohort_info$cohort_end_days[[1]]
#age_threshold_value <- cohort_info$age_threshold[[1]]
#clinical_priority_value <- cohort_info$clinical_priority[[1]]

output_dir <- here("output", "2-prepare", glue("prepare_{cohort_id}"))
fs::dir_create(output_dir)

options(width = 200)

# Import extract ----
if (length(args) == 0) {
  data_extract <- read_feather(
     here("analysis", "1-extract", "dummy-data", glue("dummy_{cohort_id}.arrow"))
   ) 
} else {
  data_extract <- read_feather(
    here("output", "1-extract", glue("extract_{cohort_id}.arrow"))
    )
}

capture.output(
  skimr::skim_without_charts(data_extract),
  file = fs::path(output_dir, "data_extract_skim.txt"),
  split = FALSE
)

vax_event_window <- 14L

# start of shingles vaccine programme
zoster_programme_start <- as.Date("2013-09-01")

# minimum age at vaccination for a record carrying each label to count as a shingles
# vaccine (vs potential chickenpox)
zostavax_min_age <- 50L # routine delivery to over-70; licensed to over-50s
shingrix_min_age <- 18L # routine delivery to over-18s with severe immunosuppression

# Zoster only: cohort includes infants, so set dates and products to NA for <18s
# to limit to shingles vaccination 
if (target_value == "Zoster") {

  data_extract <-
    data_extract |>
    mutate(
      first_vax_product_after_start = if_else(
        age >= shingrix_min_age, first_vax_product_after_start, NA_character_
      ),
      last_vax_product_before_start = if_else(
        age >= shingrix_min_age, last_vax_product_before_start, NA_character_
      ),

      across(
        c(
          first_vax_date_after_start_date,
          first_shingrix_code_after_start_date,
          first_zostavax_code_after_start_date,
          first_unknown_code_after_start_date,
          last_vax_date_before_start_date,
          last_shingrix_code_before_start_date,
          last_zostavax_code_before_start_date,
          last_unknown_code_before_start_date
        ),
        \(x) if_else(age >= shingrix_min_age, x, as.Date(NA))
      )
    )
}

# Prepare dataset ----

data_prepared <-
  data_extract |>
  lazy_dt() |>
  mutate(
    cohort_id = cohort_id_value,
    target = target_value,
    cohort = cohort_value,
    cohort_start_date = cohort_start_date_value,
    cohort_end_date = cohort_end_date_value,
    cohort_end_days = cohort_end_days_value,
    #age_threshold = age_threshold_value,

    all = "All",

    # demographics
    !!!standardise_demographic_characteristics,
    !!!standardise_primis_and_extended_characteristics) |>
  mutate(

    # eligibility
    # age_above_eligibility_threshold = age >= age_threshold,
    # 
    # # used to choose if the at risk group is all clinical risk variables
    # # or just immunosuppressed people
    # clinical_priority = .data[[clinical_priority_value]],
    # 
    # clinical_priority_only = clinical_priority & !age_above_eligibility_threshold,
    # 
    # any_eligibility = age_above_eligibility_threshold | clinical_priority | carehome_status,

    # baseline vaccination history
    baseline_vax_status = case_when(
      target == "Influenza" &
        last_vax_date_before_start_date >= cohort_start_date - years(1) ~ "Vaccinated",

      target == "Influenza" ~ "Unvaccinated",

      target == "COVID-19" &
        last_vax_date_before_start_date >= cohort_start_date - months(6) ~ "<6 months",

      target == "COVID-19" &
        last_vax_date_before_start_date >= cohort_start_date - months(12) ~ "6-11 months",

      target == "COVID-19" &
        !is.na(last_vax_date_before_start_date) ~ ">=12 months",

      target == "COVID-19" ~ "Unvaccinated",

      target == "RSV" &
        last_vax_date_before_start_date >= as.Date("2024-09-01") ~ "Vaccinated",

      target == "RSV" ~ "Unvaccinated",

      TRUE ~ NA_character_
    ) |>
      factor(),

    # censoring
    censor_date = pmin(
      deregistered_date,
      death_date,
      cohort_end_date,
      na.rm = TRUE
    ),

    # follow-up vaccination
    vax_time = as.integer(
      pmin(first_vax_date_after_start_date, death_date, censor_date, na.rm = TRUE) -
        cohort_start_date
    ) + 1L,

    vax_indicator =
      first_vax_date_after_start_date <= pmin(death_date, censor_date, na.rm = TRUE) &
      !is.na(first_vax_date_after_start_date),
   
    # primary care outcome: admitted
    primary_care_time = as.integer(
      pmin(primary_care_date, death_date, censor_date, na.rm = TRUE) -
        cohort_start_date
    ) + 1L,
    primary_care_indicator =
      primary_care_date <= pmin(death_date, censor_date, na.rm = TRUE) &
      !is.na(primary_care_date),

    # severe outcome: admitted
    admitted_time = as.integer(
      pmin(admitted_date, death_date, censor_date, na.rm = TRUE) -
        cohort_start_date
    ) + 1L,

    admitted_indicator =
      admitted_date <= pmin(death_date, censor_date, na.rm = TRUE) &
      !is.na(admitted_date),

    # severe outcome: primary diagnosis admitted
    admitted_primary_time = as.integer(
      pmin(admitted_primary_date, death_date, censor_date, na.rm = TRUE) -
        cohort_start_date
    ) + 1L,

    admitted_primary_indicator =
      admitted_primary_date <= pmin(death_date, censor_date, na.rm = TRUE) &
      !is.na(admitted_primary_date),

    # disease-specific death
    disease_death_time = as.integer(
      pmin(disease_death_date, death_date, censor_date, na.rm = TRUE) -
        cohort_start_date
    ) + 1L,

    disease_death_indicator =
      disease_death_date <= pmin(death_date, censor_date, na.rm = TRUE) &
      !is.na(disease_death_date),

    # all-cause death
    death_time = as.integer(
      pmin(death_date, censor_date, na.rm = TRUE) -
        cohort_start_date
    ) + 1L,

    death_indicator =
      death_date <= censor_date &
      !is.na(death_date),

    # deregistration
    deregistration_time = as.integer(
      pmin(deregistered_date, censor_date, na.rm = TRUE) -
        cohort_start_date
    ) + 1L,

    deregistration_indicator =
      deregistered_date <= censor_date &
      !is.na(deregistered_date),

    alive_and_registered = !death_indicator & !deregistration_indicator
  ) |>
  as_tibble() |>
  mutate(
    vax_status = case_when(
      vax_indicator ~ "vaccinated",
      death_date <= censor_date & !is.na(death_date) ~ "died",
      TRUE ~ "censored"
    ) |>
      factor(levels = c("censored", "vaccinated", "died")),

    # a vaccination can be recorded without a product name: label those "Unknown".
    # conditioning on the date keeps them distinct from people with no vaccination to
    # describe, whose product stays missing and is set to "(Missing)" by the across() below
    last_vax_product_before_start = if_else(
      !is.na(last_vax_date_before_start_date) & is.na(last_vax_product_before_start),
      "Unknown",
      as.character(last_vax_product_before_start)
    ),

    first_vax_product_after_start = if_else(
      !is.na(first_vax_date_after_start_date) & is.na(first_vax_product_after_start),
      "Unknown",
      as.character(first_vax_product_after_start)
    ),

    across(
      where(is.factor) | where(is.character),
      ~ fct_drop(fct_na_value_to_level(.x, level = "(Missing)"))
    )
  )

# Zoster only: vaccination product and era ----
if (target_value == "Zoster") {

  data_prepared <-
    data_prepared |>
    mutate(
      product_group = case_when(
        is.na(last_vax_date_before_start_date) ~ NA_character_,
        last_vax_product_before_start %in% zoster_product_shingrix ~ "Shingrix",
        last_vax_product_before_start %in% zoster_product_zostavax ~ "Zostavax",
        TRUE ~ "Unknown" # other Varicella-Zoster products listed as Unknown
        # due to age restrictions applied below, can reasonably attribute any Unknown to shingles rather than varicella
      ),

      # most recent date carrying each label, across the two sources
      last_shingrix_date = pmax_date(
        if_else(product_group == "Shingrix", last_vax_date_before_start_date, as.Date(NA)),
        last_shingrix_code_before_start_date
      ),
      last_zostavax_date = pmax_date(
        if_else(product_group == "Zostavax", last_vax_date_before_start_date, as.Date(NA)),
        last_zostavax_code_before_start_date
      ),
      last_unknown_date = pmax_date(
        if_else(product_group == "Unknown", last_vax_date_before_start_date, as.Date(NA)),
        last_unknown_code_before_start_date
      ),

      # guards: a record that fails one is dropped, so it cannot reappear under another label
      last_shingrix_date = if_else(
        last_shingrix_date >= zoster_programme_start &
          age_at_date(age, cohort_start_date, last_shingrix_date) >= shingrix_min_age,
        last_shingrix_date, as.Date(NA)
      ),
      last_zostavax_date = if_else(
        last_zostavax_date >= zoster_programme_start &
          age_at_date(age, cohort_start_date, last_zostavax_date) >= zostavax_min_age,
        last_zostavax_date, as.Date(NA)
      ),
      last_unknown_date = if_else(
        last_unknown_date >= zoster_programme_start &
          age_at_date(age, cohort_start_date, last_unknown_date) >= shingrix_min_age,
        last_unknown_date, as.Date(NA)
      ),

      # recomputed, so it reflects only the records that survive the guards
      last_vax_date_before_start_date = pmax_date(
        pmax_date(last_shingrix_date, last_zostavax_date),
        last_unknown_date
      ),

      shingrix_in_event =
        !is.na(last_shingrix_date) &
        last_shingrix_date >= (last_vax_date_before_start_date - vax_event_window),

      zostavax_in_event =
        !is.na(last_zostavax_date) &
        last_zostavax_date >= (last_vax_date_before_start_date - vax_event_window),

      baseline_vax_status = case_when(
        is.na(last_vax_date_before_start_date) ~ "Unvaccinated",
        shingrix_in_event & zostavax_in_event ~ "Unknown",
        shingrix_in_event ~ "Shingrix",
        zostavax_in_event ~ "Zostavax",
        TRUE ~ "Unknown"
      ) |>
        factor(levels = c("Unvaccinated", "Shingrix", "Zostavax", "Unknown")),

      baseline_vax_era = case_when(
        is.na(last_vax_date_before_start_date) ~ "Unvaccinated",
        last_vax_date_before_start_date >= as.Date("2023-09-01") ~ "Last dose Sep 2023 onwards",
        last_vax_date_before_start_date >= as.Date("2021-09-01") ~ "Last dose Sep 2021 - Aug 2023",
        TRUE ~ "Last dose before Sep 2021"
      ) |>
        factor(levels = factor_levels$baseline_vax_era),

      # first dose during follow-up, from either source, for the uptake curves
      first_vax_date_after_start_date = pmin_date(
        first_vax_date_after_start_date,
        pmin_date(
          pmin_date(first_shingrix_code_after_start_date, first_zostavax_code_after_start_date),
          first_unknown_code_after_start_date
        )
      ),

      # vax_time and vax_indicator are derived above from the product record alone, so
      # recomputed here now that the primary care codes have been folded in
      vax_time = as.integer(
        pmin(first_vax_date_after_start_date, death_date, censor_date, na.rm = TRUE) -
          cohort_start_date
      ) + 1L,

      vax_indicator =
        first_vax_date_after_start_date <= pmin(death_date, censor_date, na.rm = TRUE) &
        !is.na(first_vax_date_after_start_date)
    ) |>
    select(-shingrix_in_event, -zostavax_in_event)
}

# outcomes carried only by some targets: the RSV narrow phenotype, and post-herpetic
# neuralgia for zoster
extra_outcomes <- c(
  admitted_narrow         = "admitted_date_narrow",
  admitted_primary_narrow = "admitted_primary_date_narrow",
  disease_death_narrow    = "disease_death_date_narrow",
  phn                     = "phn_date"
)

for (prefix in names(extra_outcomes)) {
  date_col <- extra_outcomes[[prefix]]
  if (!date_col %in% names(data_prepared)) next
  data_prepared <- data_prepared |>
    mutate(
      "{prefix}_time" := as.integer(
        pmin(.data[[date_col]], death_date, censor_date, na.rm = TRUE) - cohort_start_date
      ) + 1L,
      "{prefix}_indicator" :=
        .data[[date_col]] <= pmin(death_date, censor_date, na.rm = TRUE) &
        !is.na(.data[[date_col]])
    )
}

# Zoster only: exclusion of recent zoster ----
if (target_value == "Zoster") {

  excluded <- data_prepared$recent_zoster | data_prepared$recent_phn

  # the phn outcome is limited to the first ever occurrence, so individuals with an
  # earlier episode leave that analysis only. counted among those already included, so
  # the steps do not overlap
  prior_phn <- !excluded & !is.na(data_prepared$phn_prior_date)

  exclusion_counts <- tibble(
    cohort_id = cohort_id,
    step = c(
      "1. Meeting eligibility criteria",
      "2. Excluded: zoster recorded in the year before cohort start",
      "3. Excluded: post-herpetic neuralgia in that year, without a zoster record",
      "4. Included in main zoster analysis",
      "5. Of those included, excluded from the post-herpetic neuralgia analysis: earlier episode",
      "6. Included in the post-herpetic neuralgia analysis"
    ),
    n = c(
      nrow(data_prepared),
      sum(data_prepared$recent_zoster),
      sum(data_prepared$recent_phn & !data_prepared$recent_zoster),
      sum(!excluded),
      sum(prior_phn),
      sum(!excluded & !prior_phn)
    )
  ) |>
    mutate(n_round10 = round_sdc(n)) |>
    select(-n)

  write_csv(
    exclusion_counts,
    fs::path(output_dir, glue("exclusion_counts_{cohort_id}.csv"))
  )

  data_prepared <- data_prepared |> filter(!recent_zoster, !recent_phn)
}

# Checks ----

time_check <- data_prepared |>
  summarise(
    min_vax_time = min(vax_time, na.rm = TRUE),
    min_primary_care_time = min(primary_care_time, na.rm = TRUE),
    min_admitted_time = min(admitted_time, na.rm = TRUE),
    min_admitted_primary_time = min(admitted_primary_time, na.rm = TRUE),
    min_disease_death_time = min(disease_death_time, na.rm = TRUE),
    min_death_time = min(death_time, na.rm = TRUE),
    min_deregistration_time = min(deregistration_time, na.rm = TRUE)
  )

print(time_check)

capture.output(
  skimr::skim_without_charts(data_prepared),
  file = fs::path(output_dir, "data_prepared_skim.txt"),
  split = FALSE
)

write_feather(
  data_prepared,
  fs::path(output_dir, glue("prepare_{cohort_id}.arrow"))
)

# minimum number of doses for a product to appear in the vaccine product table
vax_prod_min <- 1000L

# Prepare vaccine product table by month and age group, for vaccinations given during follow-up
vax_prod_table <-
  data_prepared |>
  # vax_indicator is TRUE when the first vaccination on or after cohort start falls on or
  # before the person's death / deregistration / cohort end, so this keeps only the
  # vaccinations given during their follow-up, and drops anyone never vaccinated
  filter(vax_indicator) |>
  transmute(
    date = first_vax_date_after_start_date,
    product = first_vax_product_after_start,
    # age groups for this table only, so not added to the shared subgroup definitions
    age_group = cut(
      age,
      breaks = c(-Inf, 18, 65, Inf),
      labels = c("under 18", "18-64", "65+"),
      right = FALSE
    )
  ) |>
  # drop rarely used products, counted over the whole cohort before any stratification
  filter(n() >= vax_prod_min, .by = product) |>
  mutate(
    month_year = floor_date(date, "month")
  ) |>
  count(age_group, product, month_year, name = "n_round10") |>
  arrange(month_year) |>
  mutate(
    # no cohort runs for more than a year, so the month alone identifies the column
    month = factor(format(month_year, "%b"), levels = unique(format(month_year, "%b"))),
    n_round10 = round_sdc(n_round10)
  ) |>
  select(-month_year) |>
  # one row per age group and product, one column per month of the cohort
  pivot_wider(
    names_from = month,
    values_from = n_round10,
    names_expand = TRUE,
    values_fill = 0
  ) |>
  arrange(age_group, product)

write_csv(
  vax_prod_table,
  fs::path(output_dir, glue("vax_prod_table_{cohort_id}.csv"))
)

# Table 1 ----
# This information is inside each adjusted_estimates()
# table1_summary <- function(...) {
#   group_names <- c(...)

#   summary_table <-
#     data_prepared |>
#     group_by(across(all_of(group_names))) |>
#     lazy_dt() |>
#     summarise(
#       target = first(target),
#       cohort_id = first(cohort_id),
#       cohort = first(cohort),

#       number_total_subgroup = n(),

#       number_baseline_vax_status_vaccinated =
#         sum(baseline_vax_status == "Vaccinated", na.rm = TRUE),

#       number_baseline_vax_status_unvaccinated =
#         sum(baseline_vax_status == "Unvaccinated", na.rm = TRUE),

#       number_baseline_vax_status_less_than_6_months =
#         sum(baseline_vax_status == "<6 months", na.rm = TRUE),

#       number_baseline_vax_status_6_11_months =
#         sum(baseline_vax_status == "6-11 months", na.rm = TRUE),

#       number_baseline_vax_status_12_months_or_more =
#         sum(baseline_vax_status == ">=12 months", na.rm = TRUE),

#       number_vax_post_index_date =
#         sum(vax_indicator, na.rm = TRUE),

#       number_admitted =
#         sum(admitted_indicator, na.rm = TRUE),

#       number_admitted_primary =
#         sum(admitted_primary_indicator, na.rm = TRUE),

#       number_disease_death =
#         sum(disease_death_indicator, na.rm = TRUE),

#       number_all_cause_death =
#         sum(death_indicator, na.rm = TRUE),

#       number_deregistered =
#         sum(deregistration_indicator, na.rm = TRUE),

#       .groups = "drop"
#     ) |>
#     as_tibble()

#   return(summary_table)
# }

# table1 <-
#   level_combos |>
#   mutate(
#     table1 = map2(
#       group1, group2,
#       .f = function(x, y) {
#         if (is.na(y)) y <- NULL

#         lookup <- c(
#           group1_value = x,
#           group2_value = y
#         )

#         table1_summary(x, y) |>
#           mutate(across(c(all_of(c(x, y))), as.character)) |>
#           rename(any_of(lookup))
#       }
#     )
#   ) |>
#   unnest(table1) |>
#   select(
#     target,
#     cohort_id,
#     cohort,
#     group1,
#     group1_value,
#     group2,
#     group2_value,
#     everything()
#   )

# Save ----
# write_csv(
#   table1,
#   fs::path(output_dir, glue("table1_{cohort_id}.csv"))
# )
