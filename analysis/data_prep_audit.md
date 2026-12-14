Mowtivation Data Preparation
================

- [Setup](#setup)
- [Packages](#packages)
- [File paths](#file-paths)
- [Import raw data](#import-raw-data)
- [Initial data checks](#initial-data-checks)
  - [Site-year structure](#site-year-structure)
  - [Identifier checks](#identifier-checks)
  - [Missing values](#missing-values)
- [Prepare dataset](#prepare-dataset)
- [Experimental design and treatment
  assignments](#experimental-design-and-treatment-assignments)
- [Validate experimental structure](#validate-experimental-structure)
- [Conversions](#conversions)
- [Validate processed measurements](#validate-processed-measurements)
- [Compare with existing processed
  dataset](#compare-with-existing-processed-dataset)
- [Save audit candidate](#save-audit-candidate)

This document imports the raw Mowtivation plot-level dataset, checks its
structure, applies documented data preparation steps, and saves the
processed dataset used by the outcome-specific analyses. This audit
draft adds design metadata and writes a separate candidate RDS; it does
not overwrite the existing analysis dataset.

# Setup

# Packages

``` r
library(tidyverse)
library(readxl)
library(janitor)
library(here)
```

# File paths

``` r
raw_file <- here(
  "data", "raw", "All Treatments", "combined_raw.xlsx"
)

deviation_file <- here("data", "raw", "treatment_deviations.csv")
processed_dir <- here("data", "processed")
baseline_file <- file.path(processed_dir, "combined_processed.rds")
candidate_file <- file.path(processed_dir, "combined_processed_audit.rds")

stopifnot(file.exists(raw_file), file.exists(deviation_file),
          file.exists(baseline_file))
```

# Import raw data

``` r
raw_data <- read_excel(raw_file) |>
  clean_names()

glimpse(raw_data)
```

    ## Rows: 60
    ## Columns: 18
    ## $ id                     <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_2023_B1_…
    ## $ location               <chr> "V", "V", "V", "V", "V", "V", "V", "V", "V", "V…
    ## $ year                   <dbl> 2023, 2023, 2023, 2023, 2023, 2023, 2023, 2023,…
    ## $ block                  <dbl> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4,…
    ## $ plot                   <dbl> 101, 102, 103, 104, 105, 201, 202, 203, 204, 20…
    ## $ treatment              <chr> "TIM", "TIC", "RIM", "RNO", "RIC", "RIC", "RNO"…
    ## $ cereal_rye_variety     <chr> "Aroostook", "Aroostook", "Aroostook", "Aroosto…
    ## $ bean_emergence         <dbl> 46.5, 42.5, 36.5, 41.0, 41.0, 36.5, 39.0, 40.0,…
    ## $ bean_biomass           <dbl> 223.740, 267.460, 217.890, 207.675, 230.285, 20…
    ## $ inrow_weed_biomass     <dbl> 19.000, 30.975, 0.950, 0.660, 0.495, 6.395, 1.4…
    ## $ interrow_weed_biomass  <dbl> 44.490, 0.720, 6.890, 45.735, 22.025, 19.460, 2…
    ## $ weed_biomass           <dbl> 63.490, 31.695, 7.840, 46.395, 22.520, 25.855, …
    ## $ inrow_mulch_biomass    <chr> "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA",…
    ## $ interrow_mulch_biomass <chr> "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA",…
    ## $ mulch_biomass          <chr> "NA", "NA", "285.95", "241.03000000000003", "30…
    ## $ bean_population        <dbl> 34.5, 39.5, 37.5, 35.0, 39.0, 33.5, 34.0, 32.0,…
    ## $ bean_yield             <dbl> 417.21, 565.54, 449.93, 412.59, 473.79, 484.04,…
    ## $ seed_weight            <dbl> 17.1200, 17.4750, 16.7525, 16.1450, 17.0475, 17…

# Initial data checks

## Site-year structure

``` r
raw_data |>
  count(location, year)
```

    ## # A tibble: 3 × 3
    ##   location  year     n
    ##   <chr>    <dbl> <int>
    ## 1 O2E       2024    20
    ## 2 O2W       2024    20
    ## 3 V         2023    20

``` r
raw_data |>
  count(location, year, treatment)
```

    ## # A tibble: 15 × 4
    ##    location  year treatment     n
    ##    <chr>    <dbl> <chr>     <int>
    ##  1 O2E       2024 RIC           4
    ##  2 O2E       2024 RIM           4
    ##  3 O2E       2024 RNO           4
    ##  4 O2E       2024 TIC           4
    ##  5 O2E       2024 TIM           4
    ##  6 O2W       2024 RIC           4
    ##  7 O2W       2024 RIM           4
    ##  8 O2W       2024 RNO           4
    ##  9 O2W       2024 TIC           4
    ## 10 O2W       2024 TIM           4
    ## 11 V         2023 RIC           4
    ## 12 V         2023 RIM           4
    ## 13 V         2023 RNO           4
    ## 14 V         2023 TIC           4
    ## 15 V         2023 TIM           4

## Identifier checks

``` r
raw_data |>
  summarise(
    n_rows = n(),
    n_unique_ids = n_distinct(id),
    n_unique_plot_records = n_distinct(location, year, block, plot),
    duplicate_ids = sum(duplicated(id)),
    duplicate_plot_records = sum(
      duplicated(paste(location, year, block, plot, sep = "_"))
    )
  )
```

    ## # A tibble: 1 × 5
    ##   n_rows n_unique_ids n_unique_plot_records duplicate_ids duplicate_plot_records
    ##    <int>        <int>                 <int>         <int>                  <int>
    ## 1     60           60                    60             0                      0

## Missing values

``` r
raw_data |>
  summarise(across(everything(), ~ sum(is.na(.)))) |>
  pivot_longer(
    cols = everything(),
    names_to = "variable",
    values_to = "n_missing"
  ) |>
  filter(n_missing > 0)
```

    ## # A tibble: 0 × 2
    ## # ℹ 2 variables: variable <chr>, n_missing <int>

# Prepare dataset

``` r
processed_data <- raw_data |>
  mutate(
    cereal_rye_variety = recode(
      cereal_rye_variety,
      "aroostook" = "Aroostook",
      "nd gardner" = "ND Gardner"
    ),
    site_year = paste(location, year, sep = "_"),
    treatment = factor(
      treatment,
      levels = c("RNO", "RIM", "RIC", "TIM", "TIC")
    ),
    location = factor(location, levels = c("V", "O2W", "O2E")),
    year = as.integer(year),
    block = as.factor(block),
    plot = as.integer(plot)
  )
```

# Experimental design and treatment assignments

Each site-year contains four blocks. Each block contains one tilled main
plot (two subplots) and one rolled main plot (three subplots). The five
management systems are not a complete factorial. The original `id` and
`treatment` columns are retained; `treatment` denotes implemented
management.

The existing deviation CSV is the source of original assignments for the
eight affected subplots. All other assignments equal the implemented
management. Termination labels are intentionally generic (tilled and
rolled), not implement-specific. Identifiers use the underscore
convention of the peak weed data preparation workflow.

``` r
treatment_levels <- levels(processed_data$treatment)
method_lookup <- c(RNO = "rolled", RIM = "rolled", RIC = "rolled",
                   TIM = "tilled", TIC = "tilled")
keys <- c("site_year", "plot")

observed <- processed_data |>
  transmute(site_year, plot, treatment = as.character(treatment))

deviations <- read_csv(
  deviation_file,
  col_types = cols(.default = col_character(), plot = col_integer()),
  show_col_types = FALSE
)

stopifnot(
  nrow(deviations) == 8L,
  !anyNA(deviations),
  !anyDuplicated(deviations[keys]),
  !anyNA(observed),
  !anyDuplicated(observed[keys]),
  nrow(anti_join(deviations, observed, by = keys)) == 0L,
  all(deviations$treatment_assigned %in% c("RIC", "RNO")),
  all(deviations$treatment_implemented %in% c("RIC", "RNO")),
  all(deviations$treatment_assigned != deviations$treatment_implemented)
)

# Validate recorded actual management before joining the metadata.
matched <- deviations |>
  left_join(observed, by = keys)
stopifnot(all(matched$treatment_implemented == matched$treatment))

processed_data <- processed_data |>
  left_join(
    deviations |> select(all_of(keys), treatment_assigned),
    by = keys
  ) |>
  mutate(
    treatment_implemented = treatment,
    treatment_assigned = factor(
      coalesce(treatment_assigned, as.character(treatment)),
      levels = treatment_levels
    ),
    treatment_deviation = treatment_assigned != treatment_implemented,
    termination_method = factor(
      unname(method_lookup[as.character(treatment_assigned)]),
      levels = c("rolled", "tilled")
    ),
    plot_id = paste(site_year, plot, sep = "_"),
    block_id = paste(site_year, block, sep = "_"),
    main_plot_id = paste(block_id, termination_method, sep = "_")
  )
```

# Validate experimental structure

Checks describe the known realized design, not a test of the historical
randomization procedure. Assignment deviations must remain within rolled
main plots and preserve one of each management system in every block.

``` r
main_plots <- processed_data |>
  count(site_year, block_id, main_plot_id, termination_method)

blocks <- processed_data |>
  group_by(site_year, block_id) |>
  summarise(n_subplots = n(), n_main_plots = n_distinct(main_plot_id),
            n_assigned = n_distinct(treatment_assigned),
            n_implemented = n_distinct(treatment_implemented),
            .groups = "drop")

sites <- blocks |> count(site_year, name = "n_blocks")
affected <- processed_data |> filter(treatment_deviation)

design_columns <- c("site_year", "block", "plot", "treatment", "plot_id",
                    "block_id", "main_plot_id", "termination_method",
                    "treatment_assigned", "treatment_implemented",
                    "treatment_deviation")

stopifnot(
  !anyNA(processed_data[design_columns]),
  nrow(processed_data) == 60L,
  n_distinct(processed_data$plot_id) == 60L,
  setequal(sites$site_year, c("V_2023", "O2E_2024", "O2W_2024")),
  all(sites$n_blocks == 4L),
  nrow(blocks) == 12L,
  all(as.character(processed_data$block) %in% as.character(1:4)),
  all(processed_data$plot %/% 100L == as.integer(as.character(processed_data$block))),
  all(processed_data$plot %% 100L %in% 1:5),
  all(blocks$n_subplots == 5L),
  all(blocks$n_main_plots == 2L),
  all(blocks$n_assigned == 5L),
  all(blocks$n_implemented == 5L),
  nrow(main_plots) == 24L,
  all(main_plots$n == if_else(main_plots$termination_method == "rolled", 3L, 2L)),
  all(as.character(processed_data$termination_method) ==
        unname(method_lookup[as.character(processed_data$treatment_implemented)])),
  nrow(affected) == 8L,
  n_distinct(affected$main_plot_id) == 4L,
  all(affected$termination_method == "rolled"),
  all(count(affected, main_plot_id)$n == 2L)
)

processed_data |>
  group_by(site_year) |>
  summarise(n_blocks = n_distinct(block_id),
            n_main_plots = n_distinct(main_plot_id),
            n_subplots = n_distinct(plot_id),
            n_deviations = sum(treatment_deviation), .groups = "drop")
```

    ## # A tibble: 3 × 5
    ##   site_year n_blocks n_main_plots n_subplots n_deviations
    ##   <chr>        <int>        <int>      <int>        <int>
    ## 1 O2E_2024         4            8         20            2
    ## 2 O2W_2024         4            8         20            2
    ## 3 V_2023           4            8         20            4

``` r
affected |>
  select(site_year, plot, main_plot_id, treatment_assigned,
         treatment_implemented) |>
  arrange(site_year, plot)
```

    ## # A tibble: 8 × 5
    ##   site_year  plot main_plot_id      treatment_assigned treatment_implemented
    ##   <chr>     <int> <chr>             <fct>              <fct>                
    ## 1 O2E_2024    401 O2E_2024_4_rolled RIC                RNO                  
    ## 2 O2E_2024    402 O2E_2024_4_rolled RNO                RIC                  
    ## 3 O2W_2024    401 O2W_2024_4_rolled RIC                RNO                  
    ## 4 O2W_2024    402 O2W_2024_4_rolled RNO                RIC                  
    ## 5 V_2023      104 V_2023_1_rolled   RIC                RNO                  
    ## 6 V_2023      105 V_2023_1_rolled   RNO                RIC                  
    ## 7 V_2023      401 V_2023_4_rolled   RNO                RIC                  
    ## 8 V_2023      402 V_2023_4_rolled   RIC                RNO

# Conversions

``` r
# Conversion constants
biomass_sample_area_m2 <- 0.5
row_spacing_m <- 0.762               # 30-inch rows
ha_to_ac <- 2.47105
kg_ha_to_lb_ac <- 0.892179
lb_ac_to_kg_ha <- 1.12085
lb_per_bu <- 60
g_per_lb <- 454
sqft_per_ac <- 43560
bean_yield_area_ft2 <- 16.4          # 2 m of 30-inch row

yield_moisture_factor <-
  (100 - 0.00001) / (100 - 13)

# Ensure measurement columns are numeric before calculating.
# Blank cells and common text-coded missing values become NA.
numeric_source_cols <- c(
  "bean_emergence",
  "bean_biomass",
  "inrow_weed_biomass",
  "interrow_weed_biomass",
  "weed_biomass",
  "inrow_mulch_biomass",
  "interrow_mulch_biomass",
  "mulch_biomass",
  "bean_population",
  "bean_yield",
  "seed_weight"
)

processed_data <- processed_data |>
  mutate(
    across(
      all_of(numeric_source_cols),
      ~ {
        x <- as.character(.x)
        x[x %in% c("", "NA", "N/A")] <- NA_character_
        as.numeric(x)
      }
    )
  ) |>
  mutate(
    # Biomass: all measurements converted using the 0.5 m2 basis
    bean_biomass_kg_ha =
      (bean_biomass / .env$biomass_sample_area_m2) * 10,
    bean_biomass_lb_ac =
      bean_biomass_kg_ha * .env$kg_ha_to_lb_ac,

    weed_biomass_kg_ha =
      (weed_biomass / .env$biomass_sample_area_m2) * 10,
    weed_biomass_lb_ac =
      weed_biomass_kg_ha * .env$kg_ha_to_lb_ac,

    inrow_weed_biomass_kg_ha =
      (inrow_weed_biomass / .env$biomass_sample_area_m2) * 10,
    inrow_weed_biomass_lb_ac =
      inrow_weed_biomass_kg_ha * .env$kg_ha_to_lb_ac,

    interrow_weed_biomass_kg_ha =
      (interrow_weed_biomass / .env$biomass_sample_area_m2) * 10,
    interrow_weed_biomass_lb_ac =
      interrow_weed_biomass_kg_ha * .env$kg_ha_to_lb_ac,

    mulch_biomass_kg_ha =
      (mulch_biomass / .env$biomass_sample_area_m2) * 10,
    mulch_biomass_lb_ac =
      mulch_biomass_kg_ha * .env$kg_ha_to_lb_ac,

    inrow_mulch_biomass_kg_ha =
      (inrow_mulch_biomass / .env$biomass_sample_area_m2) * 10,
    inrow_mulch_biomass_lb_ac =
      inrow_mulch_biomass_kg_ha * .env$kg_ha_to_lb_ac,

    interrow_mulch_biomass_kg_ha =
      (interrow_mulch_biomass / .env$biomass_sample_area_m2) * 10,
    interrow_mulch_biomass_lb_ac =
      interrow_mulch_biomass_kg_ha * .env$kg_ha_to_lb_ac,

    # Counts: plants per meter of row to plants per hectare and acre
    bean_emergence_plants_ha =
      (bean_emergence / .env$row_spacing_m) * 10000,
    bean_emergence_plants_ac =
      bean_emergence_plants_ha / .env$ha_to_ac,

    bean_population_plants_ha =
      (bean_population / .env$row_spacing_m) * 10000,
    bean_population_plants_ac =
      bean_population_plants_ha / .env$ha_to_ac,

    # Yield: adjust near-zero-moisture sample weight to 13% moisture
    bean_yield_adj_lbs_acre =
      ((bean_yield / .env$g_per_lb) /
         (.env$bean_yield_area_ft2 / .env$sqft_per_ac)) *
      .env$yield_moisture_factor,

    bean_yield_adj_bu_acre =
      bean_yield_adj_lbs_acre / .env$lb_per_bu,

    bean_yield_adj_kg_ha =
      bean_yield_adj_lbs_acre * .env$lb_ac_to_kg_ha,

    # Seed weight: retain measured g per 100 seeds and standardize to
    # 13% moisture using the same near-zero initial moisture assumption as yield.
    # Seed moisture was not measured; this is an assumed-moisture correction.
    seed_weight_g_100 = seed_weight,
    seed_weight_13pct_g_100 =
      seed_weight_g_100 * .env$yield_moisture_factor
  )
```

# Validate processed measurements

All biomass components are expressed per 0.5 m2 of cropped land,
including in-row and inter-row components. Missing mulch values in
tilled plots are structural. Zone-specific mulch data are not available
for all rolled plots. No missing values are replaced with zeros.

``` r
required_measurements <- c("bean_emergence", "bean_biomass",
  "inrow_weed_biomass", "interrow_weed_biomass", "weed_biomass",
  "bean_population", "bean_yield", "seed_weight")

stopifnot(
  !anyNA(processed_data[required_measurements]),
  all(vapply(processed_data[numeric_source_cols],
             function(x) all(is.finite(x[!is.na(x)]) & x[!is.na(x)] >= 0),
             logical(1))),
  all(abs(processed_data$weed_biomass_kg_ha -
          processed_data$inrow_weed_biomass_kg_ha -
          processed_data$interrow_weed_biomass_kg_ha) < 1e-6),
  all(is.na(processed_data$mulch_biomass) ==
        (processed_data$termination_method == "tilled")),
  identical(processed_data$treatment, processed_data$treatment_implemented)
)

processed_data |>
  summarise(across(all_of(numeric_source_cols),
                   list(missing = ~sum(is.na(.)),
                        zero = ~sum(. == 0, na.rm = TRUE)))) |>
  pivot_longer(everything(), names_to = c("variable", ".value"),
               names_pattern = "(.*)_(missing|zero)$")
```

    ## # A tibble: 11 × 3
    ##    variable               missing  zero
    ##    <chr>                    <int> <int>
    ##  1 bean_emergence               0     0
    ##  2 bean_biomass                 0     0
    ##  3 inrow_weed_biomass           0    18
    ##  4 interrow_weed_biomass        0    13
    ##  5 weed_biomass                 0     7
    ##  6 inrow_mulch_biomass         36     0
    ##  7 interrow_mulch_biomass      36     0
    ##  8 mulch_biomass               24     0
    ##  9 bean_population              0     0
    ## 10 bean_yield                   0     0
    ## 11 seed_weight                  0     0

# Compare with existing processed dataset

Use the current production RDS as a baseline. Compare physical subplot
keys, row order, all original columns, classes, factor levels and
values. An exact comparison is intentional: this revision should change
metadata only. If it fails, investigate rather than overwrite the
baseline.

``` r
baseline <- readRDS(baseline_file)
stopifnot(all(names(baseline) %in% names(processed_data)),
          nrow(baseline) == nrow(processed_data))

baseline_keys <- paste(baseline$site_year, baseline$plot, sep = "_")
stopifnot(!anyDuplicated(baseline_keys),
          identical(baseline_keys, processed_data$plot_id))

column_check <- tibble(
  variable = names(baseline),
  unchanged = vapply(names(baseline), function(nm) {
    identical(baseline[[nm]], processed_data[[nm]])
  }, logical(1))
)
print(column_check, n = Inf)
```

    ## # A tibble: 42 × 2
    ##    variable                     unchanged
    ##    <chr>                        <lgl>    
    ##  1 id                           TRUE     
    ##  2 location                     TRUE     
    ##  3 year                         TRUE     
    ##  4 block                        TRUE     
    ##  5 plot                         TRUE     
    ##  6 treatment                    TRUE     
    ##  7 cereal_rye_variety           TRUE     
    ##  8 bean_emergence               TRUE     
    ##  9 bean_biomass                 TRUE     
    ## 10 inrow_weed_biomass           TRUE     
    ## 11 interrow_weed_biomass        TRUE     
    ## 12 weed_biomass                 TRUE     
    ## 13 inrow_mulch_biomass          TRUE     
    ## 14 interrow_mulch_biomass       TRUE     
    ## 15 mulch_biomass                TRUE     
    ## 16 bean_population              TRUE     
    ## 17 bean_yield                   TRUE     
    ## 18 seed_weight                  TRUE     
    ## 19 site_year                    TRUE     
    ## 20 bean_biomass_kg_ha           TRUE     
    ## 21 bean_biomass_lb_ac           TRUE     
    ## 22 weed_biomass_kg_ha           TRUE     
    ## 23 weed_biomass_lb_ac           TRUE     
    ## 24 inrow_weed_biomass_kg_ha     TRUE     
    ## 25 inrow_weed_biomass_lb_ac     TRUE     
    ## 26 interrow_weed_biomass_kg_ha  TRUE     
    ## 27 interrow_weed_biomass_lb_ac  TRUE     
    ## 28 mulch_biomass_kg_ha          TRUE     
    ## 29 mulch_biomass_lb_ac          TRUE     
    ## 30 inrow_mulch_biomass_kg_ha    TRUE     
    ## 31 inrow_mulch_biomass_lb_ac    TRUE     
    ## 32 interrow_mulch_biomass_kg_ha TRUE     
    ## 33 interrow_mulch_biomass_lb_ac TRUE     
    ## 34 bean_emergence_plants_ha     TRUE     
    ## 35 bean_emergence_plants_ac     TRUE     
    ## 36 bean_population_plants_ha    TRUE     
    ## 37 bean_population_plants_ac    TRUE     
    ## 38 bean_yield_adj_lbs_acre      TRUE     
    ## 39 bean_yield_adj_bu_acre       TRUE     
    ## 40 bean_yield_adj_kg_ha         TRUE     
    ## 41 seed_weight_g_100            TRUE     
    ## 42 seed_weight_13pct_g_100      TRUE

``` r
stopifnot(all(column_check$unchanged))

cat("All", nrow(column_check), "original columns are unchanged.\n")
```

    ## All 42 original columns are unchanged.

``` r
cat("Added columns:", paste(setdiff(names(processed_data), names(baseline)),
                            collapse = ", "), "\n")
```

    ## Added columns: treatment_assigned, treatment_implemented, treatment_deviation, termination_method, plot_id, block_id, main_plot_id

# Save audit candidate

The existing `combined_processed.rds` remains untouched. After
validating this candidate and checking downstream analyses, promote it
separately.

``` r
dir.create(processed_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(processed_data, file = candidate_file)
stopifnot(identical(readRDS(candidate_file), processed_data))
cat("Audit candidate saved to:", candidate_file, "\n")
```

    ## Audit candidate saved to: /Users/ey239/Github/Mowtivation/data/processed/combined_processed_audit.rds
