Peak dominant weed species
================

- [Question and experimental design](#question-and-experimental-design)
- [Setup](#setup)
- [Import and validate](#import-and-validate)
- [Total weed cover](#total-weed-cover)
- [Frequency of recorded dominance](#frequency-of-recorded-dominance)
- [Supplementary Table S3: recorded dominant
  species](#supplementary-table-s3-recorded-dominant-species)
- [Functional groups](#functional-groups)
- [Focused exploration: TIM in 2023](#focused-exploration-tim-in-2023)
- [Dominant species height](#dominant-species-height)
  - [In-row versus inter-row height: TIM and RIM in
    2023](#in-row-versus-inter-row-height-tim-and-rim-in-2023)
- [Interpretation and manuscript
  outputs](#interpretation-and-manuscript-outputs)
  - [Manuscript output candidates](#manuscript-output-candidates)
- [R session](#r-session)

# Question and experimental design

Which weeds were recorded as dominant at peak weed biomass sampling, and
do patterns differ by management system, site-year and zone? In
particular, were grasses frequently recorded as dominant in TIM across
site-years? The focused TIM comparison is exploratory, prompted by field
observations.

The split-plot RCBD includes four blocks in each of three site-years,
with five management systems. Two quadrats per subplot and two zones per
quadrat are subsamples. The original randomized layout was reused in
separate field areas. Treatment labels reflect implemented management,
including the documented RIC/RNO swaps in the corrected workbook.
Independent randomization across site-years cannot be assumed.

This analysis is descriptive, not a formal treatment test. Species were
recorded to characterize up to approximately half of total weed cover.
Non-recording does not imply absence. Recorded species cover is not used
to estimate abundance or absolute species cover. Frequencies use all
assessed zones, including weed-free zones; a second, conditional
denominator is supplied for functional groups to distinguish dominance
patterns from weed presence. No CLDs, significance tests or causal
claims are generated.

# Setup

``` r
library(tidyverse)
library(here)
library(WrensBookshelf)

treatment_levels <- c("RNO", "RIM", "RIC", "TIM", "TIC")
experiment_labels <- c(V_2023 = "2023 – Field V",
                       O2E_2024 = "2024 – Field O2 East",
                       O2W_2024 = "2024 – Field O2 West")
zone_labels <- c(in_row = "In-row", inter_row = "Inter-row")
group_levels <- c("grass", "sedge", "broadleaf", "cereal_rye")
group_labels <- c(grass = "Grasses", sedge = "Sedges", broadleaf = "Broadleaves",
                  cereal_rye = "Cereal rye")
treatment_colors <- setNames(
  WrensBookshelf::WB_brewer(name = "WhatWellBuild", n = 5, type = "discrete"),
  treatment_levels
)
theme_set(theme_classic(base_size = 16))
fig_dir <- here("figures", "dominant_weed_species")
tab_dir <- here("output", "tables", "dominant_weed_species")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
show_table <- function(x, caption, digits = 1) {
  knitr::kable(x, caption = caption, digits = digits)
}
export_table <- function(x, name) write_csv(x, file.path(tab_dir, paste0(name, ".csv")))
export_fig <- function(p, name, width = 11, height = 6) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width,
         height = height, units = "in", dpi = 300, bg = "white")
}
se <- function(x) if (sum(!is.na(x)) > 1) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))) else NA_real_
standardize <- function(x) x |>
  mutate(site_year = factor(site_year, levels = names(experiment_labels)),
         treatment = factor(treatment, levels = treatment_levels),
         block = as.integer(as.character(block)),
         plot = as.integer(as.character(plot)))
```

# Import and validate

``` r
paths <- file.path(here("data", "processed"),
                   c("peak_weed_cover.rds", "peak_dominant_weeds.rds", "combined_processed.rds"))
stopifnot(all(file.exists(paths)))
show_table(tibble(file = basename(paths), MD5 = unname(tools::md5sum(paths))),
           "Processed-data provenance")
```

| file                    | MD5                              |
|:------------------------|:---------------------------------|
| peak_weed_cover.rds     | 348570cedd53a9ab2a29e622b7843523 |
| peak_dominant_weeds.rds | bd53c3ac57e41a7c35cb41a099f5fdcc |
| combined_processed.rds  | 47c3f8580412ddc012033b8fe3b4dc58 |

Processed-data provenance

``` r
cover <- readRDS(paths[1]) |> standardize() |>
  mutate(zone = factor(zone, levels = names(zone_labels)))
species <- readRDS(paths[2]) |> standardize() |>
  mutate(zone = factor(zone, levels = names(zone_labels)),
         functional_group = factor(functional_group, levels = group_levels))
keys <- c("site_year", "block", "plot", "treatment")
reference_keys <- readRDS(paths[3]) |> standardize() |> select(all_of(keys))
plot_keys <- cover |> distinct(across(all_of(keys)))
stopifnot(nrow(cover) == 240L, # expected complete sampling design
          nrow(species) == 257L, # audit count for the corrected workbook
          !anyDuplicated(cover$zone_id), !anyDuplicated(species[c("zone_id", "species")]),
          !anyNA(cover$weed_cover_pct), all(between(cover$weed_cover_pct, 0, 100)),
          !anyNA(cover[c(keys, "zone", "zone_id")]),
          !anyNA(species[c(keys, "zone", "zone_id", "species", "functional_group")]),
          all(species$zone_id %in% cover$zone_id),
          all(count(cover, site_year, block, treatment, zone)$n == 2L),
          all(count(cover, site_year, treatment, zone)$n == 8L),
          nrow(plot_keys) == 60L, nrow(reference_keys) == 60L,
          !anyDuplicated(reference_keys[keys]),
          nrow(anti_join(plot_keys, reference_keys, by = keys)) == 0L,
          nrow(anti_join(reference_keys, plot_keys, by = keys)) == 0L)
# Dataset-specific audit of the current workbook, not a universal sampling rule.
stopifnot(all((cover$weed_cover_pct > 0) == (cover$zone_id %in% species$zone_id)))
# Also verify metadata agree on linked records.
stopifnot(nrow(anti_join(species, cover, by = c(keys, "zone", "zone_id"))) == 0L)
show_table(cover |> group_by(site_year, zone) |>
  summarise(n_zones = n(), n_plots = n_distinct(plot_id),
            weed_free = sum(weed_cover_pct == 0), .groups = "drop"), "Validated zone assessments")
```

| site_year | zone      | n_zones | n_plots | weed_free |
|:----------|:----------|--------:|--------:|----------:|
| V_2023    | in_row    |      40 |      20 |         2 |
| V_2023    | inter_row |      40 |      20 |         5 |
| O2E_2024  | in_row    |      40 |      20 |        27 |
| O2E_2024  | inter_row |      40 |      20 |        19 |
| O2W_2024  | in_row    |      40 |      20 |        21 |
| O2W_2024  | inter_row |      40 |      20 |        15 |

Validated zone assessments

``` r
species_audit <- species |> group_by(species, common_name, eppo_code, functional_group) |>
  summarise(n_records = n(), n_plots = n_distinct(plot_id),
            missing_heights = sum(is.na(species_height_cm)),
            missing_recorded_cover = sum(is.na(species_recorded_cover_pct)),
            .groups = "drop")
show_table(species_audit, "Recorded taxa and missing measurements")
```

| species | common_name | eppo_code | functional_group | n_records | n_plots | missing_heights | missing_recorded_cover |
|:---|:---|:---|:---|---:|---:|---:|---:|
| Acalypha rhomboidea | Virginia copperleaf | ACCRH | broadleaf | 4 | 4 | 1 | 0 |
| Amaranthus retroflexus | Redroot pigweed | AMARE | broadleaf | 1 | 1 | 0 | 0 |
| Ambrosia artemisiifolia | Common ragweed | AMBEL | broadleaf | 57 | 30 | 1 | 1 |
| Calystegia sepium | Hedge bindweed | CAGSE | broadleaf | 4 | 1 | 0 | 1 |
| Cirsium arvense | Canada thistle | CIRAR | broadleaf | 6 | 5 | 0 | 0 |
| Convolvulus arvensis | Field bindweed | CONAR | broadleaf | 1 | 1 | 0 | 0 |
| Cyperus esculentus | Yellow nutsedge | CYPES | sedge | 24 | 20 | 0 | 0 |
| Fallopia convolvulus | Wild buckwheat | POLCO | broadleaf | 1 | 1 | 0 | 0 |
| Hibiscus trionum | Flower-of-an-hour | HIBTR | broadleaf | 25 | 10 | 0 | 1 |
| Lolium multiflorum | Annual ryegrass | LOLMU | grass | 8 | 5 | 1 | 0 |
| Lysimachia arvensis | Scarlet pimpernel | ANGAR | broadleaf | 1 | 1 | 0 | 0 |
| Medicago lupulina | Black medic | MEDLU | broadleaf | 4 | 3 | 0 | 0 |
| Oxalis stricta | Yellow woodsorrel | OXAST | broadleaf | 10 | 8 | 1 | 0 |
| Panicum capillare | Witchgrass | PANCA | grass | 14 | 9 | 0 | 0 |
| Persicaria maculosa | Ladysthumb | POLPE | broadleaf | 22 | 15 | 0 | 1 |
| Plantago major | Broadleaf plantain | PLAMA | broadleaf | 14 | 11 | 0 | 0 |
| Polygonum aviculare | Prostrate knotweed | POLAV | broadleaf | 4 | 4 | 0 | 0 |
| Rumex crispus | Curly dock | RUMCR | broadleaf | 3 | 3 | 0 | 0 |
| Secale cereale | Cereal rye | SECCE | cereal_rye | 6 | 3 | 0 | 0 |
| Setaria faberi | Giant foxtail | SETFA | grass | 5 | 3 | 1 | 0 |
| Setaria pumila | Yellow foxtail | SETPU | grass | 19 | 11 | 0 | 0 |
| Sonchus arvensis | Perennial sowthistle | SONAR | broadleaf | 2 | 1 | 0 | 0 |
| Stellaria media | Common chickweed | STEME | broadleaf | 3 | 3 | 0 | 0 |
| Taraxacum officinale | Common dandelion | TAROF | broadleaf | 19 | 13 | 1 | 0 |

Recorded taxa and missing measurements

``` r
export_table(species_audit, "species_measurement_audit")
```

# Total weed cover

Average the two quadrats within each subplot and zone before calculating
observed treatment means and SE. We also report the proportion of
individual quadrat zones with weeds present, which is not the same as
mean cover.

``` r
plot_cover <- cover |> group_by(across(all_of(c(keys, "zone")))) |>
  summarise(weed_cover_pct = mean(weed_cover_pct), .groups = "drop")
cover_summary <- plot_cover |> group_by(site_year, treatment, zone) |>
  summarise(n_plots = n(), mean_cover_pct = mean(weed_cover_pct),
            se_cover_pct = se(weed_cover_pct), .groups = "drop")
zone_presence <- cover |> group_by(site_year, treatment, zone) |>
  summarise(n_zones = n(), n_positive = sum(weed_cover_pct > 0),
            positive_pct = 100 * n_positive / n_zones, .groups = "drop")
show_table(cover_summary, "Observed weed cover: subplot means and SE (%)")
```

| site_year | treatment | zone      | n_plots | mean_cover_pct | se_cover_pct |
|:----------|:----------|:----------|--------:|---------------:|-------------:|
| V_2023    | RNO       | in_row    |       4 |           11.9 |          5.2 |
| V_2023    | RNO       | inter_row |       4 |           33.8 |          8.3 |
| V_2023    | RIM       | in_row    |       4 |           20.6 |          6.8 |
| V_2023    | RIM       | inter_row |       4 |           26.2 |          8.3 |
| V_2023    | RIC       | in_row    |       4 |           11.0 |          5.2 |
| V_2023    | RIC       | inter_row |       4 |           18.8 |          3.9 |
| V_2023    | TIM       | in_row    |       4 |           55.0 |         17.0 |
| V_2023    | TIM       | inter_row |       4 |           58.1 |         10.8 |
| V_2023    | TIC       | in_row    |       4 |           18.8 |          6.5 |
| V_2023    | TIC       | inter_row |       4 |            0.8 |          0.5 |
| O2E_2024  | RNO       | in_row    |       4 |            0.0 |          0.0 |
| O2E_2024  | RNO       | inter_row |       4 |            4.6 |          3.8 |
| O2E_2024  | RIM       | in_row    |       4 |            0.0 |          0.0 |
| O2E_2024  | RIM       | inter_row |       4 |            4.2 |          2.3 |
| O2E_2024  | RIC       | in_row    |       4 |            0.8 |          0.8 |
| O2E_2024  | RIC       | inter_row |       4 |            0.4 |          0.3 |
| O2E_2024  | TIM       | in_row    |       4 |            3.7 |          1.3 |
| O2E_2024  | TIM       | inter_row |       4 |           18.1 |         11.3 |
| O2E_2024  | TIC       | in_row    |       4 |            7.1 |          6.0 |
| O2E_2024  | TIC       | inter_row |       4 |            6.6 |          6.1 |
| O2W_2024  | RNO       | in_row    |       4 |            4.5 |          2.7 |
| O2W_2024  | RNO       | inter_row |       4 |           14.6 |          8.2 |
| O2W_2024  | RIM       | in_row    |       4 |            1.4 |          1.2 |
| O2W_2024  | RIM       | inter_row |       4 |            5.6 |          4.0 |
| O2W_2024  | RIC       | in_row    |       4 |            0.8 |          0.8 |
| O2W_2024  | RIC       | inter_row |       4 |            4.1 |          3.6 |
| O2W_2024  | TIM       | in_row    |       4 |           14.2 |          7.3 |
| O2W_2024  | TIM       | inter_row |       4 |           20.6 |          3.6 |
| O2W_2024  | TIC       | in_row    |       4 |            2.0 |          1.4 |
| O2W_2024  | TIC       | inter_row |       4 |            0.1 |          0.1 |

Observed weed cover: subplot means and SE (%)

``` r
show_table(zone_presence, "Quadrat zones with positive weed cover (%)")
```

| site_year | treatment | zone      | n_zones | n_positive | positive_pct |
|:----------|:----------|:----------|--------:|-----------:|-------------:|
| V_2023    | RNO       | in_row    |       8 |          7 |         87.5 |
| V_2023    | RNO       | inter_row |       8 |          8 |        100.0 |
| V_2023    | RIM       | in_row    |       8 |          7 |         87.5 |
| V_2023    | RIM       | inter_row |       8 |          7 |         87.5 |
| V_2023    | RIC       | in_row    |       8 |          8 |        100.0 |
| V_2023    | RIC       | inter_row |       8 |          8 |        100.0 |
| V_2023    | TIM       | in_row    |       8 |          8 |        100.0 |
| V_2023    | TIM       | inter_row |       8 |          8 |        100.0 |
| V_2023    | TIC       | in_row    |       8 |          8 |        100.0 |
| V_2023    | TIC       | inter_row |       8 |          4 |         50.0 |
| O2E_2024  | RNO       | in_row    |       8 |          0 |          0.0 |
| O2E_2024  | RNO       | inter_row |       8 |          3 |         37.5 |
| O2E_2024  | RIM       | in_row    |       8 |          0 |          0.0 |
| O2E_2024  | RIM       | inter_row |       8 |          6 |         75.0 |
| O2E_2024  | RIC       | in_row    |       8 |          2 |         25.0 |
| O2E_2024  | RIC       | inter_row |       8 |          3 |         37.5 |
| O2E_2024  | TIM       | in_row    |       8 |          7 |         87.5 |
| O2E_2024  | TIM       | inter_row |       8 |          6 |         75.0 |
| O2E_2024  | TIC       | in_row    |       8 |          4 |         50.0 |
| O2E_2024  | TIC       | inter_row |       8 |          3 |         37.5 |
| O2W_2024  | RNO       | in_row    |       8 |          3 |         37.5 |
| O2W_2024  | RNO       | inter_row |       8 |          6 |         75.0 |
| O2W_2024  | RIM       | in_row    |       8 |          2 |         25.0 |
| O2W_2024  | RIM       | inter_row |       8 |          6 |         75.0 |
| O2W_2024  | RIC       | in_row    |       8 |          2 |         25.0 |
| O2W_2024  | RIC       | inter_row |       8 |          4 |         50.0 |
| O2W_2024  | TIM       | in_row    |       8 |          7 |         87.5 |
| O2W_2024  | TIM       | inter_row |       8 |          8 |        100.0 |
| O2W_2024  | TIC       | in_row    |       8 |          5 |         62.5 |
| O2W_2024  | TIC       | inter_row |       8 |          1 |         12.5 |

Quadrat zones with positive weed cover (%)

``` r
export_table(cover_summary, "weed_cover_summary")
export_table(zone_presence, "weed_presence_summary")
```

# Frequency of recorded dominance

Each species counts once per quadrat-zone. The denominator is the number
of assessed zones, not the number of species records. Multiple species
may be recorded in one zone, so percentages need not sum to 100. Zero
means not recorded as dominant, not confirmed absent. Use only taxa
actually recorded at peak sampling, not the entire EPPO reference
lookup.

``` r
 taxa <- species |> distinct(species, common_name, eppo_code, functional_group)
 species_events <- species |> distinct(zone_id, site_year, treatment, zone, species)
 frequency <- function(events, strata, category, categories) {
   denominators <- cover |> group_by(across(all_of(strata))) |>
     summarise(n_zones = n(), n_vegetated_zones = sum(weed_cover_pct > 0), .groups = "drop")
   counts <- events |> distinct(across(all_of(c(strata, "zone_id", category)))) |>
     group_by(across(all_of(c(strata, category)))) |>
     summarise(n_dominant = n(), .groups = "drop")
   tidyr::crossing(denominators, categories) |>
     left_join(counts, by = c(strata, category)) |>
     mutate(n_dominant = replace_na(n_dominant, 0L),
            frequency_pct = 100 * n_dominant / n_zones,
            conditional_pct = if_else(n_vegetated_zones > 0,
                                      100 * n_dominant / n_vegetated_zones, NA_real_))
 }
 site_species <- frequency(species_events, "site_year", "species", taxa) |>
   arrange(site_year, desc(frequency_pct), species)
 system_species <- frequency(species_events, c("site_year", "treatment", "zone"), "species", taxa)
 overall_species <- frequency(species_events, character(0), "species", taxa) |>
   arrange(desc(frequency_pct), species)
 show_table(site_species |> group_by(site_year) |> slice_max(frequency_pct, n = 5, with_ties = TRUE) |>
              ungroup() |> select(site_year, species, common_name, n_dominant, n_zones, frequency_pct),
            "Most frequently recorded dominant species by site-year (both zones)")
```

| site_year | species | common_name | n_dominant | n_zones | frequency_pct |
|:---|:---|:---|---:|---:|---:|
| V_2023 | Ambrosia artemisiifolia | Common ragweed | 31 | 80 | 38.8 |
| V_2023 | Setaria pumila | Yellow foxtail | 15 | 80 | 18.8 |
| V_2023 | Taraxacum officinale | Common dandelion | 14 | 80 | 17.5 |
| V_2023 | Cyperus esculentus | Yellow nutsedge | 12 | 80 | 15.0 |
| V_2023 | Lolium multiflorum | Annual ryegrass | 8 | 80 | 10.0 |
| V_2023 | Panicum capillare | Witchgrass | 8 | 80 | 10.0 |
| O2E_2024 | Hibiscus trionum | Flower-of-an-hour | 10 | 80 | 12.5 |
| O2E_2024 | Ambrosia artemisiifolia | Common ragweed | 7 | 80 | 8.8 |
| O2E_2024 | Cirsium arvense | Canada thistle | 5 | 80 | 6.2 |
| O2E_2024 | Oxalis stricta | Yellow woodsorrel | 5 | 80 | 6.2 |
| O2E_2024 | Cyperus esculentus | Yellow nutsedge | 4 | 80 | 5.0 |
| O2E_2024 | Persicaria maculosa | Ladysthumb | 4 | 80 | 5.0 |
| O2E_2024 | Setaria pumila | Yellow foxtail | 4 | 80 | 5.0 |
| O2E_2024 | Taraxacum officinale | Common dandelion | 4 | 80 | 5.0 |
| O2W_2024 | Ambrosia artemisiifolia | Common ragweed | 19 | 80 | 23.8 |
| O2W_2024 | Hibiscus trionum | Flower-of-an-hour | 15 | 80 | 18.8 |
| O2W_2024 | Persicaria maculosa | Ladysthumb | 12 | 80 | 15.0 |
| O2W_2024 | Cyperus esculentus | Yellow nutsedge | 8 | 80 | 10.0 |
| O2W_2024 | Plantago major | Broadleaf plantain | 6 | 80 | 7.5 |

Most frequently recorded dominant species by site-year (both zones)

``` r
 export_table(site_species, "species_frequency_by_site_year")
 export_table(system_species, "species_frequency_by_system_zone_site_year")
 export_table(overall_species, "species_frequency_overall")
```

# Supplementary Table S3: recorded dominant species

Supplementary Table S3 lists every taxon recorded as dominant, with
scientific name, common name, EPPO code and frequency by site-year.
Frequencies are the percentage of assessed quadrat-zones in which the
species was recorded as one of the dominant taxa (80 zones per
site-year, combining in-row and inter-row assessments). Multiple species
could be recorded per zone; percentages do not sum to 100. A zero
denotes not recorded as dominant, not confirmed absence. The table does
not represent a complete weed inventory.

``` r
stopifnot(!anyDuplicated(taxa$species),
          !anyNA(taxa[c("species", "common_name", "eppo_code")]),
          all(nchar(taxa$eppo_code) > 0),
          all(site_species$n_zones == 80L))

supplementary_s3 <- site_species |>
  mutate(site_year = as.character(site_year)) |>
  select(species, common_name, eppo_code, site_year, n_dominant, frequency_pct) |>
  pivot_wider(names_from = site_year,
              values_from = c(n_dominant, frequency_pct),
              names_glue = "{site_year}_{.value}") |>
  select(species, common_name, eppo_code,
         V_2023_n_dominant, V_2023_frequency_pct,
         O2E_2024_n_dominant, O2E_2024_frequency_pct,
         O2W_2024_n_dominant, O2W_2024_frequency_pct) |>
  arrange(species)
stopifnot(nrow(supplementary_s3) == nrow(taxa),
          !anyNA(supplementary_s3))
export_table(supplementary_s3, "Supplementary_Table_S3")
# Compact manuscript display; preserve exact numeric counts and frequencies in CSV.
s3_display <- supplementary_s3 |>
  transmute(`Scientific name` = paste0("*", species, "*"),
            `Common name` = common_name, `EPPO code` = eppo_code,
            `2023 Field V` = sprintf("%.1f", V_2023_frequency_pct),
            `2024 Field O2 East` = sprintf("%.1f", O2E_2024_frequency_pct),
            `2024 Field O2 West` = sprintf("%.1f", O2W_2024_frequency_pct))
show_table(s3_display,
           "Supplementary Table S3. Frequency of recorded dominant weed species at peak weed biomass sampling across three site-years (%).")
```

| Scientific name | Common name | EPPO code | 2023 Field V | 2024 Field O2 East | 2024 Field O2 West |
|:---|:---|:---|:---|:---|:---|
| *Acalypha rhomboidea* | Virginia copperleaf | ACCRH | 0.0 | 3.8 | 1.2 |
| *Amaranthus retroflexus* | Redroot pigweed | AMARE | 0.0 | 0.0 | 1.2 |
| *Ambrosia artemisiifolia* | Common ragweed | AMBEL | 38.8 | 8.8 | 23.8 |
| *Calystegia sepium* | Hedge bindweed | CAGSE | 5.0 | 0.0 | 0.0 |
| *Cirsium arvense* | Canada thistle | CIRAR | 1.2 | 6.2 | 0.0 |
| *Convolvulus arvensis* | Field bindweed | CONAR | 0.0 | 0.0 | 1.2 |
| *Cyperus esculentus* | Yellow nutsedge | CYPES | 15.0 | 5.0 | 10.0 |
| *Fallopia convolvulus* | Wild buckwheat | POLCO | 1.2 | 0.0 | 0.0 |
| *Hibiscus trionum* | Flower-of-an-hour | HIBTR | 0.0 | 12.5 | 18.8 |
| *Lolium multiflorum* | Annual ryegrass | LOLMU | 10.0 | 0.0 | 0.0 |
| *Lysimachia arvensis* | Scarlet pimpernel | ANGAR | 0.0 | 0.0 | 1.2 |
| *Medicago lupulina* | Black medic | MEDLU | 0.0 | 0.0 | 5.0 |
| *Oxalis stricta* | Yellow woodsorrel | OXAST | 0.0 | 6.2 | 6.2 |
| *Panicum capillare* | Witchgrass | PANCA | 10.0 | 2.5 | 5.0 |
| *Persicaria maculosa* | Ladysthumb | POLPE | 7.5 | 5.0 | 15.0 |
| *Plantago major* | Broadleaf plantain | PLAMA | 7.5 | 2.5 | 7.5 |
| *Polygonum aviculare* | Prostrate knotweed | POLAV | 1.2 | 1.2 | 2.5 |
| *Rumex crispus* | Curly dock | RUMCR | 3.8 | 0.0 | 0.0 |
| *Secale cereale* | Cereal rye | SECCE | 7.5 | 0.0 | 0.0 |
| *Setaria faberi* | Giant foxtail | SETFA | 6.2 | 0.0 | 0.0 |
| *Setaria pumila* | Yellow foxtail | SETPU | 18.8 | 5.0 | 0.0 |
| *Sonchus arvensis* | Perennial sowthistle | SONAR | 2.5 | 0.0 | 0.0 |
| *Stellaria media* | Common chickweed | STEME | 0.0 | 0.0 | 3.8 |
| *Taraxacum officinale* | Common dandelion | TAROF | 17.5 | 5.0 | 1.2 |

Supplementary Table S3. Frequency of recorded dominant weed species at
peak weed biomass sampling across three site-years (%).

# Functional groups

Count a functional group once per zone, regardless of the number of taxa
from that group. Groups can co-occur, so their percentages are not
compositional. Cereal rye remains separate. All-zone frequency is the
primary descriptive measure; conditional frequency among vegetated zones
is supplementary and can be unstable when few zones have weeds.

``` r
 groups <- tibble(functional_group = factor(group_levels, levels = group_levels))
 group_events <- species |> distinct(zone_id, site_year, treatment, zone, functional_group)
 group_freq <- frequency(group_events, c("site_year", "treatment", "zone"), "functional_group", groups)
 group_site <- frequency(group_events, c("site_year", "zone"), "functional_group", groups)
 show_table(group_freq |> filter(functional_group == "grass"), "Grass dominance frequency by site-year, system and zone")
```

| site_year | treatment | zone | n_zones | n_vegetated_zones | functional_group | n_dominant | frequency_pct | conditional_pct |
|:---|:---|:---|---:|---:|:---|---:|---:|---:|
| V_2023 | RNO | in_row | 8 | 7 | grass | 2 | 25.0 | 28.6 |
| V_2023 | RNO | inter_row | 8 | 8 | grass | 4 | 50.0 | 50.0 |
| V_2023 | RIM | in_row | 8 | 7 | grass | 3 | 37.5 | 42.9 |
| V_2023 | RIM | inter_row | 8 | 7 | grass | 2 | 25.0 | 28.6 |
| V_2023 | RIC | in_row | 8 | 8 | grass | 0 | 0.0 | 0.0 |
| V_2023 | RIC | inter_row | 8 | 8 | grass | 0 | 0.0 | 0.0 |
| V_2023 | TIM | in_row | 8 | 8 | grass | 7 | 87.5 | 87.5 |
| V_2023 | TIM | inter_row | 8 | 8 | grass | 6 | 75.0 | 75.0 |
| V_2023 | TIC | in_row | 8 | 8 | grass | 5 | 62.5 | 62.5 |
| V_2023 | TIC | inter_row | 8 | 4 | grass | 1 | 12.5 | 25.0 |
| O2E_2024 | RNO | in_row | 8 | 0 | grass | 0 | 0.0 | NA |
| O2E_2024 | RNO | inter_row | 8 | 3 | grass | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | in_row | 8 | 0 | grass | 0 | 0.0 | NA |
| O2E_2024 | RIM | inter_row | 8 | 6 | grass | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | in_row | 8 | 2 | grass | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | inter_row | 8 | 3 | grass | 1 | 12.5 | 33.3 |
| O2E_2024 | TIM | in_row | 8 | 7 | grass | 1 | 12.5 | 14.3 |
| O2E_2024 | TIM | inter_row | 8 | 6 | grass | 3 | 37.5 | 50.0 |
| O2E_2024 | TIC | in_row | 8 | 4 | grass | 1 | 12.5 | 25.0 |
| O2E_2024 | TIC | inter_row | 8 | 3 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RNO | in_row | 8 | 3 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RNO | inter_row | 8 | 6 | grass | 1 | 12.5 | 16.7 |
| O2W_2024 | RIM | in_row | 8 | 2 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | inter_row | 8 | 6 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | in_row | 8 | 2 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | inter_row | 8 | 4 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | TIM | in_row | 8 | 7 | grass | 1 | 12.5 | 14.3 |
| O2W_2024 | TIM | inter_row | 8 | 8 | grass | 2 | 25.0 | 25.0 |
| O2W_2024 | TIC | in_row | 8 | 5 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | inter_row | 8 | 1 | grass | 0 | 0.0 | 0.0 |

Grass dominance frequency by site-year, system and zone

``` r
 export_table(group_freq, "functional_group_frequency_by_system_zone_site_year")
 export_table(group_site, "functional_group_frequency_by_site_year_zone")
```

``` r
lighten_color <- function(color, amount = 0.55) {
  rgb <- grDevices::col2rgb(color) / 255
  light <- rgb + (1 - rgb) * amount

  grDevices::rgb(light[1, ], light[2, ], light[3, ])
}

zone_colors <- c(
  setNames(
    treatment_colors,
    paste0(names(treatment_colors), "_inter_row")
  ),
  setNames(
    vapply(treatment_colors, lighten_color, character(1)),
    paste0(names(treatment_colors), "_in_row")
  )
)

p_grass <- group_freq |>
  filter(functional_group == "grass") |>
  mutate(fill_key = paste(treatment, zone, sep = "_")) |>
  ggplot(aes(treatment, frequency_pct, fill = fill_key)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  geom_text(
    aes(label = paste0(n_dominant, "/", n_zones)),
    vjust = -0.4, size = 3.4
  ) +
  facet_grid(
    zone ~ site_year,
    labeller = labeller(
      zone = zone_labels,
      site_year = experiment_labels
    )
  ) +
  scale_fill_manual(values = zone_colors, guide = "none") +
  scale_y_continuous(
    breaks = seq(0, 100, 25),
    limits = c(0, 110),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "Management system",
    y = "Frequency of recorded grass dominance (%)"
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

p_grass
```

![](dominant_weed_species--2-_files/figure-gfm/grass-figure-1.png)<!-- -->

``` r
export_fig(p_grass, "grass_dominance_by_site_year_zone", 11, 7)
```

# Focused exploration: TIM in 2023

Compare TIM with other systems in the same site-year and inspect both
the unconditional and vegetated-zone frequencies. These are post hoc
descriptive comparisons prompted by field observations, not tests of
mowing effects.

``` r
 tim_species <- system_species |> filter(site_year == "V_2023", treatment == "TIM", n_dominant > 0) |>
   arrange(zone, desc(frequency_pct), species)
 show_table(tim_species |> select(zone, species, common_name, n_dominant, n_zones, frequency_pct),
            "Dominant species in TIM in 2023")
```

| zone | species | common_name | n_dominant | n_zones | frequency_pct |
|:---|:---|:---|---:|---:|---:|
| in_row | Ambrosia artemisiifolia | Common ragweed | 7 | 8 | 87.5 |
| in_row | Setaria pumila | Yellow foxtail | 5 | 8 | 62.5 |
| in_row | Cyperus esculentus | Yellow nutsedge | 3 | 8 | 37.5 |
| in_row | Panicum capillare | Witchgrass | 3 | 8 | 37.5 |
| in_row | Persicaria maculosa | Ladysthumb | 2 | 8 | 25.0 |
| in_row | Plantago major | Broadleaf plantain | 1 | 8 | 12.5 |
| inter_row | Panicum capillare | Witchgrass | 5 | 8 | 62.5 |
| inter_row | Setaria pumila | Yellow foxtail | 5 | 8 | 62.5 |
| inter_row | Plantago major | Broadleaf plantain | 4 | 8 | 50.0 |
| inter_row | Ambrosia artemisiifolia | Common ragweed | 3 | 8 | 37.5 |
| inter_row | Persicaria maculosa | Ladysthumb | 2 | 8 | 25.0 |
| inter_row | Cyperus esculentus | Yellow nutsedge | 1 | 8 | 12.5 |

Dominant species in TIM in 2023

``` r
 export_table(tim_species, "tim_2023_species")
 # Plot-level descriptive frequencies to show whether observations are spread across blocks.
 grass_plot <- cover |> mutate(grass_dominant = zone_id %in% (group_events |>
                      filter(functional_group == "grass") |> pull(zone_id))) |>
   group_by(across(all_of(c(keys, "zone")))) |>
   summarise(n_quadrats = n(), n_grass = sum(grass_dominant),
             grass_frequency_pct = 100 * n_grass / n_quadrats, .groups = "drop")
 export_table(grass_plot, "grass_dominance_by_plot")
 show_table(grass_plot |> filter(site_year == "V_2023", zone == "inter_row") |>
              select(block, treatment, n_grass, n_quadrats), "Inter-row grass records by block in 2023")
```

| block | treatment | n_grass | n_quadrats |
|------:|:----------|--------:|-----------:|
|     1 | TIM       |       2 |          2 |
|     1 | TIC       |       1 |          2 |
|     1 | RIM       |       0 |          2 |
|     1 | RNO       |       1 |          2 |
|     1 | RIC       |       0 |          2 |
|     2 | RIC       |       0 |          2 |
|     2 | RNO       |       1 |          2 |
|     2 | RIM       |       1 |          2 |
|     2 | TIC       |       0 |          2 |
|     2 | TIM       |       1 |          2 |
|     3 | TIM       |       1 |          2 |
|     3 | TIC       |       0 |          2 |
|     3 | RIC       |       0 |          2 |
|     3 | RIM       |       0 |          2 |
|     3 | RNO       |       0 |          2 |
|     4 | RIC       |       0 |          2 |
|     4 | RNO       |       2 |          2 |
|     4 | RIM       |       1 |          2 |
|     4 | TIC       |       0 |          2 |
|     4 | TIM       |       2 |          2 |

Inter-row grass records by block in 2023

# Dominant species height

Heights are conditional on recording a species as dominant. Summarize at
plot and zone level first so plots with two observations do not receive
extra weight. Missing heights are not zero. Report the number of plots
and observations; retain all available species summaries, including
sparse observations.

``` r
 height_plots <- species |> filter(!is.na(species_height_cm)) |>
   group_by(across(all_of(c(keys, "zone", "species", "common_name")))) |>
   summarise(height_cm = mean(species_height_cm), n_heights = n(), .groups = "drop")
 height_summary <- height_plots |> group_by(site_year, treatment, zone, species, common_name) |>
   summarise(n_plots = n(), n_heights = sum(n_heights), mean_height_cm = mean(height_cm),
             se_height_cm = se(height_cm), .groups = "drop")
 export_table(height_summary, "conditional_species_height")
```

## In-row versus inter-row height: TIM and RIM in 2023

Compare the height of each recorded dominant species between zones,
first using all available subplot-zone means. These means are
conditional on a species being recorded as dominant and having a height
measurement; the number of contributing subplots can differ between
zones. In particular, an apparent difference between the zone means is
**not** necessarily a within-subplot difference. No hypothesis tests are
performed.

``` r
height_2023 <- height_summary |>
  filter(site_year == "V_2023", treatment %in% c("TIM", "RIM")) |>
  select(treatment, species, common_name, zone, n_plots, n_heights,
         mean_height_cm, se_height_cm) |>
  arrange(treatment, species, zone)
export_table(height_2023, "height_zone_comparison_TIM_RIM_2023")
show_table(height_2023,
           "2023 TIM and RIM: dominant-species heights by zone (subplot means ± SE)")
```

| treatment | species | common_name | zone | n_plots | n_heights | mean_height_cm | se_height_cm |
|:---|:---|:---|:---|---:|---:|---:|---:|
| RIM | Ambrosia artemisiifolia | Common ragweed | in_row | 1 | 1 | 60.0 | NA |
| RIM | Ambrosia artemisiifolia | Common ragweed | inter_row | 1 | 1 | 60.0 | NA |
| RIM | Cirsium arvense | Canada thistle | inter_row | 1 | 1 | 30.0 | NA |
| RIM | Cyperus esculentus | Yellow nutsedge | in_row | 1 | 1 | 70.0 | NA |
| RIM | Lolium multiflorum | Annual ryegrass | in_row | 3 | 3 | 51.7 | 16.4 |
| RIM | Lolium multiflorum | Annual ryegrass | inter_row | 2 | 2 | 40.0 | 5.0 |
| RIM | Plantago major | Broadleaf plantain | inter_row | 1 | 1 | 10.0 | NA |
| RIM | Rumex crispus | Curly dock | inter_row | 1 | 1 | 40.0 | NA |
| RIM | Secale cereale | Cereal rye | in_row | 1 | 1 | 35.0 | NA |
| RIM | Secale cereale | Cereal rye | inter_row | 2 | 3 | 16.2 | 3.8 |
| RIM | Setaria pumila | Yellow foxtail | inter_row | 1 | 1 | 65.0 | NA |
| RIM | Taraxacum officinale | Common dandelion | in_row | 3 | 4 | 35.8 | 6.8 |
| RIM | Taraxacum officinale | Common dandelion | inter_row | 1 | 1 | 12.0 | NA |
| TIM | Ambrosia artemisiifolia | Common ragweed | in_row | 4 | 7 | 58.8 | 4.3 |
| TIM | Ambrosia artemisiifolia | Common ragweed | inter_row | 2 | 3 | 66.2 | 3.8 |
| TIM | Cyperus esculentus | Yellow nutsedge | in_row | 3 | 3 | 60.0 | 5.8 |
| TIM | Cyperus esculentus | Yellow nutsedge | inter_row | 1 | 1 | 55.0 | NA |
| TIM | Panicum capillare | Witchgrass | in_row | 2 | 3 | 56.2 | 6.2 |
| TIM | Panicum capillare | Witchgrass | inter_row | 3 | 5 | 27.2 | 6.3 |
| TIM | Persicaria maculosa | Ladysthumb | in_row | 2 | 2 | 70.0 | 20.0 |
| TIM | Persicaria maculosa | Ladysthumb | inter_row | 1 | 2 | 20.0 | NA |
| TIM | Plantago major | Broadleaf plantain | in_row | 1 | 1 | 5.0 | NA |
| TIM | Plantago major | Broadleaf plantain | inter_row | 4 | 4 | 11.0 | 0.6 |
| TIM | Setaria pumila | Yellow foxtail | in_row | 4 | 5 | 89.2 | 29.0 |
| TIM | Setaria pumila | Yellow foxtail | inter_row | 3 | 5 | 19.3 | 4.1 |

2023 TIM and RIM: dominant-species heights by zone (subplot means ± SE)

For a paired description, retain only species measured in **both** zones
of the same subplot. Quadrat-level pairing is not assumed: the two zone
values are subplot means of available observations. Define the
within-subplot difference as inter-row minus in-row. A positive
difference indicates a taller recorded species in the inter-row zone of
that same subplot. Subplots without that species recorded with a valid
height in both zones do not contribute to the paired difference. Missing
or unrecorded species heights are never assigned zero. These paired
subsets can be small and selective.

``` r
height_paired_plots <- height_plots |>
  filter(site_year == "V_2023", treatment %in% c("TIM", "RIM")) |>
  select(all_of(keys), species, common_name, zone, height_cm) |>
  pivot_wider(names_from = zone, values_from = height_cm,
              names_prefix = "height_", names_expand = TRUE) |>
  filter(!is.na(height_in_row), !is.na(height_inter_row)) |>
  mutate(inter_minus_in_cm = height_inter_row - height_in_row) |>
  arrange(treatment, species, block, plot)

height_paired_summary <- height_paired_plots |>
  group_by(treatment, species, common_name) |>
  summarise(n_paired_plots = n(),
            mean_in_row_cm = mean(height_in_row),
            mean_inter_row_cm = mean(height_inter_row),
            mean_inter_minus_in_cm = mean(inter_minus_in_cm),
            se_difference_cm = se(inter_minus_in_cm),
            .groups = "drop") |>
  arrange(treatment, species)

stopifnot(!anyDuplicated(height_paired_plots[c(keys, "species")]),
          all(height_paired_summary$n_paired_plots <= 4L))
export_table(height_paired_plots, "paired_species_height_subplots_TIM_RIM_2023")
export_table(height_paired_summary, "paired_species_height_summary_TIM_RIM_2023")
show_table(height_paired_summary,
           "2023 TIM and RIM: within-subplot zone contrasts for species recorded in both zones")
```

| treatment | species | common_name | n_paired_plots | mean_in_row_cm | mean_inter_row_cm | mean_inter_minus_in_cm | se_difference_cm |
|:---|:---|:---|---:|---:|---:|---:|---:|
| RIM | Ambrosia artemisiifolia | Common ragweed | 1 | 60.0 | 60.0 | 0.0 | NA |
| RIM | Lolium multiflorum | Annual ryegrass | 2 | 47.5 | 40.0 | -7.5 | 22.5 |
| RIM | Secale cereale | Cereal rye | 1 | 35.0 | 12.5 | -22.5 | NA |
| RIM | Taraxacum officinale | Common dandelion | 1 | 45.0 | 12.0 | -33.0 | NA |
| TIM | Ambrosia artemisiifolia | Common ragweed | 2 | 55.0 | 66.2 | 11.2 | 8.8 |
| TIM | Cyperus esculentus | Yellow nutsedge | 1 | 60.0 | 55.0 | -5.0 | NA |
| TIM | Panicum capillare | Witchgrass | 1 | 62.5 | 39.0 | -23.5 | NA |
| TIM | Persicaria maculosa | Ladysthumb | 1 | 90.0 | 20.0 | -70.0 | NA |
| TIM | Plantago major | Broadleaf plantain | 1 | 5.0 | 10.0 | 5.0 | NA |
| TIM | Setaria pumila | Yellow foxtail | 3 | 89.0 | 19.3 | -69.7 | 44.4 |

2023 TIM and RIM: within-subplot zone contrasts for species recorded in
both zones

# Interpretation and manuscript outputs

The primary descriptive outcome is the frequency of recorded grass
dominance across all assessed zones. The following table summarizes the
inter-row pattern across all five management systems; the TIM and RIM
observations can be interpreted alongside the finalized weed biomass
results.

``` r
grass_interrow <- group_freq |>
  filter(functional_group == "grass", zone == "inter_row") |>
  select(site_year, treatment, n_dominant, n_zones, frequency_pct,
         n_vegetated_zones, conditional_pct)
show_table(grass_interrow, "Inter-row grass dominance and vegetated-zone frequencies")
```

| site_year | treatment | n_dominant | n_zones | frequency_pct | n_vegetated_zones | conditional_pct |
|:---|:---|---:|---:|---:|---:|---:|
| V_2023 | RNO | 4 | 8 | 50.0 | 8 | 50.0 |
| V_2023 | RIM | 2 | 8 | 25.0 | 7 | 28.6 |
| V_2023 | RIC | 0 | 8 | 0.0 | 8 | 0.0 |
| V_2023 | TIM | 6 | 8 | 75.0 | 8 | 75.0 |
| V_2023 | TIC | 1 | 8 | 12.5 | 4 | 25.0 |
| O2E_2024 | RNO | 0 | 8 | 0.0 | 3 | 0.0 |
| O2E_2024 | RIM | 0 | 8 | 0.0 | 6 | 0.0 |
| O2E_2024 | RIC | 1 | 8 | 12.5 | 3 | 33.3 |
| O2E_2024 | TIM | 3 | 8 | 37.5 | 6 | 50.0 |
| O2E_2024 | TIC | 0 | 8 | 0.0 | 3 | 0.0 |
| O2W_2024 | RNO | 1 | 8 | 12.5 | 6 | 16.7 |
| O2W_2024 | RIM | 0 | 8 | 0.0 | 6 | 0.0 |
| O2W_2024 | RIC | 0 | 8 | 0.0 | 4 | 0.0 |
| O2W_2024 | TIM | 2 | 8 | 25.0 | 8 | 25.0 |
| O2W_2024 | TIC | 0 | 8 | 0.0 | 1 | 0.0 |

Inter-row grass dominance and vegetated-zone frequencies

Recorded dominance is not species abundance or a complete weed
inventory. Differences in frequency may reflect initial weed pressure,
recruitment, rye mulch suppression, or responses to management. Low
all-zone frequencies may reflect low weed presence as well as
differences in recorded dominance. Conditional heights describe observed
dominant species, not height reductions caused by mowing. Paired
subplot-zone summaries do not track individual plants.

The earlier repeated assessments at the same sampling areas may help
clarify these patterns. Link observations only after confirming
comparable identifiers, assessment timing and measurements. Distinguish
immediate management responses from subsequent recruitment or regrowth;
do not assume all sampling occasions are paired. Keep this peak
assessment analysis separate.

## Manuscript output candidates

- Main figure: `grass_dominance_by_site_year_zone.png`.
- Supplementary species table: `Supplementary_Table_S3.csv` (number
  provisional).
- Conditional height and paired-subplot tables: supporting outputs;
  decide on manuscript inclusion after reviewing earlier assessments.

**Grass figure caption.** Frequency of recorded grass dominance at peak
weed biomass sampling by management system, site-year, and assessment
zone. Labels indicate the number of quadrat-zones with at least one
grass recorded as dominant out of eight assessed zones (two quadrats per
subplot, four blocks). Cereal rye and sedges are excluded. Non-recording
does not imply absence. Frequencies are descriptive; quadrat-zones are
subsamples, not independent treatment replicates.

**Supplementary table note.** Frequencies are percentages of 80 assessed
quadrat-zones per site-year, including weed-free zones and both
assessment zones. Multiple taxa could be recorded per zone; percentages
need not sum to 100. Zero indicates not recorded as dominant, not
confirmed absence. Cereal rye is included as a recorded taxon. This is
not a complete weed inventory.

# R session

``` r
sessionInfo()
```

    ## R version 4.5.2 (2025-10-31)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS 27.2.1
    ## 
    ## Matrix products: default
    ## BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/New_York
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] WrensBookshelf_0.1.0 here_1.0.2           lubridate_1.9.4     
    ##  [4] forcats_1.0.1        stringr_1.5.2        dplyr_1.1.4         
    ##  [7] purrr_1.1.0          readr_2.1.5          tidyr_1.3.1         
    ## [10] tibble_3.3.0         ggplot2_4.0.0        tidyverse_2.0.0     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] bit_4.6.0          gtable_0.3.6       crayon_1.5.3       compiler_4.5.2    
    ##  [5] tidyselect_1.2.1   parallel_4.5.2     textshaping_1.0.4  systemfonts_1.3.1 
    ##  [9] scales_1.4.0       yaml_2.3.10        fastmap_1.2.0      R6_2.6.1          
    ## [13] generics_0.1.4     knitr_1.50         rprojroot_2.1.1    pillar_1.11.1     
    ## [17] RColorBrewer_1.1-3 tzdb_0.5.0         rlang_1.1.6        stringi_1.8.7     
    ## [21] xfun_0.61          S7_0.2.0           bit64_4.6.0-1      timechange_0.3.0  
    ## [25] cli_3.6.5          withr_3.0.2        magrittr_2.0.4     digest_0.6.37     
    ## [29] grid_4.5.2         vroom_1.6.6        rstudioapi_0.17.1  hms_1.1.4         
    ## [33] lifecycle_1.0.4    vctrs_0.6.5        evaluate_1.0.5     glue_1.8.0        
    ## [37] farver_2.1.2       ragg_1.5.0         rmarkdown_2.30     tools_4.5.2       
    ## [41] pkgconfig_2.0.3    htmltools_0.5.8.1
