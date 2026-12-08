Peak dominant weed assessments: data preparation
================

- [Purpose and sampling structure](#purpose-and-sampling-structure)
- [Setup](#setup)
- [Import and validate sample
  identifiers](#import-and-validate-sample-identifiers)
- [Restructure into zones](#restructure-into-zones)
- [Clean dominant species records](#clean-dominant-species-records)
- [Species reference lookup](#species-reference-lookup)
- [Final validation and audit
  tables](#final-validation-and-audit-tables)
- [Save processed data](#save-processed-data)
- [R session](#r-session)

# Purpose and sampling structure

Prepare peak weed biomass sampling assessments from three site-years.
Two quadrats (A and B) were sampled in each of 20 experimental subplots
per site-year, with separate in-row and inter-row observations. Quadrats
and zones are subsamples, not independent treatment replicates.

Species were identified to characterize up to approximately half of
total weed cover. Recorded species cover is protocol-limited and is
retained for reference, not interpreted as unrestricted relative
abundance or used to calculate absolute species cover. Species not
recorded as dominant were not necessarily absent. Some missing total
cover observations were recovered from quadrat photographs before the
corrected source workbook was saved.

Treatment labels in the corrected source workbook reflect implemented
management, including the documented RIC/RNO swaps. No additional
treatment recoding is performed here. Retain site-year, subplot,
quadrat, zone and date identifiers for potential linkage to earlier
assessments at the same sampling areas.

Keep total weed cover at the quadrat-zone level, and species records in
a separate linked table. This Rmd does not fit statistical models or
modify `combined_processed.rds`.

# Setup

``` r
library(tidyverse)
library(readxl)
library(here)

raw_file <- here("data", "raw", "peak_dominant_weed_assessments.xlsx")
processed_dir <- here("data", "processed")
tab_dir <- here("output", "tables", "dominant_weeds_data_prep")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(raw_file))

trt_levels <- c("RNO", "RIM", "RIC", "TIM", "TIC")
site_levels <- c("V_2023", "O2E_2024", "O2W_2024")
zone_levels <- c("in_row", "inter_row")
sheet_spec <- tribble(
  ~sheet,                  ~site_year, ~header_row, ~expected_date,
  "dominant_weed_2023V",   "V_2023",    4L,          "2023-09-11",
  "dominant_weed_2024O2E", "O2E_2024",  1L,          "2024-09-04",
  "dominant_weed_2024O2W", "O2W_2024",  1L,          "2024-09-04"
)
stopifnot(all(sheet_spec$sheet %in% excel_sheets(raw_file)))
knitr::kable(tibble(file = basename(raw_file), MD5 = unname(tools::md5sum(raw_file))))
```

| file                                | MD5                              |
|:------------------------------------|:---------------------------------|
| peak_dominant_weed_assessments.xlsx | 4185b05fa3a1907d92405261fee85d97 |

# Import and validate sample identifiers

The source worksheets have 13 columns in the same order, but differing
headers and continuation rows. The 2023 header is on row 4; the 2024
headers are on row 1. The empty Sheet1 is not imported. Original
worksheet row numbers are retained for auditability. The plot number is
recovered from the sample ID where the plot column is blank (O2 East).
The block column is authoritative; the `CU_B1` prefix is not interpreted
as a block number.

``` r
raw_names <- c("sample_id", "treatment", "block", "plot", "date",
               "in_row_total", "in_row_species", "in_row_recorded_cover", "in_row_height",
               "inter_row_total", "inter_row_species", "inter_row_recorded_cover", "inter_row_height")

read_site <- function(sheet, site_year, header_row, expected_date) {
  header <- read_excel(raw_file, sheet = sheet,
                       range = paste0("A", header_row, ":M", header_row),
                       col_names = FALSE, col_types = "text")
  stopifnot(identical(str_to_lower(str_trim(unlist(header[1, 1:5], use.names = FALSE))),
                      raw_names[1:5]))
  dat <- read_excel(raw_file, sheet = sheet,
                    range = cellranger::cell_limits(c(header_row + 1L, 1L), c(NA, 13L)),
                    col_names = raw_names,
                    col_types = c(rep("text", 4), "date", rep("text", 8))) |>
    mutate(source_row = row_number() + header_row,
           date = as.Date(date, tz = "UTC"),
           across(where(is.character), ~ na_if(str_squish(.x), ""))) |>
    filter(if_any(all_of(raw_names), ~ !is.na(.x))) |>
    fill(sample_id, .direction = "down")
  stopifnot(!anyNA(dat$sample_id), all(str_detect(dat$sample_id, "_P[0-9]+_[AB]$")))
  dat <- dat |>
    group_by(sample_id) |>
    fill(treatment, block, plot, date, .direction = "downup") |>
    ungroup() |>
    mutate(plot_from_id = as.integer(str_match(sample_id, "_P([0-9]+)_[AB]$")[, 2]),
           subsample = str_extract(sample_id, "[AB]$"),
           block = as.integer(block), plot = as.integer(plot))
  stopifnot(all(is.na(dat$plot) | dat$plot == dat$plot_from_id),
            !anyNA(dat$block), all(dat$block == dat$plot_from_id %/% 100L),
            !anyNA(dat$treatment), all(dat$treatment %in% trt_levels),
            !anyNA(dat$date), all(dat$date == as.Date(expected_date)))
  dat |>
    mutate(plot = plot_from_id, site_year = site_year, source_sheet = sheet,
           quadrat_id = paste(site_year, plot, subsample, sep = "_"),
           plot_id = paste(site_year, plot, sep = "_"),
           block_id = paste(site_year, block, sep = "_")) |>
    select(-plot_from_id)
}

raw <- pmap_dfr(sheet_spec, read_site)
```

    ## New names:
    ## New names:
    ## New names:
    ## • `` -> `...1`
    ## • `` -> `...2`
    ## • `` -> `...3`
    ## • `` -> `...4`
    ## • `` -> `...5`
    ## • `` -> `...6`
    ## • `` -> `...7`
    ## • `` -> `...8`
    ## • `` -> `...9`
    ## • `` -> `...10`
    ## • `` -> `...11`
    ## • `` -> `...12`
    ## • `` -> `...13`

``` r
ids <- c("site_year", "sample_id", "treatment", "block", "plot", "subsample",
         "date", "block_id", "plot_id", "quadrat_id", "source_sheet")
quadrats <- raw |> select(all_of(ids)) |> distinct()
stopifnot(nrow(quadrats) == 120L, !anyDuplicated(quadrats$quadrat_id),
          all(count(quadrats, site_year)$n == 40L),
          all(count(quadrats, site_year, block, treatment)$n == 2L),
          all(count(quadrats, site_year, plot)$n == 2L),
          all(count(quadrats, site_year, plot, subsample)$n == 1L),
          nrow(distinct(quadrats, site_year, plot, treatment)) == 60L)
knitr::kable(quadrats |> group_by(site_year) |>
  summarise(blocks = n_distinct(block), plots = n_distinct(plot), quadrats = n(), .groups = "drop"))
```

| site_year | blocks | plots | quadrats |
|:----------|-------:|------:|---------:|
| O2E_2024  |      4 |    20 |       40 |
| O2W_2024  |      4 |    20 |       40 |
| V_2023    |      4 |    20 |       40 |

# Restructure into zones

``` r
zone_rows <- bind_rows(
  raw |> select(all_of(ids), source_row, starts_with("in_row_")) |>
    rename_with(~ str_remove(.x, "^in_row_"), starts_with("in_row_")) |>
    mutate(zone = "in_row"),
  raw |> select(all_of(ids), source_row, starts_with("inter_row_")) |>
    rename_with(~ str_remove(.x, "^inter_row_"), starts_with("inter_row_")) |>
    mutate(zone = "inter_row")
) |> mutate(zone_id = paste(quadrat_id, zone, sep = "_"))

# Distinguish empty continuation cells from actual numeric zeros.
# Explicit text NA in total cover was confirmed by the investigator as zero.
parse_cover <- function(x) {
  x <- str_to_lower(str_squish(x))
  x <- case_when(x == "<1" ~ "0.5", x == "na" ~ "0", TRUE ~ x)
  out <- suppressWarnings(as.numeric(x))
  stopifnot(!any(!is.na(x) & is.na(out)), all(is.na(out) | between(out, 0, 100)))
  out
}

one_value <- function(x) {
  x <- unique(x[!is.na(x)])
  if (length(x) > 1L) stop("Conflicting total cover values within a quadrat-zone")
  if (length(x) == 0L) return(NA_character_)
  x[[1]]
}

# Grouping, not filling across species rows, handles repeated values and
# cover entered on a continuation row (O2 East 302B).
weed_cover <- zone_rows |>
  group_by(across(all_of(c(ids, "zone", "zone_id")))) |>
  summarise(weed_cover_raw = one_value(total), .groups = "drop") |>
  mutate(weed_cover_pct = parse_cover(weed_cover_raw))

stopifnot(nrow(weed_cover) == 240L, !anyDuplicated(weed_cover$zone_id),
          !anyNA(weed_cover$weed_cover_pct),
          all(count(weed_cover, site_year, zone)$n == 40L))
```

# Clean dominant species records

Explicit corrections are limited to the following source entries.
Heights missing for identified species remain missing (not zero). The
2023 plot 202B in-row cover value of 50 is on a continuation row with no
species or height; it is assigned to the preceding ragweed record. This
is a layout-based interpretation of the source. The missing recorded
species cover for other species is left missing.

``` r
# Source row 33 contains the stray recorded species cover for row 32.
stray <- zone_rows |> filter(site_year == "V_2023", plot == 202L,
                             subsample == "B", zone == "in_row", source_row == 33L)
stopifnot(nrow(stray) == 1L, is.na(stray$species), stray$recorded_cover == "50",
          is.na(stray$height))
recipient <- zone_rows |> filter(site_year == "V_2023", plot == 202L,
                                  subsample == "B", zone == "in_row", source_row == 32L)
stopifnot(nrow(recipient) == 1L, recipient$species == "Ambrosia artemisiifolia",
          is.na(recipient$recorded_cover))
zone_rows <- zone_rows |>
  mutate(recorded_cover = case_when(
    site_year == "V_2023" & zone == "in_row" & source_row == 32L ~ "50",
    site_year == "V_2023" & zone == "in_row" & source_row == 33L ~ NA_character_,
    TRUE ~ recorded_cover))

# Split a single cell with two species and paired heights; retain source row.
combined <- zone_rows |> filter(site_year == "V_2023", plot == 401L,
                                 subsample == "B", zone == "inter_row", source_row == 60L)
stopifnot(nrow(combined) == 1L,
          combined$species == "Common Ragweed (40), Hedge Bindweed (10)",
          combined$height == "70, 48")
expanded <- bind_rows(
  combined |> mutate(species = "Ambrosia artemisiifolia", recorded_cover = "40", height = "70"),
  combined |> mutate(species = "Calystegia sepium", recorded_cover = "10", height = "48")
)
zone_rows <- zone_rows |>
  filter(!(site_year == "V_2023" & zone == "inter_row" & source_row == 60L)) |>
  bind_rows(expanded)

# Species placeholders (NA/0) do not represent species observations.
is_placeholder <- function(x) is.na(x) | str_to_lower(str_squish(x)) %in% c("na", "0")
orphans <- zone_rows |> filter(is_placeholder(species),
                               !is_placeholder(recorded_cover) | !is_placeholder(height))
stopifnot(nrow(orphans) == 0L)

parse_measurement <- function(x) {
  x <- if_else(is_placeholder(x), NA_character_, x)
  out <- suppressWarnings(as.numeric(x))
  stopifnot(!any(!is.na(x) & is.na(out)), all(is.na(out) | out >= 0))
  out
}

species_records <- zone_rows |>
  filter(!is_placeholder(species)) |>
  mutate(species_raw = species,
         species = recode(species,
                          "Panicum capillarere" = "Panicum capillare",
                          "Hibiscus trionium" = "Hibiscus trionum",
                          "Oxalis sticta" = "Oxalis stricta"),
         species_recorded_cover_pct = parse_measurement(recorded_cover),
         species_height_cm = parse_measurement(height)) |>
  select(all_of(ids), zone, zone_id, source_row, species_raw, species,
         recorded_cover, height, species_recorded_cover_pct, species_height_cm) |>
  rename(species_recorded_cover_raw = recorded_cover, species_height_raw = height)

# Dataset-specific audit count for the corrected workbook.
stopifnot(nrow(species_records) == 257L,
          !anyDuplicated(species_records[c("zone_id", "species")]),
          all(is.na(species_records$species_recorded_cover_pct) |
                species_records$species_recorded_cover_pct <= 100))
```

# Species reference lookup

Scientific names follow the field records with the three spelling
corrections above. All 28 scientific names and corresponding EPPO codes
were checked against the [EPPO Global Database](https://gd.eppo.int/) on
7 December 2026. Existing verified codes are retained and missing codes
are supplied. Codes may reflect historical synonyms (e.g., ANGAR for
Lysimachia arvensis). The lookup is stored locally for reproducibility;
no live web requests are made during knitting. The scientific name
remains the stable join key, and original field names remain in
`species_raw`. Cereal rye is classified separately as a cover crop
recorded among dominant weeds, without assuming whether it survived
termination or re-established.

``` r
species_lookup <- tribble(
  ~species, ~common_name, ~eppo_code, ~functional_group,
  "Acalypha rhomboidea", "Virginia copperleaf", "ACCRH", "broadleaf",
  "Amaranthus retroflexus", "Redroot pigweed", "AMARE", "broadleaf",
  "Ambrosia artemisiifolia", "Common ragweed", "AMBEL", "broadleaf",
  "Calystegia sepium", "Hedge bindweed", "CAGSE", "broadleaf",
  "Chenopodium album", "Common lambsquarters", "CHEAL", "broadleaf",
  "Cirsium arvense", "Canada thistle", "CIRAR", "broadleaf",
  "Convolvulus arvensis", "Field bindweed", "CONAR", "broadleaf",
  "Cyperus esculentus", "Yellow nutsedge", "CYPES", "sedge",
  "Fallopia convolvulus", "Wild buckwheat", "POLCO", "broadleaf",
  "Hibiscus trionum", "Flower-of-an-hour", "HIBTR", "broadleaf",
  "Lolium multiflorum", "Annual ryegrass", "LOLMU", "grass",
  "Lysimachia arvensis", "Scarlet pimpernel", "ANGAR", "broadleaf",
  "Medicago lupulina", "Black medic", "MEDLU", "broadleaf",
  "Oxalis stricta", "Yellow woodsorrel", "OXAST", "broadleaf",
  "Panicum capillare", "Witchgrass", "PANCA", "grass",
  "Persicaria maculosa", "Ladysthumb", "POLPE", "broadleaf",
  "Plantago major", "Broadleaf plantain", "PLAMA", "broadleaf",
  "Polygonum aviculare", "Prostrate knotweed", "POLAV", "broadleaf",
  "Rumex crispus", "Curly dock", "RUMCR", "broadleaf",
  "Secale cereale", "Cereal rye", "SECCE", "cereal_rye",
  "Setaria faberi", "Giant foxtail", "SETFA", "grass",
  "Setaria pumila", "Yellow foxtail", "SETPU", "grass",
  "Setaria viridis", "Green foxtail", "SETVI", "grass",
  "Sinapis arvensis", "Wild mustard", "SINAR", "broadleaf",
  "Sonchus arvensis", "Perennial sowthistle", "SONAR", "broadleaf",
  "Stellaria media", "Common chickweed", "STEME", "broadleaf",
  "Taraxacum officinale", "Common dandelion", "TAROF", "broadleaf",
  "Trifolium repens", "White clover", "TRFRE", "broadleaf"
) |> mutate(species_key = str_replace_all(str_to_lower(species), " ", "_"),
             eppo_url = paste0("https://gd.eppo.int/taxon/", eppo_code))
stopifnot(nrow(species_lookup) == 28L,
          !anyNA(species_lookup$eppo_code),
          !anyDuplicated(species_lookup$eppo_code),
          all(str_detect(species_lookup$eppo_code, "^[A-Z]{5}$")),
          !anyDuplicated(species_lookup$species),
          all(species_records$species %in% species_lookup$species))
species_records <- species_records |> left_join(species_lookup, by = "species")
knitr::kable(species_lookup)
```

| species | common_name | eppo_code | functional_group | species_key | eppo_url |
|:---|:---|:---|:---|:---|:---|
| Acalypha rhomboidea | Virginia copperleaf | ACCRH | broadleaf | acalypha_rhomboidea | <https://gd.eppo.int/taxon/ACCRH> |
| Amaranthus retroflexus | Redroot pigweed | AMARE | broadleaf | amaranthus_retroflexus | <https://gd.eppo.int/taxon/AMARE> |
| Ambrosia artemisiifolia | Common ragweed | AMBEL | broadleaf | ambrosia_artemisiifolia | <https://gd.eppo.int/taxon/AMBEL> |
| Calystegia sepium | Hedge bindweed | CAGSE | broadleaf | calystegia_sepium | <https://gd.eppo.int/taxon/CAGSE> |
| Chenopodium album | Common lambsquarters | CHEAL | broadleaf | chenopodium_album | <https://gd.eppo.int/taxon/CHEAL> |
| Cirsium arvense | Canada thistle | CIRAR | broadleaf | cirsium_arvense | <https://gd.eppo.int/taxon/CIRAR> |
| Convolvulus arvensis | Field bindweed | CONAR | broadleaf | convolvulus_arvensis | <https://gd.eppo.int/taxon/CONAR> |
| Cyperus esculentus | Yellow nutsedge | CYPES | sedge | cyperus_esculentus | <https://gd.eppo.int/taxon/CYPES> |
| Fallopia convolvulus | Wild buckwheat | POLCO | broadleaf | fallopia_convolvulus | <https://gd.eppo.int/taxon/POLCO> |
| Hibiscus trionum | Flower-of-an-hour | HIBTR | broadleaf | hibiscus_trionum | <https://gd.eppo.int/taxon/HIBTR> |
| Lolium multiflorum | Annual ryegrass | LOLMU | grass | lolium_multiflorum | <https://gd.eppo.int/taxon/LOLMU> |
| Lysimachia arvensis | Scarlet pimpernel | ANGAR | broadleaf | lysimachia_arvensis | <https://gd.eppo.int/taxon/ANGAR> |
| Medicago lupulina | Black medic | MEDLU | broadleaf | medicago_lupulina | <https://gd.eppo.int/taxon/MEDLU> |
| Oxalis stricta | Yellow woodsorrel | OXAST | broadleaf | oxalis_stricta | <https://gd.eppo.int/taxon/OXAST> |
| Panicum capillare | Witchgrass | PANCA | grass | panicum_capillare | <https://gd.eppo.int/taxon/PANCA> |
| Persicaria maculosa | Ladysthumb | POLPE | broadleaf | persicaria_maculosa | <https://gd.eppo.int/taxon/POLPE> |
| Plantago major | Broadleaf plantain | PLAMA | broadleaf | plantago_major | <https://gd.eppo.int/taxon/PLAMA> |
| Polygonum aviculare | Prostrate knotweed | POLAV | broadleaf | polygonum_aviculare | <https://gd.eppo.int/taxon/POLAV> |
| Rumex crispus | Curly dock | RUMCR | broadleaf | rumex_crispus | <https://gd.eppo.int/taxon/RUMCR> |
| Secale cereale | Cereal rye | SECCE | cereal_rye | secale_cereale | <https://gd.eppo.int/taxon/SECCE> |
| Setaria faberi | Giant foxtail | SETFA | grass | setaria_faberi | <https://gd.eppo.int/taxon/SETFA> |
| Setaria pumila | Yellow foxtail | SETPU | grass | setaria_pumila | <https://gd.eppo.int/taxon/SETPU> |
| Setaria viridis | Green foxtail | SETVI | grass | setaria_viridis | <https://gd.eppo.int/taxon/SETVI> |
| Sinapis arvensis | Wild mustard | SINAR | broadleaf | sinapis_arvensis | <https://gd.eppo.int/taxon/SINAR> |
| Sonchus arvensis | Perennial sowthistle | SONAR | broadleaf | sonchus_arvensis | <https://gd.eppo.int/taxon/SONAR> |
| Stellaria media | Common chickweed | STEME | broadleaf | stellaria_media | <https://gd.eppo.int/taxon/STEME> |
| Taraxacum officinale | Common dandelion | TAROF | broadleaf | taraxacum_officinale | <https://gd.eppo.int/taxon/TAROF> |
| Trifolium repens | White clover | TRFRE | broadleaf | trifolium_repens | <https://gd.eppo.int/taxon/TRFRE> |

# Final validation and audit tables

In the current workbook, positive-cover zones have at least one recorded
dominant species and zero-cover zones have none. This is a
dataset-specific audit, not a general assumption about future
assessments. A missing height or protocol-limited cover estimate does
not invalidate a species identity. Do not force recorded cover to sum to
50%.

``` r
zone_counts <- species_records |> count(zone_id, name = "n_recorded_species")
weed_cover <- weed_cover |> left_join(zone_counts, by = "zone_id") |>
  mutate(n_recorded_species = replace_na(n_recorded_species, 0L))
stopifnot(all(species_records$zone_id %in% weed_cover$zone_id),
          all((weed_cover$weed_cover_pct > 0) == (weed_cover$n_recorded_species > 0)))

standardize_ids <- function(dat) {
  dat |> mutate(site_year = factor(site_year, levels = site_levels),
                treatment = factor(treatment, levels = trt_levels),
                zone = factor(zone, levels = zone_levels)) |>
    arrange(site_year, block, plot, subsample, zone)
}
weed_cover <- standardize_ids(weed_cover)
species_records <- standardize_ids(species_records)

cover_audit <- weed_cover |> group_by(site_year, zone) |>
  summarise(n_quadrat_zones = n(), missing_cover = sum(is.na(weed_cover_pct)),
            zero_cover = sum(weed_cover_pct == 0, na.rm = TRUE),
            positive_cover = sum(weed_cover_pct > 0, na.rm = TRUE), .groups = "drop")
species_audit <- species_records |> group_by(site_year) |>
  summarise(n_species_records = n(), n_distinct_recorded_taxa = n_distinct(species),
            missing_heights = sum(is.na(species_height_cm)),
            missing_recorded_cover = sum(is.na(species_recorded_cover_pct)), .groups = "drop")
knitr::kable(cover_audit)
```

| site_year | zone      | n_quadrat_zones | missing_cover | zero_cover | positive_cover |
|:----------|:----------|----------------:|--------------:|-----------:|---------------:|
| V_2023    | in_row    |              40 |             0 |          2 |             38 |
| V_2023    | inter_row |              40 |             0 |          5 |             35 |
| O2E_2024  | in_row    |              40 |             0 |         27 |             13 |
| O2E_2024  | inter_row |              40 |             0 |         19 |             21 |
| O2W_2024  | in_row    |              40 |             0 |         21 |             19 |
| O2W_2024  | inter_row |              40 |             0 |         15 |             25 |

``` r
knitr::kable(species_audit)
```

| site_year | n_species_records | n_distinct_recorded_taxa | missing_heights | missing_recorded_cover |
|:---|---:|---:|---:|---:|
| V_2023 | 123 | 16 | 4 | 1 |
| O2E_2024 | 51 | 12 | 2 | 3 |
| O2W_2024 | 83 | 15 | 0 | 0 |

``` r
# Flag nonstandard cover totals for review, not correction.
recorded_cover_audit <- species_records |> group_by(site_year, zone_id) |>
  summarise(n_missing = sum(is.na(species_recorded_cover_pct)),
            recorded_cover_sum = if (all(is.na(species_recorded_cover_pct))) NA_real_ else
              sum(species_recorded_cover_pct, na.rm = TRUE), .groups = "drop") |>
  filter(n_missing > 0 | is.na(recorded_cover_sum) | recorded_cover_sum != 50)
knitr::kable(recorded_cover_audit)
```

| site_year | zone_id                  | n_missing | recorded_cover_sum |
|:----------|:-------------------------|----------:|-------------------:|
| V_2023    | V_2023_101_B_inter_row   |         0 |                 60 |
| V_2023    | V_2023_401_B_in_row      |         1 |                 NA |
| V_2023    | V_2023_405_A_in_row      |         0 |                 60 |
| V_2023    | V_2023_405_A_inter_row   |         0 |                 55 |
| O2E_2024  | O2E_2024_102_B_in_row    |         3 |                 NA |
| O2E_2024  | O2E_2024_305_A_inter_row |         0 |                 30 |
| O2W_2024  | O2W_2024_301_A_inter_row |         0 |                  5 |
| O2W_2024  | O2W_2024_305_A_inter_row |         0 |                 60 |
| O2W_2024  | O2W_2024_401_B_inter_row |         0 |                 55 |

``` r
missing_measurements <- species_records |>
  filter(is.na(species_height_cm) | is.na(species_recorded_cover_pct)) |>
  select(site_year, plot, subsample, zone, species, source_sheet, source_row,
         species_height_cm, species_recorded_cover_pct)
knitr::kable(missing_measurements)
```

| site_year | plot | subsample | zone | species | source_sheet | source_row | species_height_cm | species_recorded_cover_pct |
|:---|---:|:---|:---|:---|:---|---:|---:|---:|
| V_2023 | 202 | A | inter_row | Ambrosia artemisiifolia | dominant_weed_2023V | 29 | NA | 30 |
| V_2023 | 202 | A | inter_row | Taraxacum officinale | dominant_weed_2023V | 30 | NA | 15 |
| V_2023 | 202 | A | inter_row | Lolium multiflorum | dominant_weed_2023V | 31 | NA | 5 |
| V_2023 | 204 | A | in_row | Setaria faberi | dominant_weed_2023V | 40 | NA | 15 |
| V_2023 | 401 | B | in_row | Calystegia sepium | dominant_weed_2023V | 60 | 40 | NA |
| O2E_2024 | 102 | B | in_row | Ambrosia artemisiifolia | dominant_weed_2024O2E | 7 | 65 | NA |
| O2E_2024 | 102 | B | in_row | Persicaria maculosa | dominant_weed_2024O2E | 8 | 25 | NA |
| O2E_2024 | 102 | B | in_row | Hibiscus trionum | dominant_weed_2024O2E | 9 | 25 | NA |
| O2E_2024 | 305 | A | inter_row | Oxalis stricta | dominant_weed_2024O2E | 42 | NA | 10 |
| O2E_2024 | 305 | A | inter_row | Acalypha rhomboidea | dominant_weed_2024O2E | 43 | NA | 20 |

# Save processed data

Use `peak_weed_cover.rds` as the denominator for frequency of recorded
dominance (including weed-free zones). Use `peak_dominant_weeds.rds` for
species identities and conditional heights. Join using `zone_id` when
needed; avoid averaging duplicated total cover after joining to multiple
species records. Use `plot_id` for aggregation to experimental subplots.
The lookup contains some additional species from the repeated-assessment
worksheet for future use.

``` r
saveRDS(weed_cover, file.path(processed_dir, "peak_weed_cover.rds"))
saveRDS(species_records, file.path(processed_dir, "peak_dominant_weeds.rds"))
write_csv(species_lookup, file.path(processed_dir, "weed_species_lookup.csv"), na = "")
write_csv(cover_audit, file.path(tab_dir, "cover_validation.csv"))
write_csv(species_audit, file.path(tab_dir, "species_validation.csv"))
write_csv(recorded_cover_audit, file.path(tab_dir, "recorded_cover_audit.csv"))
write_csv(missing_measurements, file.path(tab_dir, "missing_species_measurements.csv"))

stopifnot(nrow(readRDS(file.path(processed_dir, "peak_weed_cover.rds"))) == 240L,
          nrow(readRDS(file.path(processed_dir, "peak_dominant_weeds.rds"))) == 257L)
```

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
    ##  [1] here_1.0.2      readxl_1.4.5    lubridate_1.9.4 forcats_1.0.1  
    ##  [5] stringr_1.5.2   dplyr_1.1.4     purrr_1.1.0     readr_2.1.5    
    ##  [9] tidyr_1.3.1     tibble_3.3.0    ggplot2_4.0.0   tidyverse_2.0.0
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] bit_4.6.0          rematch_2.0.0      gtable_0.3.6       crayon_1.5.3      
    ##  [5] compiler_4.5.2     tidyselect_1.2.1   parallel_4.5.2     scales_1.4.0      
    ##  [9] yaml_2.3.10        fastmap_1.2.0      R6_2.6.1           generics_0.1.4    
    ## [13] knitr_1.50         rprojroot_2.1.1    pillar_1.11.1      RColorBrewer_1.1-3
    ## [17] tzdb_0.5.0         rlang_1.1.6        stringi_1.8.7      xfun_0.61         
    ## [21] S7_0.2.0           bit64_4.6.0-1      timechange_0.3.0   cli_3.6.5         
    ## [25] withr_3.0.2        magrittr_2.0.4     digest_0.6.37      grid_4.5.2        
    ## [29] vroom_1.6.6        rstudioapi_0.17.1  hms_1.1.4          lifecycle_1.0.4   
    ## [33] vctrs_0.6.5        evaluate_1.0.5     glue_1.8.0         cellranger_1.1.0  
    ## [37] farver_2.1.2       rmarkdown_2.30     tools_4.5.2        pkgconfig_2.0.3   
    ## [41] htmltools_0.5.8.1
