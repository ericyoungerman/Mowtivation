Data preparation: repeated weed assessments
================

- [Purpose](#purpose)
- [Setup](#setup)
- [Import and standardize](#import-and-standardize)
- [Validate treatments and management
  events](#validate-treatments-and-management-events)
- [Prepare cover and species
  records](#prepare-cover-and-species-records)
- [Standardize recorded taxa](#standardize-recorded-taxa)
- [Assessment completeness](#assessment-completeness)
- [Export](#export)
- [R session](#r-session)

# Purpose

Prepare repeated visual weed assessments for descriptive analysis across
three site-years. Treatments reflect implemented management in
`combined_processed.rds`; worksheet treatment labels are retained for
provenance. Two permanent quadrats and their in-row and inter-row zones
are subsamples of each subplot. Species records describe recorded
dominance, not a complete inventory. No statistical models or derived
species abundance are calculated here.

# Setup

``` r
library(tidyverse)
library(readxl)
library(here)

raw_dir <- here("data", "raw")
processed_dir <- here("data", "processed")
tab_dir <- here("output", "tables", "repeated_weed_assessments")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# Save the latest reviewed workbooks under these stable names in data/raw.
files <- tibble(
  site_year = c("V_2023", "O2E_2024", "O2W_2024"),
  file = c("Pre and Post weed assessments.2023.xlsx",
           "Weed assessments.NDgardner.2024.xlsx",
           "Weed assessments.Aroostook.2024.xlsx")
) |> mutate(path = file.path(raw_dir, file))
# Locate the existing lookup without assuming a new directory convention.
lookup_candidates <- list.files(here("data"), pattern = "^weed_species_lookup[.]csv$",
                                recursive = TRUE, full.names = TRUE)
stopifnot(length(lookup_candidates) == 1L, all(file.exists(files$path)))
reference_path <- file.path(processed_dir, "combined_processed.rds")
stopifnot(file.exists(reference_path))
knitr::kable(files |> transmute(site_year, file, md5 = unname(tools::md5sum(path))))
```

| site_year | file | md5 |
|:---|:---|:---|
| V_2023 | Pre and Post weed assessments.2023.xlsx | 7bd09f60a1eeb27332eaec6c8f6ff02b |
| O2E_2024 | Weed assessments.NDgardner.2024.xlsx | f5c27c5725019eb10935b5c83975d8aa |
| O2W_2024 | Weed assessments.Aroostook.2024.xlsx | 195e8066a778e0e2073244dfed29131e |

# Import and standardize

All four treatment sheets have the same first 15 measurement columns,
despite minor differences in headers. Read by position after checking
the header layout. The workbook row number is retained. Equipment logs
and free-text notes outside these columns remain in the original
workbooks; the management dates are transcribed explicitly below. Blank
template rows are not observations.

``` r
column_names <- c("plot", "date", "event_number", "assessment_timing",
                  "treatment_recorded", "quadrat", "in_cover", "in_species",
                  "in_species_cover", "in_height", "inter_cover", "inter_species",
                  "inter_species_cover", "inter_height", "growth_stage")
read_sheet <- function(path, sheet, site_year) {
  x <- read_excel(path, sheet = sheet,
                  range = cell_limits(c(1, 1), c(NA, 16)),
                  col_types = c("text", "date", rep("text", 14)),
                  .name_repair = "unique")
  header <- str_to_lower(names(x))
  stopifnot(ncol(x) == 16L, str_detect(header[1], "plot"),
            str_detect(header[2], "date"), str_detect(header[3], "event"),
            str_detect(header[6], "quadrat"), str_detect(header[7], "cover"),
            str_detect(header[11], "cover"))
  names(x)[1:15] <- column_names
  names(x)[16] <- "notes"
  x |>
    mutate(source_row = row_number() + 1L, source_sheet = sheet,
           source_file = basename(path), site_year = site_year) |>
    filter(str_detect(coalesce(plot, ""), "^[0-9]{3}$"),
           !is.na(event_number), !is.na(assessment_timing)) |>
    mutate(plot = as.integer(plot), block = plot %/% 100L,
           date = as.Date(date), event_number = as.integer(event_number),
           assessment_timing = str_to_lower(str_trim(assessment_timing)),
           treatment_recorded = str_to_upper(str_trim(treatment_recorded)),
           quadrat = str_to_upper(str_trim(quadrat)),
           growth_stage = str_to_upper(str_trim(growth_stage)))
}
raw <- pmap_dfr(files, function(site_year, file, path) {
  sheets <- excel_sheets(path)
  sheets <- sheets[str_detect(str_to_lower(sheets), "interrow")]
  stopifnot(length(sheets) == 4L)
  map_dfr(sheets, function(sheet) read_sheet(path, sheet, site_year))
})
stopifnot(!anyNA(raw[c("plot", "event_number", "quadrat", "treatment_recorded")]),
          all(raw$quadrat %in% c("A", "B")),
          all(raw$assessment_timing %in% c("pre", "post")),
          all(raw$treatment_recorded %in% c("TIC", "TIM", "RIM", "RIC")))
```

# Validate treatments and management events

Join by physical plot identity, never by worksheet treatment label. In
2023, plots 104 and 402 were targeted but not cultivated; plots 105 and
401 received high-residue cultivation instead and were not separately
assessed. In both 2024 fields, plot 401 was assessed before cultivation
and plot 402 afterward. Retain observed dates and plot numbers.
Nonmatching worksheet labels are expected only for the documented
RIC/RNO deviations. No missing pairs are reconstructed.

``` r
plot_reference <- readRDS(reference_path) |>
  transmute(site_year = as.character(site_year),
            block = as.integer(as.character(block)),
            plot = as.integer(as.character(plot)),
            treatment = as.character(treatment)) |> distinct()
keys <- c("site_year", "block", "plot")
stopifnot(nrow(plot_reference) == 60L, !anyDuplicated(plot_reference[keys]),
          !anyNA(plot_reference))
stopifnot(nrow(anti_join(raw, plot_reference, by = keys)) == 0L)
raw <- raw |> left_join(plot_reference, by = keys, relationship = "many-to-one")
mismatches <- raw |> filter(treatment != treatment_recorded) |>
  distinct(site_year, block, plot, treatment_recorded, treatment)
expected_mismatches <- tibble(site_year = c("V_2023", "V_2023", "O2E_2024", "O2W_2024"),
                              plot = c(104L, 402L, 401L, 401L)) |>
  mutate(treatment_recorded = "RIC", treatment = "RNO")
knitr::kable(mismatches)
```

| site_year | block | plot | treatment_recorded | treatment |
|:----------|------:|-----:|:-------------------|:----------|
| V_2023    |     1 |  104 | RIC                | RNO       |
| V_2023    |     4 |  402 | RIC                | RNO       |
| O2E_2024  |     4 |  401 | RIC                | RNO       |
| O2W_2024  |     4 |  401 | RIC                | RNO       |

``` r
stopifnot(nrow(anti_join(mismatches, expected_mismatches,
                        by = c("site_year", "plot", "treatment_recorded", "treatment"))) == 0L,
          nrow(anti_join(expected_mismatches, mismatches,
                        by = c("site_year", "plot", "treatment_recorded", "treatment"))) == 0L)
write_csv(mismatches, file.path(tab_dir, "treatment_mismatches.csv"))
```

Management dates come from the equipment logs in the reviewed workbooks.
The August 1, 2023 RIC assessments are retained for seasonal
description, but are not the intended baseline for August 12
cultivation. In 2024 TIC, the July 9 pre-assessment has no subsequent
valid post-assessment, and event 4 has no visual assessments. Shared
post/pre dates represent one sampling occasion.

``` r
events_2023 <- tribble(
  ~treatment_recorded, ~event_number, ~management_date,
  "TIC", 1L, "2023-07-07", "TIC", 2L, "2023-07-20", "TIC", 3L, "2023-08-02",
  "TIM", 1L, "2023-07-14", "TIM", 2L, "2023-07-21", "TIM", 3L, "2023-08-02",
  "RIM", 1L, "2023-07-14", "RIM", 2L, "2023-08-02",
  "RIC", 1L, "2023-08-12"
) |> mutate(site_year = "V_2023")
events_2024 <- tribble(
  ~treatment_recorded, ~event_number, ~management_date,
  "TIC", 1L, "2024-06-14", "TIC", 2L, "2024-06-25", "TIC", 3L, "2024-07-09",
  "TIC", 4L, "2024-07-15", "TIM", 1L, "2024-07-01", "TIM", 2L, "2024-07-17",
  "RIM", 1L, "2024-07-01", "RIM", 2L, "2024-07-17", "RIC", 1L, "2024-07-09"
) |> crossing(site_year = c("O2E_2024", "O2W_2024"))
events <- bind_rows(events_2023, events_2024) |>
  mutate(management_date = as.Date(management_date))
raw <- raw |> left_join(events, by = c("site_year", "treatment_recorded", "event_number"),
                        relationship = "many-to-one")
stopifnot(!anyNA(raw$management_date))
```

# Prepare cover and species records

Use 0.5% as a provisional midpoint for trace cover (`<1` and `1<`,
assumed to mean less than 1%). Retain the original notation. Blank cells
and `NA` are missing, not zero. The two 2023 RIC text entries indicate
no observation; “at mulch surface” is a qualitative height note, not a
numeric zero. Species-specific cover is kept as recorded, without
converting it to absolute cover or weighting dominance. Species heights
are in cm. The 2023 TIC first assessment lacks species-specific cover.
ND Gardner plot 105 damage was a yield note, not an exclusion criterion
for weed observations.

``` r
clean_text <- function(x) {
  x <- str_squish(as.character(x))
  x[str_to_lower(x) %in% c("", "na", "n/a")] <- NA_character_
  x
}
number <- function(x, trace = FALSE) {
  x <- clean_text(x)
  if (trace) x[x %in% c("<1", "1<")] <- "0.5"
  x[str_detect(coalesce(x, ""), "^none,|^at mulch surface$")] <- NA_character_
  out <- suppressWarnings(as.numeric(x))
  stopifnot(!any(!is.na(x) & is.na(out)))
  out
}
# Select a single value only when all nonmissing entries agree.
one_number <- function(x) {
  v <- unique(x[!is.na(x)])
  if (length(v) > 1L) stop("Conflicting numeric values within an assessment")
  if (length(v) == 0L) NA_real_ else v[[1]]
}
combine_text <- function(x) {
  v <- sort(unique(x[!is.na(x) & x != ""]))
  if (length(v)) paste(v, collapse = "; ") else NA_character_
}
long <- raw |>
  pivot_longer(cols = matches("^(in|inter)_(cover|species|species_cover|height)$"),
               names_to = c("zone", ".value"), names_pattern = "^(in|inter)_(.*)$") |>
  mutate(zone = recode(zone, "in" = "in_row", "inter" = "inter_row"),
         cover_raw = clean_text(cover), species_cover_raw = clean_text(species_cover),
         height_raw = clean_text(height), species_raw = clean_text(species),
         weed_cover_pct = number(cover_raw, trace = TRUE),
         species_cover_recorded = number(species_cover_raw, trace = TRUE),
         species_height_cm = number(height_raw),
         species_raw = na_if(species_raw, "0"),
         plot_id = paste(site_year, plot, sep = "_"),
         quadrat_id = paste(plot_id, quadrat, sep = "_"),
         zone_id = paste(quadrat_id, zone, sep = "_"),
         assessment_id = if_else(is.na(date), NA_character_, paste(zone_id, date, sep = "_")))
stopifnot(all(between(na.omit(long$weed_cover_pct), 0, 100)),
          all(between(na.omit(long$species_cover_recorded), 0, 100)),
          all(na.omit(long$species_height_cm) >= 0))

# Keep an inventory of all labeled assessment roles, including missing visits.
role_keys <- c(keys, "treatment", "treatment_recorded", "quadrat", "zone",
               "plot_id", "quadrat_id", "zone_id", "assessment_id", "date",
               "event_number", "assessment_timing", "management_date")
roles <- long |> group_by(across(all_of(role_keys))) |>
  summarise(weed_cover_pct = one_number(weed_cover_pct),
            has_species = any(!is.na(species_raw)),
            .groups = "drop") |>
  mutate(pair_eligible = !is.na(date) & treatment == treatment_recorded &
           !(site_year == "V_2023" & treatment_recorded == "RIC" & date == as.Date("2023-08-01")))

# No dated observation is invented for empty templates.
observed <- long |> filter(!is.na(date))
occasion_keys <- c(keys, "treatment", "quadrat", "zone", "plot_id", "quadrat_id",
                   "zone_id", "assessment_id", "date")
cover <- observed |> group_by(across(all_of(occasion_keys))) |>
  summarise(weed_cover_pct = one_number(weed_cover_pct),
            cover_raw = combine_text(cover_raw),
            growth_stage = combine_text(growth_stage),
            notes = combine_text(notes),
            source_sheet = combine_text(source_sheet),
            source_file = combine_text(source_file),
            source_rows = combine_text(as.character(source_row)),
            .groups = "drop") |>
  filter(!is.na(weed_cover_pct) | assessment_id %in%
           observed$assessment_id[!is.na(observed$species_raw)])
stopifnot(!anyDuplicated(cover$assessment_id))
```

# Standardize recorded taxa

Reuse the peak weed lookup. Correct two obvious spelling errors and map
the recorded synonym Anagallis arvensis to the existing Lysimachia
arvensis entry. Pennsylvania smartweed (Persicaria pensylvanica) is
present in the repeated assessments but absent from the supplied lookup.
Add a local entry, leaving its EPPO code missing until verified; do not
modify the existing lookup.

``` r
lookup <- read_csv(lookup_candidates[[1]], show_col_types = FALSE) |>
  select(species, common_name, eppo_code, functional_group) |>
  bind_rows(tibble(species = "Persicaria pensylvanica",
                   common_name = "Pennsylvania smartweed", eppo_code = NA_character_,
                   functional_group = "broadleaf")) |>
  distinct(species, .keep_all = TRUE) |>
  mutate(species_key = str_to_lower(str_squish(species)))
stopifnot(!anyDuplicated(lookup$species_key))
species_rows <- observed |> filter(!is.na(species_raw)) |>
  select(-species) |>
  mutate(species_key = str_to_lower(species_raw),
         species_key = recode(species_key,
           "ambrosia artemisiifoila" = "ambrosia artemisiifolia",
           "taraxacum offinale" = "taraxacum officinale",
           "anagallis arvensis" = "lysimachia arvensis"))
unmatched <- anti_join(species_rows, lookup, by = "species_key") |>
  distinct(species_raw, species_key)
knitr::kable(unmatched)
```

| species_raw | species_key |
|:------------|:------------|

``` r
stopifnot(nrow(unmatched) == 0L)
species <- species_rows |> left_join(lookup, by = "species_key", relationship = "many-to-one") |>
  group_by(across(all_of(c(occasion_keys, "species", "common_name", "eppo_code", "functional_group")))) |>
  summarise(species_cover_recorded = one_number(species_cover_recorded),
            species_height_cm = one_number(species_height_cm),
            species_raw = combine_text(species_raw),
            species_cover_raw = combine_text(species_cover_raw),
            height_raw = combine_text(height_raw),
            source_rows = combine_text(as.character(source_row)),
            .groups = "drop")
stopifnot(!anyDuplicated(species[c("assessment_id", "species")]),
          all(species$assessment_id %in% cover$assessment_id))
```

# Assessment completeness

Use the role table to retain both analytical roles for shared dates
without duplicating the biological occasion in the cover or species
tables. A valid cover pair requires the same physical zone, implemented
treatment, intended event and numeric cover on both dates. Count
quadrats only when both zones are paired. Missing cover and positive
cover with no recorded species are reported rather than silently
converted into absences.

``` r
role_audit <- roles |> group_by(site_year, treatment_recorded, event_number, assessment_timing) |>
  summarise(n_zone_records = n(), n_measured = sum(!is.na(weed_cover_pct)),
            n_missing = sum(is.na(weed_cover_pct)), .groups = "drop")
knitr::kable(role_audit)
```

| site_year | treatment_recorded | event_number | assessment_timing | n_zone_records | n_measured | n_missing |
|:---|:---|---:|:---|---:|---:|---:|
| O2E_2024 | RIC | 1 | post | 16 | 16 | 0 |
| O2E_2024 | RIC | 1 | pre | 16 | 16 | 0 |
| O2E_2024 | RIM | 1 | post | 16 | 16 | 0 |
| O2E_2024 | RIM | 1 | pre | 16 | 16 | 0 |
| O2E_2024 | RIM | 2 | post | 16 | 16 | 0 |
| O2E_2024 | RIM | 2 | pre | 16 | 16 | 0 |
| O2E_2024 | TIC | 1 | post | 16 | 16 | 0 |
| O2E_2024 | TIC | 1 | pre | 16 | 0 | 16 |
| O2E_2024 | TIC | 2 | post | 16 | 16 | 0 |
| O2E_2024 | TIC | 2 | pre | 16 | 16 | 0 |
| O2E_2024 | TIC | 3 | pre | 16 | 16 | 0 |
| O2E_2024 | TIM | 1 | post | 16 | 16 | 0 |
| O2E_2024 | TIM | 1 | pre | 16 | 16 | 0 |
| O2E_2024 | TIM | 2 | post | 16 | 16 | 0 |
| O2E_2024 | TIM | 2 | pre | 16 | 16 | 0 |
| O2W_2024 | RIC | 1 | post | 16 | 16 | 0 |
| O2W_2024 | RIC | 1 | pre | 16 | 16 | 0 |
| O2W_2024 | RIM | 1 | post | 16 | 16 | 0 |
| O2W_2024 | RIM | 1 | pre | 16 | 16 | 0 |
| O2W_2024 | RIM | 2 | post | 16 | 16 | 0 |
| O2W_2024 | RIM | 2 | pre | 16 | 16 | 0 |
| O2W_2024 | TIC | 1 | post | 16 | 16 | 0 |
| O2W_2024 | TIC | 1 | pre | 16 | 16 | 0 |
| O2W_2024 | TIC | 2 | post | 16 | 16 | 0 |
| O2W_2024 | TIC | 2 | pre | 16 | 16 | 0 |
| O2W_2024 | TIC | 3 | pre | 16 | 16 | 0 |
| O2W_2024 | TIM | 1 | post | 16 | 16 | 0 |
| O2W_2024 | TIM | 1 | pre | 16 | 16 | 0 |
| O2W_2024 | TIM | 2 | post | 16 | 16 | 0 |
| O2W_2024 | TIM | 2 | pre | 16 | 16 | 0 |
| V_2023 | RIC | 1 | post | 16 | 8 | 8 |
| V_2023 | RIC | 1 | pre | 32 | 32 | 0 |
| V_2023 | RIM | 1 | post | 16 | 16 | 0 |
| V_2023 | RIM | 1 | pre | 16 | 16 | 0 |
| V_2023 | RIM | 2 | post | 16 | 16 | 0 |
| V_2023 | RIM | 2 | pre | 16 | 16 | 0 |
| V_2023 | TIC | 1 | post | 16 | 16 | 0 |
| V_2023 | TIC | 1 | pre | 16 | 16 | 0 |
| V_2023 | TIC | 2 | post | 16 | 16 | 0 |
| V_2023 | TIC | 2 | pre | 16 | 16 | 0 |
| V_2023 | TIC | 3 | post | 16 | 16 | 0 |
| V_2023 | TIC | 3 | pre | 16 | 16 | 0 |
| V_2023 | TIM | 1 | post | 16 | 16 | 0 |
| V_2023 | TIM | 1 | pre | 16 | 16 | 0 |
| V_2023 | TIM | 2 | post | 16 | 16 | 0 |
| V_2023 | TIM | 2 | pre | 16 | 16 | 0 |
| V_2023 | TIM | 3 | post | 16 | 16 | 0 |
| V_2023 | TIM | 3 | pre | 16 | 16 | 0 |

``` r
# Verify there is at most one eligible assessment per event, role and zone.
pair_keys <- c(keys, "treatment", "quadrat", "zone", "event_number")
eligible <- roles |> filter(pair_eligible) |>
  select(all_of(pair_keys), assessment_timing, date, weed_cover_pct, management_date)
stopifnot(!anyDuplicated(eligible[c(pair_keys, "assessment_timing")]))
pairs <- eligible |> pivot_wider(names_from = assessment_timing,
                                 values_from = c(date, weed_cover_pct)) |>
  mutate(complete_pair = !is.na(weed_cover_pct_pre) & !is.na(weed_cover_pct_post) &
           !is.na(date_pre) & !is.na(date_post) & date_pre <= management_date &
           date_post >= management_date & date_pre < date_post)
quadrat_pairs <- pairs |> group_by(site_year, treatment, block, plot, quadrat, event_number) |>
  summarise(complete_pair = n_distinct(zone[complete_pair]) == 2L, .groups = "drop")
pair_summary <- quadrat_pairs |> group_by(site_year, treatment, event_number) |>
  summarise(n_quadrat_pairs = sum(complete_pair),
            n_plots_with_pairs = n_distinct(plot[complete_pair]), .groups = "drop")
knitr::kable(pair_summary)
```

| site_year | treatment | event_number | n_quadrat_pairs | n_plots_with_pairs |
|:----------|:----------|-------------:|----------------:|-------------------:|
| O2E_2024  | RIC       |            1 |               6 |                  3 |
| O2E_2024  | RIM       |            1 |               8 |                  4 |
| O2E_2024  | RIM       |            2 |               8 |                  4 |
| O2E_2024  | TIC       |            1 |               0 |                  0 |
| O2E_2024  | TIC       |            2 |               8 |                  4 |
| O2E_2024  | TIC       |            3 |               0 |                  0 |
| O2E_2024  | TIM       |            1 |               8 |                  4 |
| O2E_2024  | TIM       |            2 |               8 |                  4 |
| O2W_2024  | RIC       |            1 |               6 |                  3 |
| O2W_2024  | RIM       |            1 |               8 |                  4 |
| O2W_2024  | RIM       |            2 |               8 |                  4 |
| O2W_2024  | TIC       |            1 |               8 |                  4 |
| O2W_2024  | TIC       |            2 |               8 |                  4 |
| O2W_2024  | TIC       |            3 |               0 |                  0 |
| O2W_2024  | TIM       |            1 |               8 |                  4 |
| O2W_2024  | TIM       |            2 |               8 |                  4 |
| V_2023    | RIC       |            1 |               4 |                  2 |
| V_2023    | RIM       |            1 |               8 |                  4 |
| V_2023    | RIM       |            2 |               8 |                  4 |
| V_2023    | TIC       |            1 |               8 |                  4 |
| V_2023    | TIC       |            2 |               8 |                  4 |
| V_2023    | TIC       |            3 |               8 |                  4 |
| V_2023    | TIM       |            1 |               8 |                  4 |
| V_2023    | TIM       |            2 |               8 |                  4 |
| V_2023    | TIM       |            3 |               8 |                  4 |

``` r
cover <- cover |> mutate(n_recorded_species = as.integer(table(factor(species$assessment_id,
                         levels = assessment_id))),
                         species_record_status = case_when(
                           is.na(weed_cover_pct) ~ "cover_missing",
                           weed_cover_pct == 0 & n_recorded_species == 0 ~ "weed_free",
                           weed_cover_pct > 0 & n_recorded_species > 0 ~ "species_recorded",
                           TRUE ~ "review"))
review <- cover |> filter(species_record_status %in% c("cover_missing", "review"))
knitr::kable(review |> select(site_year, plot, quadrat, zone, date, weed_cover_pct,
                             n_recorded_species, source_rows))
```

| site_year | plot | quadrat | zone | date | weed_cover_pct | n_recorded_species | source_rows |
|:----------|-----:|:--------|:-----|:-----|---------------:|-------------------:|:------------|

``` r
# Check shared sampling roles for differences in recorded species sets.
role_species <- species_rows |> distinct(assessment_id, event_number, assessment_timing, species_key)
shared_species_review <- roles |> filter(!is.na(assessment_id)) |>
  distinct(assessment_id, event_number, assessment_timing) |>
  left_join(role_species, by = c("assessment_id", "event_number", "assessment_timing")) |>
  group_by(assessment_id, event_number, assessment_timing) |>
  summarise(species_set = combine_text(species_key), .groups = "drop") |>
  group_by(assessment_id) |> filter(n() > 1, n_distinct(species_set) > 1) |> ungroup()
knitr::kable(shared_species_review)
```

| assessment_id | event_number | assessment_timing | species_set |
|:--------------|-------------:|:------------------|:------------|

# Export

The role table links each unique assessment to its pre/post event(s);
use it for paired descriptions. The cover and species files are keyed by
assessment_id. For seasonal summaries use the unique occasion tables
directly. The spatial keys site_year, block, plot, quadrat and zone can
link to peak observations where the sampling positions match. Do not
treat repeated quadrats as independent replicates. Review audit outputs
before starting descriptive analyses.

``` r
write_csv(role_audit, file.path(tab_dir, "assessment_completeness.csv"))
write_csv(pair_summary, file.path(tab_dir, "quadrat_pair_summary.csv"))
write_csv(pairs, file.path(tab_dir, "zone_pair_audit.csv"))
write_csv(review, file.path(tab_dir, "cover_species_review.csv"))
write_csv(shared_species_review, file.path(tab_dir, "shared_species_review.csv"))
write_csv(events, file.path(tab_dir, "management_events.csv"))
saveRDS(cover, file.path(processed_dir, "repeated_weed_cover.rds"))
saveRDS(species, file.path(processed_dir, "repeated_weed_species.rds"))
saveRDS(roles, file.path(processed_dir, "repeated_weed_assessment_roles.rds"))
knitr::kable(tibble(dataset = c("cover", "species", "assessment roles"),
                    n_rows = c(nrow(cover), nrow(species), nrow(roles))))
```

| dataset          | n_rows |
|:-----------------|-------:|
| cover            |    648 |
| species          |    765 |
| assessment roles |    784 |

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
    ##  [1] bit_4.6.0          gtable_0.3.6       crayon_1.5.3       compiler_4.5.2    
    ##  [5] tidyselect_1.2.1   parallel_4.5.2     scales_1.4.0       yaml_2.3.10       
    ##  [9] fastmap_1.2.0      R6_2.6.1           generics_0.1.4     knitr_1.50        
    ## [13] rprojroot_2.1.1    pillar_1.11.1      RColorBrewer_1.1-3 tzdb_0.5.0        
    ## [17] rlang_1.1.6        stringi_1.8.7      xfun_0.61          S7_0.2.0          
    ## [21] bit64_4.6.0-1      timechange_0.3.0   cli_3.6.5          withr_3.0.2       
    ## [25] magrittr_2.0.4     digest_0.6.37      grid_4.5.2         vroom_1.6.6       
    ## [29] rstudioapi_0.17.1  hms_1.1.4          lifecycle_1.0.4    vctrs_0.6.5       
    ## [33] evaluate_1.0.5     glue_1.8.0         cellranger_1.1.0   farver_2.1.2      
    ## [37] rmarkdown_2.30     tools_4.5.2        pkgconfig_2.0.3    htmltools_0.5.8.1
