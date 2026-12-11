Repeated weed assessments
================

- [Question and experimental design](#question-and-experimental-design)
- [Setup](#setup)
- [Import and validate](#import-and-validate)
- [Physically matched pre/post weed
  cover](#physically-matched-prepost-weed-cover)
  - [Subplot-level cover summaries](#subplot-level-cover-summaries)
  - [Explore changes in weed cover](#explore-changes-in-weed-cover)
  - [Manuscript candidate: inter-row cover changes following
    management](#manuscript-candidate-inter-row-cover-changes-following-management)
- [Seasonal weed cover](#seasonal-weed-cover)
  - [Peak weed cover endpoint](#peak-weed-cover-endpoint)
  - [Management dates and seasonal cover
    figure](#management-dates-and-seasonal-cover-figure)
- [Seasonal patterns in weed functional
  groups](#seasonal-patterns-in-weed-functional-groups)
  - [Frequency of recorded dominance by
    date](#frequency-of-recorded-dominance-by-date)
  - [Before the first recorded management
    event](#before-the-first-recorded-management-event)
  - [Explore seasonal functional group
    dominance](#explore-seasonal-functional-group-dominance)
- [Recorded dominant species
  heights](#recorded-dominant-species-heights)
  - [Height availability](#height-availability)
  - [Matched pre/post species heights](#matched-prepost-species-heights)
  - [Seasonal species heights](#seasonal-species-heights)
  - [Matched in-row and inter-row species
    heights](#matched-in-row-and-inter-row-species-heights)
  - [Explore matched zone height
    differences](#explore-matched-zone-height-differences)
- [Synthesis and agronomic
  interpretation](#synthesis-and-agronomic-interpretation)
  - [Total weed cover](#total-weed-cover)
  - [Recorded functional group
    dominance](#recorded-functional-group-dominance)
  - [Recorded dominant species
    heights](#recorded-dominant-species-heights-1)
  - [Interpretation and limitations](#interpretation-and-limitations)
  - [Candidate supplementary
    material](#candidate-supplementary-material)
- [R session](#r-session)

# Question and experimental design

Can repeated weed assessments help explain the agronomic performance of
inter-row mowing as a supplemental weed management practice in organic
soybean production, particularly in combination with roller-crimped rye
mulch? These assessments provide biological context for the primary crop
performance and peak weed biomass analyses. They address three
descriptive questions:

1.  How did visually estimated total weed cover change following
    management and throughout the assessment period?
2.  How did the frequency of recorded grass, broadleaf and sedge
    dominance vary among management systems, sampling zones, dates and
    site-years?
3.  Did recorded heights of dominant species change following
    management, and did height differences between in-row and inter-row
    zones emerge during the management period?

The split-plot randomized complete block design included four blocks in
each of three site-years. The two permanent quadrats (A and B) and their
two zones are subsamples of each management subplot, not independent
experimental units. Treatments are classified by management **as
implemented**. Incidental RNO observations are not a systematically
sampled untreated comparison; all five systems are represented at peak
sampling.

Pre/post cover changes are differences in visually estimated **total
weed cover** (percentage points), not proportional reductions in
abundance. Only physically matched, complete quadrats are used for
paired cover responses. Seasonal summaries use unique dated sampling
occasions, including valid standalone observations. Assessment intervals
differ among events; no daily rates or elapsed-time adjustments are
calculated.

Recorded dominance is not equivalent to species presence, abundance or
relative biomass. Heights are conditional on recorded dominance and
available numeric measurements. Matched species heights describe
observations within sampling units, not tracked individual plants.
Comparisons with peak sampling are descriptive and require comparable
field measurement and recording criteria. The analysis contains no
statistical models, hypothesis tests or compact letter displays.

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
treatment_colors <- setNames(
  WrensBookshelf::WB_brewer(name = "WhatWellBuild", n = 5, type = "discrete"),
  treatment_levels
)
theme_set(theme_classic(base_size = 16))

fig_dir <- here("figures", "repeated_weed_assessments")
tab_dir <- here("output", "tables", "repeated_weed_assessments")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

show_table <- function(x, caption, digits = 1) {
  knitr::kable(x, caption = caption, digits = digits)
}
export_table <- function(x, name) {
  readr::write_csv(x, file.path(tab_dir, paste0(name, ".csv")))
}
export_fig <- function(p, name, width = 12, height = 7) {
  ggplot2::ggsave(file.path(fig_dir, paste0(name, ".png")), p,
                  width = width, height = height, units = "in", dpi = 300,
                  bg = "white")
}
se <- function(x) {
  if (sum(!is.na(x)) > 1L) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))) else NA_real_
}
standardize <- function(x) x |>
  mutate(site_year = factor(site_year, levels = names(experiment_labels)),
         treatment = factor(treatment, levels = treatment_levels),
         block = as.integer(as.character(block)),
         plot = as.integer(as.character(plot)),
         zone = factor(zone, levels = names(zone_labels)))
```

# Import and validate

The `roles` table retains event-specific pre/post designations. The
`cover` table contains **unique dated sampling occasions**; an occasion
serving as post for one event and pre for the next appears only once
there.

``` r
processed_dir <- here("data", "processed")
paths <- file.path(processed_dir,
                   c("repeated_weed_cover.rds",
                     "repeated_weed_species.rds",
                     "repeated_weed_assessment_roles.rds"))
stopifnot(all(file.exists(paths)))
show_table(tibble(file = basename(paths), md5 = unname(tools::md5sum(paths))),
           "Processed repeated-assessment files")
```

| file                               | md5                              |
|:-----------------------------------|:---------------------------------|
| repeated_weed_cover.rds            | f032b31ba89404d0e4748ef587d0b85e |
| repeated_weed_species.rds          | b3016e7689cc8e1131d361e5d8e5b8c9 |
| repeated_weed_assessment_roles.rds | b5db65183bd4134993bd14514d0c9b09 |

Processed repeated-assessment files

``` r
cover <- readRDS(paths[1]) |> standardize()
species <- readRDS(paths[2]) |> standardize()
roles <- readRDS(paths[3]) |> standardize()
stopifnot(nrow(cover) == 664L, nrow(species) == 779L,
          nrow(roles) == 784L,
          !anyDuplicated(cover$assessment_id),
          !anyDuplicated(species[c("assessment_id", "species")]),
          all(species$assessment_id %in% cover$assessment_id),
          all(na.omit(cover$weed_cover_pct) >= 0),
          all(na.omit(cover$weed_cover_pct) <= 100),
          all(!is.na(roles$treatment)),
          all(roles$assessment_timing %in% c("pre", "post")))

show_table(
  cover |>
    group_by(site_year) |>
    summarise(n_occasions = n(), n_plots = n_distinct(plot_id),
              n_missing_cover = sum(is.na(weed_cover_pct)), .groups = "drop"),
  "Unique repeated cover assessments by site-year"
)
```

| site_year | n_occasions | n_plots | n_missing_cover |
|:----------|------------:|--------:|----------------:|
| V_2023    |         280 |      16 |               0 |
| O2E_2024  |         192 |      17 |               0 |
| O2W_2024  |         192 |      17 |               0 |

Unique repeated cover assessments by site-year

# Physically matched pre/post weed cover

Match by site-year, block, physical plot, quadrat, zone, management
event, and pre/post role. Use the **eligible** roles established in data
preparation, which exclude known RIC/RNO deviations and the August 1,
2023 RIC assessment that was not the intended pre-cultivation baseline.
For a complete pair, both numeric covers and dates must be present and
the visits must bracket the recorded management date. Only quadrats with
valid pairs in **both** zones enter the analysis. No missing visits are
reconstructed.

``` r
pair_keys <- c("site_year", "block", "plot", "treatment", "quadrat", "zone",
               "event_number")

eligible_roles <- roles |>
  filter(pair_eligible) |>
  select(all_of(pair_keys), assessment_timing, date, management_date,
         weed_cover_pct)

stopifnot(!anyDuplicated(eligible_roles[c(pair_keys, "assessment_timing")]))

zone_pairs <- eligible_roles |>
  tidyr::pivot_wider(names_from = assessment_timing,
                     values_from = c(date, weed_cover_pct)) |>
  mutate(complete_pair = !is.na(date_pre) & !is.na(date_post) &
           !is.na(weed_cover_pct_pre) & !is.na(weed_cover_pct_post) &
           date_pre <= management_date & date_post >= management_date &
           date_pre < date_post)

# Require two complete zones per quadrat-event.
complete_quadrats <- zone_pairs |>
  group_by(site_year, block, plot, treatment, quadrat, event_number) |>
  summarise(n_complete_zones = n_distinct(zone[complete_pair]),
            .groups = "drop") |>
  filter(n_complete_zones == 2L) |>
  select(-n_complete_zones)

paired_cover <- zone_pairs |>
  inner_join(complete_quadrats,
             by = c("site_year", "block", "plot", "treatment", "quadrat", "event_number")) |>
  filter(complete_pair) |>
  mutate(change_pp = weed_cover_pct_post - weed_cover_pct_pre)

stopifnot(nrow(complete_quadrats) == 176L,
          nrow(paired_cover) == 352L,
          all(count(paired_cover, site_year, block, plot, quadrat,
                    treatment, event_number)$n == 2L),
          !anyDuplicated(paired_cover[pair_keys]))

pair_counts <- complete_quadrats |>
  group_by(site_year, treatment, event_number) |>
  summarise(n_quadrat_pairs = n(),
            n_plots = n_distinct(plot), .groups = "drop") |>
  arrange(site_year, treatment, event_number)
show_table(pair_counts, "Complete matched quadrats and subplots by event")
```

| site_year | treatment | event_number | n_quadrat_pairs | n_plots |
|:----------|:----------|-------------:|----------------:|--------:|
| V_2023    | RIM       |            1 |               8 |       4 |
| V_2023    | RIM       |            2 |               8 |       4 |
| V_2023    | RIC       |            1 |               4 |       2 |
| V_2023    | TIM       |            1 |               8 |       4 |
| V_2023    | TIM       |            2 |               8 |       4 |
| V_2023    | TIM       |            3 |               8 |       4 |
| V_2023    | TIC       |            1 |               8 |       4 |
| V_2023    | TIC       |            2 |               8 |       4 |
| V_2023    | TIC       |            3 |               8 |       4 |
| O2E_2024  | RIM       |            1 |               8 |       4 |
| O2E_2024  | RIM       |            2 |               8 |       4 |
| O2E_2024  | RIC       |            1 |               6 |       3 |
| O2E_2024  | TIM       |            1 |               8 |       4 |
| O2E_2024  | TIM       |            2 |               8 |       4 |
| O2E_2024  | TIC       |            1 |               8 |       4 |
| O2E_2024  | TIC       |            2 |               8 |       4 |
| O2W_2024  | RIM       |            1 |               8 |       4 |
| O2W_2024  | RIM       |            2 |               8 |       4 |
| O2W_2024  | RIC       |            1 |               6 |       3 |
| O2W_2024  | TIM       |            1 |               8 |       4 |
| O2W_2024  | TIM       |            2 |               8 |       4 |
| O2W_2024  | TIC       |            1 |               8 |       4 |
| O2W_2024  | TIC       |            2 |               8 |       4 |

Complete matched quadrats and subplots by event

``` r
export_table(pair_counts, "paired_cover_completeness")
```

## Subplot-level cover summaries

Average valid quadrats within each subplot-event-zone before describing
the management-system mean and SE. Pre, post, and change all use the
**same matched subset**, so mean change equals mean post minus mean pre
at the subplot scale. Report the contributing subplots and quadrats
rather than assuming full replication at every event.

``` r
subplot_cover <- paired_cover |>
  group_by(site_year, block, plot, treatment, event_number, zone) |>
  summarise(n_quadrats = n(),
            pre_cover_pct = mean(weed_cover_pct_pre),
            post_cover_pct = mean(weed_cover_pct_post),
            change_pp = mean(change_pp),
            .groups = "drop")

stopifnot(all(subplot_cover$n_quadrats %in% c(1L, 2L)),
          all(abs(subplot_cover$post_cover_pct - subplot_cover$pre_cover_pct -
                  subplot_cover$change_pp) < 1e-10))

cover_response <- subplot_cover |>
  group_by(site_year, treatment, event_number, zone) |>
  summarise(n_plots = n(),
            n_quadrat_pairs = sum(n_quadrats),
            mean_pre_pct = mean(pre_cover_pct),
            se_pre_pct = se(pre_cover_pct),
            mean_post_pct = mean(post_cover_pct),
            se_post_pct = se(post_cover_pct),
            mean_change_pp = mean(change_pp),
            se_change_pp = se(change_pp),
            n_plots_declined = sum(change_pp < 0),
            n_plots_unchanged = sum(change_pp == 0),
            n_plots_increased = sum(change_pp > 0),
            .groups = "drop") |>
  arrange(site_year, treatment, event_number, zone)

show_table(cover_response,
           "Matched pre/post weed cover and post-minus-pre change (subplot means ± SE)")
```

| site_year | treatment | event_number | zone | n_plots | n_quadrat_pairs | mean_pre_pct | se_pre_pct | mean_post_pct | se_post_pct | mean_change_pp | se_change_pp | n_plots_declined | n_plots_unchanged | n_plots_increased |
|:---|:---|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| V_2023 | RIM | 1 | in_row | 4 | 8 | 9.1 | 2.1 | 11.2 | 3.0 | 2.1 | 2.8 | 1 | 0 | 3 |
| V_2023 | RIM | 1 | inter_row | 4 | 8 | 11.5 | 3.7 | 13.8 | 3.8 | 2.2 | 2.2 | 1 | 1 | 2 |
| V_2023 | RIM | 2 | in_row | 4 | 8 | 9.8 | 1.8 | 9.4 | 3.0 | -0.4 | 2.6 | 1 | 1 | 2 |
| V_2023 | RIM | 2 | inter_row | 4 | 8 | 39.4 | 5.1 | 28.8 | 2.2 | -10.6 | 3.4 | 4 | 0 | 0 |
| V_2023 | RIC | 1 | in_row | 2 | 4 | 7.5 | 2.5 | 15.0 | 5.0 | 7.5 | 2.5 | 0 | 0 | 2 |
| V_2023 | RIC | 1 | inter_row | 2 | 4 | 46.2 | 1.2 | 21.2 | 6.2 | -25.0 | 5.0 | 2 | 0 | 0 |
| V_2023 | TIM | 1 | in_row | 4 | 8 | 45.0 | 10.2 | 41.9 | 2.4 | -3.1 | 9.8 | 2 | 0 | 2 |
| V_2023 | TIM | 1 | inter_row | 4 | 8 | 69.4 | 3.7 | 62.5 | 4.0 | -6.9 | 2.1 | 4 | 0 | 0 |
| V_2023 | TIM | 2 | in_row | 4 | 8 | 41.9 | 2.4 | 40.6 | 3.3 | -1.2 | 3.8 | 2 | 0 | 2 |
| V_2023 | TIM | 2 | inter_row | 4 | 8 | 62.5 | 4.0 | 68.1 | 3.1 | 5.6 | 6.0 | 1 | 1 | 2 |
| V_2023 | TIM | 3 | in_row | 4 | 8 | 39.4 | 6.9 | 39.4 | 6.3 | 0.0 | 1.8 | 2 | 1 | 1 |
| V_2023 | TIM | 3 | inter_row | 4 | 8 | 74.4 | 4.4 | 69.4 | 4.0 | -5.0 | 6.0 | 2 | 1 | 1 |
| V_2023 | TIC | 1 | in_row | 4 | 8 | 18.1 | 5.0 | 25.6 | 7.0 | 7.5 | 5.1 | 1 | 1 | 2 |
| V_2023 | TIC | 1 | inter_row | 4 | 8 | 43.8 | 10.4 | 13.8 | 2.2 | -30.0 | 10.9 | 3 | 1 | 0 |
| V_2023 | TIC | 2 | in_row | 4 | 8 | 30.6 | 8.2 | 24.4 | 4.5 | -6.2 | 4.1 | 3 | 0 | 1 |
| V_2023 | TIC | 2 | inter_row | 4 | 8 | 21.2 | 3.3 | 4.2 | 0.8 | -17.0 | 2.6 | 4 | 0 | 0 |
| V_2023 | TIC | 3 | in_row | 4 | 8 | 31.2 | 1.6 | 14.4 | 4.1 | -16.9 | 5.3 | 4 | 0 | 0 |
| V_2023 | TIC | 3 | inter_row | 4 | 8 | 2.6 | 1.0 | 1.9 | 1.2 | -0.8 | 0.2 | 3 | 1 | 0 |
| O2E_2024 | RIM | 1 | in_row | 4 | 8 | 0.6 | 0.6 | 0.6 | 0.6 | 0.0 | 0.0 | 0 | 4 | 0 |
| O2E_2024 | RIM | 1 | inter_row | 4 | 8 | 1.9 | 0.6 | 1.9 | 0.6 | 0.1 | 0.1 | 0 | 3 | 1 |
| O2E_2024 | RIM | 2 | in_row | 4 | 8 | 0.6 | 0.6 | 0.0 | 0.0 | -0.6 | 0.6 | 1 | 3 | 0 |
| O2E_2024 | RIM | 2 | inter_row | 4 | 8 | 1.9 | 0.6 | 5.0 | 1.0 | 3.1 | 1.5 | 0 | 1 | 3 |
| O2E_2024 | RIC | 1 | in_row | 3 | 6 | 0.9 | 0.8 | 9.2 | 3.6 | 8.2 | 3.1 | 0 | 0 | 3 |
| O2E_2024 | RIC | 1 | inter_row | 3 | 6 | 1.2 | 0.7 | 0.3 | 0.3 | -0.9 | 0.8 | 2 | 1 | 0 |
| O2E_2024 | TIM | 1 | in_row | 4 | 8 | 4.5 | 0.7 | 14.8 | 7.7 | 10.2 | 7.1 | 0 | 0 | 4 |
| O2E_2024 | TIM | 1 | inter_row | 4 | 8 | 28.8 | 5.3 | 35.0 | 2.9 | 6.2 | 2.6 | 0 | 1 | 3 |
| O2E_2024 | TIM | 2 | in_row | 4 | 8 | 14.8 | 7.7 | 10.6 | 2.4 | -4.1 | 5.5 | 2 | 0 | 2 |
| O2E_2024 | TIM | 2 | inter_row | 4 | 8 | 35.0 | 2.9 | 23.8 | 4.7 | -11.2 | 4.3 | 4 | 0 | 0 |
| O2E_2024 | TIC | 1 | in_row | 4 | 8 | 1.8 | 0.2 | 2.5 | 1.4 | 0.8 | 1.3 | 2 | 0 | 2 |
| O2E_2024 | TIC | 1 | inter_row | 4 | 8 | 10.0 | 2.7 | 3.5 | 1.7 | -6.5 | 1.7 | 4 | 0 | 0 |
| O2E_2024 | TIC | 2 | in_row | 4 | 8 | 2.5 | 1.4 | 4.6 | 2.0 | 2.1 | 1.9 | 1 | 0 | 3 |
| O2E_2024 | TIC | 2 | inter_row | 4 | 8 | 3.5 | 1.7 | 1.3 | 1.3 | -2.2 | 1.0 | 3 | 1 | 0 |
| O2W_2024 | RIM | 1 | in_row | 4 | 8 | 0.9 | 0.6 | 1.9 | 1.2 | 1.0 | 0.9 | 1 | 1 | 2 |
| O2W_2024 | RIM | 1 | inter_row | 4 | 8 | 3.2 | 1.9 | 4.6 | 2.9 | 1.3 | 1.0 | 1 | 0 | 3 |
| O2W_2024 | RIM | 2 | in_row | 4 | 8 | 1.9 | 1.2 | 3.1 | 1.9 | 1.2 | 0.7 | 0 | 2 | 2 |
| O2W_2024 | RIM | 2 | inter_row | 4 | 8 | 4.6 | 2.9 | 12.5 | 3.1 | 7.9 | 2.5 | 0 | 0 | 4 |
| O2W_2024 | RIC | 1 | in_row | 3 | 6 | 0.8 | 0.8 | 1.2 | 0.7 | 0.3 | 0.3 | 0 | 2 | 1 |
| O2W_2024 | RIC | 1 | inter_row | 3 | 6 | 1.0 | 0.9 | 0.9 | 0.9 | -0.1 | 0.1 | 1 | 2 | 0 |
| O2W_2024 | TIM | 1 | in_row | 4 | 8 | 8.2 | 2.7 | 7.1 | 2.6 | -1.2 | 2.2 | 3 | 0 | 1 |
| O2W_2024 | TIM | 1 | inter_row | 4 | 8 | 27.5 | 7.3 | 34.4 | 3.3 | 6.9 | 5.8 | 1 | 0 | 3 |
| O2W_2024 | TIM | 2 | in_row | 4 | 8 | 7.1 | 2.6 | 5.0 | 0.0 | -2.1 | 2.6 | 2 | 1 | 1 |
| O2W_2024 | TIM | 2 | inter_row | 4 | 8 | 34.4 | 3.3 | 22.5 | 3.4 | -11.9 | 4.0 | 3 | 1 | 0 |
| O2W_2024 | TIC | 1 | in_row | 4 | 8 | 3.8 | 1.2 | 2.3 | 0.4 | -1.4 | 1.7 | 3 | 0 | 1 |
| O2W_2024 | TIC | 1 | inter_row | 4 | 8 | 19.4 | 2.4 | 0.8 | 0.2 | -18.6 | 2.3 | 4 | 0 | 0 |
| O2W_2024 | TIC | 2 | in_row | 4 | 8 | 2.3 | 0.4 | 1.3 | 0.6 | -1.0 | 0.8 | 2 | 1 | 1 |
| O2W_2024 | TIC | 2 | inter_row | 4 | 8 | 0.8 | 0.2 | 0.1 | 0.1 | -0.7 | 0.2 | 4 | 0 | 0 |

Matched pre/post weed cover and post-minus-pre change (subplot means ±
SE)

``` r
export_table(subplot_cover, "paired_cover_by_subplot_zone")
export_table(cover_response, "paired_cover_response_by_event_zone")
```

## Explore changes in weed cover

Positive values represent higher observed cover at the post-assessment;
negative values represent lower observed cover. Points and error bars
represent means ± descriptive SE among subplots. These are not tests of
a management effect. Each event is shown separately, with no assumption
that timing or intervals are comparable among events.

``` r
p_cover_change <- cover_response |>
  filter(treatment %in% c("RIM", "RIC", "TIM", "TIC")) |>
  ggplot(aes(x = factor(event_number), y = mean_change_pp,
             color = treatment, group = treatment)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.5) +
  geom_line(linewidth = 0.7) +
  geom_errorbar(aes(ymin = mean_change_pp - se_change_pp,
                    ymax = mean_change_pp + se_change_pp),
                width = 0.12, linewidth = 0.6) +
  geom_point(size = 2.8) +
  facet_grid(zone ~ site_year,
             labeller = labeller(zone = zone_labels,
                                 site_year = experiment_labels)) +
  scale_color_manual(values = treatment_colors, drop = TRUE) +
  scale_x_discrete(drop = FALSE) +
  labs(x = "Management event number",
       y = "Post minus pre weed cover (percentage points)",
       color = "Management system") +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom")
p_cover_change
```

![](repeated_weed_assessments_updated_files/figure-gfm/cover-change-figure-1.png)<!-- -->

``` r
export_fig(p_cover_change, "paired_cover_change_by_event_zone", 12, 7)
```

## Manuscript candidate: inter-row cover changes following management

This focused figure uses the **same matched, complete pre/post
quadrats** and subplot-level means as the preceding analysis, but
displays only the inter-row zone, where mowing and cultivation were
applied. Each point represents the observed post-minus-pre change after
an individual management event; negative values indicate lower inter-row
weed cover at the subsequent assessment.

Events are numbered *within each management system and site-year*. They
were not assessed on common dates or over equal intervals. Points are
**not joined** because changes at successive events are separate,
descriptive comparisons, not an estimated trend. Error bars are
descriptive SE among subplots rather than confidence intervals. The
labels identify events with fewer than four contributing subplots. No
treatment significance is implied. Changes may also reflect weed growth,
soybean canopy competition, and elapsed time, not solely the mechanical
operation.

``` r
interrow_change <- cover_response |>
  filter(zone == "inter_row", treatment %in% c("RIM", "RIC", "TIM", "TIC")) |>
  mutate(treatment = factor(treatment, levels = c("RIM", "RIC", "TIM", "TIC")),
         event_number = as.integer(event_number),
         n_label = if_else(n_plots < 4L, paste0("n = ", n_plots), ""))

stopifnot(nrow(interrow_change) == nrow(cover_response |>
                      filter(zone == "inter_row")),
          !anyNA(interrow_change[c("mean_change_pp", "n_plots", "event_number")]),
          all(interrow_change$n_plots >= 2L),
          !anyDuplicated(interrow_change[c("site_year", "treatment", "event_number")]))

p_manuscript_interrow_change <- ggplot(
  interrow_change,
  aes(x = event_number, y = mean_change_pp, color = treatment)
) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.5) +
  geom_errorbar(
    aes(ymin = mean_change_pp - se_change_pp,
        ymax = mean_change_pp + se_change_pp),
    width = 0.12, linewidth = 0.7
  ) +
  geom_point(size = 3) +
  geom_text(aes(label = n_label), color = "grey25", size = 3.2,
            nudge_x = 0.26, hjust = 0, show.legend = FALSE) +
  facet_grid(treatment ~ site_year,
             labeller = labeller(site_year = experiment_labels),
             switch = "y") +
  scale_color_manual(values = treatment_colors, guide = "none") +
  scale_x_continuous(breaks = 1:3, limits = c(0.7, 3.5)) +
  labs(x = "Management event number",
       y = "Change in inter-row weed cover (percentage points)") +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    strip.placement = "outside",
    panel.spacing = grid::unit(0.8, "lines")
  )

p_manuscript_interrow_change
```

![](repeated_weed_assessments_updated_files/figure-gfm/manuscript-interrow-cover-figure-1.png)<!-- -->

``` r
export_fig(p_manuscript_interrow_change,
           "manuscript_candidate_interrow_cover_change", 11, 8.5)
```

The event-level summary below makes sample size and observation
intervals explicit. The displayed date ranges encompass eligible matched
quadrats; they should not be interpreted as uniform sampling dates if
dates differ within an event.

``` r
interrow_event_details <- paired_cover |>
  filter(zone == "inter_row", treatment %in% c("RIM", "RIC", "TIM", "TIC")) |>
  group_by(site_year, treatment, event_number) |>
  summarise(n_plots = n_distinct(block, plot),
            n_quadrat_pairs = n(),
            earliest_pre = min(date_pre),
            latest_pre = max(date_pre),
            earliest_post = min(date_post),
            latest_post = max(date_post),
            interval_min_days = min(as.integer(date_post - date_pre)),
            interval_max_days = max(as.integer(date_post - date_pre)),
            .groups = "drop") |>
  arrange(site_year, treatment, event_number)

stopifnot(nrow(interrow_event_details) == nrow(interrow_change))
show_table(interrow_event_details,
           "Inter-row matched assessment timing and completeness by event")
```

| site_year | treatment | event_number | n_plots | n_quadrat_pairs | earliest_pre | latest_pre | earliest_post | latest_post | interval_min_days | interval_max_days |
|:---|:---|---:|---:|---:|:---|:---|:---|:---|---:|---:|
| V_2023 | RIM | 1 | 4 | 8 | 2023-07-14 | 2023-07-14 | 2023-07-21 | 2023-07-21 | 7 | 7 |
| V_2023 | RIM | 2 | 4 | 8 | 2023-08-01 | 2023-08-01 | 2023-08-11 | 2023-08-11 | 10 | 10 |
| V_2023 | RIC | 1 | 2 | 4 | 2023-08-11 | 2023-08-11 | 2023-08-21 | 2023-08-21 | 10 | 10 |
| V_2023 | TIM | 1 | 4 | 8 | 2023-07-14 | 2023-07-14 | 2023-07-21 | 2023-07-21 | 7 | 7 |
| V_2023 | TIM | 2 | 4 | 8 | 2023-07-21 | 2023-07-21 | 2023-07-27 | 2023-07-27 | 6 | 6 |
| V_2023 | TIM | 3 | 4 | 8 | 2023-08-01 | 2023-08-01 | 2023-08-11 | 2023-08-11 | 10 | 10 |
| V_2023 | TIC | 1 | 4 | 8 | 2023-07-07 | 2023-07-07 | 2023-07-14 | 2023-07-14 | 7 | 7 |
| V_2023 | TIC | 2 | 4 | 8 | 2023-07-20 | 2023-07-20 | 2023-07-27 | 2023-07-27 | 7 | 7 |
| V_2023 | TIC | 3 | 4 | 8 | 2023-08-01 | 2023-08-01 | 2023-08-11 | 2023-08-11 | 10 | 10 |
| O2E_2024 | RIM | 1 | 4 | 8 | 2024-07-01 | 2024-07-01 | 2024-07-12 | 2024-07-12 | 11 | 11 |
| O2E_2024 | RIM | 2 | 4 | 8 | 2024-07-12 | 2024-07-12 | 2024-07-24 | 2024-07-24 | 12 | 12 |
| O2E_2024 | RIC | 1 | 3 | 6 | 2024-07-09 | 2024-07-09 | 2024-07-16 | 2024-07-16 | 7 | 7 |
| O2E_2024 | TIM | 1 | 4 | 8 | 2024-06-28 | 2024-06-28 | 2024-07-12 | 2024-07-12 | 14 | 14 |
| O2E_2024 | TIM | 2 | 4 | 8 | 2024-07-12 | 2024-07-12 | 2024-07-24 | 2024-07-24 | 12 | 12 |
| O2E_2024 | TIC | 1 | 4 | 8 | 2024-06-14 | 2024-06-14 | 2024-06-25 | 2024-06-25 | 11 | 11 |
| O2E_2024 | TIC | 2 | 4 | 8 | 2024-06-25 | 2024-06-25 | 2024-07-01 | 2024-07-01 | 6 | 6 |
| O2W_2024 | RIM | 1 | 4 | 8 | 2024-07-01 | 2024-07-01 | 2024-07-12 | 2024-07-12 | 11 | 11 |
| O2W_2024 | RIM | 2 | 4 | 8 | 2024-07-12 | 2024-07-12 | 2024-07-24 | 2024-07-24 | 12 | 12 |
| O2W_2024 | RIC | 1 | 3 | 6 | 2024-07-09 | 2024-07-09 | 2024-07-16 | 2024-07-16 | 7 | 7 |
| O2W_2024 | TIM | 1 | 4 | 8 | 2024-06-28 | 2024-06-28 | 2024-07-12 | 2024-07-12 | 14 | 14 |
| O2W_2024 | TIM | 2 | 4 | 8 | 2024-07-12 | 2024-07-12 | 2024-07-24 | 2024-07-24 | 12 | 12 |
| O2W_2024 | TIC | 1 | 4 | 8 | 2024-06-14 | 2024-06-14 | 2024-06-25 | 2024-06-25 | 11 | 11 |
| O2W_2024 | TIC | 2 | 4 | 8 | 2024-06-25 | 2024-06-25 | 2024-07-01 | 2024-07-01 | 6 | 6 |

Inter-row matched assessment timing and completeness by event

``` r
export_table(interrow_event_details, "manuscript_interrow_cover_event_details")
```

**Suggested figure caption.** Change in visually estimated inter-row
weed cover following individual mowing or cultivation events in three
site-years. Points show mean post-minus-pre cover (percentage points),
and bars show standard errors among management subplots. Negative values
indicate lower cover at the post-assessment. Numbers beside points
indicate events with fewer than four contributing subplots. Only
physically matched quadrats with complete pre/post measurements were
included; quadrats were averaged within subplot before summarizing.
Events and assessment intervals differ among treatments and site-years.
Observations are descriptive and do not isolate management effects from
concurrent crop and weed development.

# Seasonal weed cover

How did observed weed cover vary across the management period? Unlike
the paired analysis, this section uses all unique dated cover
observations from the four systematically assessed management systems.
Standalone visits, including the August 1, 2023 RIC assessment and the
2024 TIC event 3 pre-assessments, are retained. Incidental RNO
observations are excluded from this comparison but remain in the
processed data. Shared pre/post roles do not duplicate cover
observations.

Average the available quadrats within each subplot, date and zone, then
calculate observed means and SE among subplots. Each date is summarized
separately; the contributing subplots need not be identical across
dates. Cover refers to total weed cover within a zone, not the sum of
the two zone percentages.

``` r
seasonal_cover <- cover |>
  filter(treatment %in% c("RIM", "RIC", "TIM", "TIC"),
         !is.na(date), !is.na(weed_cover_pct))

stopifnot(!anyDuplicated(seasonal_cover$assessment_id),
          inherits(seasonal_cover$date, "Date"))

seasonal_subplot_cover <- seasonal_cover |>
  group_by(site_year, treatment, block, plot, date, zone) |>
  summarise(n_quadrats = n(),
            cover_pct = mean(weed_cover_pct), .groups = "drop")

stopifnot(all(seasonal_subplot_cover$n_quadrats %in% c(1L, 2L)))

seasonal_cover_summary <- seasonal_subplot_cover |>
  group_by(site_year, treatment, date, zone) |>
  summarise(n_plots = n(), n_quadrats = sum(n_quadrats),
            mean_cover_pct = mean(cover_pct),
            se_cover_pct = se(cover_pct), .groups = "drop") |>
  arrange(site_year, treatment, date, zone)

stopifnot(all(seasonal_cover_summary$n_plots <= 4L),
          sum(seasonal_cover_summary$n_quadrats) == nrow(seasonal_cover))

show_table(seasonal_cover_summary,
           "Seasonal weed cover by actual date (subplot means and SE, %)")
```

| site_year | treatment | date | zone | n_plots | n_quadrats | mean_cover_pct | se_cover_pct |
|:---|:---|:---|:---|---:|---:|---:|---:|
| V_2023 | RIM | 2023-07-14 | in_row | 4 | 8 | 9.1 | 2.1 |
| V_2023 | RIM | 2023-07-14 | inter_row | 4 | 8 | 11.5 | 3.7 |
| V_2023 | RIM | 2023-07-21 | in_row | 4 | 8 | 11.2 | 3.0 |
| V_2023 | RIM | 2023-07-21 | inter_row | 4 | 8 | 13.8 | 3.8 |
| V_2023 | RIM | 2023-08-01 | in_row | 4 | 8 | 9.8 | 1.8 |
| V_2023 | RIM | 2023-08-01 | inter_row | 4 | 8 | 39.4 | 5.1 |
| V_2023 | RIM | 2023-08-11 | in_row | 4 | 8 | 9.4 | 3.0 |
| V_2023 | RIM | 2023-08-11 | inter_row | 4 | 8 | 28.8 | 2.2 |
| V_2023 | RIC | 2023-08-01 | in_row | 2 | 4 | 4.5 | 0.5 |
| V_2023 | RIC | 2023-08-01 | inter_row | 2 | 4 | 36.2 | 8.8 |
| V_2023 | RIC | 2023-08-11 | in_row | 2 | 4 | 7.5 | 2.5 |
| V_2023 | RIC | 2023-08-11 | inter_row | 2 | 4 | 46.2 | 1.2 |
| V_2023 | RIC | 2023-08-21 | in_row | 2 | 4 | 15.0 | 5.0 |
| V_2023 | RIC | 2023-08-21 | inter_row | 2 | 4 | 21.2 | 6.2 |
| V_2023 | TIM | 2023-07-14 | in_row | 4 | 8 | 45.0 | 10.2 |
| V_2023 | TIM | 2023-07-14 | inter_row | 4 | 8 | 69.4 | 3.7 |
| V_2023 | TIM | 2023-07-21 | in_row | 4 | 8 | 41.9 | 2.4 |
| V_2023 | TIM | 2023-07-21 | inter_row | 4 | 8 | 62.5 | 4.0 |
| V_2023 | TIM | 2023-07-27 | in_row | 4 | 8 | 40.6 | 3.3 |
| V_2023 | TIM | 2023-07-27 | inter_row | 4 | 8 | 68.1 | 3.1 |
| V_2023 | TIM | 2023-08-01 | in_row | 4 | 8 | 39.4 | 6.9 |
| V_2023 | TIM | 2023-08-01 | inter_row | 4 | 8 | 74.4 | 4.4 |
| V_2023 | TIM | 2023-08-11 | in_row | 4 | 8 | 39.4 | 6.3 |
| V_2023 | TIM | 2023-08-11 | inter_row | 4 | 8 | 69.4 | 4.0 |
| V_2023 | TIC | 2023-07-07 | in_row | 4 | 8 | 18.1 | 5.0 |
| V_2023 | TIC | 2023-07-07 | inter_row | 4 | 8 | 43.8 | 10.4 |
| V_2023 | TIC | 2023-07-14 | in_row | 4 | 8 | 25.6 | 7.0 |
| V_2023 | TIC | 2023-07-14 | inter_row | 4 | 8 | 13.8 | 2.2 |
| V_2023 | TIC | 2023-07-20 | in_row | 4 | 8 | 30.6 | 8.2 |
| V_2023 | TIC | 2023-07-20 | inter_row | 4 | 8 | 21.2 | 3.3 |
| V_2023 | TIC | 2023-07-27 | in_row | 4 | 8 | 24.4 | 4.5 |
| V_2023 | TIC | 2023-07-27 | inter_row | 4 | 8 | 4.2 | 0.8 |
| V_2023 | TIC | 2023-08-01 | in_row | 4 | 8 | 31.2 | 1.6 |
| V_2023 | TIC | 2023-08-01 | inter_row | 4 | 8 | 2.6 | 1.0 |
| V_2023 | TIC | 2023-08-11 | in_row | 4 | 8 | 14.4 | 4.1 |
| V_2023 | TIC | 2023-08-11 | inter_row | 4 | 8 | 1.9 | 1.2 |
| O2E_2024 | RIM | 2024-07-01 | in_row | 4 | 8 | 0.6 | 0.6 |
| O2E_2024 | RIM | 2024-07-01 | inter_row | 4 | 8 | 1.9 | 0.6 |
| O2E_2024 | RIM | 2024-07-12 | in_row | 4 | 8 | 0.6 | 0.6 |
| O2E_2024 | RIM | 2024-07-12 | inter_row | 4 | 8 | 1.9 | 0.6 |
| O2E_2024 | RIM | 2024-07-24 | in_row | 4 | 8 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-24 | inter_row | 4 | 8 | 5.0 | 1.0 |
| O2E_2024 | RIC | 2024-07-09 | in_row | 3 | 6 | 0.9 | 0.8 |
| O2E_2024 | RIC | 2024-07-09 | inter_row | 3 | 6 | 1.2 | 0.7 |
| O2E_2024 | RIC | 2024-07-16 | in_row | 4 | 8 | 6.9 | 3.4 |
| O2E_2024 | RIC | 2024-07-16 | inter_row | 4 | 8 | 0.2 | 0.2 |
| O2E_2024 | TIM | 2024-06-28 | in_row | 4 | 8 | 4.5 | 0.7 |
| O2E_2024 | TIM | 2024-06-28 | inter_row | 4 | 8 | 28.8 | 5.3 |
| O2E_2024 | TIM | 2024-07-12 | in_row | 4 | 8 | 14.8 | 7.7 |
| O2E_2024 | TIM | 2024-07-12 | inter_row | 4 | 8 | 35.0 | 2.9 |
| O2E_2024 | TIM | 2024-07-24 | in_row | 4 | 8 | 10.6 | 2.4 |
| O2E_2024 | TIM | 2024-07-24 | inter_row | 4 | 8 | 23.8 | 4.7 |
| O2E_2024 | TIC | 2024-06-14 | in_row | 4 | 8 | 1.8 | 0.2 |
| O2E_2024 | TIC | 2024-06-14 | inter_row | 4 | 8 | 10.0 | 2.7 |
| O2E_2024 | TIC | 2024-06-25 | in_row | 4 | 8 | 2.5 | 1.4 |
| O2E_2024 | TIC | 2024-06-25 | inter_row | 4 | 8 | 3.5 | 1.7 |
| O2E_2024 | TIC | 2024-07-01 | in_row | 4 | 8 | 4.6 | 2.0 |
| O2E_2024 | TIC | 2024-07-01 | inter_row | 4 | 8 | 1.3 | 1.3 |
| O2E_2024 | TIC | 2024-07-09 | in_row | 4 | 8 | 3.2 | 1.0 |
| O2E_2024 | TIC | 2024-07-09 | inter_row | 4 | 8 | 3.6 | 3.1 |
| O2W_2024 | RIM | 2024-07-01 | in_row | 4 | 8 | 0.9 | 0.6 |
| O2W_2024 | RIM | 2024-07-01 | inter_row | 4 | 8 | 3.2 | 1.9 |
| O2W_2024 | RIM | 2024-07-12 | in_row | 4 | 8 | 1.9 | 1.2 |
| O2W_2024 | RIM | 2024-07-12 | inter_row | 4 | 8 | 4.6 | 2.9 |
| O2W_2024 | RIM | 2024-07-24 | in_row | 4 | 8 | 3.1 | 1.9 |
| O2W_2024 | RIM | 2024-07-24 | inter_row | 4 | 8 | 12.5 | 3.1 |
| O2W_2024 | RIC | 2024-07-09 | in_row | 3 | 6 | 0.8 | 0.8 |
| O2W_2024 | RIC | 2024-07-09 | inter_row | 3 | 6 | 1.0 | 0.9 |
| O2W_2024 | RIC | 2024-07-16 | in_row | 4 | 8 | 2.1 | 1.1 |
| O2W_2024 | RIC | 2024-07-16 | inter_row | 4 | 8 | 2.6 | 1.8 |
| O2W_2024 | TIM | 2024-06-28 | in_row | 4 | 8 | 8.2 | 2.7 |
| O2W_2024 | TIM | 2024-06-28 | inter_row | 4 | 8 | 27.5 | 7.3 |
| O2W_2024 | TIM | 2024-07-12 | in_row | 4 | 8 | 7.1 | 2.6 |
| O2W_2024 | TIM | 2024-07-12 | inter_row | 4 | 8 | 34.4 | 3.3 |
| O2W_2024 | TIM | 2024-07-24 | in_row | 4 | 8 | 5.0 | 0.0 |
| O2W_2024 | TIM | 2024-07-24 | inter_row | 4 | 8 | 22.5 | 3.4 |
| O2W_2024 | TIC | 2024-06-14 | in_row | 4 | 8 | 3.8 | 1.2 |
| O2W_2024 | TIC | 2024-06-14 | inter_row | 4 | 8 | 19.4 | 2.4 |
| O2W_2024 | TIC | 2024-06-25 | in_row | 4 | 8 | 2.3 | 0.4 |
| O2W_2024 | TIC | 2024-06-25 | inter_row | 4 | 8 | 0.8 | 0.2 |
| O2W_2024 | TIC | 2024-07-01 | in_row | 4 | 8 | 1.3 | 0.6 |
| O2W_2024 | TIC | 2024-07-01 | inter_row | 4 | 8 | 0.1 | 0.1 |
| O2W_2024 | TIC | 2024-07-09 | in_row | 4 | 8 | 1.8 | 0.7 |
| O2W_2024 | TIC | 2024-07-09 | inter_row | 4 | 8 | 0.1 | 0.1 |

Seasonal weed cover by actual date (subplot means and SE, %)

``` r
export_table(seasonal_subplot_cover, "seasonal_cover_by_subplot_date_zone")
export_table(seasonal_cover_summary, "seasonal_cover_by_date_zone")
```

## Peak weed cover endpoint

Peak weed biomass sampling occurred on September 11, 2023 in Field V and
September 4, 2024 in both O2 fields (field schedule supplied by the
researcher). Use the previously validated peak cover dataset, not peak
biomass converted to cover. The endpoint comparison assumes that visual
cover was estimated on the same 0–100% within-zone basis at both stages;
confirm this against the field protocol before manuscript use. Peak
observations are summarized separately and are not added to the paired
analysis. No assumption of individual-quadrat continuity is needed for
these subplot-level descriptive endpoints.

``` r
peak_dates <- tibble(
  site_year = factor(names(experiment_labels), levels = names(experiment_labels)),
  peak_date = as.Date(c("2023-09-11", "2024-09-04", "2024-09-04"))
)
peak_path <- file.path(processed_dir, "peak_weed_cover.rds")
stopifnot(file.exists(peak_path))
peak_cover <- readRDS(peak_path) |> standardize()
stopifnot(nrow(peak_cover) == 240L,
          !anyDuplicated(peak_cover$zone_id),
          !anyNA(peak_cover[c("site_year", "treatment", "block", "plot", "zone", "weed_cover_pct")]),
          all(between(peak_cover$weed_cover_pct, 0, 100)))

# Check recorded dates against the supplied field schedule; do not silently
# overwrite a conflicting recorded sampling date.
peak_cover <- peak_cover |>
  left_join(peak_dates, by = "site_year", relationship = "many-to-one")
show_table(peak_cover |> distinct(site_year, date, peak_date),
           "Recorded peak dates and supplied field schedule")
```

| site_year | date       | peak_date  |
|:----------|:-----------|:-----------|
| V_2023    | 2023-09-11 | 2023-09-11 |
| O2E_2024  | 2024-09-04 | 2024-09-04 |
| O2W_2024  | 2024-09-04 | 2024-09-04 |

Recorded peak dates and supplied field schedule

``` r
stopifnot(all(is.na(peak_cover$date) | as.Date(peak_cover$date) == peak_cover$peak_date))

peak_subplot_cover <- peak_cover |>
  group_by(site_year, treatment, block, plot, date = peak_date, zone) |>
  summarise(n_quadrats = n(), cover_pct = mean(weed_cover_pct), .groups = "drop")
stopifnot(all(peak_subplot_cover$n_quadrats == 2L))
peak_cover_summary <- peak_subplot_cover |>
  group_by(site_year, treatment, date, zone) |>
  summarise(n_plots = n(), n_quadrats = sum(n_quadrats),
            mean_cover_pct = mean(cover_pct), se_cover_pct = se(cover_pct),
            .groups = "drop")
stopifnot(nrow(peak_cover_summary) == 30L, all(peak_cover_summary$n_plots == 4L))
show_table(peak_cover_summary, "Peak weed cover (subplot means and SE, %)")
```

| site_year | treatment | date | zone | n_plots | n_quadrats | mean_cover_pct | se_cover_pct |
|:---|:---|:---|:---|---:|---:|---:|---:|
| V_2023 | RNO | 2023-09-11 | in_row | 4 | 8 | 11.9 | 5.2 |
| V_2023 | RNO | 2023-09-11 | inter_row | 4 | 8 | 33.8 | 8.3 |
| V_2023 | RIM | 2023-09-11 | in_row | 4 | 8 | 20.6 | 6.8 |
| V_2023 | RIM | 2023-09-11 | inter_row | 4 | 8 | 26.2 | 8.3 |
| V_2023 | RIC | 2023-09-11 | in_row | 4 | 8 | 11.0 | 5.2 |
| V_2023 | RIC | 2023-09-11 | inter_row | 4 | 8 | 18.8 | 3.9 |
| V_2023 | TIM | 2023-09-11 | in_row | 4 | 8 | 55.0 | 17.0 |
| V_2023 | TIM | 2023-09-11 | inter_row | 4 | 8 | 58.1 | 10.8 |
| V_2023 | TIC | 2023-09-11 | in_row | 4 | 8 | 18.8 | 6.5 |
| V_2023 | TIC | 2023-09-11 | inter_row | 4 | 8 | 0.8 | 0.5 |
| O2E_2024 | RNO | 2024-09-04 | in_row | 4 | 8 | 0.0 | 0.0 |
| O2E_2024 | RNO | 2024-09-04 | inter_row | 4 | 8 | 4.6 | 3.8 |
| O2E_2024 | RIM | 2024-09-04 | in_row | 4 | 8 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-09-04 | inter_row | 4 | 8 | 4.2 | 2.3 |
| O2E_2024 | RIC | 2024-09-04 | in_row | 4 | 8 | 0.8 | 0.8 |
| O2E_2024 | RIC | 2024-09-04 | inter_row | 4 | 8 | 0.4 | 0.3 |
| O2E_2024 | TIM | 2024-09-04 | in_row | 4 | 8 | 3.7 | 1.3 |
| O2E_2024 | TIM | 2024-09-04 | inter_row | 4 | 8 | 18.1 | 11.3 |
| O2E_2024 | TIC | 2024-09-04 | in_row | 4 | 8 | 7.1 | 6.0 |
| O2E_2024 | TIC | 2024-09-04 | inter_row | 4 | 8 | 6.6 | 6.1 |
| O2W_2024 | RNO | 2024-09-04 | in_row | 4 | 8 | 4.5 | 2.7 |
| O2W_2024 | RNO | 2024-09-04 | inter_row | 4 | 8 | 14.6 | 8.2 |
| O2W_2024 | RIM | 2024-09-04 | in_row | 4 | 8 | 1.4 | 1.2 |
| O2W_2024 | RIM | 2024-09-04 | inter_row | 4 | 8 | 5.6 | 4.0 |
| O2W_2024 | RIC | 2024-09-04 | in_row | 4 | 8 | 0.8 | 0.8 |
| O2W_2024 | RIC | 2024-09-04 | inter_row | 4 | 8 | 4.1 | 3.6 |
| O2W_2024 | TIM | 2024-09-04 | in_row | 4 | 8 | 14.2 | 7.3 |
| O2W_2024 | TIM | 2024-09-04 | inter_row | 4 | 8 | 20.6 | 3.6 |
| O2W_2024 | TIC | 2024-09-04 | in_row | 4 | 8 | 2.0 | 1.4 |
| O2W_2024 | TIC | 2024-09-04 | inter_row | 4 | 8 | 0.1 | 0.1 |

Peak weed cover (subplot means and SE, %)

``` r
export_table(peak_cover_summary, "peak_cover_endpoint_summary")

# Retain all five systems in the peak table, but only the four systems
# with systematic repeated assessments in the seasonal figure.
peak_plot_data <- peak_cover_summary |> filter(treatment != "RNO")
last_dates <- seasonal_cover_summary |>
  group_by(site_year, treatment, zone) |>
  summarise(last_date = max(date), .groups = "drop")
endpoint_check <- peak_plot_data |> left_join(last_dates,
  by = c("site_year", "treatment", "zone"))
stopifnot(all(endpoint_check$date > endpoint_check$last_date))
```

## Management dates and seasonal cover figure

Obtain management dates from the role inventory, not from the paired
subset. These dates describe the recorded operation schedule for the
management system; they do not imply every subplot received that
operation. The RIC/RNO implementation deviations remain relevant. The
fourth 2024 TIC operation is known from the preparation report but has
no assessment roles; include its recorded date explicitly so the
schedule is not incomplete.

``` r
seasonal_events <- roles |>
  transmute(site_year, treatment = factor(treatment_recorded,
                                         levels = treatment_levels),
            event_number, management_date) |>
  filter(!is.na(management_date), treatment != "RNO") |>
  distinct() |>
  bind_rows(tibble(
    site_year = factor(c("O2E_2024", "O2W_2024"),
                       levels = names(experiment_labels)),
    treatment = factor(rep("TIC", 2), levels = treatment_levels),
    event_number = 4L,
    management_date = as.Date("2024-07-15")
  )) |>
  distinct() |>
  arrange(site_year, treatment, event_number)

stopifnot(nrow(seasonal_events) == 27L,
          !anyDuplicated(seasonal_events[c("site_year", "treatment", "event_number")]))
export_table(seasonal_events, "seasonal_management_dates")
```

Use actual calendar dates and separate site-year columns. Within each
site-year, separate management systems into rows so operation dates can
be identified without confusing them with operations in another system.
Both zones use the same treatment color, with shape and line type
distinguishing zones. Dashed vertical lines indicate management dates.
Connecting lines are visual guides only; they do not represent
observations between visits. The accompanying table gives the number of
contributing subplots for each date and zone. The SE is descriptive; no
SE is available for a single subplot. Error bars are shown on the
original scale and clipped to the physical cover range only for display.
Peak observations are shown as larger, unconnected squares (open for
in-row, filled for inter-row). The gap after the final repeated visit is
intentionally not interpolated.

``` r
p_seasonal_cover <- ggplot(seasonal_cover_summary,
                          aes(date, mean_cover_pct, color = treatment,
                              group = zone)) +
  geom_vline(data = seasonal_events, aes(xintercept = management_date),
             linetype = "dashed",
             color = "grey65", linewidth = 0.5) +
  geom_line(aes(linetype = zone), linewidth = 0.7) +
  geom_errorbar(aes(ymin = pmax(0, mean_cover_pct - se_cover_pct),
                    ymax = pmin(100, mean_cover_pct + se_cover_pct)),
                width = 0.7, linewidth = 0.5, na.rm = TRUE) +
  geom_point(aes(shape = zone), size = 2.7) +
  geom_errorbar(data = peak_plot_data,
                aes(ymin = pmax(0, mean_cover_pct - se_cover_pct),
                    ymax = pmin(100, mean_cover_pct + se_cover_pct)),
                width = 0.7, linewidth = 0.5) +
  geom_point(data = filter(peak_plot_data, zone == "in_row"),
             shape = 0, size = 3.5, stroke = 1) +
  geom_point(data = filter(peak_plot_data, zone == "inter_row"),
             shape = 15, size = 3.5) +
  facet_grid(treatment ~ site_year, scales = "free_x",
             labeller = labeller(site_year = experiment_labels)) +
  scale_color_manual(values = treatment_colors, guide = "none") +
  scale_shape_manual(values = c(in_row = 1, inter_row = 16),
                     labels = zone_labels) +
  scale_linetype_manual(values = c(in_row = "dotted", inter_row = "solid"),
                        labels = zone_labels) +
  scale_x_date(date_breaks = "2 weeks", date_labels = "%b %d") +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Assessment date", y = "Total weed cover within zone (%)",
       shape = "Zone", linetype = "Zone",
       caption = "Circles: repeated visits; squares: peak sampling (open = in-row, filled = inter-row).\nMeans ± SE; vertical dashed lines: management dates. Sample sizes in accompanying tables.") +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")
p_seasonal_cover
```

![](repeated_weed_assessments_updated_files/figure-gfm/seasonal-cover-figure-1.png)<!-- -->

``` r
export_fig(p_seasonal_cover, "seasonal_weed_cover_with_peak", 14, 11)
```

The accompanying summary retains sample sizes rather than labeling every
point, to keep the figure readable. Date-specific means are not paired
responses unless the same physical quadrats were matched as in the
earlier section. Comparisons across systems are not necessarily
contemporaneous.

# Seasonal patterns in weed functional groups

Which functional groups were recorded as dominant before the first
management event, and how did their recorded dominance vary through the
management period and at peak sampling? Explore grasses, broadleaves and
sedges; retain cereal rye in the exported tables. The aim is to provide
biological context for weed suppression and soybean productivity, not to
demonstrate functional-group-specific control efficacy.

Count each functional group at most once per assessed quadrat-zone and
date, regardless of how many species in that group were recorded. Groups
may co-occur, so frequencies need not sum to 100%. The primary
denominator is all assessed zones, including weed-free zones. A
secondary denominator is zones with positive total weed cover.
Non-recording is not confirmed absence; these frequencies do not
quantify abundance, biomass or species cover. Use the same definitions
for repeated and peak assessments. Quadrat-zones are subsamples; report
counts and subplot representation, not binomial SEs or
independent-replicate inference. No pooling across dates or site-years.

``` r
group_levels <- c("grass", "sedge", "broadleaf", "cereal_rye")
group_labels <- c(grass = "Grasses", sedge = "Sedges",
                  broadleaf = "Broadleaves", cereal_rye = "Cereal rye")
peak_species_path <- file.path(processed_dir, "peak_dominant_weeds.rds")
stopifnot(file.exists(peak_species_path))
peak_species <- readRDS(peak_species_path) |> standardize()
show_table(tibble(file = basename(peak_species_path),
                  md5 = unname(tools::md5sum(peak_species_path))),
           "Peak dominant species data provenance")
```

| file                    | md5                              |
|:------------------------|:---------------------------------|
| peak_dominant_weeds.rds | bd53c3ac57e41a7c35cb41a099f5fdcc |

Peak dominant species data provenance

``` r
stopifnot(nrow(peak_species) == 257L,
          !anyDuplicated(peak_species[c("zone_id", "species")]),
          all(species$functional_group %in% group_levels),
          all(peak_species$functional_group %in% group_levels))

# Use the respective occasion keys; do not join repeated and peak quadrats
# to each other or assume that the same individual plants were measured.
make_group_records <- function(assessments, taxa, id) {
  keys <- c(id, "site_year", "treatment", "block", "plot", "zone")
  stopifnot(!anyDuplicated(assessments[[id]]),
            !anyNA(assessments$weed_cover_pct),
            nrow(anti_join(taxa, assessments, by = keys)) == 0L,
            all((assessments$weed_cover_pct > 0) ==
                  (assessments[[id]] %in% taxa[[id]])))
  recorded <- taxa |>
    transmute(occasion_id = .data[[id]],
              functional_group = as.character(functional_group),
              recorded = TRUE) |>
    distinct()
  assessments |>
    transmute(occasion_id = .data[[id]], site_year, treatment,
              block, plot, zone, date = as.Date(date), weed_cover_pct) |>
    tidyr::crossing(functional_group = group_levels) |>
    left_join(recorded, by = c("occasion_id", "functional_group"),
              relationship = "one-to-one") |>
    mutate(recorded = replace_na(recorded, FALSE),
           functional_group = factor(functional_group, levels = group_levels))
}

repeated_groups <- make_group_records(cover, species, "assessment_id") |>
  mutate(stage = "Repeated")
peak_groups <- make_group_records(peak_cover, peak_species, "zone_id") |>
  mutate(stage = "Peak")
stopifnot(nrow(repeated_groups) == 664L * 4L,
          nrow(peak_groups) == 240L * 4L)
```

## Frequency of recorded dominance by date

Summarize each sampling date independently. Incidental repeated RNO
records remain in the input but are excluded from the seasonal
comparison. All five systems are retained at peak in the exported table.
Frequencies are raw quadrat-zone proportions, consistent with the peak
dominant species analysis; conditional frequencies may be unstable where
few zones are vegetated.

``` r
summarize_groups <- function(x, strata) {
  x |>
    group_by(across(all_of(c(strata, "functional_group")))) |>
    summarise(n_plots = n_distinct(plot),
              n_zones = n(),
              n_vegetated_zones = sum(weed_cover_pct > 0),
              n_dominant = sum(recorded), .groups = "drop") |>
    mutate(frequency_pct = 100 * n_dominant / n_zones,
           conditional_pct = if_else(n_vegetated_zones > 0,
                                     100 * n_dominant / n_vegetated_zones,
                                     NA_real_))
}

group_strata <- c("site_year", "treatment", "date", "zone", "stage")
seasonal_group_summary <- bind_rows(
  repeated_groups |> filter(treatment != "RNO"), peak_groups
) |>
  summarize_groups(group_strata) |>
  arrange(site_year, treatment, date, zone, functional_group)
stopifnot(all(seasonal_group_summary$n_dominant <= seasonal_group_summary$n_vegetated_zones),
          all(seasonal_group_summary$n_zones <= 8L),
          all(seasonal_group_summary$n_plots <= 4L))
export_table(seasonal_group_summary, "seasonal_functional_group_frequency")
show_table(seasonal_group_summary |>
             filter(functional_group %in% c("grass", "broadleaf", "sedge"), zone == "inter_row"),
           "Inter-row grass, broadleaf and sedge dominance by sampling date (all-zone and conditional frequencies, %)")
```

| site_year | treatment | date | zone | stage | functional_group | n_plots | n_zones | n_vegetated_zones | n_dominant | frequency_pct | conditional_pct |
|:---|:---|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|
| V_2023 | RNO | 2023-09-11 | inter_row | Peak | grass | 4 | 8 | 8 | 4 | 50.0 | 50.0 |
| V_2023 | RNO | 2023-09-11 | inter_row | Peak | sedge | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| V_2023 | RNO | 2023-09-11 | inter_row | Peak | broadleaf | 4 | 8 | 8 | 6 | 75.0 | 75.0 |
| V_2023 | RIM | 2023-07-14 | inter_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | RIM | 2023-07-14 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| V_2023 | RIM | 2023-07-14 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| V_2023 | RIM | 2023-07-21 | inter_row | Repeated | grass | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| V_2023 | RIM | 2023-07-21 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| V_2023 | RIM | 2023-07-21 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| V_2023 | RIM | 2023-08-01 | inter_row | Repeated | grass | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | RIM | 2023-08-01 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| V_2023 | RIM | 2023-08-01 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| V_2023 | RIM | 2023-08-11 | inter_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | RIM | 2023-08-11 | inter_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | RIM | 2023-08-11 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| V_2023 | RIM | 2023-09-11 | inter_row | Peak | grass | 4 | 8 | 7 | 2 | 25.0 | 28.6 |
| V_2023 | RIM | 2023-09-11 | inter_row | Peak | sedge | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| V_2023 | RIM | 2023-09-11 | inter_row | Peak | broadleaf | 4 | 8 | 7 | 3 | 37.5 | 42.9 |
| V_2023 | RIC | 2023-08-01 | inter_row | Repeated | grass | 2 | 4 | 4 | 0 | 0.0 | 0.0 |
| V_2023 | RIC | 2023-08-01 | inter_row | Repeated | sedge | 2 | 4 | 4 | 0 | 0.0 | 0.0 |
| V_2023 | RIC | 2023-08-01 | inter_row | Repeated | broadleaf | 2 | 4 | 4 | 4 | 100.0 | 100.0 |
| V_2023 | RIC | 2023-08-11 | inter_row | Repeated | grass | 2 | 4 | 4 | 0 | 0.0 | 0.0 |
| V_2023 | RIC | 2023-08-11 | inter_row | Repeated | sedge | 2 | 4 | 4 | 1 | 25.0 | 25.0 |
| V_2023 | RIC | 2023-08-11 | inter_row | Repeated | broadleaf | 2 | 4 | 4 | 4 | 100.0 | 100.0 |
| V_2023 | RIC | 2023-08-21 | inter_row | Repeated | grass | 2 | 4 | 4 | 0 | 0.0 | 0.0 |
| V_2023 | RIC | 2023-08-21 | inter_row | Repeated | sedge | 2 | 4 | 4 | 0 | 0.0 | 0.0 |
| V_2023 | RIC | 2023-08-21 | inter_row | Repeated | broadleaf | 2 | 4 | 4 | 4 | 100.0 | 100.0 |
| V_2023 | RIC | 2023-09-11 | inter_row | Peak | grass | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| V_2023 | RIC | 2023-09-11 | inter_row | Peak | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| V_2023 | RIC | 2023-09-11 | inter_row | Peak | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| V_2023 | TIM | 2023-07-14 | inter_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | TIM | 2023-07-14 | inter_row | Repeated | sedge | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| V_2023 | TIM | 2023-07-14 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| V_2023 | TIM | 2023-07-21 | inter_row | Repeated | grass | 4 | 8 | 8 | 5 | 62.5 | 62.5 |
| V_2023 | TIM | 2023-07-21 | inter_row | Repeated | sedge | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| V_2023 | TIM | 2023-07-21 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 6 | 75.0 | 75.0 |
| V_2023 | TIM | 2023-07-27 | inter_row | Repeated | grass | 4 | 8 | 8 | 5 | 62.5 | 62.5 |
| V_2023 | TIM | 2023-07-27 | inter_row | Repeated | sedge | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | TIM | 2023-07-27 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 5 | 62.5 | 62.5 |
| V_2023 | TIM | 2023-08-01 | inter_row | Repeated | grass | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| V_2023 | TIM | 2023-08-01 | inter_row | Repeated | sedge | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | TIM | 2023-08-01 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| V_2023 | TIM | 2023-08-11 | inter_row | Repeated | grass | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| V_2023 | TIM | 2023-08-11 | inter_row | Repeated | sedge | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | TIM | 2023-08-11 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | TIM | 2023-09-11 | inter_row | Peak | grass | 4 | 8 | 8 | 6 | 75.0 | 75.0 |
| V_2023 | TIM | 2023-09-11 | inter_row | Peak | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | TIM | 2023-09-11 | inter_row | Peak | broadleaf | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| V_2023 | TIC | 2023-07-07 | inter_row | Repeated | grass | 4 | 8 | 8 | 5 | 62.5 | 62.5 |
| V_2023 | TIC | 2023-07-07 | inter_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | TIC | 2023-07-07 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| V_2023 | TIC | 2023-07-14 | inter_row | Repeated | grass | 4 | 8 | 8 | 5 | 62.5 | 62.5 |
| V_2023 | TIC | 2023-07-14 | inter_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | TIC | 2023-07-14 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| V_2023 | TIC | 2023-07-20 | inter_row | Repeated | grass | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | TIC | 2023-07-20 | inter_row | Repeated | sedge | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | TIC | 2023-07-20 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 6 | 75.0 | 75.0 |
| V_2023 | TIC | 2023-07-27 | inter_row | Repeated | grass | 4 | 8 | 7 | 3 | 37.5 | 42.9 |
| V_2023 | TIC | 2023-07-27 | inter_row | Repeated | sedge | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| V_2023 | TIC | 2023-07-27 | inter_row | Repeated | broadleaf | 4 | 8 | 7 | 5 | 62.5 | 71.4 |
| V_2023 | TIC | 2023-08-01 | inter_row | Repeated | grass | 4 | 8 | 6 | 4 | 50.0 | 66.7 |
| V_2023 | TIC | 2023-08-01 | inter_row | Repeated | sedge | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| V_2023 | TIC | 2023-08-01 | inter_row | Repeated | broadleaf | 4 | 8 | 6 | 3 | 37.5 | 50.0 |
| V_2023 | TIC | 2023-08-11 | inter_row | Repeated | grass | 4 | 8 | 3 | 2 | 25.0 | 66.7 |
| V_2023 | TIC | 2023-08-11 | inter_row | Repeated | sedge | 4 | 8 | 3 | 0 | 0.0 | 0.0 |
| V_2023 | TIC | 2023-08-11 | inter_row | Repeated | broadleaf | 4 | 8 | 3 | 1 | 12.5 | 33.3 |
| V_2023 | TIC | 2023-09-11 | inter_row | Peak | grass | 4 | 8 | 4 | 1 | 12.5 | 25.0 |
| V_2023 | TIC | 2023-09-11 | inter_row | Peak | sedge | 4 | 8 | 4 | 2 | 25.0 | 50.0 |
| V_2023 | TIC | 2023-09-11 | inter_row | Peak | broadleaf | 4 | 8 | 4 | 1 | 12.5 | 25.0 |
| O2E_2024 | RNO | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RNO | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 3 | 1 | 12.5 | 33.3 |
| O2E_2024 | RNO | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 3 | 2 | 25.0 | 66.7 |
| O2E_2024 | RIM | 2024-07-01 | inter_row | Repeated | grass | 4 | 8 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-01 | inter_row | Repeated | sedge | 4 | 8 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-01 | inter_row | Repeated | broadleaf | 4 | 8 | 3 | 3 | 37.5 | 100.0 |
| O2E_2024 | RIM | 2024-07-12 | inter_row | Repeated | grass | 4 | 8 | 4 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-12 | inter_row | Repeated | sedge | 4 | 8 | 4 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-12 | inter_row | Repeated | broadleaf | 4 | 8 | 4 | 4 | 50.0 | 100.0 |
| O2E_2024 | RIM | 2024-07-24 | inter_row | Repeated | grass | 4 | 8 | 5 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-24 | inter_row | Repeated | sedge | 4 | 8 | 5 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-24 | inter_row | Repeated | broadleaf | 4 | 8 | 5 | 5 | 62.5 | 100.0 |
| O2E_2024 | RIM | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 6 | 6 | 75.0 | 100.0 |
| O2E_2024 | RIC | 2024-07-09 | inter_row | Repeated | grass | 3 | 6 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | 2024-07-09 | inter_row | Repeated | sedge | 3 | 6 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | 2024-07-09 | inter_row | Repeated | broadleaf | 3 | 6 | 3 | 3 | 50.0 | 100.0 |
| O2E_2024 | RIC | 2024-07-16 | inter_row | Repeated | grass | 4 | 8 | 1 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | 2024-07-16 | inter_row | Repeated | sedge | 4 | 8 | 1 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | 2024-07-16 | inter_row | Repeated | broadleaf | 4 | 8 | 1 | 1 | 12.5 | 100.0 |
| O2E_2024 | RIC | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 3 | 1 | 12.5 | 33.3 |
| O2E_2024 | RIC | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 3 | 1 | 12.5 | 33.3 |
| O2E_2024 | RIC | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 3 | 3 | 37.5 | 100.0 |
| O2E_2024 | TIM | 2024-06-28 | inter_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| O2E_2024 | TIM | 2024-06-28 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIM | 2024-06-28 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2E_2024 | TIM | 2024-07-12 | inter_row | Repeated | grass | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| O2E_2024 | TIM | 2024-07-12 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIM | 2024-07-12 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| O2E_2024 | TIM | 2024-07-24 | inter_row | Repeated | grass | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| O2E_2024 | TIM | 2024-07-24 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIM | 2024-07-24 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| O2E_2024 | TIM | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 6 | 3 | 37.5 | 50.0 |
| O2E_2024 | TIM | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 6 | 1 | 12.5 | 16.7 |
| O2E_2024 | TIM | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 6 | 5 | 62.5 | 83.3 |
| O2E_2024 | TIC | 2024-06-14 | inter_row | Repeated | grass | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-06-14 | inter_row | Repeated | sedge | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-06-14 | inter_row | Repeated | broadleaf | 4 | 8 | 7 | 7 | 87.5 | 100.0 |
| O2E_2024 | TIC | 2024-06-25 | inter_row | Repeated | grass | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-06-25 | inter_row | Repeated | sedge | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-06-25 | inter_row | Repeated | broadleaf | 4 | 8 | 6 | 6 | 75.0 | 100.0 |
| O2E_2024 | TIC | 2024-07-01 | inter_row | Repeated | grass | 4 | 8 | 2 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-07-01 | inter_row | Repeated | sedge | 4 | 8 | 2 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-07-01 | inter_row | Repeated | broadleaf | 4 | 8 | 2 | 2 | 25.0 | 100.0 |
| O2E_2024 | TIC | 2024-07-09 | inter_row | Repeated | grass | 4 | 8 | 4 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-07-09 | inter_row | Repeated | sedge | 4 | 8 | 4 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-07-09 | inter_row | Repeated | broadleaf | 4 | 8 | 4 | 4 | 50.0 | 100.0 |
| O2E_2024 | TIC | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 3 | 3 | 37.5 | 100.0 |
| O2W_2024 | RNO | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 6 | 1 | 12.5 | 16.7 |
| O2W_2024 | RNO | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 6 | 3 | 37.5 | 50.0 |
| O2W_2024 | RNO | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 6 | 5 | 62.5 | 83.3 |
| O2W_2024 | RIM | 2024-07-01 | inter_row | Repeated | grass | 4 | 8 | 5 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-01 | inter_row | Repeated | sedge | 4 | 8 | 5 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-01 | inter_row | Repeated | broadleaf | 4 | 8 | 5 | 5 | 62.5 | 100.0 |
| O2W_2024 | RIM | 2024-07-12 | inter_row | Repeated | grass | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-12 | inter_row | Repeated | sedge | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-12 | inter_row | Repeated | broadleaf | 4 | 8 | 6 | 6 | 75.0 | 100.0 |
| O2W_2024 | RIM | 2024-07-24 | inter_row | Repeated | grass | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-24 | inter_row | Repeated | sedge | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-24 | inter_row | Repeated | broadleaf | 4 | 8 | 7 | 7 | 87.5 | 100.0 |
| O2W_2024 | RIM | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 6 | 1 | 12.5 | 16.7 |
| O2W_2024 | RIM | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 6 | 6 | 75.0 | 100.0 |
| O2W_2024 | RIC | 2024-07-09 | inter_row | Repeated | grass | 3 | 6 | 3 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-07-09 | inter_row | Repeated | sedge | 3 | 6 | 3 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-07-09 | inter_row | Repeated | broadleaf | 3 | 6 | 3 | 3 | 50.0 | 100.0 |
| O2W_2024 | RIC | 2024-07-16 | inter_row | Repeated | grass | 4 | 8 | 4 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-07-16 | inter_row | Repeated | sedge | 4 | 8 | 4 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-07-16 | inter_row | Repeated | broadleaf | 4 | 8 | 4 | 4 | 50.0 | 100.0 |
| O2W_2024 | RIC | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 4 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 4 | 1 | 12.5 | 25.0 |
| O2W_2024 | RIC | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 4 | 4 | 50.0 | 100.0 |
| O2W_2024 | TIM | 2024-06-28 | inter_row | Repeated | grass | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| O2W_2024 | TIM | 2024-06-28 | inter_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| O2W_2024 | TIM | 2024-06-28 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2W_2024 | TIM | 2024-07-12 | inter_row | Repeated | grass | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIM | 2024-07-12 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIM | 2024-07-12 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2W_2024 | TIM | 2024-07-24 | inter_row | Repeated | grass | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIM | 2024-07-24 | inter_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| O2W_2024 | TIM | 2024-07-24 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2W_2024 | TIM | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| O2W_2024 | TIM | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| O2W_2024 | TIM | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2W_2024 | TIC | 2024-06-14 | inter_row | Repeated | grass | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-06-14 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-06-14 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2W_2024 | TIC | 2024-06-25 | inter_row | Repeated | grass | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-06-25 | inter_row | Repeated | sedge | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-06-25 | inter_row | Repeated | broadleaf | 4 | 8 | 6 | 6 | 75.0 | 100.0 |
| O2W_2024 | TIC | 2024-07-01 | inter_row | Repeated | grass | 4 | 8 | 1 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-07-01 | inter_row | Repeated | sedge | 4 | 8 | 1 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-07-01 | inter_row | Repeated | broadleaf | 4 | 8 | 1 | 1 | 12.5 | 100.0 |
| O2W_2024 | TIC | 2024-07-09 | inter_row | Repeated | grass | 4 | 8 | 2 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-07-09 | inter_row | Repeated | sedge | 4 | 8 | 2 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-07-09 | inter_row | Repeated | broadleaf | 4 | 8 | 2 | 2 | 25.0 | 100.0 |
| O2W_2024 | TIC | 2024-09-04 | inter_row | Peak | grass | 4 | 8 | 1 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-09-04 | inter_row | Peak | sedge | 4 | 8 | 1 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-09-04 | inter_row | Peak | broadleaf | 4 | 8 | 1 | 1 | 12.5 | 100.0 |

Inter-row grass, broadleaf and sedge dominance by sampling date
(all-zone and conditional frequencies, %)

## Before the first recorded management event

Identify first-event pre-assessments from the role inventory rather than
assuming the earliest available observation is a baseline. Use eligible
roles with actual cover and dates on or before the management date.
These are system-specific baselines, not a common pre-treatment
assessment; earlier management and different sampling dates may
influence composition. The 2023 RIC standalone August 1 visit is not its
intended pre-event baseline.

``` r
first_pre_ids <- roles |>
  filter(pair_eligible, event_number == 1L, assessment_timing == "pre",
         !is.na(weed_cover_pct), !is.na(date), date <= management_date,
         treatment != "RNO") |>
  distinct(assessment_id)
stopifnot(all(first_pre_ids$assessment_id %in% cover$assessment_id))
first_pre_groups <- repeated_groups |>
  semi_join(first_pre_ids, by = c("occasion_id" = "assessment_id")) |>
  summarize_groups(group_strata) |>
  arrange(site_year, treatment, date, zone, functional_group)
export_table(first_pre_groups, "first_pre_management_functional_group_frequency")
show_table(first_pre_groups |>
             filter(functional_group %in% c("grass", "broadleaf", "sedge")),
           "Grass, broadleaf and sedge dominance before first recorded management event (%)")
```

| site_year | treatment | date | zone | stage | functional_group | n_plots | n_zones | n_vegetated_zones | n_dominant | frequency_pct | conditional_pct |
|:---|:---|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|
| V_2023 | RIM | 2023-07-14 | in_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | RIM | 2023-07-14 | in_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | RIM | 2023-07-14 | in_row | Repeated | broadleaf | 4 | 8 | 8 | 6 | 75.0 | 75.0 |
| V_2023 | RIM | 2023-07-14 | inter_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | RIM | 2023-07-14 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| V_2023 | RIM | 2023-07-14 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 7 | 87.5 | 87.5 |
| V_2023 | RIC | 2023-08-11 | in_row | Repeated | grass | 2 | 4 | 4 | 1 | 25.0 | 25.0 |
| V_2023 | RIC | 2023-08-11 | in_row | Repeated | sedge | 2 | 4 | 4 | 1 | 25.0 | 25.0 |
| V_2023 | RIC | 2023-08-11 | in_row | Repeated | broadleaf | 2 | 4 | 4 | 3 | 75.0 | 75.0 |
| V_2023 | RIC | 2023-08-11 | inter_row | Repeated | grass | 2 | 4 | 4 | 0 | 0.0 | 0.0 |
| V_2023 | RIC | 2023-08-11 | inter_row | Repeated | sedge | 2 | 4 | 4 | 1 | 25.0 | 25.0 |
| V_2023 | RIC | 2023-08-11 | inter_row | Repeated | broadleaf | 2 | 4 | 4 | 4 | 100.0 | 100.0 |
| V_2023 | TIM | 2023-07-14 | in_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | TIM | 2023-07-14 | in_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | TIM | 2023-07-14 | in_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| V_2023 | TIM | 2023-07-14 | inter_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| V_2023 | TIM | 2023-07-14 | inter_row | Repeated | sedge | 4 | 8 | 8 | 3 | 37.5 | 37.5 |
| V_2023 | TIM | 2023-07-14 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| V_2023 | TIC | 2023-07-07 | in_row | Repeated | grass | 4 | 8 | 8 | 5 | 62.5 | 62.5 |
| V_2023 | TIC | 2023-07-07 | in_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | TIC | 2023-07-07 | in_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| V_2023 | TIC | 2023-07-07 | inter_row | Repeated | grass | 4 | 8 | 8 | 5 | 62.5 | 62.5 |
| V_2023 | TIC | 2023-07-07 | inter_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| V_2023 | TIC | 2023-07-07 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2E_2024 | RIM | 2024-07-01 | in_row | Repeated | grass | 4 | 8 | 1 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-01 | in_row | Repeated | sedge | 4 | 8 | 1 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-01 | in_row | Repeated | broadleaf | 4 | 8 | 1 | 1 | 12.5 | 100.0 |
| O2E_2024 | RIM | 2024-07-01 | inter_row | Repeated | grass | 4 | 8 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-01 | inter_row | Repeated | sedge | 4 | 8 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIM | 2024-07-01 | inter_row | Repeated | broadleaf | 4 | 8 | 3 | 3 | 37.5 | 100.0 |
| O2E_2024 | RIC | 2024-07-09 | in_row | Repeated | grass | 3 | 6 | 2 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | 2024-07-09 | in_row | Repeated | sedge | 3 | 6 | 2 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | 2024-07-09 | in_row | Repeated | broadleaf | 3 | 6 | 2 | 2 | 33.3 | 100.0 |
| O2E_2024 | RIC | 2024-07-09 | inter_row | Repeated | grass | 3 | 6 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | 2024-07-09 | inter_row | Repeated | sedge | 3 | 6 | 3 | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | 2024-07-09 | inter_row | Repeated | broadleaf | 3 | 6 | 3 | 3 | 50.0 | 100.0 |
| O2E_2024 | TIM | 2024-06-28 | in_row | Repeated | grass | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIM | 2024-06-28 | in_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIM | 2024-06-28 | in_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2E_2024 | TIM | 2024-06-28 | inter_row | Repeated | grass | 4 | 8 | 8 | 2 | 25.0 | 25.0 |
| O2E_2024 | TIM | 2024-06-28 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIM | 2024-06-28 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2E_2024 | TIC | 2024-06-14 | in_row | Repeated | grass | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-06-14 | in_row | Repeated | sedge | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-06-14 | in_row | Repeated | broadleaf | 4 | 8 | 7 | 7 | 87.5 | 100.0 |
| O2E_2024 | TIC | 2024-06-14 | inter_row | Repeated | grass | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-06-14 | inter_row | Repeated | sedge | 4 | 8 | 7 | 0 | 0.0 | 0.0 |
| O2E_2024 | TIC | 2024-06-14 | inter_row | Repeated | broadleaf | 4 | 8 | 7 | 7 | 87.5 | 100.0 |
| O2W_2024 | RIM | 2024-07-01 | in_row | Repeated | grass | 4 | 8 | 2 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-01 | in_row | Repeated | sedge | 4 | 8 | 2 | 2 | 25.0 | 100.0 |
| O2W_2024 | RIM | 2024-07-01 | in_row | Repeated | broadleaf | 4 | 8 | 2 | 1 | 12.5 | 50.0 |
| O2W_2024 | RIM | 2024-07-01 | inter_row | Repeated | grass | 4 | 8 | 5 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-01 | inter_row | Repeated | sedge | 4 | 8 | 5 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | 2024-07-01 | inter_row | Repeated | broadleaf | 4 | 8 | 5 | 5 | 62.5 | 100.0 |
| O2W_2024 | RIC | 2024-07-09 | in_row | Repeated | grass | 3 | 6 | 1 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-07-09 | in_row | Repeated | sedge | 3 | 6 | 1 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-07-09 | in_row | Repeated | broadleaf | 3 | 6 | 1 | 1 | 16.7 | 100.0 |
| O2W_2024 | RIC | 2024-07-09 | inter_row | Repeated | grass | 3 | 6 | 3 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-07-09 | inter_row | Repeated | sedge | 3 | 6 | 3 | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | 2024-07-09 | inter_row | Repeated | broadleaf | 3 | 6 | 3 | 3 | 50.0 | 100.0 |
| O2W_2024 | TIM | 2024-06-28 | in_row | Repeated | grass | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIM | 2024-06-28 | in_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIM | 2024-06-28 | in_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2W_2024 | TIM | 2024-06-28 | inter_row | Repeated | grass | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| O2W_2024 | TIM | 2024-06-28 | inter_row | Repeated | sedge | 4 | 8 | 8 | 1 | 12.5 | 12.5 |
| O2W_2024 | TIM | 2024-06-28 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |
| O2W_2024 | TIC | 2024-06-14 | in_row | Repeated | grass | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-06-14 | in_row | Repeated | sedge | 4 | 8 | 6 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-06-14 | in_row | Repeated | broadleaf | 4 | 8 | 6 | 6 | 75.0 | 100.0 |
| O2W_2024 | TIC | 2024-06-14 | inter_row | Repeated | grass | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-06-14 | inter_row | Repeated | sedge | 4 | 8 | 8 | 0 | 0.0 | 0.0 |
| O2W_2024 | TIC | 2024-06-14 | inter_row | Repeated | broadleaf | 4 | 8 | 8 | 8 | 100.0 | 100.0 |

Grass, broadleaf and sedge dominance before first recorded management
event (%)

## Explore seasonal functional group dominance

Use identical axes and styling for all three plotted groups. The main
exploratory figures focus on the inter-row, where the supplemental
management operates; both zones remain in the exported tables. Labels
give the number of zones with recorded dominance out of the assessed
zones. Squares show the separately sampled peak endpoint; lines do not
bridge the final sampling gap.

``` r
plot_group <- function(group) {
  d <- seasonal_group_summary |>
    filter(functional_group == group, zone == "inter_row", treatment != "RNO") |>
    mutate(count_label = paste0(n_dominant, "/", n_zones))
  ggplot(d, aes(date, frequency_pct, color = treatment)) +
    geom_vline(data = seasonal_events, aes(xintercept = management_date),
               linetype = "dashed", color = "grey65", linewidth = 0.5) +
    geom_line(data = filter(d, stage == "Repeated"), linewidth = 0.7) +
    geom_point(aes(shape = stage), size = 3) +
    geom_text(aes(label = count_label), vjust = -0.8, size = 3.2,
              show.legend = FALSE) +
    facet_grid(treatment ~ site_year, scales = "free_x",
               labeller = labeller(site_year = experiment_labels)) +
    scale_color_manual(values = treatment_colors, guide = "none") +
    scale_shape_manual(values = c(Repeated = 16, Peak = 15),
                       breaks = c("Repeated", "Peak")) +
    scale_x_date(date_breaks = "2 weeks", date_labels = "%b %d") +
    scale_y_continuous(breaks = seq(0, 100, 25)) +
    coord_cartesian(ylim = c(0, 110)) +
    labs(x = "Assessment date",
         y = paste0("Recorded ", group, " dominance (%)"),
         shape = "Assessment", title = paste(group_labels[[group]], "– inter-row"),
         caption = "Labels: dominant / assessed quadrat-zones. Dashed lines: management dates. Descriptive frequencies, not independent replicates.") +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom")
}
p_seasonal_grass <- plot_group("grass")
p_seasonal_broadleaf <- plot_group("broadleaf")
p_seasonal_sedge <- plot_group("sedge")
p_seasonal_grass
```

![](repeated_weed_assessments_updated_files/figure-gfm/functional-group-figures-1.png)<!-- -->

``` r
p_seasonal_broadleaf
```

![](repeated_weed_assessments_updated_files/figure-gfm/functional-group-figures-2.png)<!-- -->

``` r
p_seasonal_sedge
```

![](repeated_weed_assessments_updated_files/figure-gfm/functional-group-figures-3.png)<!-- -->

``` r
export_fig(p_seasonal_grass, "seasonal_grass_dominance", 14, 10)
export_fig(p_seasonal_broadleaf, "seasonal_broadleaf_dominance", 14, 10)
export_fig(p_seasonal_sedge, "seasonal_sedge_dominance", 14, 10)
```

Interpret all-zone frequencies alongside total cover and conditional
frequencies. A decline in recorded dominance can accompany lower total
weed presence or a change in which taxa were recorded; it is not
evidence of group-specific mortality. Peak and repeated assessments must
have comparable dominance recording criteria for direct descriptive
comparison. Do not infer a shift in biomass composition or selection by
mowing from these frequencies alone.

# Recorded dominant species heights

Height measurements describe recorded dominant species, not all weeds or
tracked individual plants. Missing heights remain missing (including
qualitative height notes). Compare species separately rather than
pooling grasses or broadleaves, which would confound height with species
composition. All summaries are descriptive; quadrats are subsamples of
management subplots.

## Height availability

Audit all recorded taxa, including those without numeric heights. Retain
both zones and all systematically assessed systems; RNO is retained at
peak only.

``` r
stopifnot(all(is.finite(na.omit(species$species_height_cm))),
          all(na.omit(species$species_height_cm) >= 0),
          all(is.finite(na.omit(peak_species$species_height_cm))),
          all(na.omit(peak_species$species_height_cm) >= 0))

height_records <- bind_rows(
  species |> filter(treatment != "RNO") |> mutate(stage = "Repeated"),
  peak_species |> mutate(stage = "Peak")
) |>
  select(site_year, treatment, block, plot, zone, date, stage,
         species, common_name, functional_group, species_height_cm)

height_availability <- height_records |>
  group_by(stage, site_year, treatment, zone, functional_group, species, common_name) |>
  summarise(n_records = n(), n_heights = sum(!is.na(species_height_cm)),
            n_missing = sum(is.na(species_height_cm)),
            n_plots_with_height = n_distinct(plot[!is.na(species_height_cm)]),
            n_dates_with_height = n_distinct(date[!is.na(species_height_cm)]),
            .groups = "drop")
export_table(height_availability, "species_height_availability")

height_inventory <- height_records |>
  filter(stage == "Repeated") |>
  group_by(functional_group, species, common_name) |>
  summarise(n_records = n(), n_heights = sum(!is.na(species_height_cm)),
            n_missing = sum(is.na(species_height_cm)),
            n_subplots = n_distinct(site_year[!is.na(species_height_cm)],
                                    plot[!is.na(species_height_cm)]),
            n_site_years = n_distinct(site_year[!is.na(species_height_cm)]),
            .groups = "drop") |>
  arrange(functional_group, desc(n_heights))
show_table(height_inventory, "Repeated dominant-species height inventory")
```

| functional_group | species | common_name | n_records | n_heights | n_missing | n_subplots | n_site_years |
|:---|:---|:---|---:|---:|---:|---:|---:|
| broadleaf | Ambrosia artemisiifolia | Common ragweed | 211 | 210 | 1 | 34 | 3 |
| broadleaf | Hibiscus trionum | Flower-of-an-hour | 158 | 158 | 0 | 16 | 2 |
| broadleaf | Taraxacum officinale | Common dandelion | 42 | 42 | 0 | 11 | 3 |
| broadleaf | Persicaria maculosa | Ladysthumb | 32 | 32 | 0 | 8 | 3 |
| broadleaf | Plantago major | Broadleaf plantain | 13 | 13 | 0 | 7 | 3 |
| broadleaf | Medicago lupulina | Black medic | 12 | 12 | 0 | 4 | 2 |
| broadleaf | Cirsium arvense | Canada thistle | 9 | 9 | 0 | 4 | 2 |
| broadleaf | Persicaria pensylvanica | Pennsylvania smartweed | 10 | 9 | 1 | 4 | 1 |
| broadleaf | Lysimachia arvensis | Scarlet pimpernel | 6 | 6 | 0 | 4 | 2 |
| broadleaf | Calystegia sepium | Hedge bindweed | 5 | 5 | 0 | 1 | 1 |
| broadleaf | Oxalis stricta | Yellow woodsorrel | 5 | 5 | 0 | 3 | 2 |
| broadleaf | Rumex crispus | Curly dock | 5 | 5 | 0 | 2 | 1 |
| broadleaf | Sinapis arvensis | Wild mustard | 4 | 4 | 0 | 2 | 1 |
| broadleaf | Trifolium repens | White clover | 4 | 4 | 0 | 2 | 1 |
| broadleaf | Polygonum aviculare | Prostrate knotweed | 3 | 3 | 0 | 2 | 2 |
| broadleaf | Sonchus arvensis | Perennial sowthistle | 3 | 3 | 0 | 1 | 1 |
| broadleaf | Chenopodium album | Common lambsquarters | 2 | 2 | 0 | 2 | 1 |
| broadleaf | Acalypha rhomboidea | Virginia copperleaf | 1 | 1 | 0 | 1 | 1 |
| cereal_rye | Secale cereale | Cereal rye | 40 | 40 | 0 | 5 | 1 |
| grass | Setaria pumila | Yellow foxtail | 82 | 82 | 0 | 13 | 2 |
| grass | Setaria faberi | Giant foxtail | 17 | 17 | 0 | 4 | 1 |
| grass | Panicum capillare | Witchgrass | 16 | 16 | 0 | 6 | 3 |
| grass | Lolium multiflorum | Annual ryegrass | 10 | 10 | 0 | 4 | 1 |
| grass | Setaria viridis | Green foxtail | 6 | 6 | 0 | 2 | 1 |
| sedge | Cyperus esculentus | Yellow nutsedge | 53 | 53 | 0 | 13 | 2 |

Repeated dominant-species height inventory

``` r
export_table(height_inventory, "repeated_species_height_inventory")
```

## Matched pre/post species heights

Use the existing complete cover-pair framework to identify eligible
visits. Within each event, match the same species in the same physical
quadrat-zone on both dates. A taxon recorded at only one visit is not
assigned a zero height at the other. The audit counts species recorded
at both visits even when one or both heights are missing. This
conditions the analysis on continued recorded dominance and therefore
may omit species no longer recorded after management. It does not
measure individual plant survival.

``` r
height_keys <- c(pair_keys, "species", "common_name", "functional_group")
visit_keys <- c("site_year", "block", "plot", "treatment", "quadrat", "zone", "date")
height_visits <- paired_cover |>
  select(all_of(pair_keys), date_pre, date_post) |>
  pivot_longer(c(date_pre, date_post), names_to = "timing", values_to = "date") |>
  mutate(timing = recode(timing, date_pre = "pre", date_post = "post"))

# Shared sampling dates may legitimately have roles in two events.
height_matches <- height_visits |>
  inner_join(species |> select(all_of(visit_keys), species, common_name,
                              functional_group, species_height_cm),
             by = visit_keys, relationship = "many-to-many")
stopifnot(!anyDuplicated(height_matches[c(height_keys, "timing")]))

height_pair_audit <- height_matches |>
  mutate(recorded = TRUE) |>
  select(all_of(height_keys), timing, recorded, species_height_cm) |>
  pivot_wider(names_from = timing, values_from = c(recorded, species_height_cm),
              values_fill = list(recorded = FALSE)) |>
  mutate(both_recorded = recorded_pre & recorded_post,
         complete_height_pair = both_recorded & !is.na(species_height_cm_pre) &
           !is.na(species_height_cm_post))

height_pair_counts <- height_pair_audit |>
  group_by(site_year, treatment, event_number, zone, functional_group, species, common_name) |>
  summarise(n_pre_recorded = sum(recorded_pre), n_post_recorded = sum(recorded_post),
            n_both_recorded = sum(both_recorded),
            n_height_pairs = sum(complete_height_pair),
            n_plots_with_pairs = n_distinct(plot[complete_height_pair]),
            .groups = "drop")
export_table(height_pair_counts, "species_height_pair_availability")

height_pairs <- height_pair_audit |>
  filter(complete_height_pair) |>
  mutate(change_cm = species_height_cm_post - species_height_cm_pre)

height_pair_plots <- height_pairs |>
  group_by(site_year, treatment, block, plot, event_number, zone,
           functional_group, species, common_name) |>
  summarise(n_pairs = n(), pre_cm = mean(species_height_cm_pre),
            post_cm = mean(species_height_cm_post), change_cm = mean(change_cm),
            .groups = "drop")
stopifnot(all(height_pair_plots$n_pairs %in% c(1L, 2L)))
height_pair_summary <- height_pair_plots |>
  group_by(site_year, treatment, event_number, zone, functional_group, species, common_name) |>
  summarise(n_plots = n(), n_pairs = sum(n_pairs),
            mean_pre_cm = mean(pre_cm), se_pre_cm = se(pre_cm),
            mean_post_cm = mean(post_cm), se_post_cm = se(post_cm),
            mean_change_cm = mean(change_cm), se_change_cm = se(change_cm),
            .groups = "drop")
export_table(height_pair_plots, "matched_species_height_by_subplot")
export_table(height_pair_summary, "matched_species_height_by_event")

# First inspect event-specific support; repeated events are not new replicates.
show_table(height_pair_summary |> filter(treatment %in% c("TIM", "RIM"),
                                         zone == "inter_row") |>
             arrange(site_year, treatment, event_number, functional_group, desc(n_plots)),
           "Matched inter-row species height responses in mowed systems (cm)")
```

| site_year | treatment | event_number | zone | functional_group | species | common_name | n_plots | n_pairs | mean_pre_cm | se_pre_cm | mean_post_cm | se_post_cm | mean_change_cm | se_change_cm |
|:---|:---|---:|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| V_2023 | RIM | 1 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 2 | 2 | 14.0 | 1.0 | 6.0 | 1.0 | -8.0 | 2.0 |
| V_2023 | RIM | 1 | inter_row | broadleaf | Trifolium repens | White clover | 2 | 2 | 8.5 | 1.5 | 8.0 | 2.0 | -0.5 | 0.5 |
| V_2023 | RIM | 1 | inter_row | broadleaf | Calystegia sepium | Hedge bindweed | 1 | 1 | 22.0 | NA | 18.0 | NA | -4.0 | NA |
| V_2023 | RIM | 1 | inter_row | broadleaf | Rumex crispus | Curly dock | 1 | 1 | 20.0 | NA | 15.0 | NA | -5.0 | NA |
| V_2023 | RIM | 1 | inter_row | broadleaf | Taraxacum officinale | Common dandelion | 1 | 2 | 14.0 | NA | 10.5 | NA | -3.5 | NA |
| V_2023 | RIM | 1 | inter_row | cereal_rye | Secale cereale | Cereal rye | 2 | 2 | 25.0 | 5.0 | 15.0 | 5.0 | -10.0 | 0.0 |
| V_2023 | RIM | 2 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 15.0 | NA | 12.0 | NA | -3.0 | NA |
| V_2023 | RIM | 2 | inter_row | broadleaf | Taraxacum officinale | Common dandelion | 1 | 1 | 25.0 | NA | 22.0 | NA | -3.0 | NA |
| V_2023 | RIM | 2 | inter_row | cereal_rye | Secale cereale | Cereal rye | 4 | 7 | 13.0 | 1.2 | 10.0 | 0.0 | -3.0 | 1.2 |
| V_2023 | RIM | 2 | inter_row | grass | Setaria pumila | Yellow foxtail | 1 | 1 | 20.0 | NA | 15.0 | NA | -5.0 | NA |
| V_2023 | TIM | 1 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 4 | 6 | 13.6 | 2.3 | 15.1 | 1.6 | 1.5 | 0.9 |
| V_2023 | TIM | 1 | inter_row | grass | Setaria pumila | Yellow foxtail | 2 | 2 | 16.0 | 5.0 | 15.0 | 0.0 | -1.0 | 5.0 |
| V_2023 | TIM | 1 | inter_row | sedge | Cyperus esculentus | Yellow nutsedge | 3 | 3 | 29.3 | 4.3 | 23.0 | 2.6 | -6.3 | 2.0 |
| V_2023 | TIM | 2 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 2 | 2 | 11.5 | 0.5 | 11.0 | 0.0 | -0.5 | 0.5 |
| V_2023 | TIM | 2 | inter_row | grass | Setaria pumila | Yellow foxtail | 3 | 4 | 12.7 | 1.5 | 13.3 | 1.5 | 0.7 | 2.3 |
| V_2023 | TIM | 2 | inter_row | sedge | Cyperus esculentus | Yellow nutsedge | 2 | 2 | 20.5 | 1.5 | 14.0 | 4.0 | -6.5 | 2.5 |
| V_2023 | TIM | 3 | inter_row | broadleaf | Plantago major | Broadleaf plantain | 2 | 2 | 9.0 | 1.0 | 10.5 | 2.5 | 1.5 | 3.5 |
| V_2023 | TIM | 3 | inter_row | grass | Setaria pumila | Yellow foxtail | 4 | 6 | 20.4 | 1.0 | 16.4 | 1.5 | -4.0 | 0.9 |
| V_2023 | TIM | 3 | inter_row | grass | Panicum capillare | Witchgrass | 1 | 1 | 15.0 | NA | 12.0 | NA | -3.0 | NA |
| V_2023 | TIM | 3 | inter_row | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 35.0 | NA | 18.0 | NA | -17.0 | NA |
| O2E_2024 | RIM | 1 | inter_row | broadleaf | Taraxacum officinale | Common dandelion | 2 | 2 | 13.5 | 1.5 | 11.0 | 1.0 | -2.5 | 2.5 |
| O2E_2024 | RIM | 1 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 8.0 | NA | 12.0 | NA | 4.0 | NA |
| O2E_2024 | RIM | 1 | inter_row | broadleaf | Cirsium arvense | Canada thistle | 1 | 1 | 8.0 | NA | 10.0 | NA | 2.0 | NA |
| O2E_2024 | RIM | 2 | inter_row | broadleaf | Taraxacum officinale | Common dandelion | 2 | 2 | 11.0 | 1.0 | 12.5 | 2.5 | 1.5 | 1.5 |
| O2E_2024 | RIM | 2 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 12.0 | NA | 10.0 | NA | -2.0 | NA |
| O2E_2024 | RIM | 2 | inter_row | broadleaf | Cirsium arvense | Canada thistle | 1 | 1 | 10.0 | NA | 5.0 | NA | -5.0 | NA |
| O2E_2024 | RIM | 2 | inter_row | broadleaf | Medicago lupulina | Black medic | 1 | 1 | 10.0 | NA | 5.0 | NA | -5.0 | NA |
| O2E_2024 | TIM | 1 | inter_row | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 7 | 10.5 | 0.9 | 13.0 | 0.8 | 2.5 | 1.2 |
| O2E_2024 | TIM | 1 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 10.0 | NA | 15.0 | NA | 5.0 | NA |
| O2E_2024 | TIM | 1 | inter_row | broadleaf | Persicaria maculosa | Ladysthumb | 1 | 1 | 27.0 | NA | 12.0 | NA | -15.0 | NA |
| O2E_2024 | TIM | 1 | inter_row | grass | Setaria pumila | Yellow foxtail | 2 | 2 | 25.0 | 5.0 | 13.5 | 1.5 | -11.5 | 6.5 |
| O2E_2024 | TIM | 2 | inter_row | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 6 | 13.0 | 0.8 | 10.5 | 0.5 | -2.5 | 0.5 |
| O2E_2024 | TIM | 2 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 15.0 | NA | 15.0 | NA | 0.0 | NA |
| O2E_2024 | TIM | 2 | inter_row | grass | Setaria pumila | Yellow foxtail | 2 | 2 | 15.5 | 0.5 | 13.5 | 1.5 | -2.0 | 2.0 |
| O2W_2024 | RIM | 1 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 2 | 22.5 | NA | 13.5 | NA | -9.0 | NA |
| O2W_2024 | RIM | 1 | inter_row | broadleaf | Medicago lupulina | Black medic | 1 | 2 | 22.5 | NA | 13.5 | NA | -9.0 | NA |
| O2W_2024 | RIM | 1 | inter_row | broadleaf | Oxalis stricta | Yellow woodsorrel | 1 | 1 | 7.0 | NA | 10.0 | NA | 3.0 | NA |
| O2W_2024 | RIM | 2 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 2 | 13.5 | NA | 12.5 | NA | -1.0 | NA |
| O2W_2024 | RIM | 2 | inter_row | broadleaf | Medicago lupulina | Black medic | 1 | 1 | 15.0 | NA | 20.0 | NA | 5.0 | NA |
| O2W_2024 | RIM | 2 | inter_row | broadleaf | Oxalis stricta | Yellow woodsorrel | 1 | 1 | 10.0 | NA | 12.0 | NA | 2.0 | NA |
| O2W_2024 | RIM | 2 | inter_row | broadleaf | Taraxacum officinale | Common dandelion | 1 | 1 | 12.0 | NA | 10.0 | NA | -2.0 | NA |
| O2W_2024 | TIM | 1 | inter_row | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 8 | 11.1 | 1.3 | 15.1 | 1.5 | 4.0 | 1.2 |
| O2W_2024 | TIM | 1 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 15.0 | NA | 15.0 | NA | 0.0 | NA |
| O2W_2024 | TIM | 1 | inter_row | broadleaf | Persicaria pensylvanica | Pennsylvania smartweed | 1 | 1 | 8.0 | NA | 15.0 | NA | 7.0 | NA |
| O2W_2024 | TIM | 2 | inter_row | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 8 | 15.1 | 1.5 | 11.2 | 0.7 | -3.9 | 1.5 |
| O2W_2024 | TIM | 2 | inter_row | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 15.0 | NA | 10.0 | NA | -5.0 | NA |
| O2W_2024 | TIM | 2 | inter_row | broadleaf | Persicaria pensylvanica | Pennsylvania smartweed | 1 | 1 | 15.0 | NA | 15.0 | NA | 0.0 | NA |

Matched inter-row species height responses in mowed systems (cm)

## Seasonal species heights

Average numeric heights of each species within each subplot-date-zone,
then summarize subplot means. Retain singleton observations in tables
but show no SE for a single subplot. Peak heights are separate
endpoints. Compare only if field height measurement and dominance
criteria were comparable.

``` r
seasonal_height_plots <- height_records |>
  filter(!is.na(species_height_cm)) |>
  group_by(stage, site_year, treatment, block, plot, date, zone,
           functional_group, species, common_name) |>
  summarise(n_heights = n(), height_cm = mean(species_height_cm), .groups = "drop")
seasonal_height_summary <- seasonal_height_plots |>
  group_by(stage, site_year, treatment, date, zone, functional_group, species, common_name) |>
  summarise(n_plots = n(), n_heights = sum(n_heights),
            mean_height_cm = mean(height_cm), se_height_cm = se(height_cm),
            .groups = "drop")
export_table(seasonal_height_summary, "seasonal_conditional_species_height")

# Exploratory screening, not a statistical threshold: a candidate must have
# >= 2 contributing subplots on >= 2 repeated inter-row dates within at least
# one mowing system/site-year. Rank by number of supported dates across
# mowing systems; select up to two taxa per group for a manageable preview.
height_candidates <- seasonal_height_summary |>
  filter(stage == "Repeated", treatment %in% c("RIM", "TIM"),
         zone == "inter_row", functional_group %in% c("grass", "broadleaf"),
         n_plots >= 2L) |>
  group_by(functional_group, species, common_name, site_year, treatment) |>
  summarise(n_supported_dates = n_distinct(date), .groups = "drop") |>
  filter(n_supported_dates >= 2L) |>
  group_by(functional_group, species, common_name) |>
  summarise(n_supported_dates = sum(n_supported_dates), n_supported_cells = n(),
            .groups = "drop") |>
  arrange(functional_group, desc(n_supported_dates), species) |>
  group_by(functional_group) |> slice_head(n = 2) |> ungroup()
show_table(height_candidates, "Candidate species for exploratory seasonal height figures")
```

| functional_group | species | common_name | n_supported_dates | n_supported_cells |
|:---|:---|:---|---:|---:|
| broadleaf | Ambrosia artemisiifolia | Common ragweed | 9 | 3 |
| broadleaf | Hibiscus trionum | Flower-of-an-hour | 6 | 2 |
| grass | Setaria pumila | Yellow foxtail | 8 | 2 |
| grass | Panicum capillare | Witchgrass | 2 | 1 |

Candidate species for exploratory seasonal height figures

``` r
export_table(height_candidates, "seasonal_height_candidate_species")
```

``` r
# Plot all available date-specific means for candidates, including singletons
# Yellow nutsedge is added as a focal sedge because of its representation
# and observed matched pre/post responses. Points only: no interpolation across missing species visits.
# Cultivation systems are included for context, not as matched time controls.
height_plot_taxa <- unique(c(height_candidates$species, "Cyperus esculentus"))
for (taxon in height_plot_taxa) {
  d <- seasonal_height_summary |>
    filter(species == taxon, treatment != "RNO") |>
    mutate(symbol = paste(stage, zone))
  event_data <- seasonal_events |>
    semi_join(d |> distinct(site_year, treatment), by = c("site_year", "treatment"))
  p <- ggplot(d, aes(date, mean_height_cm, color = treatment)) +
    geom_vline(data = event_data, aes(xintercept = management_date),
               linetype = "dashed", color = "grey65", linewidth = 0.5) +
    geom_errorbar(aes(ymin = pmax(0, mean_height_cm - se_height_cm),
                      ymax = mean_height_cm + se_height_cm),
                  width = 0.7, linewidth = 0.5, na.rm = TRUE) +
    geom_point(aes(shape = symbol), size = 3) +
    facet_grid(treatment ~ site_year, scales = "free_x",
               labeller = labeller(site_year = experiment_labels)) +
    scale_color_manual(values = treatment_colors, guide = "none") +
    scale_shape_manual(values = c("Repeated in_row" = 1, "Repeated inter_row" = 16,
                                  "Peak in_row" = 0, "Peak inter_row" = 15),
                       breaks = c("Repeated in_row", "Repeated inter_row", "Peak in_row", "Peak inter_row"),
                       labels = c("Repeated: in-row", "Repeated: inter-row",
                                  "Peak: in-row", "Peak: inter-row")) +
    scale_x_date(date_breaks = "2 weeks", date_labels = "%b %d") +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    labs(x = "Assessment date", y = "Recorded dominant species height (cm)",
         title = taxon, shape = NULL,
         caption = "Observed subplot means ± SE; single-subplot means have no SE.\nDashed lines: management dates. Sample sizes in accompanying table.") +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  print(p)
  export_fig(p, paste0("seasonal_height_", gsub("[^a-z0-9]+", "_", tolower(taxon))), 14, 10)
}
```

![](repeated_weed_assessments_updated_files/figure-gfm/seasonal-height-figures-1.png)<!-- -->![](repeated_weed_assessments_updated_files/figure-gfm/seasonal-height-figures-2.png)<!-- -->![](repeated_weed_assessments_updated_files/figure-gfm/seasonal-height-figures-3.png)<!-- -->![](repeated_weed_assessments_updated_files/figure-gfm/seasonal-height-figures-4.png)<!-- -->![](repeated_weed_assessments_updated_files/figure-gfm/seasonal-height-figures-5.png)<!-- -->

The candidate screen is a pragmatic starting point, not evidence of a
management response. Do not interpret unrecorded taxa as absent or
shorter. Review the available paired heights and their subplot
representation before selecting any manuscript figures. A decrease in
height among repeatedly recorded dominant species is consistent with
restricted vertical growth, but assessment intervals, species turnover
and conditional measurement prevent attribution to individual plant
responses.

## Matched in-row and inter-row species heights

Do height differences between zones emerge during the management period?
Match the same recorded dominant species within the same physical
quadrat and sampling date, separately for repeated and peak assessments.
Use the validated `quadrat_id` in each dataset; do not match quadrats
across stages. The response is in-row minus inter-row height (cm).
Positive differences indicate taller recorded weeds in the in-row zone.
Both zones must have a numeric height for the same species. Unrecorded
species and missing heights are not assigned zero. A quadrat may
contribute on multiple dates, but is not an independent replicate;
average pairs within each subplot and date before calculating
descriptive means and SE among subplots.

``` r
zone_height_records <- bind_rows(
  species |> filter(treatment != "RNO") |> mutate(stage = "Repeated"),
  peak_species |> mutate(stage = "Peak")
) |>
  select(stage, site_year, treatment, block, plot, quadrat_id, date, zone,
         functional_group, species, common_name, species_height_cm) |>
  mutate(zone = as.character(zone))

zone_match_keys <- c("stage", "site_year", "treatment", "block", "plot",
                     "quadrat_id", "date", "functional_group", "species", "common_name")
stopifnot(!anyNA(zone_height_records[c("quadrat_id", "date", "zone", "species")]),
          all(zone_height_records$zone %in% c("in_row", "inter_row")),
          !anyDuplicated(zone_height_records[c(zone_match_keys, "zone")]))

zone_height_audit <- zone_height_records |>
  mutate(recorded = TRUE) |>
  pivot_wider(id_cols = all_of(zone_match_keys), names_from = zone,
              values_from = c(recorded, species_height_cm),
              values_fill = list(recorded = FALSE)) |>
  mutate(both_recorded = recorded_in_row & recorded_inter_row,
         complete_pair = both_recorded & !is.na(species_height_cm_in_row) &
           !is.na(species_height_cm_inter_row))

zone_height_counts <- zone_height_audit |>
  group_by(stage, site_year, treatment, date, functional_group, species, common_name) |>
  summarise(n_in_recorded = sum(recorded_in_row),
            n_inter_recorded = sum(recorded_inter_row),
            n_both_recorded = sum(both_recorded),
            n_height_pairs = sum(complete_pair),
            n_plots_with_pairs = n_distinct(plot[complete_pair]), .groups = "drop")
export_table(zone_height_counts, "matched_zone_height_availability")

zone_height_pairs <- zone_height_audit |>
  filter(complete_pair) |>
  mutate(difference_cm = species_height_cm_in_row - species_height_cm_inter_row)
export_table(zone_height_pairs, "matched_zone_height_by_quadrat")

zone_height_subplots <- zone_height_pairs |>
  group_by(stage, site_year, treatment, block, plot, date,
           functional_group, species, common_name) |>
  summarise(n_pairs = n(), in_cm = mean(species_height_cm_in_row),
            inter_cm = mean(species_height_cm_inter_row),
            difference_cm = mean(difference_cm), .groups = "drop")
stopifnot(all(zone_height_subplots$n_pairs %in% c(1L, 2L)))
zone_height_summary <- zone_height_subplots |>
  group_by(stage, site_year, treatment, date, functional_group, species, common_name) |>
  summarise(n_plots = n(), n_pairs = sum(n_pairs),
            mean_in_cm = mean(in_cm), mean_inter_cm = mean(inter_cm),
            mean_difference_cm = mean(difference_cm),
            se_difference_cm = se(difference_cm), .groups = "drop")
stopifnot(all(zone_height_summary$n_plots <= 4L),
          all(abs(zone_height_summary$mean_difference_cm -
                  (zone_height_summary$mean_in_cm - zone_height_summary$mean_inter_cm)) < 1e-10))
export_table(zone_height_subplots, "matched_zone_height_by_subplot")
export_table(zone_height_summary, "matched_zone_height_by_date")

# Count supported dates independently within each species/system/site-year.
zone_height_support <- zone_height_counts |>
  group_by(stage, site_year, treatment, functional_group, species, common_name) |>
  summarise(n_dates_recorded = n_distinct(date),
            n_dates_with_pairs = sum(n_height_pairs > 0),
            n_dates_two_plots = sum(n_plots_with_pairs >= 2L),
            n_pair_occasions = sum(n_height_pairs), .groups = "drop")
export_table(zone_height_support, "matched_zone_height_support")
show_table(zone_height_support |>
             filter(species %in% height_plot_taxa, treatment %in% c("RIM", "TIM")),
           "Within-quadrat height-pair support for focal species in mowing systems")
```

| stage | site_year | treatment | functional_group | species | common_name | n_dates_recorded | n_dates_with_pairs | n_dates_two_plots | n_pair_occasions |
|:---|:---|:---|:---|:---|:---|---:|---:|---:|---:|
| Peak | V_2023 | RIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 0 | 1 |
| Peak | V_2023 | RIM | grass | Setaria pumila | Yellow foxtail | 1 | 0 | 0 | 0 |
| Peak | V_2023 | RIM | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 0 | 0 | 0 |
| Peak | V_2023 | TIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 1 | 3 |
| Peak | V_2023 | TIM | grass | Panicum capillare | Witchgrass | 1 | 1 | 0 | 2 |
| Peak | V_2023 | TIM | grass | Setaria pumila | Yellow foxtail | 1 | 1 | 1 | 4 |
| Peak | V_2023 | TIM | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 0 | 1 |
| Peak | O2E_2024 | RIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 0 | 0 | 0 |
| Peak | O2E_2024 | TIM | broadleaf | Hibiscus trionum | Flower-of-an-hour | 1 | 1 | 0 | 2 |
| Peak | O2E_2024 | TIM | grass | Panicum capillare | Witchgrass | 1 | 0 | 0 | 0 |
| Peak | O2E_2024 | TIM | grass | Setaria pumila | Yellow foxtail | 1 | 1 | 0 | 1 |
| Peak | O2E_2024 | TIM | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 0 | 0 | 0 |
| Peak | O2W_2024 | RIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 0 | 0 | 0 |
| Peak | O2W_2024 | RIM | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 0 | 0 | 0 |
| Peak | O2W_2024 | TIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 1 | 2 |
| Peak | O2W_2024 | TIM | broadleaf | Hibiscus trionum | Flower-of-an-hour | 1 | 1 | 1 | 6 |
| Peak | O2W_2024 | TIM | grass | Panicum capillare | Witchgrass | 1 | 0 | 0 | 0 |
| Peak | O2W_2024 | TIM | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 0 | 0 | 0 |
| Repeated | V_2023 | RIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 4 | 4 | 0 | 4 |
| Repeated | V_2023 | RIM | grass | Setaria pumila | Yellow foxtail | 2 | 0 | 0 | 0 |
| Repeated | V_2023 | RIM | sedge | Cyperus esculentus | Yellow nutsedge | 4 | 1 | 0 | 1 |
| Repeated | V_2023 | TIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 5 | 4 | 4 | 18 |
| Repeated | V_2023 | TIM | grass | Panicum capillare | Witchgrass | 5 | 3 | 0 | 3 |
| Repeated | V_2023 | TIM | grass | Setaria pumila | Yellow foxtail | 5 | 5 | 3 | 10 |
| Repeated | V_2023 | TIM | sedge | Cyperus esculentus | Yellow nutsedge | 5 | 4 | 0 | 4 |
| Repeated | O2E_2024 | RIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 3 | 0 | 0 | 0 |
| Repeated | O2E_2024 | TIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 3 | 1 | 0 | 1 |
| Repeated | O2E_2024 | TIM | broadleaf | Hibiscus trionum | Flower-of-an-hour | 3 | 3 | 3 | 19 |
| Repeated | O2E_2024 | TIM | grass | Panicum capillare | Witchgrass | 1 | 0 | 0 | 0 |
| Repeated | O2E_2024 | TIM | grass | Setaria pumila | Yellow foxtail | 3 | 0 | 0 | 0 |
| Repeated | O2W_2024 | RIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 3 | 3 | 0 | 3 |
| Repeated | O2W_2024 | RIM | sedge | Cyperus esculentus | Yellow nutsedge | 3 | 0 | 0 | 0 |
| Repeated | O2W_2024 | TIM | broadleaf | Ambrosia artemisiifolia | Common ragweed | 3 | 1 | 0 | 1 |
| Repeated | O2W_2024 | TIM | broadleaf | Hibiscus trionum | Flower-of-an-hour | 3 | 3 | 3 | 21 |
| Repeated | O2W_2024 | TIM | grass | Panicum capillare | Witchgrass | 1 | 0 | 0 | 0 |
| Repeated | O2W_2024 | TIM | sedge | Cyperus esculentus | Yellow nutsedge | 3 | 1 | 0 | 1 |

Within-quadrat height-pair support for focal species in mowing systems

``` r
show_table(zone_height_summary |>
             filter(species %in% height_plot_taxa, treatment %in% c("RIM", "TIM")) |>
             arrange(species, site_year, treatment, date),
           "Matched zone height differences for focal species in mowing systems (cm)")
```

| stage | site_year | treatment | date | functional_group | species | common_name | n_plots | n_pairs | mean_in_cm | mean_inter_cm | mean_difference_cm | se_difference_cm |
|:---|:---|:---|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|
| Repeated | V_2023 | RIM | 2023-07-14 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 15.0 | 13.0 | 2.0 | NA |
| Repeated | V_2023 | RIM | 2023-07-21 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 19.0 | 7.0 | 12.0 | NA |
| Repeated | V_2023 | RIM | 2023-08-01 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 38.0 | 15.0 | 23.0 | NA |
| Repeated | V_2023 | RIM | 2023-08-11 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 60.0 | 12.0 | 48.0 | NA |
| Peak | V_2023 | RIM | 2023-09-11 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 60.0 | 60.0 | 0.0 | NA |
| Repeated | V_2023 | TIM | 2023-07-14 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 4 | 8 | 12.5 | 14.4 | -1.9 | 1.2 |
| Repeated | V_2023 | TIM | 2023-07-21 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 4 | 5 | 18.2 | 14.2 | 4.0 | 3.5 |
| Repeated | V_2023 | TIM | 2023-07-27 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 2 | 2 | 26.5 | 11.0 | 15.5 | 8.5 |
| Repeated | V_2023 | TIM | 2023-08-01 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 2 | 3 | 55.0 | 15.8 | 39.2 | 0.2 |
| Peak | V_2023 | TIM | 2023-09-11 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 2 | 3 | 55.0 | 66.2 | -11.2 | 8.8 |
| Repeated | O2E_2024 | TIM | 2024-07-12 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 30.0 | 13.0 | 17.0 | NA |
| Repeated | O2W_2024 | RIM | 2024-07-01 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 20.0 | 20.0 | 0.0 | NA |
| Repeated | O2W_2024 | RIM | 2024-07-12 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 28.0 | 12.0 | 16.0 | NA |
| Repeated | O2W_2024 | RIM | 2024-07-24 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 45.0 | 10.0 | 35.0 | NA |
| Repeated | O2W_2024 | TIM | 2024-07-24 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 25.0 | 10.0 | 15.0 | NA |
| Peak | O2W_2024 | TIM | 2024-09-04 | broadleaf | Ambrosia artemisiifolia | Common ragweed | 2 | 2 | 69.0 | 40.0 | 29.0 | 55.0 |
| Repeated | V_2023 | RIM | 2023-08-11 | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 18.0 | 15.0 | 3.0 | NA |
| Repeated | V_2023 | TIM | 2023-07-14 | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 18.0 | 25.0 | -7.0 | NA |
| Repeated | V_2023 | TIM | 2023-07-21 | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 34.0 | 19.0 | 15.0 | NA |
| Repeated | V_2023 | TIM | 2023-07-27 | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 33.0 | 10.0 | 23.0 | NA |
| Repeated | V_2023 | TIM | 2023-08-01 | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 45.0 | 20.0 | 25.0 | NA |
| Peak | V_2023 | TIM | 2023-09-11 | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 60.0 | 55.0 | 5.0 | NA |
| Repeated | O2W_2024 | TIM | 2024-07-24 | sedge | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 20.0 | 15.0 | 5.0 | NA |
| Repeated | O2E_2024 | TIM | 2024-06-28 | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 7 | 6.6 | 10.5 | -3.9 | 1.6 |
| Repeated | O2E_2024 | TIM | 2024-07-12 | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 6 | 22.2 | 13.0 | 9.2 | 2.1 |
| Repeated | O2E_2024 | TIM | 2024-07-24 | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 6 | 21.9 | 10.5 | 11.4 | 4.5 |
| Peak | O2E_2024 | TIM | 2024-09-04 | broadleaf | Hibiscus trionum | Flower-of-an-hour | 1 | 2 | 25.0 | 17.5 | 7.5 | NA |
| Repeated | O2W_2024 | TIM | 2024-06-28 | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 8 | 6.1 | 11.1 | -5.0 | 1.3 |
| Repeated | O2W_2024 | TIM | 2024-07-12 | broadleaf | Hibiscus trionum | Flower-of-an-hour | 3 | 6 | 21.7 | 16.5 | 5.2 | 1.6 |
| Repeated | O2W_2024 | TIM | 2024-07-24 | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 7 | 28.8 | 10.6 | 18.1 | 5.9 |
| Peak | O2W_2024 | TIM | 2024-09-04 | broadleaf | Hibiscus trionum | Flower-of-an-hour | 4 | 6 | 39.9 | 30.8 | 9.1 | 9.3 |
| Repeated | V_2023 | TIM | 2023-07-21 | grass | Panicum capillare | Witchgrass | 1 | 1 | 11.0 | 12.0 | -1.0 | NA |
| Repeated | V_2023 | TIM | 2023-08-01 | grass | Panicum capillare | Witchgrass | 1 | 1 | 35.0 | 15.0 | 20.0 | NA |
| Repeated | V_2023 | TIM | 2023-08-11 | grass | Panicum capillare | Witchgrass | 1 | 1 | 55.0 | 12.0 | 43.0 | NA |
| Peak | V_2023 | TIM | 2023-09-11 | grass | Panicum capillare | Witchgrass | 1 | 2 | 62.5 | 39.0 | 23.5 | NA |
| Repeated | V_2023 | TIM | 2023-07-14 | grass | Setaria pumila | Yellow foxtail | 1 | 1 | 8.0 | 11.0 | -3.0 | NA |
| Repeated | V_2023 | TIM | 2023-07-21 | grass | Setaria pumila | Yellow foxtail | 3 | 4 | 30.5 | 12.7 | 17.8 | 7.7 |
| Repeated | V_2023 | TIM | 2023-07-27 | grass | Setaria pumila | Yellow foxtail | 2 | 2 | 42.5 | 15.5 | 27.0 | 7.0 |
| Repeated | V_2023 | TIM | 2023-08-01 | grass | Setaria pumila | Yellow foxtail | 1 | 1 | 55.0 | 16.0 | 39.0 | NA |
| Repeated | V_2023 | TIM | 2023-08-11 | grass | Setaria pumila | Yellow foxtail | 2 | 2 | 65.5 | 20.0 | 45.5 | 11.5 |
| Peak | V_2023 | TIM | 2023-09-11 | grass | Setaria pumila | Yellow foxtail | 3 | 4 | 89.0 | 24.0 | 65.0 | 49.1 |
| Peak | O2E_2024 | TIM | 2024-09-04 | grass | Setaria pumila | Yellow foxtail | 1 | 1 | 30.0 | 20.0 | 10.0 | NA |

Matched zone height differences for focal species in mowing systems (cm)

## Explore matched zone height differences

Plot focal species only where at least two repeated dates each have
pairs from at least two subplots within a mowing system and site-year.
This is an exploratory support rule, not a test or a criterion for
biological response. Show all available paired dates (including
single-subplot observations) in supported species figures, with
cultivation systems for context and RNO retained in peak tables only.
Points are labeled with contributing subplot counts. Do not connect
dates because the matched subsets can change; peak sampling remains
distinct. The in-row zone is not an untreated experimental control.
Comparisons across time are conditional on recorded dominance in both
zones and are not a longitudinal comparison of a fixed set of plants or
quadrats. Dashed lines indicate management dates.

``` r
zone_plot_taxa <- zone_height_support |>
  filter(stage == "Repeated", treatment %in% c("RIM", "TIM"),
         species %in% height_plot_taxa, n_dates_two_plots >= 2L) |>
  distinct(species) |> pull(species)
show_table(tibble(species = zone_plot_taxa),
           "Focal species meeting the exploratory matched-zone support rule")
```

| species                 |
|:------------------------|
| Ambrosia artemisiifolia |
| Setaria pumila          |
| Hibiscus trionum        |

Focal species meeting the exploratory matched-zone support rule

``` r
if (length(zone_plot_taxa) == 0L) {
  cat("No focal species meets the plotting support rule; retain the tables.")
}
for (taxon in zone_plot_taxa) {
  d <- zone_height_summary |>
    filter(species == taxon, treatment != "RNO")
  event_data <- seasonal_events |>
    semi_join(d |> distinct(site_year, treatment), by = c("site_year", "treatment"))
  p <- ggplot(d, aes(date, mean_difference_cm, color = treatment)) +
    geom_hline(yintercept = 0, color = "grey50", linewidth = 0.5) +
    geom_vline(data = event_data, aes(xintercept = management_date),
               linetype = "dashed", color = "grey65", linewidth = 0.5) +
    geom_errorbar(aes(ymin = mean_difference_cm - se_difference_cm,
                      ymax = mean_difference_cm + se_difference_cm),
                  width = 0.7, linewidth = 0.5, na.rm = TRUE) +
    geom_point(aes(shape = stage), size = 3) +
    geom_text(aes(label = paste0("n=", n_plots)), vjust = -0.9,
              size = 3, show.legend = FALSE) +
    facet_grid(treatment ~ site_year, scales = "free_x",
               labeller = labeller(site_year = experiment_labels)) +
    scale_color_manual(values = treatment_colors, guide = "none") +
    scale_shape_manual(values = c(Repeated = 16, Peak = 15), breaks = c("Repeated", "Peak")) +
    scale_x_date(date_breaks = "2 weeks", date_labels = "%b %d") +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.15))) +
    labs(x = "Assessment date", y = "In-row minus inter-row height (cm)",
         title = taxon, shape = "Assessment",
         caption = "Matched species and quadrat; subplot means ± SE. n = contributing subplots.\nDashed lines: management dates. No SE for single-subplot observations.") +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  print(p)
  export_fig(p, paste0("matched_zone_height_", gsub("[^a-z0-9]+", "_", tolower(taxon))), 13, 8)
}
```

![](repeated_weed_assessments_updated_files/figure-gfm/matched-zone-height-figures-1.png)<!-- -->![](repeated_weed_assessments_updated_files/figure-gfm/matched-zone-height-figures-2.png)<!-- -->![](repeated_weed_assessments_updated_files/figure-gfm/matched-zone-height-figures-3.png)<!-- -->

# Synthesis and agronomic interpretation

## Total weed cover

Mean inter-row cover declined following all seven paired TIC cultivation
events (approximately 0.7 to 30 percentage points). In contrast, mean
inter-row cover declined following four of seven TIM mowing events and
one of six RIM mowing events. These are descriptive event summaries, not
independent treatment replicates or tests of management efficacy.

In Field V (2023), mean TIM inter-row cover was approximately 69% before
the first mowing and 69% after the final mowing assessment. In both 2024
fields, RIM had low initial inter-row cover (approximately 2–3%) and
relatively low cover throughout the assessed period (approximately
2–13%). Peak inter-row cover was approximately 4% and 6% in RIM in O2
East and O2 West, respectively, compared with 26% in Field V. The low
initial cover in the rolled system is important: these observations do
not isolate the contribution of mowing from mulch suppression or other
differences between systems.

## Recorded functional group dominance

In 2023 TIM, grasses were recorded as dominant in two of eight inter-row
quadrat-zones before the first mowing and seven of eight after the final
mowing. Broadleaf dominance declined from eight of eight to two of
eight, while sedge dominance changed from three of eight to two of
eight. All eight zones had positive weed cover throughout these repeated
assessments. At peak sampling, grasses, broadleaves and sedges were
recorded as dominant in six, seven and one of eight zones, respectively.
These frequencies describe co-occurring recorded groups, not mutually
exclusive proportions of biomass.

The pronounced 2023 TIM pattern was not reproduced in both 2024 fields.
Broadleaves remained frequently recorded as dominant during mowing in
2024 TIM. In both 2024 RIM fields, grasses were not recorded as dominant
in the inter-row during repeated or peak assessments. Broadleaf
dominance was frequently recorded even where total cover was low. In
TIC, declining all-zone broadleaf dominance often accompanied a decline
in the number of vegetated zones. Thus, changes in recorded dominance
must be interpreted alongside total cover and the conditional
frequencies among vegetated zones.

## Recorded dominant species heights

Matched pre/post heights varied by species and management event and did
not show a uniform decrease following mowing. Within-date, same-species,
within-quadrat zone comparisons provided additional evidence of
developing height differences during management.

Flower-of-an-hour (*Hibiscus trionum*) provided the most consistent
example across the two 2024 TIM fields. Mean in-row minus inter-row
height changed from -3.9 and -5.0 cm before the first mowing to 11.4 and
18.1 cm after the second mowing in O2 East and O2 West, respectively.
Each of these initial and final repeated summaries included all four
subplots; the intermediate summaries included three or four subplots. At
peak, differences were less well supported in O2 East and more variable
in O2 West.

In 2023 TIM, yellow foxtail (*Setaria pumila*) and common ragweed
(*Ambrosia artemisiifolia*) also exhibited increasing observed zone
height differences during management, although subplot representation
was more limited at some dates. Yellow foxtail remained shorter in the
inter-row at peak among matched observations, whereas the ragweed
difference reversed. Similar developing zone differences occurred in
TIC, so the pattern is not unique to mowing. Witchgrass and yellow
nutsedge were retained in the seasonal height exploration, but neither
met the matched-zone plotting support rule. Yellow nutsedge recorded
inter-row height declined following all three 2023 TIM mowing events
among available pre/post pairs, with only one subplot contributing to
the third event.

## Interpretation and limitations

Together, the observations are consistent with restriction of vertical
weed growth during mowing without a consistent reduction in horizontal
weed cover. This pattern is not confined to grasses, but the data do not
establish differential control efficacy among functional groups,
selection for grasses, individual plant survival, or regrowth after
mowing. In-row zones are not untreated experimental controls, and zone
differences may also reflect crop competition, establishment conditions
or other management. Matched height subsets can change between dates and
omit species no longer recorded as dominant. Visually estimated cover
and conditional heights do not quantify species-specific biomass or seed
production. Sampling schedules and subplot representation vary among
systems; peak and repeated comparisons require comparable field
measurement and dominance recording criteria.

The agronomic objective is adequate weed suppression and soybean
productivity without tillage, rather than elimination of all weeds. The
repeated assessments provide supporting context, especially for the
contrasting rolled and tilled mowing systems, but the primary weed
biomass and soybean yield analyses remain the basis for evaluating
agronomic performance.

## Candidate supplementary material

Retain the full exploratory outputs and tables in the reproducible
analysis repository. For the manuscript, compare the **focused matched
inter-row cover-change figure** with the existing seasonal total cover
figure (including the separate peak endpoint) before selecting a
main-text figure. The focused figure avoids implying a continuous
response across unobserved dates, but still cannot isolate the effect of
management from concurrent crop and weed development. If the
interpretation of weed height is retained, consider a compact
matched-zone height figure with contributing subplot counts and
cultivation context. The functional group frequencies can be provided as
a supporting table or a compact figure including grasses, broadleaves
and sedges if seasonal dominance becomes an explicit manuscript result.
These are candidate presentations, not additional analyses. Confirm peak
sampling comparability before including combined repeated and peak
figures.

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
    ##  [1] generics_0.1.4     stringi_1.8.7      hms_1.1.4          digest_0.6.37     
    ##  [5] magrittr_2.0.4     evaluate_1.0.5     grid_4.5.2         timechange_0.3.0  
    ##  [9] RColorBrewer_1.1-3 fastmap_1.2.0      rprojroot_2.1.1    scales_1.4.0      
    ## [13] textshaping_1.0.4  cli_3.6.5          rlang_1.1.6        crayon_1.5.3      
    ## [17] bit64_4.6.0-1      withr_3.0.2        yaml_2.3.10        tools_4.5.2       
    ## [21] parallel_4.5.2     tzdb_0.5.0         vctrs_0.6.5        R6_2.6.1          
    ## [25] lifecycle_1.0.4    bit_4.6.0          vroom_1.6.6        ragg_1.5.0        
    ## [29] pkgconfig_2.0.3    pillar_1.11.1      gtable_0.3.6       glue_1.8.0        
    ## [33] systemfonts_1.3.1  xfun_0.61          tidyselect_1.2.1   rstudioapi_0.17.1 
    ## [37] knitr_1.50         farver_2.1.2       htmltools_0.5.8.1  rmarkdown_2.30    
    ## [41] labeling_0.4.3     compiler_4.5.2     S7_0.2.0
