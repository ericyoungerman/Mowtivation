Peak dominant weed species: exploratory analysis
================

- [Question and experimental design](#question-and-experimental-design)
- [Setup](#setup)
- [Import and validate](#import-and-validate)
- [Total weed cover](#total-weed-cover)
- [Frequency of recorded dominance](#frequency-of-recorded-dominance)
- [Functional groups](#functional-groups)
- [Focused exploration: TIM in 2023](#focused-exploration-tim-in-2023)
- [Dominant species height](#dominant-species-height)
- [Relationship between cover and
  biomass](#relationship-between-cover-and-biomass)
- [Interpretation and next steps](#interpretation-and-next-steps)
- [R session](#r-session)

# Question and experimental design

Which weeds were recorded as dominant at peak weed biomass sampling, and
do patterns differ by management system, site-year and zone? In
particular, were grasses frequently recorded as dominant in TIM in 2023?
Do visual cover and measured biomass show similar patterns?

The split-plot RCBD includes four blocks in each of three site-years,
with five management systems. Two quadrats per subplot and two zones per
quadrat are subsamples. The original randomized layout was reused in
separate field areas. Original assigned treatment labels are retained,
including the 2023 implementation deviation documented in the weed
biomass analysis.

This is a descriptive first pass, not a formal treatment test. Species
were recorded to characterize up to approximately half of total weed
cover. Non-recording does not imply absence. Recorded species cover is
not used to estimate abundance or absolute species cover. Frequencies
use all assessed zones, including weed-free zones; a second, conditional
denominator is supplied for functional groups to distinguish dominance
patterns from weed presence. No CLDs, significance tests or causal
claims are generated.

# Setup

``` r
library(tidyverse)
library(here)
library(WrensBookshelf)

treatment_levels <- c("RNO", "RIM", "RIC", "TIM", "TIC")
experiment_labels <- c(V_2023 = "2023 Field V",
                       O2E_2024 = "2024 Field O2 East",
                       O2W_2024 = "2024 Field O2 West")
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
| peak_weed_cover.rds     | 9e652386ea3ce8f9d7ac3f483b98dfbe |
| peak_dominant_weeds.rds | 5f11266c8ed4ab2153225eb26726c9d7 |
| combined_processed.rds  | 961d925f8e3687b4b7fdf68df99c66b8 |

Processed-data provenance

``` r
cover <- readRDS(paths[1]) |> standardize() |>
  mutate(zone = factor(zone, levels = names(zone_labels)))
species <- readRDS(paths[2]) |> standardize() |>
  mutate(zone = factor(zone, levels = names(zone_labels)),
         functional_group = factor(functional_group, levels = group_levels))
keys <- c("site_year", "block", "plot", "treatment")
biomass_cols <- c("weed_biomass_kg_ha", "inrow_weed_biomass_kg_ha", "interrow_weed_biomass_kg_ha")
biomass <- readRDS(paths[3]) |> standardize() |> select(all_of(c(keys, biomass_cols)))
plot_keys <- cover |> distinct(across(all_of(keys)))
stopifnot(nrow(cover) == 240L, nrow(species) == 257L,
          !anyDuplicated(cover$zone_id), !anyDuplicated(species[c("zone_id", "species")]),
          !anyNA(cover$weed_cover_pct), all(between(cover$weed_cover_pct, 0, 100)),
          !anyNA(cover[c(keys, "zone", "zone_id")]),
          !anyNA(species[c(keys, "zone", "zone_id", "species", "functional_group")]),
          all(species$zone_id %in% cover$zone_id),
          all(count(cover, site_year, block, treatment, zone)$n == 2L),
          all(count(cover, site_year, treatment, zone)$n == 8L),
          nrow(plot_keys) == 60L, nrow(biomass) == 60L,
          !anyDuplicated(biomass[keys]),
          nrow(anti_join(plot_keys, biomass, by = keys)) == 0L,
          nrow(anti_join(biomass, plot_keys, by = keys)) == 0L,
          all(vapply(biomass[biomass_cols], function(x) all(is.finite(x) & x >= 0), logical(1))))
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
| O2E_2024  | RNO       | inter_row |       4 |            4.3 |          3.9 |
| O2E_2024  | RIM       | in_row    |       4 |            0.0 |          0.0 |
| O2E_2024  | RIM       | inter_row |       4 |            4.2 |          2.3 |
| O2E_2024  | RIC       | in_row    |       4 |            0.8 |          0.8 |
| O2E_2024  | RIC       | inter_row |       4 |            0.8 |          0.6 |
| O2E_2024  | TIM       | in_row    |       4 |            3.7 |          1.3 |
| O2E_2024  | TIM       | inter_row |       4 |           18.1 |         11.3 |
| O2E_2024  | TIC       | in_row    |       4 |            7.1 |          6.0 |
| O2E_2024  | TIC       | inter_row |       4 |            6.6 |          6.1 |
| O2W_2024  | RNO       | in_row    |       4 |            1.9 |          1.9 |
| O2W_2024  | RNO       | inter_row |       4 |           10.9 |          6.5 |
| O2W_2024  | RIM       | in_row    |       4 |            1.4 |          1.2 |
| O2W_2024  | RIM       | inter_row |       4 |            5.6 |          4.0 |
| O2W_2024  | RIC       | in_row    |       4 |            3.4 |          2.5 |
| O2W_2024  | RIC       | inter_row |       4 |            7.9 |          7.4 |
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
| O2E_2024  | RNO       | inter_row |       8 |          4 |         50.0 |
| O2E_2024  | RIM       | in_row    |       8 |          0 |          0.0 |
| O2E_2024  | RIM       | inter_row |       8 |          6 |         75.0 |
| O2E_2024  | RIC       | in_row    |       8 |          2 |         25.0 |
| O2E_2024  | RIC       | inter_row |       8 |          2 |         25.0 |
| O2E_2024  | TIM       | in_row    |       8 |          7 |         87.5 |
| O2E_2024  | TIM       | inter_row |       8 |          6 |         75.0 |
| O2E_2024  | TIC       | in_row    |       8 |          4 |         50.0 |
| O2E_2024  | TIC       | inter_row |       8 |          3 |         37.5 |
| O2W_2024  | RNO       | in_row    |       8 |          1 |         12.5 |
| O2W_2024  | RNO       | inter_row |       8 |          6 |         75.0 |
| O2W_2024  | RIM       | in_row    |       8 |          2 |         25.0 |
| O2W_2024  | RIM       | inter_row |       8 |          6 |         75.0 |
| O2W_2024  | RIC       | in_row    |       8 |          4 |         50.0 |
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

``` r
p_cover <- ggplot(cover_summary, aes(treatment, mean_cover_pct, fill = treatment)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = pmax(0, mean_cover_pct - se_cover_pct),
                    ymax = mean_cover_pct + se_cover_pct), width = 0.16) +
  facet_grid(zone ~ site_year, labeller = labeller(zone = zone_labels, site_year = experiment_labels)) +
  scale_fill_manual(values = treatment_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Management system", y = "Weed cover (%)") +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
p_cover
```

![](dominant_weed_species_files/figure-gfm/cover-figure-1.png)<!-- -->

``` r
export_fig(p_cover, "weed_cover_by_site_year_zone", 11, 7)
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

``` r
# Display all recorded taxa; keep a consistent order across site-years.
 species_order <- rev(overall_species$species)
 p_species <- site_species |>
   mutate(species = factor(species, levels = species_order)) |>
   ggplot(aes(site_year, species, fill = frequency_pct)) +
   geom_tile(color = "white", linewidth = 0.3) +
   geom_text(aes(label = if_else(n_dominant > 0, sprintf("%.1f", frequency_pct), "")), size = 3) +
   scale_fill_gradient(low = "white", high = "#849F83", limits = c(0, 100), name = "Frequency (%)") +
   scale_x_discrete(labels = experiment_labels) +
   labs(x = NULL, y = NULL) +
   theme(axis.text.y = element_text(face = "italic", size = 11), axis.ticks = element_blank(),
         axis.line = element_blank(), axis.text.x = element_text(size = 11))
 p_species
```

![](dominant_weed_species_files/figure-gfm/species-heatmap-1.png)<!-- -->

``` r
 export_fig(p_species, "species_frequency_site_year", 10, 8)
```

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
| O2E_2024 | RNO | inter_row | 8 | 4 | grass | 1 | 12.5 | 25.0 |
| O2E_2024 | RIM | in_row | 8 | 0 | grass | 0 | 0.0 | NA |
| O2E_2024 | RIM | inter_row | 8 | 6 | grass | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | in_row | 8 | 2 | grass | 0 | 0.0 | 0.0 |
| O2E_2024 | RIC | inter_row | 8 | 2 | grass | 0 | 0.0 | 0.0 |
| O2E_2024 | TIM | in_row | 8 | 7 | grass | 1 | 12.5 | 14.3 |
| O2E_2024 | TIM | inter_row | 8 | 6 | grass | 3 | 37.5 | 50.0 |
| O2E_2024 | TIC | in_row | 8 | 4 | grass | 1 | 12.5 | 25.0 |
| O2E_2024 | TIC | inter_row | 8 | 3 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RNO | in_row | 8 | 1 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RNO | inter_row | 8 | 6 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | in_row | 8 | 2 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RIM | inter_row | 8 | 6 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | in_row | 8 | 4 | grass | 0 | 0.0 | 0.0 |
| O2W_2024 | RIC | inter_row | 8 | 4 | grass | 1 | 12.5 | 25.0 |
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
 p_grass <- group_freq |> filter(functional_group == "grass") |>
   ggplot(aes(treatment, frequency_pct, fill = treatment)) +
   geom_col(width = 0.7, color = "black", linewidth = 0.3) +
   geom_text(aes(label = paste0(n_dominant, "/", n_zones)), vjust = -0.4, size = 3.4) +
   facet_grid(zone ~ site_year, labeller = labeller(zone = zone_labels, site_year = experiment_labels)) +
   scale_fill_manual(values = treatment_colors, guide = "none") +
   scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 110), expand = expansion(mult = c(0, 0))) +
   labs(x = "Management system", y = "Grass dominance frequency (%)") +
   theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
 p_grass
```

![](dominant_weed_species_files/figure-gfm/grass-figure-1.png)<!-- -->

``` r
 export_fig(p_grass, "grass_dominance_by_site_year_zone", 11, 7)
```

``` r
 p_groups <- group_freq |>
   ggplot(aes(treatment, functional_group, fill = frequency_pct)) +
   geom_tile(color = "white") +
   geom_text(aes(label = paste0(n_dominant, "/", n_zones)), size = 3.2) +
   facet_grid(zone ~ site_year, labeller = labeller(zone = zone_labels, site_year = experiment_labels)) +
   scale_y_discrete(labels = group_labels) +
   scale_fill_gradient(low = "white", high = "#849F83", limits = c(0, 100), name = "Frequency (%)") +
   labs(x = "Management system", y = NULL) +
   theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), axis.ticks = element_blank())
 p_groups
```

![](dominant_weed_species_files/figure-gfm/all-groups-1.png)<!-- -->

``` r
 export_fig(p_groups, "functional_group_frequency", 12, 6)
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
 grass_like <- species |> filter(functional_group %in% c("grass", "sedge")) |>
   distinct(zone_id, site_year, treatment, zone) |> mutate(category = "grass_or_sedge")
 grass_like_freq <- frequency(grass_like, c("site_year", "treatment", "zone"), "category",
                              tibble(category = "grass_or_sedge"))
 show_table(grass_like_freq |> filter(site_year == "V_2023"), "Grass or sedge dominance, 2023 (union, not sum)")
```

| site_year | treatment | zone | n_zones | n_vegetated_zones | category | n_dominant | frequency_pct | conditional_pct |
|:---|:---|:---|---:|---:|:---|---:|---:|---:|
| V_2023 | RNO | in_row | 8 | 7 | grass_or_sedge | 3 | 37.5 | 42.9 |
| V_2023 | RNO | inter_row | 8 | 8 | grass_or_sedge | 4 | 50.0 | 50.0 |
| V_2023 | RIM | in_row | 8 | 7 | grass_or_sedge | 4 | 50.0 | 57.1 |
| V_2023 | RIM | inter_row | 8 | 7 | grass_or_sedge | 2 | 25.0 | 28.6 |
| V_2023 | RIC | in_row | 8 | 8 | grass_or_sedge | 1 | 12.5 | 12.5 |
| V_2023 | RIC | inter_row | 8 | 8 | grass_or_sedge | 0 | 0.0 | 0.0 |
| V_2023 | TIM | in_row | 8 | 8 | grass_or_sedge | 7 | 87.5 | 87.5 |
| V_2023 | TIM | inter_row | 8 | 8 | grass_or_sedge | 6 | 75.0 | 75.0 |
| V_2023 | TIC | in_row | 8 | 8 | grass_or_sedge | 5 | 62.5 | 62.5 |
| V_2023 | TIC | inter_row | 8 | 4 | grass_or_sedge | 3 | 37.5 | 75.0 |

Grass or sedge dominance, 2023 (union, not sum)

``` r
 export_table(grass_like_freq, "grass_or_sedge_frequency")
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
and observations; only visualize species represented by at least four
distinct plots across the study (an exploratory display rule, not a
statistical threshold).

``` r
 height_plots <- species |> filter(!is.na(species_height_cm)) |>
   group_by(across(all_of(c(keys, "zone", "species", "common_name")))) |>
   summarise(height_cm = mean(species_height_cm), n_heights = n(), .groups = "drop")
 height_summary <- height_plots |> group_by(site_year, treatment, zone, species, common_name) |>
   summarise(n_plots = n(), n_heights = sum(n_heights), mean_height_cm = mean(height_cm),
             se_height_cm = se(height_cm), .groups = "drop")
 export_table(height_summary, "conditional_species_height")
 height_eligible <- height_plots |> distinct(site_year, plot, species) |> count(species) |>
   filter(n >= 4) |> pull(species)
 show_table(height_summary |> filter(site_year == "V_2023", zone == "inter_row",
                                    species %in% height_eligible), "Conditional heights in the 2023 inter-row")
```

| site_year | treatment | zone | species | common_name | n_plots | n_heights | mean_height_cm | se_height_cm |
|:---|:---|:---|:---|:---|---:|---:|---:|---:|
| V_2023 | RNO | inter_row | Ambrosia artemisiifolia | Common ragweed | 3 | 4 | 71.7 | 6.0 |
| V_2023 | RNO | inter_row | Cyperus esculentus | Yellow nutsedge | 2 | 3 | 65.0 | 5.0 |
| V_2023 | RNO | inter_row | Lolium multiflorum | Annual ryegrass | 1 | 1 | 60.0 | NA |
| V_2023 | RNO | inter_row | Setaria pumila | Yellow foxtail | 1 | 1 | 60.0 | NA |
| V_2023 | RNO | inter_row | Taraxacum officinale | Common dandelion | 3 | 3 | 35.0 | 2.9 |
| V_2023 | RIM | inter_row | Ambrosia artemisiifolia | Common ragweed | 1 | 1 | 60.0 | NA |
| V_2023 | RIM | inter_row | Cirsium arvense | Canada thistle | 1 | 1 | 30.0 | NA |
| V_2023 | RIM | inter_row | Lolium multiflorum | Annual ryegrass | 2 | 2 | 40.0 | 5.0 |
| V_2023 | RIM | inter_row | Plantago major | Broadleaf plantain | 1 | 1 | 10.0 | NA |
| V_2023 | RIM | inter_row | Setaria pumila | Yellow foxtail | 1 | 1 | 65.0 | NA |
| V_2023 | RIM | inter_row | Taraxacum officinale | Common dandelion | 1 | 1 | 12.0 | NA |
| V_2023 | RIC | inter_row | Ambrosia artemisiifolia | Common ragweed | 3 | 5 | 62.5 | 6.3 |
| V_2023 | RIC | inter_row | Taraxacum officinale | Common dandelion | 1 | 1 | 45.0 | NA |
| V_2023 | TIM | inter_row | Ambrosia artemisiifolia | Common ragweed | 2 | 3 | 66.2 | 3.8 |
| V_2023 | TIM | inter_row | Cyperus esculentus | Yellow nutsedge | 1 | 1 | 55.0 | NA |
| V_2023 | TIM | inter_row | Panicum capillare | Witchgrass | 3 | 5 | 27.2 | 6.3 |
| V_2023 | TIM | inter_row | Persicaria maculosa | Ladysthumb | 1 | 2 | 20.0 | NA |
| V_2023 | TIM | inter_row | Plantago major | Broadleaf plantain | 4 | 4 | 11.0 | 0.6 |
| V_2023 | TIM | inter_row | Setaria pumila | Yellow foxtail | 3 | 5 | 19.3 | 4.1 |
| V_2023 | TIC | inter_row | Cyperus esculentus | Yellow nutsedge | 1 | 2 | 30.0 | NA |
| V_2023 | TIC | inter_row | Persicaria maculosa | Ladysthumb | 1 | 1 | 25.0 | NA |
| V_2023 | TIC | inter_row | Setaria pumila | Yellow foxtail | 1 | 1 | 60.0 | NA |

Conditional heights in the 2023 inter-row

``` r
 p_height <- height_plots |> filter(site_year == "V_2023", zone == "inter_row",
                                   species %in% height_eligible) |>
   ggplot(aes(treatment, height_cm, color = treatment)) +
   geom_point(position = position_jitter(width = 0.08, height = 0, seed = 123), size = 2) +
   facet_wrap(~ species, scales = "free_y") +
   scale_color_manual(values = treatment_colors, guide = "none") +
   labs(x = "Management system", y = "Dominant species height (cm)") +
   theme(strip.background = element_blank(), strip.text = element_text(face = "italic", size = 11))
 p_height
```

![](dominant_weed_species_files/figure-gfm/height-figure-1.png)<!-- -->

``` r
 export_fig(p_height, "conditional_height_2023_inter_row", 12, 8)
```

# Relationship between cover and biomass

Join the two-quadrat mean cover to the existing subplot-level biomass
values using site-year, block, plot and treatment. Biomass zone values
are expressed per hectare of the entire quadrat, not per hectare of the
zone. Compare zones separately; do not sum zone cover percentages or
assume equal zone areas. Correlations are descriptive and pooled across
treatments within site-year and zone; they do not account for the
split-plot design and are not tests.

``` r
 biomass_long <- biomass |> select(all_of(keys), inrow_weed_biomass_kg_ha, interrow_weed_biomass_kg_ha) |>
   pivot_longer(cols = ends_with("biomass_kg_ha"), names_to = "zone", values_to = "weed_biomass_kg_ha") |>
   mutate(zone = factor(recode(zone, inrow_weed_biomass_kg_ha = "in_row",
                               interrow_weed_biomass_kg_ha = "inter_row"), levels = names(zone_labels)))
 paired <- plot_cover |> inner_join(biomass_long, by = c(keys, "zone"), relationship = "one-to-one")
 stopifnot(nrow(paired) == 120L)
 safe_cor <- function(x, y, method) {
   if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) NA_real_ else cor(x, y, method = method)
 }
 correlations <- paired |> group_by(site_year, zone) |>
   summarise(n_plots = n(), pearson_r = safe_cor(weed_cover_pct, weed_biomass_kg_ha, "pearson"),
             spearman_rho = safe_cor(weed_cover_pct, weed_biomass_kg_ha, "spearman"), .groups = "drop")
 show_table(correlations, "Descriptive cover–biomass correlations", digits = 2)
```

| site_year | zone      | n_plots | pearson_r | spearman_rho |
|:----------|:----------|--------:|----------:|-------------:|
| V_2023    | in_row    |      20 |      0.56 |         0.64 |
| V_2023    | inter_row |      20 |      0.75 |         0.81 |
| O2E_2024  | in_row    |      20 |      0.97 |         0.94 |
| O2E_2024  | inter_row |      20 |      0.76 |         0.95 |
| O2W_2024  | in_row    |      20 |      0.25 |         0.86 |
| O2W_2024  | inter_row |      20 |      0.76 |         0.95 |

Descriptive cover–biomass correlations

``` r
 export_table(correlations, "cover_biomass_correlations")
 export_table(paired, "plot_cover_biomass_pairs")
```

``` r
 p_relationship <- ggplot(paired, aes(weed_cover_pct, weed_biomass_kg_ha, color = treatment)) +
   geom_point(size = 2.8, alpha = 0.85) +
   facet_grid(zone ~ site_year, labeller = labeller(zone = zone_labels, site_year = experiment_labels)) +
   scale_color_manual(values = treatment_colors) +
   labs(x = "Weed cover (%)", y = expression("Weed biomass (kg " * ha^{-1} * ")"), color = "Management system") +
   theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom")
 p_relationship
```

![](dominant_weed_species_files/figure-gfm/cover-biomass-figure-1.png)<!-- -->

``` r
 export_fig(p_relationship, "cover_biomass_relationship", 11, 7)
```

# Interpretation and next steps

Review the descriptive outputs before selecting manuscript tables or
figures. The cover–biomass relationship and dominance frequencies may
help contextualize site-year-dependent management performance, but do
not establish mediation or causal species shifts. If a formal comparison
is warranted later, use the subplot as the treatment-level unit and
respect the whole-plot termination structure. No new inferential
analyses are included here.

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
