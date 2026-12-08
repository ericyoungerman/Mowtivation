Total rolled mulch biomass at peak weed sampling
================

- [Question and experimental design](#question-and-experimental-design)
- [Setup](#setup)
- [Import and validate](#import-and-validate)
- [Describe the observations](#describe-the-observations)
- [Fit the primary model](#fit-the-primary-model)
- [Check assumptions and block
  variance](#check-assumptions-and-block-variance)
- [Tests and overall estimates](#tests-and-overall-estimates)
  - [Site-year estimates and Fisher’s
    LSD](#site-year-estimates-and-fishers-lsd)
- [Final figures: raw means ± SE](#final-figures-raw-means--se)
  - [Treatment means](#treatment-means)
  - [Site-year means](#site-year-means)
- [Results summary](#results-summary)
- [Appendix: supporting analyses](#appendix-supporting-analyses)
  - [Exploratory treatment patterns within
    site-years](#exploratory-treatment-patterns-within-site-years)
  - [In-row and inter-row mulch biomass (2024
    only)](#in-row-and-inter-row-mulch-biomass-2024-only)
  - [Interpretation notes](#interpretation-notes)
- [Appendix: sensitivity to residual
  variance](#appendix-sensitivity-to-residual-variance)
- [Appendix: sensitivity to original randomized
  assignments](#appendix-sensitivity-to-original-randomized-assignments)
- [Reproducibility](#reproducibility)
- [R session](#r-session)

# Question and experimental design

Does supplemental inter-row weed management affect the amount of cereal
rye mulch remaining at peak weed sampling? The primary planned
comparison is inter-row mowing (RIM) versus rolled rye with no
supplemental management (RNO). High-residue cultivation (RIC) versus RNO
is a secondary planned comparison.

Only the three rolled treatments have mulch measurements. Total mulch
biomass was measured in 2023 Field V, 2024 O2 East, and 2024 O2 West,
with four blocks per site-year. Each rolled subplot contributes one
observation (3 site-years × 4 blocks × 3 treatments = 36 subplots), with
subplots grouped within 12 rolled main plots. The response is
**remaining mulch biomass**, not a direct pre/post estimate of biomass
removed by an operation.

Four reciprocal RIC/RNO treatment swaps occurred within rolled whole
plots: two in Field V in 2023 and one in each 2024 field. The primary
analysis uses management as implemented. The eight affected plot records
are documented in `data/raw/treatment_deviations.csv`. Replication and
whole-plot membership are unchanged, but subplot assignments depart from
the original randomization. A separate sensitivity analysis restores the
original assignments.

# Setup

``` r
library(tidyverse)
library(here)
library(conflicted)
library(WrensBookshelf)
library(nlme)
library(lmerTest)
library(emmeans)

conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::select)
treatment_codes <- c("RNO", "RIM", "RIC", "TIM", "TIC")
treatment_colors <- setNames(
  WrensBookshelf::WB_brewer(name = "WhatWellBuild", n = 5, type = "discrete"),
  treatment_codes
)
rolled_colors <- treatment_colors[c("RNO", "RIM", "RIC")]
rolled_labels <- c("RNO" = "Rolled only", "RIM" = "Inter-row mowing",
                   "RIC" = "High-residue cultivation")
theme_set(theme_classic(base_size = 16))
emm_options(lmer.df = "satterthwaite")
show_table <- function(x, caption, digits = 1) {
  x <- as.data.frame(x)
  p_cols <- names(x)[names(x) %in% c("p.value", "Pr(>F)", "p_holm") |
                         grepl("^p_", names(x))]
  for (nm in p_cols) {
    x[[nm]] <- ifelse(is.na(x[[nm]]), NA_character_,
                      ifelse(x[[nm]] < 0.001, "<0.001", sprintf("%.3f", x[[nm]])))
  }
  knitr::kable(x, digits = digits, caption = caption)
}

experiment_labels <- c(
  V_2023 = "2023 – Field V",
  O2E_2024 = "2024 – Field O2 East",
  O2W_2024 = "2024 – Field O2 West"
)
tab_dir <- here("output", "tables", "mulch_biomass")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(here("figures", "mulch_biomass"), recursive = TRUE, showWarnings = FALSE)
```

# Import and validate

Read the standardized processed dataset directly from the Mowtivation
project. Mulch biomass is already in kg/ha, so no second conversion is
needed.

``` r
data_path <- here("data", "processed", "combined_processed.rds")
combined <- readRDS(data_path)

required <- c("site_year", "block", "treatment", "mulch_biomass_kg_ha",
              "inrow_mulch_biomass_kg_ha", "interrow_mulch_biomass_kg_ha")
missing_columns <- setdiff(required, names(combined))
if (length(missing_columns)) {
  stop("Missing processed-data columns: ", paste(missing_columns, collapse = ", "))
}

mulch <- combined |>
  filter(as.character(treatment) %in% c("RNO", "RIM", "RIC")) |>
  transmute(
    site_year = factor(as.character(site_year), levels = names(experiment_labels)),
    block = factor(block),
    treatment = factor(as.character(treatment), levels = c("RNO", "RIM", "RIC")),
    mulch_kg_ha = as.numeric(mulch_biomass_kg_ha)
  ) |>
  mutate(
    termination_method = factor("Roller-crimper", levels = c("Roller-crimper", "Moldboard plow")),
    block_id = interaction(site_year, block, drop = TRUE),
    main_plot_id = interaction(block_id, termination_method, drop = TRUE)
  )

stopifnot(nrow(mulch) == 36, !anyNA(mulch),
          all(mulch$mulch_kg_ha > 0),
          all(as.vector(table(mulch$site_year, mulch$treatment)) == 4),
          all(as.vector(table(mulch$site_year, mulch$block)) == 3))

stopifnot(n_distinct(mulch$block_id) == 12L,
          n_distinct(mulch$main_plot_id) == 12L)
show_table(mulch |> count(site_year, treatment), "Validated rolled mulch observations")
```

| site_year | treatment |   n |
|:----------|:----------|----:|
| V_2023    | RNO       |   4 |
| V_2023    | RIM       |   4 |
| V_2023    | RIC       |   4 |
| O2E_2024  | RNO       |   4 |
| O2E_2024  | RIM       |   4 |
| O2E_2024  | RIC       |   4 |
| O2W_2024  | RNO       |   4 |
| O2W_2024  | RIM       |   4 |
| O2W_2024  | RIC       |   4 |

Validated rolled mulch observations

``` r
show_table(tibble(input = "data/processed/combined_processed.rds",
                  MD5 = unname(tools::md5sum(data_path))),
           "Processed-data provenance")
```

| input                                 | MD5                              |
|:--------------------------------------|:---------------------------------|
| data/processed/combined_processed.rds | 47c3f8580412ddc012033b8fe3b4dc58 |

Processed-data provenance

``` r
stopifnot(all(count(mulch, site_year, block, treatment)$n == 1L))
```

# Describe the observations

The tables and figures below show **observed plot means ± standard
errors**. They are not model-adjusted estimates. With a balanced design,
each site-year contributes equally to the overall treatment means.

``` r
summary_by_site <- mulch |>
  group_by(site_year, treatment) |>
  summarise(n = n(), mean = mean(mulch_kg_ha),
            sd = sd(mulch_kg_ha), se = sd / sqrt(n), .groups = "drop")

summary_overall <- mulch |>
  group_by(treatment) |>
  summarise(n = n(), mean = mean(mulch_kg_ha),
            sd = sd(mulch_kg_ha), se = sd / sqrt(n), .groups = "drop")

# Average rolled subplots within each block before calculating site-year SE.
block_means <- mulch |>
  group_by(site_year, block_id) |>
  summarise(mulch_kg_ha = mean(mulch_kg_ha), .groups = "drop")
summary_site_year <- block_means |>
  group_by(site_year) |>
  summarise(n_blocks = n(), mean = mean(mulch_kg_ha),
            sd = sd(mulch_kg_ha), se = sd / sqrt(n_blocks), .groups = "drop")

show_table(summary_by_site, "Observed mulch biomass by site-year and treatment (kg/ha)")
```

| site_year | treatment |   n |   mean |     sd |    se |
|:----------|:----------|----:|-------:|-------:|------:|
| V_2023    | RNO       |   4 | 5798.0 | 1187.9 | 594.0 |
| V_2023    | RIM       |   4 | 5375.2 | 1239.7 | 619.8 |
| V_2023    | RIC       |   4 | 5911.5 | 1138.0 | 569.0 |
| O2E_2024  | RNO       |   4 | 6639.7 |  880.1 | 440.0 |
| O2E_2024  | RIM       |   4 | 5602.8 | 1060.0 | 530.0 |
| O2E_2024  | RIC       |   4 | 5875.7 |  913.0 | 456.5 |
| O2W_2024  | RNO       |   4 | 3401.0 | 1311.5 | 655.7 |
| O2W_2024  | RIM       |   4 | 3457.8 |  335.9 | 167.9 |
| O2W_2024  | RIC       |   4 | 4445.5 |  883.4 | 441.7 |

Observed mulch biomass by site-year and treatment (kg/ha)

``` r
show_table(summary_overall, "Observed mulch biomass by treatment (kg/ha)")
```

| treatment |   n |   mean |     sd |    se |
|:----------|----:|-------:|-------:|------:|
| RNO       |  12 | 5279.6 | 1766.0 | 509.8 |
| RIM       |  12 | 4811.9 | 1328.9 | 383.6 |
| RIC       |  12 | 5410.9 | 1141.0 | 329.4 |

Observed mulch biomass by treatment (kg/ha)

``` r
show_table(summary_site_year, "Observed mulch biomass by site-year, averaged within blocks (kg/ha)")
```

| site_year | n_blocks |   mean |    sd |    se |
|:----------|---------:|-------:|------:|------:|
| V_2023    |        4 | 5694.9 | 635.3 | 317.7 |
| O2E_2024  |        4 | 6039.4 | 516.4 | 258.2 |
| O2W_2024  |        4 | 3768.1 | 784.1 | 392.0 |

Observed mulch biomass by site-year, averaged within blocks (kg/ha)

``` r
readr::write_csv(summary_overall, file.path(tab_dir, "treatment_raw_means_se.csv"))
readr::write_csv(summary_by_site, file.path(tab_dir, "site_year_treatment_raw_means_se.csv"))
readr::write_csv(summary_site_year, file.path(tab_dir, "site_year_raw_means_se.csv"))
```

The across-site-year raw SE above includes between-site-year
variability. That SE is descriptive and should not be used to test
treatment differences. The original randomized treatment layout was
reused across three physically separate field areas, so independent
randomization across site-years cannot be assumed. The blocked model
below assumes that errors at corresponding positions across fields are
independent after accounting for the fitted effects, and that treatment
placement is not systematically associated with underlying field
gradients after accounting for the design. This limitation primarily
qualifies management-system inference and will be discussed with Matt
before manuscript finalization.

# Fit the primary model

Site-year and treatment are fixed effects, including their interaction;
`block_id` identifies blocks nested within site-years. All three sampled
subplots belong to the same rolled main plot in each block, so a
separate `main_plot_id` random intercept is redundant here. The Gaussian
model is fitted on the original kg/ha scale and evaluated using residual
diagnostics.

``` r
options(contrasts = c("contr.sum", "contr.poly"))
mulch_model <- lmerTest::lmer(
  mulch_kg_ha ~ site_year * treatment + (1 | block_id),
  data = mulch, REML = TRUE
)
```

# Check assumptions and block variance

Inspect the residual-versus-fitted plot for changing variance or
systematic patterns, and the Q-Q plot for substantial departures from
normality. Site-year residual spreads are also summarized. If serious
heterogeneity appears, revisit the residual variance structure before
drawing conclusions.

``` r
variance_table <- as.data.frame(lme4::VarCorr(mulch_model)) |>
  transmute(component = grp, variance = vcov, SD = sdcor)
show_table(variance_table, "Variance components (kg/ha scale)")
```

| component | variance |    SD |
|:----------|---------:|------:|
| block_id  | 109910.6 | 331.5 |
| Residual  | 955413.2 | 977.5 |

Variance components (kg/ha scale)

``` r
cat("Singular fit:", lme4::isSingular(mulch_model, tol = 1e-4), "\n")
```

    ## Singular fit: FALSE

``` r
diagnostics <- tibble(
  fitted = fitted(mulch_model),
  residual = resid(mulch_model),
  site_year = mulch$site_year
)

p_resid <- ggplot(diagnostics, aes(fitted, residual, color = site_year)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 2.5) +
  labs(x = "Fitted mulch biomass (kg/ha)", y = "Residual (kg/ha)", color = "Site-year") +
  theme_classic(base_size = 14)

p_qq <- ggplot(diagnostics, aes(sample = residual)) +
  stat_qq(size = 2) + stat_qq_line() +
  labs(x = "Theoretical quantiles", y = "Sample residual quantiles") +
  theme_classic(base_size = 14)

print(p_resid)
```

![](remaining_mulch_biomass_revised_files/figure-gfm/diagnostics-1.png)<!-- -->

``` r
print(p_qq)
```

![](remaining_mulch_biomass_revised_files/figure-gfm/diagnostics-2.png)<!-- -->

``` r
diagnostics |> group_by(site_year) |>
  summarise(residual_sd = sd(residual), .groups = "drop") |>
  knitr::kable(digits = 1)
```

| site_year | residual_sd |
|:----------|------------:|
| V_2023    |      1004.7 |
| O2E_2024  |       804.6 |
| O2W_2024  |       698.3 |

# Tests and overall estimates

``` r
anova_table <- anova(mulch_model, type = 3, ddf = "Satterthwaite") |>
  as.data.frame() |>
  tibble::rownames_to_column("Effect") |>
  select(Effect, NumDF, DenDF, `F value`, `Pr(>F)`)
show_table(anova_table, "Type III tests (Satterthwaite degrees of freedom)", digits = 4)
```

| Effect              | NumDF | DenDF | F value | Pr(\>F) |
|:--------------------|------:|------:|--------:|:--------|
| site_year           |     2 |     9 | 13.9904 | 0.002   |
| treatment           |     2 |    18 |  1.2449 | 0.312   |
| site_year:treatment |     4 |    18 |  0.8716 | 0.500   |

Type III tests (Satterthwaite degrees of freedom)

``` r
readr::write_csv(anova_table,
                 file.path(tab_dir, "primary_model_anova.csv"))
```

The main inferential question is **RIM − RNO** averaged equally over the
three site-years. We also report RIC − RNO. These prespecified
comparisons are reported with unadjusted pointwise 95% confidence
intervals and two-sided tests, consistent with the soybean yield
analysis. Because the omnibus treatment test was nonsignificant, they
are not protected Fisher’s LSD comparisons and should not be interpreted
as confirmatory post-hoc findings. A negative difference indicates less
remaining mulch than RNO. Comparisons are averaged equally across the
three site-years.

``` r
emm_treatment <- emmeans(mulch_model, ~ treatment, weights = "equal")
show_table(as.data.frame(confint(emm_treatment)),
           "Overall model-estimated treatment means (kg/ha)")
```

| treatment | emmean |  SE |   df | lower.CL | upper.CL |
|:----------|-------:|----:|-----:|---------:|---------:|
| RNO       | 5279.6 | 298 | 26.4 |   4667.6 |   5891.5 |
| RIM       | 4811.9 | 298 | 26.4 |   4200.0 |   5423.9 |
| RIC       | 5410.9 | 298 | 26.4 |   4798.9 |   6022.9 |

Overall model-estimated treatment means (kg/ha)

``` r
planned_vs_rno <- contrast(emm_treatment, method = "trt.vs.ctrl", ref = 1)
planned_results <- as.data.frame(summary(
  planned_vs_rno, infer = c(TRUE, TRUE), adjust = "none"
))
show_table(planned_results, "Planned comparisons versus RNO (unadjusted, pointwise 95% CIs)", digits = 3)
```

| contrast  | estimate |      SE |  df |  lower.CL | upper.CL | t.ratio | p.value |
|:----------|---------:|--------:|----:|----------:|---------:|--------:|:--------|
| RIM - RNO | -467.658 | 399.043 |  18 | -1306.017 |  370.700 |  -1.172 | 0.256   |
| RIC - RNO |  131.317 | 399.043 |  18 |  -707.042 |  969.675 |   0.329 | 0.746   |

Planned comparisons versus RNO (unadjusted, pointwise 95% CIs)

``` r
readr::write_csv(as.data.frame(confint(emm_treatment)),
                 file.path(tab_dir, "treatment_model_means.csv"))
readr::write_csv(planned_results,
                 file.path(tab_dir, "planned_comparisons_vs_rno.csv"))
```

## Site-year estimates and Fisher’s LSD

The site-year omnibus effect was significant, so we retain unadjusted
pairwise site-year comparisons (Fisher’s LSD-style). These compare
site-year averages across the rolled treatments, not treatment effects
within each site-year. Inference is limited to the observed site-years.

``` r
emm_site_year <- emmeans(mulch_model, ~ site_year, weights = "equal")
show_table(as.data.frame(confint(emm_site_year)),
           "Model-estimated site-year means (kg/ha)")
```

| site_year | emmean |    SE |  df | lower.CL | upper.CL |
|:----------|-------:|------:|----:|---------:|---------:|
| V_2023    | 5694.9 | 327.3 |   9 |   4954.6 |   6435.2 |
| O2E_2024  | 6039.4 | 327.3 |   9 |   5299.1 |   6779.7 |
| O2W_2024  | 3768.1 | 327.3 |   9 |   3027.8 |   4508.4 |

Model-estimated site-year means (kg/ha)

``` r
site_year_p <- anova_table[["Pr(>F)"]][anova_table$Effect == "site_year"]
stopifnot(length(site_year_p) == 1L)
if (site_year_p < 0.05) {
  site_year_pairs <- as.data.frame(summary(
    pairs(emm_site_year, adjust = "none"), infer = c(TRUE, TRUE)
  ))
  print(show_table(site_year_pairs, "Site-year Fisher's LSD comparisons", digits = 3))
  readr::write_csv(site_year_pairs,
                 file.path(tab_dir, "site_year_comparisons_fisher_lsd.csv"))
} else {
  cat("Site-year omnibus test not significant; no post-hoc comparisons.\n")
}
```

    ## 
    ## 
    ## Table: Site-year Fisher's LSD comparisons
    ## 
    ## |contrast            | estimate|      SE| df|  lower.CL| upper.CL| t.ratio|p.value |
    ## |:-------------------|--------:|-------:|--:|---------:|--------:|-------:|:-------|
    ## |V_2023 - O2E_2024   | -344.475| 462.808|  9| -1391.418|  702.468|  -0.744|0.476   |
    ## |V_2023 - O2W_2024   | 1926.792| 462.808|  9|   879.848| 2973.735|   4.163|0.002   |
    ## |O2E_2024 - O2W_2024 | 2271.267| 462.808|  9|  1224.323| 3318.210|   4.908|<0.001  |

``` r
readr::write_csv(as.data.frame(confint(emm_site_year)),
                 file.path(tab_dir, "site_year_model_means.csv"))
```

# Final figures: raw means ± SE

The overall treatment test is nonsignificant, so no exploratory Fisher’s
LSD post-hoc grouping or CLD letters are shown. The prespecified
comparisons against RNO above provide exploratory estimates for the
mowing and cultivation questions despite the nonsignificant omnibus
treatment test. Figure means and error bars are descriptive; statistical
inference uses the blocked mixed model.

## Treatment means

``` r
mulch_overall_fig <- ggplot(summary_overall, aes(treatment, mean, fill = treatment)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                width = 0.16, linewidth = 0.7) +
  scale_fill_manual(values = rolled_colors, guide = "none") +
  scale_x_discrete(labels = rolled_labels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = "Rolled rye treatment", y = "Remaining mulch biomass (kg/ha)") +
  theme(axis.text.x = element_text(size = 13))

mulch_overall_fig
```

![](remaining_mulch_biomass_revised_files/figure-gfm/overall-figure-1.png)<!-- -->

## Site-year means

The rolled treatments are averaged within each block before calculating
observed site-year means ± SE (four blocks per site-year). Lowercase
letters, when shown, come from model-based unadjusted site-year
comparisons.

``` r
site_year_plot_data <- summary_site_year
if (site_year_p < 0.05) {
  site_year_letters <- multcomp::cld(
    emm_site_year, adjust = "none", Letters = letters, reversed = TRUE
  ) |>
    as.data.frame() |>
    transmute(site_year, cld = gsub(" ", "", .group))
  site_year_plot_data <- site_year_plot_data |>
    left_join(site_year_letters, by = "site_year")
  readr::write_csv(site_year_letters,
                   file.path(tab_dir, "site_year_cld_unadjusted.csv"))
}

mulch_site_year_fig <- ggplot(site_year_plot_data, aes(site_year, mean)) +
  geom_col(width = 0.65, fill = "grey65", color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                width = 0.16, linewidth = 0.7) +
  scale_x_discrete(labels = experiment_labels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Site-year", y = "Remaining mulch biomass (kg/ha)")
if (site_year_p < 0.05) {
  mulch_site_year_fig <- mulch_site_year_fig +
    geom_text(aes(y = mean + se + 200, label = cld), size = 5)
}

mulch_site_year_fig
```

![](remaining_mulch_biomass_revised_files/figure-gfm/site-year-figure-1.png)<!-- -->

``` r
dir.create(here("figures", "mulch_biomass"), showWarnings = FALSE, recursive = TRUE)
ggsave(here("figures", "mulch_biomass", "treatment_raw_means.png"),
       mulch_overall_fig, width = 8, height = 6, dpi = 300, bg = "white")
ggsave(here("figures", "mulch_biomass", "site_year_raw_means.png"),
       mulch_site_year_fig, width = 9, height = 6, dpi = 300, bg = "white")
```

# Results summary

The site-year effect was significant (p = 0.002), but treatment (p =
0.312) and the treatment × site-year interaction (p = 0.5) were not
significant. The planned RIM–RNO contrast was -468 kg/ha (unadjusted
pointwise 95% CI: -1306 to 371 kg/ha; p = 0.256). This single
post-treatment sampling occasion does not directly quantify biomass lost
through mowing or cultivation.

# Appendix: supporting analyses

## Exploratory treatment patterns within site-years

The faceted plot helps visualize site-year-specific treatment patterns,
but is not the figure used to show the significant overall site-year
effect. No within-site-year treatment letters are displayed because the
interaction was nonsignificant and these were not the primary planned
comparisons.

``` r
mulch_site_treatment_fig <- ggplot(summary_by_site,
                                  aes(treatment, mean, fill = treatment)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                width = 0.16, linewidth = 0.7) +
  facet_wrap(~ site_year, nrow = 1,
             labeller = labeller(site_year = experiment_labels)) +
  scale_fill_manual(values = rolled_colors, guide = "none") +
  scale_x_discrete(labels = c("RNO", "RIM", "RIC")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = "Rolled rye treatment", y = "Remaining mulch biomass (kg/ha)") +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 14))
mulch_site_treatment_fig
```

![](remaining_mulch_biomass_revised_files/figure-gfm/exploratory-site-year-treatment-figure-1.png)<!-- -->

``` r
ggsave(here("figures", "mulch_biomass", "site_year_treatment_raw_means.png"),
       mulch_site_treatment_fig, width = 11, height = 6, dpi = 300, bg = "white")
```

## In-row and inter-row mulch biomass (2024 only)

In 2024, mulch was separated into in-row and inter-row components using
the same sampling and area-weighting approach as the weed biomass
measurements. The two components sum to total mulch biomass. The values
below therefore represent contributions to the plot-level kg/ha total,
not independent measurements of biomass density over each sampling zone.

This descriptive analysis asks whether differences among rolled
treatments are concentrated in the area directly managed by mowing or
cultivation. Both sampling zones belong to the same plot, so they should
not be treated as independent experimental replicates in any subsequent
statistical model.

``` r
mulch_zones_wide <- combined |>
  filter(as.character(site_year) %in% c("O2E_2024", "O2W_2024"),
         as.character(treatment) %in% c("RNO", "RIM", "RIC")) |>
  transmute(
    site_year = factor(as.character(site_year),
                       levels = c("O2E_2024", "O2W_2024")),
    block = factor(block),
    treatment = factor(as.character(treatment), levels = c("RNO", "RIM", "RIC")),
    in_row = as.numeric(inrow_mulch_biomass_kg_ha),
    inter_row = as.numeric(interrow_mulch_biomass_kg_ha),
    total = as.numeric(mulch_biomass_kg_ha)
  )

stopifnot(
  nrow(mulch_zones_wide) == 24L,
  !anyNA(mulch_zones_wide),
  all(as.vector(table(mulch_zones_wide$site_year,
                      mulch_zones_wide$treatment)) == 4L),
  isTRUE(all.equal(mulch_zones_wide$in_row + mulch_zones_wide$inter_row,
                   mulch_zones_wide$total, tolerance = 1e-7))
)

mulch_zones <- mulch_zones_wide |>
  select(site_year, block, treatment, in_row, inter_row) |>
  pivot_longer(c(in_row, inter_row),
               names_to = "sampling_zone", values_to = "mulch_kg_ha") |>
  mutate(sampling_zone = factor(sampling_zone,
                                levels = c("in_row", "inter_row"),
                                labels = c("In-row", "Inter-row")))

mulch_zone_summary <- mulch_zones |>
  group_by(site_year, sampling_zone, treatment) |>
  summarise(n = n(), mean = mean(mulch_kg_ha),
            sd = sd(mulch_kg_ha), se = sd / sqrt(n), .groups = "drop")

show_table(mulch_zone_summary,
           "2024 in-row and inter-row contributions to mulch biomass (kg/ha)")
```

| site_year | sampling_zone | treatment |   n |   mean |     sd |    se |
|:----------|:--------------|:----------|----:|-------:|-------:|------:|
| O2E_2024  | In-row        | RNO       |   4 | 1673.8 |  245.6 | 122.8 |
| O2E_2024  | In-row        | RIM       |   4 | 1176.6 |  169.3 |  84.6 |
| O2E_2024  | In-row        | RIC       |   4 | 1422.0 |  380.8 | 190.4 |
| O2E_2024  | Inter-row     | RNO       |   4 | 4965.9 |  834.8 | 417.4 |
| O2E_2024  | Inter-row     | RIM       |   4 | 4426.2 |  968.5 | 484.2 |
| O2E_2024  | Inter-row     | RIC       |   4 | 4453.7 |  557.9 | 279.0 |
| O2W_2024  | In-row        | RNO       |   4 |  840.9 |  320.0 | 160.0 |
| O2W_2024  | In-row        | RIM       |   4 |  846.7 |  159.4 |  79.7 |
| O2W_2024  | In-row        | RIC       |   4 |  985.9 |  431.7 | 215.8 |
| O2W_2024  | Inter-row     | RNO       |   4 | 2560.2 | 1311.7 | 655.8 |
| O2W_2024  | Inter-row     | RIM       |   4 | 2611.1 |  270.4 | 135.2 |
| O2W_2024  | Inter-row     | RIC       |   4 | 3459.6 |  512.9 | 256.4 |

2024 in-row and inter-row contributions to mulch biomass (kg/ha)

``` r
mulch_zone_fig <- ggplot(mulch_zone_summary,
                         aes(treatment, mean, fill = treatment)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                width = 0.16, linewidth = 0.7) +
  facet_grid(sampling_zone ~ site_year, scales = "free_y",
             labeller = labeller(site_year = experiment_labels)) +
  scale_fill_manual(values = rolled_colors, guide = "none") +
  scale_x_discrete(labels = c("RNO", "RIM", "RIC")) +
  scale_y_continuous(labels = scales::label_comma(),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Rolled rye treatment",
       y = "Contribution to remaining mulch biomass (kg/ha)") +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 13))
mulch_zone_fig
```

![](remaining_mulch_biomass_revised_files/figure-gfm/mulch-zone-figure-2024-1.png)<!-- -->

``` r
ggsave(here("figures", "mulch_biomass", "zone_2024_raw_means.png"),
       mulch_zone_fig, width = 11, height = 8, dpi = 300, bg = "white")
```

The error bars show raw plot-level means ± SE (four plots per treatment
within each site-year and sampling zone). No post-hoc comparisons are
made here. The free y-scales help compare treatments *within* a zone but
should not be used to judge the relative magnitudes of in-row and
inter-row contributions.

## Interpretation notes

Emphasize the site-year test and the nonsignificant treatment and
interaction tests. Report RIM − RNO and RIC − RNO as planned, unadjusted
comparisons, interpreted cautiously in light of the nonsignificant
omnibus treatment test. Biomass was sampled once after treatment, so
remaining mulch is not a direct measure of mulch loss. Raw SEs are
descriptive; planned contrasts use model-based uncertainty. The 2024
zone data are descriptive and do not provide independent treatment
tests.

# Appendix: sensitivity to residual variance

The primary model assumes a common residual variance. The residual plots
suggest somewhat different spreads among site-years and
lighter-than-normal tails, but do not establish a severe assumption
violation. As a sensitivity check, compare common and site-year-specific
residual variance using the same fixed effects and block intercept,
fitted with `nlme` by REML. The likelihood comparison addresses variance
structure, not residual normality. The primary model remains the
reference. Both sensitivity fits use the same engine and
degrees-of-freedom method.

``` r
variance_data <- mulch
contrasts(variance_data$treatment) <- NULL
contrasts(variance_data$site_year) <- NULL
variance_equal <- nlme::lme(
  mulch_kg_ha ~ site_year * treatment, random = ~ 1 | block_id,
  data = variance_data, method = "REML",
  contrasts = list(site_year = contr.sum(3), treatment = contr.sum(3)))
variance_by_year <- update(variance_equal,
  weights = nlme::varIdent(form = ~ 1 | site_year))
variance_comparison <- as.data.frame(anova(variance_equal, variance_by_year)) |>
  tibble::rownames_to_column("model")
show_table(variance_comparison, "Common versus site-year-specific residual variance (REML)", digits = 3)
```

| model | call | Model | df | AIC | BIC | logLik | Test | L.Ratio | p-value |
|:---|:---|---:|---:|---:|---:|---:|:---|---:|---:|
| variance_equal | lme.formula(fixed = mulch_kg_ha ~ site_year \* treatment, data = variance_data, random = ~1 \| block_id, method = “REML”, contrasts = list(site_year = contr.sum(3), treatment = contr.sum(3))) | 1 | 11 | 498.738 | 512.993 | -238.369 |  | NA | NA |
| variance_by_year | lme.formula(fixed = mulch_kg_ha ~ site_year \* treatment, data = variance_data, random = ~1 \| block_id, weights = nlme::varIdent(form = ~1 \| site_year), method = “REML”, contrasts = list(site_year = contr.sum(3), treatment = contr.sum(3))) | 2 | 13 | 501.032 | 517.878 | -237.516 | 1 vs 2 | 1.706 | 0.426 |

Common versus site-year-specific residual variance (REML)

``` r
ratios <- coef(variance_by_year$modelStruct$varStruct,
               unconstrained = FALSE, allCoef = TRUE)
show_table(tibble(site_year = names(ratios), residual_SD_ratio = unname(ratios)),
           "Relative residual SD by site-year", digits = 3)
```

| site_year | residual_SD_ratio |
|:----------|------------------:|
| V_2023    |             1.000 |
| O2E_2024  |             0.798 |
| O2W_2024  |             0.569 |

Relative residual SD by site-year

``` r
# Keep effect estimates, intervals and p-values, not just threshold decisions.
contrast_comparison <- function(reference, alternative) {
  cols <- function(x, label) {
    as.data.frame(summary(x, infer = c(TRUE, TRUE), adjust = "none")) |>
      select(contrast, estimate, SE, df, lower.CL, upper.CL, p.value) |>
      rename(p = p.value) |>
      rename_with(~ paste0(.x, "_", label), -contrast)
  }
  out <- left_join(cols(reference, "reference"), cols(alternative, "alternative"),
                   by = "contrast")
  stopifnot(!anyNA(out))
  out |> mutate(changed_decision = (p_reference < 0.05) != (p_alternative < 0.05))
}
planned_mulch <- function(model) {
  contrast(emmeans(model, ~ treatment, weights = "equal"),
           method = "trt.vs.ctrl", ref = 1)
}
site_mulch <- function(model) {
  pairs(emmeans(model, ~ site_year, weights = "equal"), adjust = "none")
}
```

``` r
variance_planned <- contrast_comparison(planned_mulch(variance_equal),
                                        planned_mulch(variance_by_year))
variance_site <- contrast_comparison(site_mulch(variance_equal),
                                     site_mulch(variance_by_year))
show_table(variance_planned, "Planned contrasts: common (reference) versus unequal residual variance", digits = 3)
```

| contrast | estimate_reference | SE_reference | df_reference | lower.CL_reference | upper.CL_reference | p_reference | estimate_alternative | SE_alternative | df_alternative | lower.CL_alternative | upper.CL_alternative | p_alternative | changed_decision |
|:---|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|:---|:---|
| RIM - RNO | -467.658 | 399.043 | 18 | -1306.017 | 370.701 | 0.256 | -467.658 | 381.641 | 18 | -1269.456 | 334.139 | 0.236 | FALSE |
| RIC - RNO | 131.317 | 399.043 | 18 | -707.042 | 969.676 | 0.746 | 131.317 | 381.641 | 18 | -670.481 | 933.114 | 0.735 | FALSE |

Planned contrasts: common (reference) versus unequal residual variance

``` r
show_table(variance_site, "Site-year contrasts: common (reference) versus unequal residual variance", digits = 3)
```

| contrast | estimate_reference | SE_reference | df_reference | lower.CL_reference | upper.CL_reference | p_reference | estimate_alternative | SE_alternative | df_alternative | lower.CL_alternative | upper.CL_alternative | p_alternative | changed_decision |
|:---|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|:---|:---|
| V_2023 - O2E_2024 | -344.475 | 462.807 | 9 | -1391.418 | 702.468 | 0.476 | -344.475 | 550.764 | 9 | -1590.390 | 901.440 | 0.547 | FALSE |
| V_2023 - O2W_2024 | 1926.792 | 462.807 | 9 | 879.849 | 2973.735 | 0.002 | 1926.792 | 518.012 | 9 | 754.968 | 3098.615 | 0.005 | FALSE |
| O2E_2024 - O2W_2024 | 2271.267 | 462.807 | 9 | 1224.324 | 3318.210 | \<0.001 | 2271.267 | 477.425 | 9 | 1191.255 | 3351.278 | 0.001 | FALSE |

Site-year contrasts: common (reference) versus unequal residual variance

``` r
variance_dir <- file.path(tab_dir, "variance_sensitivity")
dir.create(variance_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(variance_comparison, file.path(variance_dir, "model_comparison.csv"))
readr::write_csv(variance_planned, file.path(variance_dir, "planned_comparisons.csv"))
readr::write_csv(variance_site, file.path(variance_dir, "site_year_comparisons.csv"))
```

The alternative variance model changed 0 of the two planned treatment
decisions and 0 of the three site-year pairwise decisions at the nominal
0.05 threshold. These are sensitivity comparisons, not additional
confirmatory tests. Review the likelihood comparison, estimates and
intervals before drawing conclusions.

# Appendix: sensitivity to original randomized assignments

Restore all eight original subplot labels in a separate dataset. The
response, block membership, and primary model specification are
unchanged. This compares implemented and originally assigned management,
not the earlier partially corrected dataset. The 2024 zone summaries
remain descriptive and are not subjected to additional tests.

``` r
dev <- readr::read_csv(here("data", "raw", "treatment_deviations.csv"),
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE)
ids <- combined |>
  filter(as.character(treatment) %in% c("RNO", "RIM", "RIC")) |>
  transmute(site_year = as.character(site_year), block = as.character(block),
            plot = as.character(plot), treatment = as.character(treatment),
            mulch_kg_ha = as.numeric(mulch_biomass_kg_ha))
stopifnot(nrow(dev) == 8L, !anyDuplicated(dev[c("site_year", "plot")]),
          !anyDuplicated(ids[c("site_year", "plot")]),
          nrow(anti_join(dev, ids, by = c("site_year", "plot"))) == 0L)
assigned_ids <- ids |> left_join(dev, by = c("site_year", "plot"))
affected <- !is.na(assigned_ids$treatment_assigned)
stopifnot(sum(affected) == 8L,
          all(assigned_ids$treatment[affected] == assigned_ids$treatment_implemented[affected]),
          all(assigned_ids$treatment_assigned[affected] %in% c("RIC", "RNO")),
          all(assigned_ids$treatment[affected] %in% c("RIC", "RNO")),
          all(assigned_ids$treatment_assigned[affected] != assigned_ids$treatment[affected]),
          identical(as.character(mulch$site_year), ids$site_year),
          identical(as.character(mulch$block), ids$block),
          identical(as.character(mulch$treatment), ids$treatment),
          identical(mulch$mulch_kg_ha, ids$mulch_kg_ha))
assigned_mulch <- mulch |>
  mutate(treatment = factor(coalesce(assigned_ids$treatment_assigned, ids$treatment),
                            levels = levels(mulch$treatment)))
stopifnot(!anyNA(assigned_mulch),
          all(count(assigned_mulch, site_year, block, treatment)$n == 1L),
          identical(assigned_mulch$block_id, mulch$block_id),
          identical(assigned_mulch$main_plot_id, mulch$main_plot_id))
show_table(assigned_ids |> filter(!is.na(treatment_assigned)), "Verified treatment deviations")
```

| site_year | block | plot | treatment | mulch_kg_ha | treatment_assigned | treatment_implemented | reason |
|:---|:---|:---|:---|---:|:---|:---|:---|
| V_2023 | 1 | 104 | RNO | 4820.6 | RIC | RNO | High-residue cultivation applied to plot 105 instead of 104 |
| V_2023 | 1 | 105 | RIC | 6132.8 | RNO | RIC | High-residue cultivation applied to plot 105 instead of 104 |
| V_2023 | 4 | 401 | RIC | 5233.7 | RNO | RIC | High-residue cultivation applied to plot 401 instead of 402 |
| V_2023 | 4 | 402 | RNO | 4720.9 | RIC | RNO | High-residue cultivation applied to plot 401 instead of 402 |
| O2W_2024 | 4 | 401 | RNO | 2188.6 | RIC | RNO | High-residue cultivation applied to plot 402 instead of 401 |
| O2W_2024 | 4 | 402 | RIC | 3195.3 | RNO | RIC | High-residue cultivation applied to plot 402 instead of 401 |
| O2E_2024 | 4 | 401 | RNO | 6145.7 | RIC | RNO | High-residue cultivation applied to plot 402 instead of 401 |
| O2E_2024 | 4 | 402 | RIC | 6319.2 | RNO | RIC | High-residue cultivation applied to plot 402 instead of 401 |

Verified treatment deviations

``` r
assigned_model <- update(mulch_model, data = assigned_mulch)
print(lme4::VarCorr(assigned_model))
```

    ##  Groups   Name        Std.Dev.
    ##  block_id (Intercept) 329.71  
    ##  Residual             979.29

``` r
cat("As-assigned model singular:", lme4::isSingular(assigned_model), "\n")
```

    ## As-assigned model singular: FALSE

``` r
assigned_messages <- assigned_model@optinfo$conv$lme4$messages
if (length(assigned_messages)) print(assigned_messages)
assigned_anova <- anova(assigned_model, type = 3, ddf = "Satterthwaite") |>
  as.data.frame() |> tibble::rownames_to_column("Effect")
assignment_anova <- anova_table |>
  transmute(Effect, implemented_F = `F value`, p_implemented = `Pr(>F)`) |>
  left_join(assigned_anova |>
    transmute(Effect, assigned_F = `F value`, p_assigned = `Pr(>F)`), by = "Effect") |>
  mutate(changed_decision = (p_implemented < 0.05) != (p_assigned < 0.05))
show_table(assignment_anova, "Omnibus tests by assignment", digits = 3)
```

| Effect | implemented_F | p_implemented | assigned_F | p_assigned | changed_decision |
|:---|---:|:---|---:|:---|:---|
| site_year | 13.990 | 0.002 | 13.990 | 0.002 | FALSE |
| treatment | 1.245 | 0.312 | 1.614 | 0.227 | FALSE |
| site_year:treatment | 0.872 | 0.500 | 0.665 | 0.625 | FALSE |

Omnibus tests by assignment

``` r
assignment_planned <- contrast_comparison(planned_vs_rno, planned_mulch(assigned_model))
assignment_site <- contrast_comparison(site_mulch(mulch_model), site_mulch(assigned_model))
show_table(assignment_planned, "Planned contrasts: implemented (reference) versus assigned", digits = 3)
```

| contrast | estimate_reference | SE_reference | df_reference | lower.CL_reference | upper.CL_reference | p_reference | estimate_alternative | SE_alternative | df_alternative | lower.CL_alternative | upper.CL_alternative | p_alternative | changed_decision |
|:---|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|:---|:---|
| RIM - RNO | -467.658 | 399.043 | 18 | -1306.017 | 370.700 | 0.256 | -718.092 | 399.795 | 18 | -1558.030 | 121.846 | 0.089 | FALSE |
| RIC - RNO | 131.317 | 399.043 | 18 | -707.042 | 969.675 | 0.746 | -369.550 | 399.795 | 18 | -1209.488 | 470.388 | 0.368 | FALSE |

Planned contrasts: implemented (reference) versus assigned

``` r
show_table(assignment_site, "Site-year contrasts: implemented (reference) versus assigned", digits = 3)
```

| contrast | estimate_reference | SE_reference | df_reference | lower.CL_reference | upper.CL_reference | p_reference | estimate_alternative | SE_alternative | df_alternative | lower.CL_alternative | upper.CL_alternative | p_alternative | changed_decision |
|:---|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|:---|:---|
| V_2023 - O2E_2024 | -344.475 | 462.808 | 9 | -1391.418 | 702.468 | 0.476 | -344.475 | 462.808 | 9 | -1391.418 | 702.468 | 0.476 | FALSE |
| V_2023 - O2W_2024 | 1926.792 | 462.808 | 9 | 879.848 | 2973.735 | 0.002 | 1926.792 | 462.808 | 9 | 879.848 | 2973.735 | 0.002 | FALSE |
| O2E_2024 - O2W_2024 | 2271.267 | 462.808 | 9 | 1224.323 | 3318.210 | \<0.001 | 2271.267 | 462.808 | 9 | 1224.323 | 3318.210 | \<0.001 | FALSE |

Site-year contrasts: implemented (reference) versus assigned

``` r
sens_dir <- file.path(tab_dir, "assignment_sensitivity")
dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(assignment_anova, file.path(sens_dir, "omnibus_tests.csv"))
readr::write_csv(assignment_planned, file.path(sens_dir, "planned_comparisons.csv"))
readr::write_csv(assignment_site, file.path(sens_dir, "site_year_comparisons.csv"))
```

There were 0 changed omnibus decisions, 0 changed planned treatment
decisions, and 0 changed site-year pairwise decisions. The comparisons
use unadjusted pointwise intervals and nominal 0.05 thresholds.
Unchanged decisions do not demonstrate equivalent effects. The primary
dataset and manuscript outputs are not overwritten by either sensitivity
analysis.

``` r
old_par <- par(mfrow = c(1, 2))
plot(fitted(assigned_model), resid(assigned_model),
     xlab = "Fitted mulch biomass (kg/ha)", ylab = "Residual (kg/ha)",
     main = "As assigned: residuals vs fitted")
abline(h = 0, lty = 2)
qqnorm(resid(assigned_model), main = "As assigned: normal Q-Q")
qqline(resid(assigned_model))
```

![](remaining_mulch_biomass_revised_files/figure-gfm/assignment-diagnostics-1.png)<!-- -->

``` r
par(old_par)
```

# Reproducibility

The processed-data MD5 identifies the input used for this run. The
deviation log is used only to reconstruct original assignments for
sensitivity analysis. The additional residual variance check requires
`nlme`. Existing figure and primary table filenames are retained;
sensitivity tables are exported separately.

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
    ##  [1] emmeans_1.11.2-8     lmerTest_3.1-3       lme4_1.1-37         
    ##  [4] Matrix_1.7-4         nlme_3.1-168         WrensBookshelf_0.1.0
    ##  [7] conflicted_1.2.0     here_1.0.2           lubridate_1.9.4     
    ## [10] forcats_1.0.1        stringr_1.5.2        dplyr_1.1.4         
    ## [13] purrr_1.1.0          readr_2.1.5          tidyr_1.3.1         
    ## [16] tibble_3.3.0         ggplot2_4.0.0        tidyverse_2.0.0     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gtable_0.3.6        xfun_0.61           lattice_0.22-7     
    ##  [4] tzdb_0.5.0          numDeriv_2016.8-1.1 vctrs_0.6.5        
    ##  [7] tools_4.5.2         Rdpack_2.6.4        generics_0.1.4     
    ## [10] parallel_4.5.2      sandwich_3.1-1      pkgconfig_2.0.3    
    ## [13] RColorBrewer_1.1-3  S7_0.2.0            lifecycle_1.0.4    
    ## [16] compiler_4.5.2      farver_2.1.2        textshaping_1.0.4  
    ## [19] codetools_0.2-20    htmltools_0.5.8.1   yaml_2.3.10        
    ## [22] crayon_1.5.3        pillar_1.11.1       nloptr_2.2.1       
    ## [25] MASS_7.3-65         cachem_1.1.0        reformulas_0.4.4   
    ## [28] boot_1.3-32         multcomp_1.4-29     tidyselect_1.2.1   
    ## [31] digest_0.6.37       mvtnorm_1.3-3       stringi_1.8.7      
    ## [34] labeling_0.4.3      splines_4.5.2       rprojroot_2.1.1    
    ## [37] fastmap_1.2.0       grid_4.5.2          cli_3.6.5          
    ## [40] magrittr_2.0.4      survival_3.8-3      TH.data_1.1-4      
    ## [43] withr_3.0.2         scales_1.4.0        bit64_4.6.0-1      
    ## [46] timechange_0.3.0    estimability_1.5.1  rmarkdown_2.30     
    ## [49] bit_4.6.0           ragg_1.5.0          zoo_1.8-14         
    ## [52] hms_1.1.4           memoise_2.0.1       coda_0.19-4.1      
    ## [55] evaluate_1.0.5      knitr_1.50          rbibutils_2.3      
    ## [58] rlang_1.1.6         Rcpp_1.1.0          xtable_1.8-4       
    ## [61] glue_1.8.0          vroom_1.6.6         rstudioapi_0.17.1  
    ## [64] minqa_1.2.8         R6_2.6.1            systemfonts_1.3.1  
    ## [67] multcompView_0.1-10
