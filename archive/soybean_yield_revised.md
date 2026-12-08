Soybean yield
================

- [Question and experimental design](#question-and-experimental-design)
- [Setup](#setup)
- [Data preparation](#data-preparation)
- [Observed yield summaries](#observed-yield-summaries)
  - [Observed management-system means and SE for manuscript Table
    2](#observed-management-system-means-and-se-for-manuscript-table-2)
  - [Internal reference: subplot yield by management system and
    site-year](#internal-reference-subplot-yield-by-management-system-and-site-year)
- [Primary model](#primary-model)
- [Model diagnostics and variance
  components](#model-diagnostics-and-variance-components)
- [Tests and overall estimates](#tests-and-overall-estimates)
- [Estimated means and planned
  comparisons](#estimated-means-and-planned-comparisons)
  - [Internal reference: observed yield by
    site-year](#internal-reference-observed-yield-by-site-year)
  - [Internal reference: observed soybean yield by management
    system](#internal-reference-observed-soybean-yield-by-management-system)
- [Yield estimates in bushels per
  acre](#yield-estimates-in-bushels-per-acre)
- [Results summary](#results-summary)
- [Interpretation notes](#interpretation-notes)
- [Appendix: sensitivity to the singular block
  effect](#appendix-sensitivity-to-the-singular-block-effect)
- [Appendix: exploratory noninferiority and
  equivalence](#appendix-exploratory-noninferiority-and-equivalence)
  - [Candidate supplementary table: exploratory noninferiority and
    equivalence](#candidate-supplementary-table-exploratory-noninferiority-and-equivalence)
  - [Secondary treatment comparisons against tilled
    cultivation](#secondary-treatment-comparisons-against-tilled-cultivation)
- [Appendix: sensitivity to original randomized
  assignments](#appendix-sensitivity-to-original-randomized-assignments)
  - [Conventional yield tests by
    assignment](#conventional-yield-tests-by-assignment)
  - [Noninferiority and equivalence by
    assignment](#noninferiority-and-equivalence-by-assignment)
  - [Secondary equivalence comparisons against TIC by
    assignment](#secondary-equivalence-comparisons-against-tic-by-assignment)
- [R session](#r-session)

# Question and experimental design

Did soybean yield differ among the five weed-management treatments, and
was yield different between roller-crimped cereal rye and tilled
systems? Did treatment differences vary among site-years?

The study used a split-plot randomized complete block design. Rye
termination system (rolled or tilled) was randomized to whole plots
within blocks, and weed-control treatments were assigned to subplots
within each system. There were three rolled treatments (no supplemental
control, inter-row mowing, and high-residue cultivation) and two tilled
treatments (inter-row mowing and cultivation). The trial includes three
site-years: 2023 Field V, 2024 O2 East, and 2024 O2 West.

The primary analysis includes all site-years. Site-year is fixed because
these three specific experiments are of interest; blocks and main plots
are random. The five-level treatment factor is used because the design
is not a complete system-by-weed-control factorial. Consequently, a
rolled-versus-tilled contrast averages over *different* weed-control
treatment sets and should be interpreted as a comparison of the tested
management packages, not a pure termination-method effect.

Four reciprocal RIC/RNO treatment swaps occurred within rolled whole
plots: two in Field V in 2023 and one in each 2024 field. The primary
analysis uses management as implemented. The eight affected plot records
are documented in `data/raw/treatment_deviations.csv`. Replication and
whole-plot assignments are unchanged, but subplot assignments depart
from the original randomization. A separate sensitivity analysis
restores the original randomized assignments.

Statistical inference remains provisional pending review of the reused
randomized experimental layout with Matt. The primary model and
contrasts are retained unchanged for this revision.

# Setup

``` r
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.1.4     ✔ readr     2.1.5
    ## ✔ forcats   1.0.1     ✔ stringr   1.5.2
    ## ✔ ggplot2   4.0.0     ✔ tibble    3.3.0
    ## ✔ lubridate 1.9.4     ✔ tidyr     1.3.1
    ## ✔ purrr     1.1.0     
    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(lmerTest)
```

    ## Loading required package: lme4
    ## Loading required package: Matrix
    ## 
    ## Attaching package: 'Matrix'
    ## 
    ## The following objects are masked from 'package:tidyr':
    ## 
    ##     expand, pack, unpack
    ## 
    ## 
    ## Attaching package: 'lmerTest'
    ## 
    ## The following object is masked from 'package:lme4':
    ## 
    ##     lmer
    ## 
    ## The following object is masked from 'package:stats':
    ## 
    ##     step

``` r
library(emmeans)
```

    ## Welcome to emmeans.
    ## Caution: You lose important information if you filter this package's results.
    ## See '? untidy'

``` r
library(here)
```

    ## here() starts at /Users/ey239/Github/Mowtivation

``` r
library(WrensBookshelf)

options(contrasts = c("contr.sum", "contr.poly"))

trt_levels <- c("Rolled, no control", "Rolled, mowing",
                "Rolled, high-residue cultivation", "Tilled, mowing",
                "Tilled, cultivation")
trt_labels <- c("Rolled,\nno control", "Rolled,\nmowing",
                "Rolled,\nhigh-residue cultivation", "Tilled,\nmowing",
                "Tilled,\ncultivation")
treatment_codes <- c("RNO", "RIM", "RIC", "TIM", "TIC")
experiment_labels <- c(
  V_2023 = "2023 Field V",
  O2E_2024 = "2024 Field O2 East",
  O2W_2024 = "2024 Field O2 West"
)
# Treatment colors match the other Mowtivation analyses.
treatment_colors <- setNames(
  WrensBookshelf::WB_brewer(name = "WhatWellBuild", n = 5,
                            type = "discrete"), treatment_codes
)
fill_cols <- setNames(unname(treatment_colors), trt_levels)
yield_axis_label <- expression("Soybean yield (kg " * ha^{-1} * ", 13% moisture)")
theme_set(theme_classic(base_size = 16))
emm_options(lmer.df = "satterthwaite")
# Format displayed p-values only; CSV exports retain numeric precision.
fmt_p <- function(x) {
  ifelse(is.na(x), NA_character_,
         ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
}
show_table <- function(x, caption, digits = 1) {
  x <- as.data.frame(x)
  p_columns <- names(x)[grepl("^p[._]|[._]p$", names(x)) |
                          startsWith(names(x), "Pr(")]
  x[p_columns] <- lapply(x[p_columns], fmt_p)
  knitr::kable(x, digits = digits, caption = caption)
}
hypothesis_comparisons <- list(
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0)
)
package_comparisons <- list(
  "Rolled minus tilled packages" = c(1/3, 1/3, 1/3, -1/2, -1/2),
  "Rolled mowing minus tilled mowing" = c(0, 1, 0, -1, 0)
)
kg_ha_per_bu_ac <- 67.2511  # Soybean: 60 lb/bu, for reporting conversions.

fig_dir <- here("figures", "soybean_yield")
tab_dir <- here("output", "tables", "soybean_yield")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
```

# Data preparation

Read the standardized dataset created by `data_prep.Rmd`, as in the
other Mowtivation analyses. Grain yield (`bean_yield_adj_kg_ha`) is
already converted to kg/ha at 13% moisture. **Do not repeat raw import,
harvested-area conversion, or moisture adjustment in this Rmd.** Check
the input’s identity, columns, factor levels, and experimental
replication before fitting the model.

``` r
processed_file <- here("data", "processed", "combined_processed.rds")
processed_data <- readRDS(processed_file)

show_table(
  tibble(input = "data/processed/combined_processed.rds",
         MD5 = unname(tools::md5sum(processed_file))),
  "Processed-data provenance"
)
```

| input                                 | MD5                              |
|:--------------------------------------|:---------------------------------|
| data/processed/combined_processed.rds | 47c3f8580412ddc012033b8fe3b4dc58 |

Processed-data provenance

``` r
required <- c("site_year", "block", "treatment", "bean_yield_adj_kg_ha")
missing_columns <- setdiff(required, names(processed_data))
if (length(missing_columns)) {
  stop("Missing processed-data columns: ", paste(missing_columns, collapse = ", "),
       ". Confirm names and yield units in data_prep.Rmd before proceeding.")
}

plot_data <- processed_data |>
  select(all_of(required)) |>
  mutate(across(c(site_year, block, treatment), as.character))

if (anyNA(plot_data) ||
    any(vapply(plot_data[c("site_year", "block", "treatment")],
               function(x) any(trimws(x) == ""), logical(1)))) {
  stop("Missing values or blank identifiers; inspect data_prep.Rmd output.")
}
if (!is.numeric(plot_data$bean_yield_adj_kg_ha) ||
    any(!is.finite(plot_data$bean_yield_adj_kg_ha)) ||
    any(plot_data$bean_yield_adj_kg_ha < 0)) {
  stop("Processed soybean yield must be finite, nonnegative numeric kg/ha values.")
}
if (!setequal(unique(plot_data$site_year), names(experiment_labels)) ||
    !setequal(unique(plot_data$treatment), treatment_codes)) {
  stop("Site-year or treatment identifiers differ from the Mowtivation design.")
}

replication_check <- plot_data |> count(site_year, block, treatment)
block_check <- replication_check |> count(site_year, block, name = "n_treatments")
experiment_check <- block_check |> count(site_year, name = "n_blocks")
if (any(replication_check$n != 1L) || any(block_check$n_treatments != 5L) ||
    any(experiment_check$n_blocks != 4L)) {
  stop("Expected one yield value per subplot, five treatments per block, and four blocks per site-year.")
}

yield_dat <- plot_data |>
  mutate(
    site_year = factor(site_year, levels = names(experiment_labels)),
    block = factor(block),
    weed_trt = factor(trt_levels[match(treatment, treatment_codes)],
                      levels = trt_levels),
    termination_method = factor(
      if_else(treatment %in% c("RNO", "RIM", "RIC"),
              "Roller-crimper", "Moldboard plow"),
      levels = c("Roller-crimper", "Moldboard plow")
    ),
    block_id = interaction(site_year, block, drop = TRUE),
    main_plot_id = interaction(block_id, termination_method, drop = TRUE),
    yield_kg_ha = bean_yield_adj_kg_ha
  )

# Check the number of observations and randomization units.
show_table(yield_dat |>
  group_by(site_year) |>
  summarise(n_subplots = n(), n_main_plots = n_distinct(main_plot_id),
            yield_min = min(yield_kg_ha), yield_max = max(yield_kg_ha),
            .groups = "drop"),
  "Validated soybean yield records and range (kg/ha)")
```

| site_year | n_subplots | n_main_plots | yield_min | yield_max |
|:----------|-----------:|-------------:|----------:|----------:|
| V_2023    |         20 |            8 |    3109.8 |    5171.1 |
| O2E_2024  |         20 |            8 |    3753.6 |    5502.2 |
| O2W_2024  |         20 |            8 |    4024.9 |    5954.5 |

Validated soybean yield records and range (kg/ha)

# Observed yield summaries

``` r
raw_summary <- yield_dat |>
  group_by(site_year, weed_trt) |>
  summarise(n = n(), raw_mean = mean(yield_kg_ha),
            raw_sd = sd(yield_kg_ha), .groups = "drop")
show_table(raw_summary, "Observed soybean yield: mean and SD (kg/ha)", digits = 1)
```

| site_year | weed_trt                         |   n | raw_mean | raw_sd |
|:----------|:---------------------------------|----:|---------:|-------:|
| V_2023    | Rolled, no control               |   4 |   3737.1 |  546.9 |
| V_2023    | Rolled, mowing                   |   4 |   4114.7 |  768.5 |
| V_2023    | Rolled, high-residue cultivation |   4 |   3823.5 |  350.2 |
| V_2023    | Tilled, mowing                   |   4 |   3421.2 |  251.7 |
| V_2023    | Tilled, cultivation              |   4 |   3990.0 |  397.4 |
| O2E_2024  | Rolled, no control               |   4 |   5170.6 |  234.8 |
| O2E_2024  | Rolled, mowing                   |   4 |   5001.0 |  341.4 |
| O2E_2024  | Rolled, high-residue cultivation |   4 |   5091.5 |  252.4 |
| O2E_2024  | Tilled, mowing                   |   4 |   4808.8 |  606.1 |
| O2E_2024  | Tilled, cultivation              |   4 |   4763.6 |  678.9 |
| O2W_2024  | Rolled, no control               |   4 |   4556.3 |  424.5 |
| O2W_2024  | Rolled, mowing                   |   4 |   4667.5 |  218.7 |
| O2W_2024  | Rolled, high-residue cultivation |   4 |   4737.2 |  437.7 |
| O2W_2024  | Tilled, mowing                   |   4 |   4718.4 |  243.1 |
| O2W_2024  | Tilled, cultivation              |   4 |   5287.4 |  447.9 |

Observed soybean yield: mean and SD (kg/ha)

``` r
readr::write_csv(raw_summary, file.path(tab_dir, "raw_summary.csv"))
```

## Observed management-system means and SE for manuscript Table 2

The table below reports observed means and standard errors across the
three site-years, using the same subplot-level observations as the
overall yield figure. These SEs are descriptive; treatment inference is
based on the mixed-effects model.

``` r
yield_table2 <- yield_dat |>
  group_by(weed_trt) |>
  summarise(
    n = n(),
    mean_kg_ha = mean(yield_kg_ha),
    sd_kg_ha = sd(yield_kg_ha),
    se_kg_ha = sd_kg_ha / sqrt(n),
    .groups = "drop"
  ) |>
  mutate(
    management_system = treatment_codes[match(as.character(weed_trt), trt_levels)]
  ) |>
  select(management_system, n, mean_kg_ha, sd_kg_ha, se_kg_ha)

show_table(
  yield_table2,
  "Observed soybean grain yield by management system: mean and SE (kg/ha at 13% moisture)",
  digits = 1
)
```

| management_system |   n | mean_kg_ha | sd_kg_ha | se_kg_ha |
|:------------------|----:|-----------:|---------:|---------:|
| RNO               |  12 |     4488.0 |    722.4 |    208.5 |
| RIM               |  12 |     4594.4 |    593.0 |    171.2 |
| RIC               |  12 |     4550.7 |    643.7 |    185.8 |
| TIM               |  12 |     4316.1 |    756.2 |    218.3 |
| TIC               |  12 |     4680.3 |    730.3 |    210.8 |

Observed soybean grain yield by management system: mean and SE (kg/ha at
13% moisture)

``` r
readr::write_csv(
  yield_table2,
  file.path(tab_dir, "treatment_raw_means_se_for_manuscript.csv")
)
```

## Internal reference: subplot yield by management system and site-year

Colored points represent individual subplot observations; black diamonds
are observed treatment means. This descriptive figure is retained for
internal reference rather than planned manuscript inclusion.

``` r
observed_yield_fig <- yield_dat |>
  mutate(treatment_code = factor(treatment_codes[as.integer(weed_trt)],
                                 levels = treatment_codes)) |>
  ggplot(aes(treatment_code, yield_kg_ha)) +
  geom_point(aes(color = treatment_code),
             position = position_jitter(width = 0.08, height = 0, seed = 123),
             size = 2.3, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3.8,
               color = "black") +
  facet_wrap(~ site_year, nrow = 1,
             labeller = labeller(site_year = experiment_labels)) +
  scale_color_manual(values = treatment_colors, guide = "none") +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = "Management system", y = yield_axis_label) +
  theme_classic(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 13))

observed_yield_fig
```

![](soybean_yield_revised_files/figure-gfm/observed-figure-1.png)<!-- -->

``` r
ggsave(file.path(fig_dir, "observed_by_site_year.png"),
       observed_yield_fig, width = 11, height = 5, dpi = 300, bg = "white")
```

# Primary model

The model includes a treatment-by-site-year interaction and separate
random intercepts for blocks within site-years and main plots within
blocks. The main-plot term preserves the correct randomization level for
comparisons between rolled and tilled systems. Treatment differences
within a system are estimated using subplot-level information. Inspect
the main-plot variance component and singular-fit warning; do not
automatically remove this term solely because its fitted variance is
small.

``` r
yield_mod <- lmer(
  yield_kg_ha ~ weed_trt * site_year +
    (1 | block_id) + (1 | main_plot_id),
  data = yield_dat, REML = TRUE
)
```

    ## boundary (singular) fit: see help('isSingular')

# Model diagnostics and variance components

``` r
isSingular(yield_mod)
```

    ## [1] TRUE

``` r
VarCorr(yield_mod)
```

    ##  Groups       Name        Std.Dev.
    ##  main_plot_id (Intercept) 190.34  
    ##  block_id     (Intercept)   0.00  
    ##  Residual                 402.57

Check the shape and spread of residuals, especially whether variability
differs among site-years. The site-year summaries below are descriptive
and do not constitute a formal test of equal variances.

``` r
par(mfrow = c(1, 2))
plot(fitted(yield_mod), resid(yield_mod),
     xlab = "Fitted yield (kg/ha)", ylab = "Residual",
     main = "Residuals vs fitted")
abline(h = 0, lty = 2)
qqnorm(resid(yield_mod), main = "Normal Q-Q plot")
qqline(resid(yield_mod))
```

![](soybean_yield_revised_files/figure-gfm/residual-diagnostics-1.png)<!-- -->

``` r
par(mfrow = c(1, 1))

yield_residuals <- yield_dat |>
  mutate(residual = resid(yield_mod))

residual_by_site_year <- yield_residuals |>
  group_by(site_year) |>
  summarise(n = n(), residual_sd = sd(residual),
            residual_min = min(residual), residual_max = max(residual),
            .groups = "drop")
show_table(residual_by_site_year, digits = 1,
             caption = "Residual variation by site-year (kg/ha)")
```

| site_year |   n | residual_sd | residual_min | residual_max |
|:----------|----:|------------:|-------------:|-------------:|
| V_2023    |  20 |       364.7 |       -508.9 |        865.7 |
| O2E_2024  |  20 |       358.8 |       -858.6 |        480.5 |
| O2W_2024  |  20 |       259.9 |       -420.9 |        580.3 |

Residual variation by site-year (kg/ha)

``` r
yield_residuals |>
  ggplot(aes(site_year, residual)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 123),
             alpha = 0.65) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
  scale_x_discrete(labels = experiment_labels) +
  labs(x = NULL, y = "Model residual (kg/ha)") +
  theme_classic(base_size = 16)
```

![](soybean_yield_revised_files/figure-gfm/residual-diagnostics-2.png)<!-- -->

# Tests and overall estimates

``` r
# Satterthwaite denominator degrees of freedom for fixed-effect tests.
yield_anova <- anova(yield_mod, type = 3, ddf = "Satterthwaite")
show_table(as.data.frame(yield_anova) |> tibble::rownames_to_column("Effect"),
           "Type III tests (Satterthwaite degrees of freedom)", digits = 3)
```

| Effect             |    Sum Sq |   Mean Sq | NumDF |  DenDF | F value | Pr(\>F) |
|:-------------------|----------:|----------:|------:|-------:|--------:|:--------|
| weed_trt           |  884420.1 |  221105.0 |     4 | 31.564 |   1.364 | 0.268   |
| site_year          | 9717888.9 | 4858944.4 |     2 | 17.329 |  29.981 | \<0.001 |
| weed_trt:site_year | 1624793.4 |  203099.2 |     8 | 31.564 |   1.253 | 0.302   |

Type III tests (Satterthwaite degrees of freedom)

``` r
readr::write_csv(as.data.frame(yield_anova) |> tibble::rownames_to_column("Effect"),
                 file.path(tab_dir, "primary_model_anova.csv"))
```

# Estimated means and planned comparisons

Estimated marginal means weight the three site-years equally. The
original hypothesis-driven comparisons (TIC vs. TIM, RIM vs. RNO, and
RIC vs. RNO) are reported with unadjusted pointwise confidence
intervals. Because the overall treatment effect was not significant,
these comparisons are descriptive, not protected Fisher LSD tests, and
should not be treated as confirmatory. An exploratory comparison of the
rolled and tilled management packages is also retained; it is not a pure
effect of termination method. All contrasts use the existing
mixed-effects model.

``` r
emm_trt <- emmeans(yield_mod, ~ weed_trt, weights = "equal")
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
emm_sy <- emmeans(yield_mod, ~ weed_trt | site_year)

trt_table <- as_tibble(confint(emm_trt, level = 0.95, adjust = "none"))
sy_table <- as_tibble(confint(emm_sy, level = 0.95, adjust = "none"))

show_table(trt_table, digits = 1,
           caption = "Model-estimated yield by treatment (kg/ha, 13% moisture; pointwise 95% CIs)")
```

| weed_trt                         | emmean |    SE |   df | lower.CL | upper.CL |
|:---------------------------------|-------:|------:|-----:|---------:|---------:|
| Rolled, no control               | 4488.0 | 128.5 | 42.8 |   4228.7 |   4747.3 |
| Rolled, mowing                   | 4594.4 | 128.5 | 42.8 |   4335.1 |   4853.7 |
| Rolled, high-residue cultivation | 4550.7 | 128.5 | 42.8 |   4291.4 |   4810.0 |
| Tilled, mowing                   | 4316.1 | 128.5 | 42.8 |   4056.8 |   4575.4 |
| Tilled, cultivation              | 4680.3 | 128.5 | 42.8 |   4421.0 |   4939.6 |

Model-estimated yield by treatment (kg/ha, 13% moisture; pointwise 95%
CIs)

``` r
planned_yield_contrasts <- contrast(emm_trt, method = hypothesis_comparisons)
planned_yield_table <- as_tibble(summary(
  planned_yield_contrasts, infer = c(TRUE, TRUE), adjust = "none"
))
show_table(planned_yield_table,
           "Hypothesis-driven yield comparisons (unadjusted)", digits = 2)
```

| contrast  | estimate |     SE |    df | lower.CL | upper.CL | t.ratio | p.value |
|:----------|---------:|-------:|------:|---------:|---------:|--------:|:--------|
| TIC - TIM |   364.20 | 164.35 | 27.54 |    27.29 |   701.10 |    2.22 | 0.035   |
| RIM - RNO |   106.38 | 164.35 | 27.54 |  -230.53 |   443.29 |    0.65 | 0.523   |
| RIC - RNO |    62.72 | 164.35 | 27.54 |  -274.19 |   399.62 |    0.38 | 0.706   |

Hypothesis-driven yield comparisons (unadjusted)

``` r
# Specific rolled vs tilled management-package comparison: equal weight
# among the three rolled treatments and among the two tilled treatments.
system_contrast <- contrast(emm_trt, package_comparisons[1])
system_table <- as_tibble(summary(system_contrast, infer = TRUE, level = 0.95, adjust = "none"))
show_table(system_table, digits = 2,
             caption = "Exploratory rolled vs tilled packages (kg/ha; unadjusted test, pointwise 95% CI)")
```

| contrast | estimate | SE | df | lower.CL | upper.CL | t.ratio | p.value |
|:---|---:|---:|---:|---:|---:|---:|:---|
| Rolled minus tilled packages | 46.14 | 131.5 | 19.18 | -228.92 | 321.21 | 0.35 | 0.729 |

Exploratory rolled vs tilled packages (kg/ha; unadjusted test, pointwise
95% CI)

``` r
# A direct comparison with both systems receiving inter-row mowing.
mowing_contrast <- contrast(emm_trt, package_comparisons[2])
mowing_table <- as_tibble(summary(mowing_contrast, infer = TRUE, level = 0.95, adjust = "none"))
show_table(mowing_table, "Exploratory rolled vs tilled mowing (kg/ha; unadjusted test, pointwise 95% CI)", digits = 2)
```

| contrast | estimate | SE | df | lower.CL | upper.CL | t.ratio | p.value |
|:---|---:|---:|---:|---:|---:|---:|:---|
| Rolled mowing minus tilled mowing | 278.26 | 181.79 | 42.78 | -88.42 | 644.93 | 1.53 | 0.133 |

Exploratory rolled vs tilled mowing (kg/ha; unadjusted test, pointwise
95% CI)

``` r
readr::write_csv(trt_table, file.path(tab_dir, "treatment_model_means.csv"))
readr::write_csv(planned_yield_table, file.path(tab_dir, "hypothesis_driven_comparisons.csv"))
readr::write_csv(sy_table, file.path(tab_dir, "site_year_treatment_model_means.csv"))
readr::write_csv(system_table, file.path(tab_dir, "rolled_vs_tilled.csv"))
readr::write_csv(mowing_table, file.path(tab_dir, "mowing_system_comparison.csv"))
```

## Internal reference: observed yield by site-year

Bars show observed means ± SE. Different lowercase letters indicate
differences among site-years from unadjusted model-based pairwise
comparisons at alpha = 0.05. The figure is retained for internal
reference.

``` r
# Calculate observed yield means and SE by site-year
site_year_fig_df <- yield_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean_yield = mean(yield_kg_ha),
    SE = sd(yield_kg_ha) / sqrt(n),
    .groups = "drop"
  )

# Site-year compact-letter display from unadjusted model-based comparisons
site_year_cld <- emmeans(yield_mod, ~ site_year) |>
  multcomp::cld(
    adjust = "none",
    Letters = letters,
    reversed = TRUE
  ) |>
  as_tibble() |>
  transmute(
    site_year,
    cld = trimws(.group)
  )
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Add significance letters
site_year_fig_df <- site_year_fig_df |>
  left_join(site_year_cld, by = "site_year")

# Figure: observed means ± SE
site_year_fig <- ggplot(
  site_year_fig_df,
  aes(site_year, mean_yield)
) +
  geom_col(
    width = 0.65,
    fill = "grey70",
    color = "black",
    linewidth = 0.3
  ) +
  geom_errorbar(
    aes(
      ymin = mean_yield - SE,
      ymax = mean_yield + SE
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_text(
    aes(
      y = mean_yield + SE + 150,
      label = cld
    ),
    size = 6
  ) +
  scale_x_discrete(labels = experiment_labels) +
  scale_y_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    x = "Site-year",
    y = yield_axis_label
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      margin = margin(r = 8)
    )
  )

site_year_fig
```

![](soybean_yield_revised_files/figure-gfm/site-year-figure-1.png)<!-- -->

``` r
ggsave(
  file.path(fig_dir, "site_year_raw_means.png"),
  site_year_fig,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)
```

## Internal reference: observed soybean yield by management system

Bars represent observed treatment means averaged across three
site-years. Error bars indicate ±1 SE calculated from observed yields.
Statistical comparisons were conducted using the mixed-effects model
described above. Table 2 and the Results text are the planned manuscript
presentation; this figure is retained for internal reference.

``` r
# Calculate observed treatment means and standard errors
fig_df <- yield_dat |>
  group_by(weed_trt) |>
  summarise(
    n = n(),
    mean_yield = mean(yield_kg_ha),
    SE = sd(yield_kg_ha) / sqrt(n),
    .groups = "drop"
  ) |>
  mutate(weed_trt = factor(weed_trt, levels = trt_levels))

# Figure: observed means ± SE
yield_fig <- ggplot(
  fig_df,
  aes(weed_trt, mean_yield, fill = weed_trt)
) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(ymin = mean_yield - SE, ymax = mean_yield + SE),
    width = 0.15,
    linewidth = 0.8
  ) +
  scale_fill_manual(values = fill_cols, guide = "none") +
  scale_x_discrete(labels = setNames(treatment_codes, trt_levels)) +
  scale_y_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Management system",
    y = yield_axis_label
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(
      lineheight = 0.95,
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(margin = margin(r = 8))
  )

yield_fig
```

![](soybean_yield_revised_files/figure-gfm/treatment-figure-1.png)<!-- -->

``` r
ggsave(
  file.path(fig_dir, "treatment_raw_means.png"),
  yield_fig,
  width = 9,
  height = 6,
  dpi = 300,
  bg = "white"
)
```

# Yield estimates in bushels per acre

The unit conversion below uses estimates from the same fitted model.

``` r
# Bushels per acre are a display conversion of the SAME model, not a refit.
trt_table_bu <- trt_table |>
  mutate(across(any_of(c("emmean", "SE", "lower.CL", "upper.CL")),
                ~ .x / kg_ha_per_bu_ac))
show_table(trt_table_bu, digits = 2,
             caption = "Model-estimated soybean yield in bu/ac")
```

| weed_trt                         | emmean |   SE |    df | lower.CL | upper.CL |
|:---------------------------------|-------:|-----:|------:|---------:|---------:|
| Rolled, no control               |  66.74 | 1.91 | 42.78 |    62.88 |    70.59 |
| Rolled, mowing                   |  68.32 | 1.91 | 42.78 |    64.46 |    72.17 |
| Rolled, high-residue cultivation |  67.67 | 1.91 | 42.78 |    63.81 |    71.52 |
| Tilled, mowing                   |  64.18 | 1.91 | 42.78 |    60.32 |    68.03 |
| Tilled, cultivation              |  69.59 | 1.91 | 42.78 |    65.74 |    73.45 |

Model-estimated soybean yield in bu/ac

# Results summary

The primary split-plot model detected no statistically significant
overall treatment effect (Satterthwaite F = 1.36; p = 0.268) or
treatment-by-site-year interaction (F = 1.25; p = 0.302). Yield differed
among site-years (p \<0.001). The exploratory rolled-minus-tilled
package difference was 46 kg/ha (pointwise 95% CI: -229 to 321;
unadjusted p = 0.729). Nonsignificant difference tests do not establish
equivalence.

# Interpretation notes

Report the estimated contrasts, confidence intervals, and
treatment-by-site-year test alongside the overall treatment test. If
treatment differences are not statistically detected, report that a
difference was not detected, rather than claiming yields were
equivalent. The absence of a significant overall treatment effect does
not establish equivalent yields. Exploratory noninferiority and
equivalence analyses were therefore conducted using an agronomically
motivated working margin of ±450 kg/ha. The margin was revisited after
examining the yield results, so these analyses are interpreted as
exploratory rather than confirmatory. The former Rmd’s ±10% margin based
on the observed tilled mean is therefore omitted from this primary
analysis.

Because site-years are fixed, conclusions describe these experiments
rather than a random population of environments. Interpret results in
light of the weed-biomass and stand-establishment analyses: similar
yield despite differences in weed suppression can be biologically
informative without demonstrating that supplemental control has no
agronomic value.

# Appendix: sensitivity to the singular block effect

The primary model estimated zero variance for blocks within site-years
but a positive main-plot variance. This sensitivity analysis drops only
the zero-variance block intercept, retaining the main-plot random effect
required by the split-plot randomization. It uses the same response,
fixed effects, and REML fitting method. The primary design-based model
remains the reference.

``` r
yield_mod_reduced <- lmer(
  yield_kg_ha ~ weed_trt * site_year + (1 | main_plot_id),
  data = yield_dat, REML = TRUE
)

model_checks <- tibble(
  model = c("Primary: block + main plot", "Sensitivity: main plot only"),
  singular = c(isSingular(yield_mod), isSingular(yield_mod_reduced)),
  main_plot_sd = c(
    as.data.frame(VarCorr(yield_mod)) |>
      filter(grp == "main_plot_id") |> pull(sdcor),
    as.data.frame(VarCorr(yield_mod_reduced)) |>
      filter(grp == "main_plot_id") |> pull(sdcor)
  ),
  residual_sd = c(sigma(yield_mod), sigma(yield_mod_reduced))
)
show_table(model_checks, digits = 2,
             caption = "Random-effect sensitivity: variance components (kg/ha)")
```

| model                       | singular | main_plot_sd | residual_sd |
|:----------------------------|:---------|-------------:|------------:|
| Primary: block + main plot  | TRUE     |       190.34 |      402.57 |
| Sensitivity: main plot only | FALSE    |       190.34 |      402.57 |

Random-effect sensitivity: variance components (kg/ha)

``` r
get_sensitivity <- function(model, label) {
  means <- emmeans(model, ~ weed_trt, weights = "equal")
  comparisons <- contrast(means, c(hypothesis_comparisons, package_comparisons))
  as_tibble(summary(comparisons, infer = TRUE, level = 0.95,
                    adjust = "none")) |>
    mutate(model = label, .before = 1) |>
    select(model, contrast, estimate, SE, df, lower.CL, upper.CL, p.value)
}

sensitivity_contrasts <- bind_rows(
  get_sensitivity(yield_mod, "Primary: block + main plot"),
  get_sensitivity(yield_mod_reduced, "Sensitivity: main plot only")
)
```

    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions

``` r
show_table(sensitivity_contrasts, digits = 2,
             caption = "Planned contrasts under both random-effect structures (kg/ha; pointwise 95% CI)")
```

| model | contrast | estimate | SE | df | lower.CL | upper.CL | p.value |
|:---|:---|---:|---:|---:|---:|---:|:---|
| Primary: block + main plot | TIC - TIM | 364.20 | 164.35 | 27.54 | 27.29 | 701.10 | 0.035 |
| Primary: block + main plot | RIM - RNO | 106.38 | 164.35 | 27.54 | -230.53 | 443.29 | 0.523 |
| Primary: block + main plot | RIC - RNO | 62.72 | 164.35 | 27.54 | -274.19 | 399.62 | 0.706 |
| Primary: block + main plot | Rolled minus tilled packages | 46.14 | 131.50 | 19.18 | -228.92 | 321.21 | 0.729 |
| Primary: block + main plot | Rolled mowing minus tilled mowing | 278.26 | 181.79 | 42.78 | -88.42 | 644.93 | 0.133 |
| Sensitivity: main plot only | TIC - TIM | 364.20 | 164.35 | 27.54 | 27.29 | 701.10 | 0.035 |
| Sensitivity: main plot only | RIM - RNO | 106.38 | 164.35 | 27.54 | -230.53 | 443.29 | 0.523 |
| Sensitivity: main plot only | RIC - RNO | 62.72 | 164.35 | 27.54 | -274.19 | 399.62 | 0.706 |
| Sensitivity: main plot only | Rolled minus tilled packages | 46.14 | 131.50 | 19.18 | -228.92 | 321.21 | 0.729 |
| Sensitivity: main plot only | Rolled mowing minus tilled mowing | 278.26 | 181.79 | 42.78 | -88.42 | 644.93 | 0.133 |

Planned contrasts under both random-effect structures (kg/ha; pointwise
95% CI)

``` r
readr::write_csv(sensitivity_contrasts,
                 file.path(tab_dir, "random_effect_sensitivity.csv"))
```

If estimates and SEs are effectively unchanged, the zero block variance
is unlikely to materially affect the main conclusions. This check does
not by itself establish equal residual variance among site-years. If
site-year residual SDs differ markedly, consider a separate
heteroscedastic model sensitivity analysis before finalizing
site-year-specific inference.

# Appendix: exploratory noninferiority and equivalence

The primary scientific question here is whether the rolled management
packages avoid an agronomically important yield penalty relative to the
tilled packages. We therefore emphasize **noninferiority** (rolled minus
tilled yield greater than −450 kg/ha), followed by a two-sided
**equivalence** check (the difference within ±450 kg/ha). These are
different hypotheses, and neither follows from a nonsignificant
conventional treatment test.

The fixed working margin of 450 kg/ha is approximately 10% of a rounded
4,500 kg/ha soybean yield benchmark (approximately 66.9 bu/ac). The 450
kg/ha margin is approximately 6.7 bu/ac. This benchmark is a transparent
*working assumption*, not an independently validated economic threshold.
It must be justified using agronomic or economic considerations before
confirmatory manuscript claims. These analyses are exploratory because
the margin and hypotheses were revisited after seeing the yield results.
The margin is intentionally **not** recalculated from the observed TIC
or rolled/tilled model means. Margins of 225 and 675 kg/ha
(approximately 5% and 15% of the same benchmark) illustrate sensitivity
to the chosen threshold.

The analysis uses the same split-plot model, equal weighting of
site-years, and equal weighting of the three rolled and two tilled
management packages. Because these packages contain different
supplemental weed-control treatments, the contrast is not an isolated
effect of termination method.

``` r
margin_kg_ha <- 450
contrast_packages <- system_contrast

# A one-sided lower bound and p-value evaluate noninferiority.
# emmeans: side = ">", delta > 0 tests H0: difference <= -delta.
noninferiority_primary <- as_tibble(summary(
  contrast_packages, infer = c(TRUE, TRUE), level = 0.95,
  side = ">", delta = margin_kg_ha, adjust = "none"
))
show_table(noninferiority_primary, digits = 2,
  caption = "Exploratory noninferiority: rolled minus tilled management packages; margin −450 kg/ha")
```

| contrast | estimate | SE | df | lower.CL | upper.CL | t.ratio | p.value |
|:---|---:|---:|---:|---:|---:|---:|:---|
| Rolled minus tilled packages | 46.14 | 131.5 | 19.18 | -181.13 | Inf | 3.77 | \<0.001 |

Exploratory noninferiority: rolled minus tilled management packages;
margin −450 kg/ha

``` r
# TOST tests both boundaries simultaneously. Equivalence requires the entire
# ordinary two-sided 90% CI to lie inside [-450, +450] kg/ha.
equivalence_primary <- as_tibble(summary(
  contrast_packages, infer = c(TRUE, TRUE), level = 0.90,
  side = "equivalence", delta = margin_kg_ha, adjust = "none"
))
show_table(equivalence_primary, digits = 2,
  caption = "Exploratory TOST equivalence: rolled versus tilled packages; margin ±450 kg/ha")
```

| contrast | estimate | SE | df | lower.CL | upper.CL | t.ratio | p.value |
|:---|---:|---:|---:|---:|---:|---:|:---|
| Rolled minus tilled packages | 46.14 | 131.5 | 19.18 | -181.13 | 273.42 | -3.07 | 0.003 |

Exploratory TOST equivalence: rolled versus tilled packages; margin ±450
kg/ha

``` r
ordinary_90ci <- as_tibble(confint(
  contrast_packages, level = 0.90, adjust = "none"
))
show_table(ordinary_90ci, digits = 2,
  caption = "Ordinary two-sided 90% confidence interval for checking equivalence boundaries")
```

| contrast                     | estimate |    SE |    df | lower.CL | upper.CL |
|:-----------------------------|---------:|------:|------:|---------:|---------:|
| Rolled minus tilled packages |    46.14 | 131.5 | 19.18 |  -181.13 |   273.42 |

Ordinary two-sided 90% confidence interval for checking equivalence
boundaries

``` r
# A sensitivity table makes dependence on the chosen margin explicit.
margin_sensitivity <- purrr::map_dfr(c(225, 450, 675), function(margin) {
  ni <- as_tibble(test(contrast_packages, side = ">",
                       delta = margin, adjust = "none"))
  eq <- as_tibble(test(contrast_packages, side = "equivalence",
                       delta = margin, adjust = "none"))
  tibble(
    margin_kg_ha = margin,
    margin_bu_ac = margin / kg_ha_per_bu_ac,
    noninferiority_p = ni$p.value,
    equivalence_p = eq$p.value,
    noninferiority_supported = ni$p.value < 0.05,
    equivalence_supported = eq$p.value < 0.05
  )
})
show_table(margin_sensitivity, digits = 3,
  caption = "Exploratory threshold sensitivity (unadjusted p-values)")
```

| margin_kg_ha | margin_bu_ac | noninferiority_p | equivalence_p | noninferiority_supported | equivalence_supported |
|---:|---:|:---|:---|:---|:---|
| 225 | 3.346 | 0.027 | 0.095 | TRUE | FALSE |
| 450 | 6.691 | \<0.001 | 0.003 | TRUE | TRUE |
| 675 | 10.037 | \<0.001 | \<0.001 | TRUE | TRUE |

Exploratory threshold sensitivity (unadjusted p-values)

``` r
readr::write_csv(noninferiority_primary,
                 file.path(tab_dir, "exploratory_noninferiority.csv"))
readr::write_csv(equivalence_primary,
                 file.path(tab_dir, "exploratory_equivalence.csv"))
readr::write_csv(margin_sensitivity,
                 file.path(tab_dir, "exploratory_margin_sensitivity.csv"))
```

## Candidate supplementary table: exploratory noninferiority and equivalence

This table consolidates the existing package contrast, ordinary
two-sided 90% confidence interval, and margin sensitivity results
without refitting the model or repeating statistical tests. Positive
estimates favor rolled packages. The noninferiority null boundary is the
negative of the listed margin; the TOST equivalence boundaries are plus
and minus that margin. The 450 kg/ha working margin is exploratory, as
it was revisited after inspecting results. The three margins are
sensitivity scenarios, not independent contrasts. All p-values are
unadjusted. Manuscript inclusion remains provisional pending review of
the experimental layout and agronomic justification of the margin.

``` r
stopifnot(nrow(ordinary_90ci) == 1L)

noninferiority_equivalence_table <- margin_sensitivity |>
  transmute(
    contrast = as.character(ordinary_90ci$contrast[[1]]),
    estimate_kg_ha = ordinary_90ci$estimate[[1]],
    lower_90ci_kg_ha = ordinary_90ci$lower.CL[[1]],
    upper_90ci_kg_ha = ordinary_90ci$upper.CL[[1]],
    margin_kg_ha,
    noninferiority_p,
    equivalence_p
  )

show_table(
  noninferiority_equivalence_table,
  caption = "Exploratory noninferiority and equivalence of soybean yield: rolled minus tilled management packages (kg ha⁻¹ at 13% moisture; ordinary two-sided 90% CI)",
  digits = 1
)
```

| contrast | estimate_kg_ha | lower_90ci_kg_ha | upper_90ci_kg_ha | margin_kg_ha | noninferiority_p | equivalence_p |
|:---|---:|---:|---:|---:|:---|:---|
| Rolled minus tilled packages | 46.1 | -181.1 | 273.4 | 225 | 0.027 | 0.095 |
| Rolled minus tilled packages | 46.1 | -181.1 | 273.4 | 450 | \<0.001 | 0.003 |
| Rolled minus tilled packages | 46.1 | -181.1 | 273.4 | 675 | \<0.001 | \<0.001 |

Exploratory noninferiority and equivalence of soybean yield: rolled
minus tilled management packages (kg ha⁻¹ at 13% moisture; ordinary
two-sided 90% CI)

``` r
readr::write_csv(
  noninferiority_equivalence_table,
  file.path(tab_dir, "noninferiority_equivalence_for_manuscript.csv")
)
```

## Secondary treatment comparisons against tilled cultivation

The four comparisons against TIC are exploratory and share a common
reference. For these, we report the differences and 90% confidence
intervals, together with both unadjusted and Holm-adjusted TOST
equivalence-test p-values. Unadjusted pairwise difference tests apply to
the conventional contrasts above, not to these equivalence tests. The
adjustment is conservative, and the fixed margin remains ±450 kg/ha.
Individual differences may have wider intervals than the average
management-package contrast.

``` r
vs_tic <- contrast(emm_trt, method = "trt.vs.ctrl",
                   ref = which(trt_levels == "Tilled, cultivation"))
vs_tic_ci <- as_tibble(confint(vs_tic, level = 0.90, adjust = "none"))
vs_tic_tost <- as_tibble(test(vs_tic, side = "equivalence",
                              delta = margin_kg_ha, adjust = "none")) |>
  transmute(contrast, p_equiv = p.value)
vs_tic_table <- vs_tic_ci |>
  left_join(vs_tic_tost, by = "contrast") |>
  mutate(p_equiv_holm = p.adjust(p_equiv, method = "holm"),
         equivalence_supported_holm = p_equiv_holm < 0.05)
show_table(vs_tic_table, digits = 2,
  caption = "Exploratory equivalence to TIC (±450 kg/ha): pointwise 90% CIs, unadjusted and Holm-adjusted TOST p-values")
```

| contrast | estimate | SE | df | lower.CL | upper.CL | p_equiv | p_equiv_holm | equivalence_supported_holm |
|:---|---:|---:|---:|---:|---:|:---|:---|:---|
| Rolled, no control - Tilled, cultivation | -192.32 | 181.79 | 42.78 | -497.96 | 113.32 | 0.082 | 0.164 | FALSE |
| Rolled, mowing - Tilled, cultivation | -85.94 | 181.79 | 42.78 | -391.58 | 219.70 | 0.026 | 0.103 | FALSE |
| (Rolled, high-residue cultivation) - Tilled, cultivation | -129.60 | 181.79 | 42.78 | -435.25 | 176.04 | 0.043 | 0.128 | FALSE |
| Tilled, mowing - Tilled, cultivation | -364.20 | 164.35 | 27.54 | -643.94 | -84.46 | 0.303 | 0.303 | FALSE |

Exploratory equivalence to TIC (±450 kg/ha): pointwise 90% CIs,
unadjusted and Holm-adjusted TOST p-values

``` r
readr::write_csv(vs_tic_table,
                 file.path(tab_dir, "exploratory_vs_tic.csv"))
```

Methodological references: Mahala et al. (2026), *Weed Research*,
<doi:10.1111/wre.70100> (published agricultural ±10% precedent); Horita
and Yuan (2026), bioRxiv <doi:10.64898/2026.06.16.732230> (preprint
evaluating ±10% and ±15% of control yield). Neither establishes a
universal soybean yield equivalence threshold.

# Appendix: sensitivity to original randomized assignments

The primary analysis uses implemented management labels. This
sensitivity analysis restores the original randomized labels for the
eight affected subplot records using the same deviation log as the weed
and soybean biomass analyses. It retains the response values, whole-plot
membership, replication, primary model specification, contrast
definitions, and fixed yield margins. It is not a comparison with the
earlier partially corrected dataset.

``` r
dev <- readr::read_csv(here("data", "raw", "treatment_deviations.csv"),
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE)
ids <- processed_data |>
  transmute(site_year = as.character(site_year), block = as.character(block),
            plot = as.character(plot), treatment = as.character(treatment))
stopifnot(nrow(dev) == 8L, !anyDuplicated(dev[c("site_year", "plot")]),
          !anyDuplicated(ids[c("site_year", "plot")]),
          nrow(anti_join(dev, ids, by = c("site_year", "plot"))) == 0L)
assigned_ids <- ids |>
  left_join(dev, by = c("site_year", "plot"))
affected <- !is.na(assigned_ids$treatment_assigned)
stopifnot(sum(affected) == 8L,
          all(assigned_ids$treatment[affected] == assigned_ids$treatment_implemented[affected]),
          all(assigned_ids$treatment_assigned[affected] %in% c("RIC", "RNO")),
          all(assigned_ids$treatment[affected] %in% c("RIC", "RNO")),
          all(assigned_ids$treatment_assigned[affected] != assigned_ids$treatment[affected]),
          identical(as.character(yield_dat$treatment), ids$treatment),
          identical(as.character(yield_dat$site_year), ids$site_year),
          identical(as.character(yield_dat$block), ids$block),
          identical(yield_dat$yield_kg_ha, processed_data$bean_yield_adj_kg_ha))
assigned_yield <- yield_dat |>
  mutate(treatment = coalesce(assigned_ids$treatment_assigned, ids$treatment),
         weed_trt = factor(trt_levels[match(treatment, treatment_codes)],
                           levels = trt_levels))
stopifnot(!anyNA(assigned_yield$weed_trt),
          all(count(assigned_yield, site_year, block, treatment)$n == 1L),
          identical(if_else(assigned_yield$treatment %in% c("RNO", "RIM", "RIC"),
                            "Roller-crimper", "Moldboard plow"),
                    as.character(assigned_yield$termination_method)),
          identical(assigned_yield$main_plot_id, yield_dat$main_plot_id))
show_table(assigned_ids |> filter(!is.na(treatment_assigned)),
           "Verified treatment deviations")
```

| site_year | block | plot | treatment | treatment_assigned | treatment_implemented | reason |
|:---|:---|:---|:---|:---|:---|:---|
| V_2023 | 1 | 104 | RNO | RIC | RNO | High-residue cultivation applied to plot 105 instead of 104 |
| V_2023 | 1 | 105 | RIC | RNO | RIC | High-residue cultivation applied to plot 105 instead of 104 |
| V_2023 | 4 | 401 | RIC | RNO | RIC | High-residue cultivation applied to plot 401 instead of 402 |
| V_2023 | 4 | 402 | RNO | RIC | RNO | High-residue cultivation applied to plot 401 instead of 402 |
| O2W_2024 | 4 | 401 | RNO | RIC | RNO | High-residue cultivation applied to plot 402 instead of 401 |
| O2W_2024 | 4 | 402 | RIC | RNO | RIC | High-residue cultivation applied to plot 402 instead of 401 |
| O2E_2024 | 4 | 401 | RNO | RIC | RNO | High-residue cultivation applied to plot 402 instead of 401 |
| O2E_2024 | 4 | 402 | RIC | RNO | RIC | High-residue cultivation applied to plot 402 instead of 401 |

Verified treatment deviations

``` r
assigned_yield_mod <- update(yield_mod, data = assigned_yield)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
print(VarCorr(assigned_yield_mod))
```

    ##  Groups       Name        Std.Dev.
    ##  main_plot_id (Intercept) 213.14  
    ##  block_id     (Intercept)   0.00  
    ##  Residual                 372.09

``` r
cat("As-assigned model singular:", isSingular(assigned_yield_mod), "\n")
```

    ## As-assigned model singular: TRUE

``` r
assigned_messages <- assigned_yield_mod@optinfo$conv$lme4$messages
if (length(assigned_messages)) print(assigned_messages)
```

    ## [1] "boundary (singular) fit: see help('isSingular')"

## Conventional yield tests by assignment

Use the same Satterthwaite tests and equal site-year weighting. Compare
the three hypothesis-driven contrasts and both exploratory package
comparisons. The contrast p-values and confidence intervals remain
unadjusted.

``` r
assigned_yield_anova <- anova(assigned_yield_mod, type = 3,
                             ddf = "Satterthwaite")
anova_columns <- function(x, label) {
  as.data.frame(x) |>
    tibble::rownames_to_column("effect") |>
    transmute(effect, F = `F value`, p = `Pr(>F)`) |>
    rename_with(~ paste0(label, "_", .x), -effect)
}
assignment_anova <- anova_columns(yield_anova, "implemented") |>
  left_join(anova_columns(assigned_yield_anova, "assigned"), by = "effect") |>
  mutate(changed_decision = (implemented_p < 0.05) != (assigned_p < 0.05))

assigned_emm <- emmeans(assigned_yield_mod, ~ weed_trt, weights = "equal")
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
assigned_planned <- contrast(assigned_emm, method = hypothesis_comparisons)
assigned_packages <- contrast(assigned_emm, method = package_comparisons)
assigned_system <- contrast(assigned_emm, method = package_comparisons[1])

contrast_columns <- function(x, label) {
  as_tibble(summary(x, infer = c(TRUE, TRUE), level = 0.95, adjust = "none")) |>
    select(contrast, estimate, SE, df, lower.CL, upper.CL, p.value) |>
    rename(p = p.value) |>
    rename_with(~ paste0(label, "_", .x), -contrast)
}
compare_yield_assignment <- function(implemented, assigned) {
  contrast_columns(implemented, "implemented") |>
    left_join(contrast_columns(assigned, "assigned"), by = "contrast") |>
    mutate(changed_decision = (implemented_p < 0.05) != (assigned_p < 0.05))
}
assignment_planned <- compare_yield_assignment(planned_yield_contrasts,
                                               assigned_planned)
assignment_packages <- compare_yield_assignment(
  contrast(emm_trt, method = package_comparisons), assigned_packages)
show_table(assignment_anova, "Omnibus tests by assignment", digits = 3)
```

| effect | implemented_F | implemented_p | assigned_F | assigned_p | changed_decision |
|:---|---:|:---|---:|:---|:---|
| weed_trt | 1.364 | 0.268 | 1.726 | 0.168 | FALSE |
| site_year | 29.981 | \<0.001 | 29.945 | \<0.001 | FALSE |
| weed_trt:site_year | 1.253 | 0.302 | 1.890 | 0.096 | FALSE |

Omnibus tests by assignment

``` r
show_table(assignment_planned, "Hypothesis-driven contrasts by assignment (kg/ha; 95% CI)", digits = 2)
```

| contrast | implemented_estimate | implemented_SE | implemented_df | implemented_lower.CL | implemented_upper.CL | implemented_p | assigned_estimate | assigned_SE | assigned_df | assigned_lower.CL | assigned_upper.CL | assigned_p | changed_decision |
|:---|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|:---|:---|
| TIC - TIM | 364.20 | 164.35 | 27.54 | 27.29 | 701.10 | 0.035 | 364.20 | 151.9 | 27.36 | 52.71 | 675.68 | 0.024 | FALSE |
| RIM - RNO | 106.38 | 164.35 | 27.54 | -230.53 | 443.29 | 0.523 | 11.26 | 151.9 | 27.36 | -300.22 | 322.75 | 0.941 | FALSE |
| RIC - RNO | 62.72 | 164.35 | 27.54 | -274.19 | 399.62 | 0.706 | -127.53 | 151.9 | 27.36 | -439.01 | 183.96 | 0.408 | FALSE |

Hypothesis-driven contrasts by assignment (kg/ha; 95% CI)

``` r
show_table(assignment_packages, "Package contrasts by assignment (kg/ha; 95% CI)", digits = 2)
```

| contrast | implemented_estimate | implemented_SE | implemented_df | implemented_lower.CL | implemented_upper.CL | implemented_p | assigned_estimate | assigned_SE | assigned_df | assigned_lower.CL | assigned_upper.CL | assigned_p | changed_decision |
|:---|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|:---|:---|
| Rolled minus tilled packages | 46.14 | 131.50 | 19.18 | -228.92 | 321.21 | 0.729 | 46.14 | 131.10 | 18.83 | -228.41 | 320.70 | 0.729 | FALSE |
| Rolled mowing minus tilled mowing | 278.26 | 181.79 | 42.78 | -88.42 | 644.93 | 0.133 | 278.26 | 175.06 | 41.09 | -75.26 | 631.78 | 0.120 | FALSE |

Package contrasts by assignment (kg/ha; 95% CI)

## Noninferiority and equivalence by assignment

The package point estimate should be unchanged because the swaps
occurred within rolled whole plots. Model-based variance estimates,
degrees of freedom, confidence limits and p-values may change. Retain
the same exploratory margins (225, 450 and 675 kg/ha), without
recalibrating them to the data. The ordinary two-sided 90% interval also
supplies the one-sided 95% lower bound for noninferiority.

``` r
assigned_90ci <- as_tibble(confint(assigned_system, level = 0.90,
                                  adjust = "none"))
assigned_margin <- purrr::map_dfr(margin_sensitivity$margin_kg_ha, function(margin) {
  ni <- as_tibble(test(assigned_system, side = ">", delta = margin, adjust = "none"))
  eq <- as_tibble(test(assigned_system, side = "equivalence", delta = margin, adjust = "none"))
  tibble(margin_kg_ha = margin, assigned_ni_p = ni$p.value,
         assigned_eq_p = eq$p.value)
})
assignment_margins <- margin_sensitivity |>
  transmute(margin_kg_ha, implemented_ni_p = noninferiority_p,
            implemented_eq_p = equivalence_p) |>
  left_join(assigned_margin, by = "margin_kg_ha") |>
  mutate(ni_changed_decision = (implemented_ni_p < 0.05) != (assigned_ni_p < 0.05),
         eq_changed_decision = (implemented_eq_p < 0.05) != (assigned_eq_p < 0.05))
assignment_package_ci <- bind_rows(
  ordinary_90ci |> mutate(assignment = "As implemented", .before = 1),
  assigned_90ci |> mutate(assignment = "As assigned", .before = 1)
)
show_table(assignment_package_ci, "Rolled minus tilled packages by assignment (kg/ha; 90% CI)", digits = 2)
```

| assignment | contrast | estimate | SE | df | lower.CL | upper.CL |
|:---|:---|---:|---:|---:|---:|---:|
| As implemented | Rolled minus tilled packages | 46.14 | 131.5 | 19.18 | -181.13 | 273.42 |
| As assigned | Rolled minus tilled packages | 46.14 | 131.1 | 18.83 | -180.64 | 272.93 |

Rolled minus tilled packages by assignment (kg/ha; 90% CI)

``` r
show_table(assignment_margins, "Noninferiority and equivalence margin sensitivity by assignment", digits = 3)
```

| margin_kg_ha | implemented_ni_p | implemented_eq_p | assigned_ni_p | assigned_eq_p | ni_changed_decision | eq_changed_decision |
|---:|:---|:---|:---|:---|:---|:---|
| 225 | 0.027 | 0.095 | 0.026 | 0.094 | FALSE | FALSE |
| 450 | \<0.001 | 0.003 | \<0.001 | 0.003 | FALSE | FALSE |
| 675 | \<0.001 | \<0.001 | \<0.001 | \<0.001 | FALSE | FALSE |

Noninferiority and equivalence margin sensitivity by assignment

## Secondary equivalence comparisons against TIC by assignment

Repeat the four exploratory comparisons at ±450 kg/ha, using the same
Holm adjustment across the four equivalence tests within each assignment
analysis. These comparisons do not replace the package-level assessment.

``` r
assigned_vs_tic <- contrast(assigned_emm, method = "trt.vs.ctrl",
                             ref = which(trt_levels == "Tilled, cultivation"))
assigned_vs_tic_table <- as_tibble(confint(assigned_vs_tic, level = 0.90, adjust = "none")) |>
  left_join(as_tibble(test(assigned_vs_tic, side = "equivalence",
                           delta = margin_kg_ha, adjust = "none")) |>
              transmute(contrast, p_equiv = p.value), by = "contrast") |>
  mutate(p_equiv_holm = p.adjust(p_equiv, method = "holm"))

tic_columns <- function(x, label) {
  x |>
    select(contrast, estimate, lower.CL, upper.CL, p_equiv, p_equiv_holm) |>
    rename(eq_p = p_equiv, holm_p = p_equiv_holm) |>
    rename_with(~ paste0(label, "_", .x), -contrast)
}
assignment_vs_tic <- tic_columns(vs_tic_table, "implemented") |>
  left_join(tic_columns(assigned_vs_tic_table, "assigned"), by = "contrast") |>
  mutate(unadjusted_changed_decision = (implemented_eq_p < 0.05) != (assigned_eq_p < 0.05),
         holm_changed_decision = (implemented_holm_p < 0.05) != (assigned_holm_p < 0.05))
show_table(assignment_vs_tic, "Equivalence to TIC by assignment (kg/ha; 90% CI)", digits = 2)
```

| contrast | implemented_estimate | implemented_lower.CL | implemented_upper.CL | implemented_eq_p | implemented_holm_p | assigned_estimate | assigned_lower.CL | assigned_upper.CL | assigned_eq_p | assigned_holm_p | unadjusted_changed_decision | holm_changed_decision |
|:---|---:|---:|---:|:---|:---|---:|---:|---:|:---|:---|:---|:---|
| Rolled, no control - Tilled, cultivation | -192.32 | -497.96 | 113.32 | 0.082 | 0.164 | -97.20 | -391.79 | 197.39 | 0.025 | 0.088 | TRUE | FALSE |
| Rolled, mowing - Tilled, cultivation | -85.94 | -391.58 | 219.70 | 0.026 | 0.103 | -85.94 | -380.53 | 208.65 | 0.022 | 0.088 | FALSE | FALSE |
| (Rolled, high-residue cultivation) - Tilled, cultivation | -129.60 | -435.25 | 176.04 | 0.043 | 0.128 | -224.72 | -519.32 | 69.87 | 0.103 | 0.205 | TRUE | FALSE |
| Tilled, mowing - Tilled, cultivation | -364.20 | -643.94 | -84.46 | 0.303 | 0.303 | -364.20 | -622.81 | -105.58 | 0.288 | 0.288 | FALSE | FALSE |

Equivalence to TIC by assignment (kg/ha; 90% CI)

``` r
sens_dir <- file.path(tab_dir, "assignment_sensitivity")
dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(assignment_anova, file.path(sens_dir, "omnibus_tests.csv"))
readr::write_csv(assignment_planned, file.path(sens_dir, "hypothesis_driven_comparisons.csv"))
readr::write_csv(assignment_packages, file.path(sens_dir, "package_comparisons.csv"))
readr::write_csv(assignment_package_ci, file.path(sens_dir, "package_90ci.csv"))
readr::write_csv(assignment_margins, file.path(sens_dir, "margin_sensitivity.csv"))
readr::write_csv(assignment_vs_tic, file.path(sens_dir, "equivalence_vs_tic.csv"))
```

There were 0 changed omnibus decisions, 0 changed hypothesis-driven
decisions, and 0 changed conventional package decisions at the nominal
0.05 threshold. Across the three margin scenarios, 0 noninferiority and
0 equivalence decisions changed. For individual comparisons against TIC,
2 unadjusted and 0 Holm-adjusted equivalence decisions changed. Review
estimates and intervals as well as threshold crossings; unchanged
decisions alone do not demonstrate identical effects. All margin-based
conclusions remain exploratory.

``` r
old_par <- par(mfrow = c(1, 2))
plot(fitted(assigned_yield_mod), resid(assigned_yield_mod),
     xlab = "Fitted yield (kg/ha)", ylab = "Residual (kg/ha)",
     main = "As assigned: residuals vs fitted")
abline(h = 0, lty = 2)
qqnorm(resid(assigned_yield_mod), main = "As assigned: normal Q-Q")
qqline(resid(assigned_yield_mod))
```

![](soybean_yield_revised_files/figure-gfm/assignment-diagnostics-1.png)<!-- -->

``` r
par(old_par)
```

The sensitivity analysis does not modify the processed dataset or
overwrite the primary manuscript tables and figures. The deviation log
documents the departure from original subplot randomization; the
as-implemented analysis and as-assigned sensitivity answer related but
distinct questions.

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
    ##  [1] WrensBookshelf_0.1.0 here_1.0.2           emmeans_1.11.2-8    
    ##  [4] lmerTest_3.1-3       lme4_1.1-37          Matrix_1.7-4        
    ##  [7] lubridate_1.9.4      forcats_1.0.1        stringr_1.5.2       
    ## [10] dplyr_1.1.4          purrr_1.1.0          readr_2.1.5         
    ## [13] tidyr_1.3.1          tibble_3.3.0         ggplot2_4.0.0       
    ## [16] tidyverse_2.0.0     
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
    ## [25] MASS_7.3-65         reformulas_0.4.4    boot_1.3-32        
    ## [28] multcomp_1.4-29     nlme_3.1-168        tidyselect_1.2.1   
    ## [31] digest_0.6.37       mvtnorm_1.3-3       stringi_1.8.7      
    ## [34] labeling_0.4.3      splines_4.5.2       rprojroot_2.1.1    
    ## [37] fastmap_1.2.0       grid_4.5.2          cli_3.6.5          
    ## [40] magrittr_2.0.4      survival_3.8-3      TH.data_1.1-4      
    ## [43] withr_3.0.2         scales_1.4.0        bit64_4.6.0-1      
    ## [46] timechange_0.3.0    estimability_1.5.1  rmarkdown_2.30     
    ## [49] bit_4.6.0           ragg_1.5.0          zoo_1.8-14         
    ## [52] hms_1.1.4           coda_0.19-4.1       evaluate_1.0.5     
    ## [55] knitr_1.50          rbibutils_2.3       rlang_1.1.6        
    ## [58] Rcpp_1.1.0          xtable_1.8-4        glue_1.8.0         
    ## [61] vroom_1.6.6         rstudioapi_0.17.1   minqa_1.2.8        
    ## [64] R6_2.6.1            multcompView_0.1-10 systemfonts_1.3.1
