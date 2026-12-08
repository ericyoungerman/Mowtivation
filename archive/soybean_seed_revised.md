Soybean 100-seed weight
================

- [Question and experimental design](#question-and-experimental-design)
- [Setup](#setup)
- [Data preparation](#data-preparation)
- [Observed seed weight summaries](#observed-seed-weight-summaries)
- [Primary model](#primary-model)
  - [Variance components and model
    selection](#variance-components-and-model-selection)
- [Residual diagnostics](#residual-diagnostics)
- [Split-plot ANOVA](#split-plot-anova)
- [Tests and overall estimates](#tests-and-overall-estimates)
- [Estimated means and planned
  comparisons](#estimated-means-and-planned-comparisons)
- [Preliminary pooled-error Fisher’s LSD
  comparisons](#preliminary-pooled-error-fishers-lsd-comparisons)
- [Contrast sensitivity analysis](#contrast-sensitivity-analysis)
  - [Design-based treatment CLDs](#design-based-treatment-clds)
  - [Design-based site-year CLDs](#design-based-site-year-clds)
- [Seed weight by site-year](#seed-weight-by-site-year)
- [Overall management-system means](#overall-management-system-means)
- [Management-system means within
  site-years](#management-system-means-within-site-years)
- [Manuscript Table 2](#manuscript-table-2)
- [Results summary](#results-summary)
- [Appendix: sensitivity to original randomized
  assignments](#appendix-sensitivity-to-original-randomized-assignments)
- [R session](#r-session)

# Question and experimental design

Did soybean 100-seed weight differ among the five weed-management
treatments, and was seed weight different between roller-crimped cereal
rye and tilled systems? Did treatment differences vary among site-years?

The study used a split-plot randomized complete block design. Rye
termination system (rolled or tilled) was randomized to whole plots
within blocks, and weed-control treatments were assigned to subplots
within each system. There were three rolled treatments (no supplemental
control, inter-row mowing, and high-residue cultivation) and two tilled
treatments (inter-row mowing and cultivation). The trial includes three
site-years: 2023 Field V, 2024 O2 East, and 2024 O2 West.

The original randomized treatment layout was reused across three
physically separate field areas. Independent randomization across
site-years therefore cannot be assumed. Model-based inference assumes
independent errors across field areas and no systematic association
between treatment placement and underlying field gradients after
accounting for the design. This limitation will be discussed with Matt
before manuscript finalization.

The primary analysis includes all site-years. Site-year is fixed because
these three specific environments are of interest. The initial mixed
model includes random intercepts for blocks and main plots; the model
evaluation below explains the selected linear model and design-based
inference. The five-level treatment factor is used because the design is
not a complete system-by-weed-control factorial. Consequently, a
rolled-versus-tilled contrast averages over *different* weed-control
treatment sets and should be interpreted as a comparison of the tested
management packages, not a pure termination-method effect.

Four reciprocal RIC/RNO swaps occurred within rolled whole plots: two in
2023 Field V and one in each 2024 field. The primary analysis uses
implemented management. All eight affected records are documented in
`data/raw/treatment_deviations.csv`. Replication and whole-plot
membership are unchanged. A separate sensitivity analysis restores
original assignments.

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
treatment_codes <- c("RNO", "RIM", "RIC", "TIM", "TIC")
experiment_labels <- c(
  V_2023 = "2023 – Field V",
  O2E_2024 = "2024 – Field O2 East",
  O2W_2024 = "2024 – Field O2 West"
)
# Treatment colors match the other Mowtivation analyses.
treatment_colors <- setNames(
  WrensBookshelf::WB_brewer(name = "WhatWellBuild", n = 5,
                            type = "discrete"), treatment_codes
)
fill_cols <- setNames(unname(treatment_colors), trt_levels)
theme_set(theme_classic(base_size = 16))
# Format displayed p-values only; CSV exports retain numeric precision.
fmt_p <- function(x) {
  ifelse(is.na(x), NA_character_,
         ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
}
fmt_p_text <- function(x) {
  ifelse(x < 0.001, "p < 0.001", paste("p =", fmt_p(x)))
}
show_table <- function(x, caption, digits = 2) {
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

fig_dir <- here("figures", "soybean_seed_weight")
tab_dir <- here("output", "tables", "soybean_seed_weight")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
```

The knitted Rmd retains intermediate statistical tables and diagnostics.
CSV exports are limited to key model documentation, final comparisons,
and observed summaries for figures and manuscript Table 2. Existing
outputs from older versions are not automatically deleted.

# Data preparation

Read the standardized dataset created by `data_prep.Rmd`. Seed weight is
already expressed in g per 100 seeds at 13% moisture, assuming near-zero
initial moisture (not measured). Verify the stored correction without
reapplying it. Check the experimental units and replication before
modeling.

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
required <- c("site_year", "block", "treatment", "seed_weight_13pct_g_100", "seed_weight_g_100", "plot")
missing_columns <- setdiff(required, names(processed_data))
if (length(missing_columns)) {
  stop("Missing processed-data columns: ", paste(missing_columns, collapse = ", "),
       ". Confirm names and seed weight units in data_prep.Rmd before proceeding.")
}

plot_data <- processed_data |>
  select(all_of(required)) |>
  mutate(across(c(site_year, block, treatment), as.character))

if (anyNA(plot_data) ||
    any(vapply(plot_data[c("site_year", "block", "treatment")],
               function(x) any(trimws(x) == ""), logical(1)))) {
  stop("Missing values or blank identifiers; inspect data_prep.Rmd output.")
}
if (!is.numeric(plot_data$seed_weight_13pct_g_100) ||
    any(!is.finite(plot_data$seed_weight_13pct_g_100)) ||
    any(plot_data$seed_weight_13pct_g_100 <= 0)) {
  stop("Processed soybean 100-seed weight must be finite, positive numeric g/100 seeds values.")
}
if (!setequal(unique(plot_data$site_year), names(experiment_labels)) ||
    !setequal(unique(plot_data$treatment), treatment_codes)) {
  stop("Site-year or treatment identifiers differ from the Mowtivation design.")
}

stopifnot(is.numeric(plot_data$seed_weight_g_100),
          all(is.finite(plot_data$seed_weight_g_100)),
          all(plot_data$seed_weight_g_100 > 0),
          isTRUE(all.equal(plot_data$seed_weight_13pct_g_100,
                           plot_data$seed_weight_g_100 * (100 - 0.00001) / 87)),
          !anyDuplicated(plot_data[c("site_year", "block", "plot")]))

replication_check <- plot_data |> count(site_year, block, treatment)
block_check <- replication_check |> count(site_year, block, name = "n_treatments")
experiment_check <- block_check |> count(site_year, name = "n_blocks")
if (any(replication_check$n != 1L) || any(block_check$n_treatments != 5L) ||
    any(experiment_check$n_blocks != 4L)) {
  stop("Expected one seed weight value per subplot, five treatments per block, and four blocks per site-year.")
}

seed_weight_dat <- plot_data |>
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
    seed_weight = seed_weight_13pct_g_100
  )

# Check the number of observations and randomization units.
show_table(seed_weight_dat |>
  group_by(site_year) |>
  summarise(n_subplots = n(), n_blocks = n_distinct(block_id), n_main_plots = n_distinct(main_plot_id),
            seed_weight_min = min(seed_weight), seed_weight_max = max(seed_weight),
            .groups = "drop"),
  "Validated soybean 100-seed weight records and range (g/100 seeds)")
```

| site_year | n_subplots | n_blocks | n_main_plots | seed_weight_min | seed_weight_max |
|:----------|-----------:|---------:|-------------:|----------------:|----------------:|
| V_2023    |         20 |        4 |            8 |           18.56 |           20.81 |
| O2E_2024  |         20 |        4 |            8 |           20.22 |           22.41 |
| O2W_2024  |         20 |        4 |            8 |           19.65 |           22.29 |

Validated soybean 100-seed weight records and range (g/100 seeds)

# Observed seed weight summaries

``` r
raw_summary <- seed_weight_dat |>
  group_by(site_year, weed_trt) |>
  summarise(n = n(), raw_mean = mean(seed_weight),
            raw_sd = sd(seed_weight), raw_se = raw_sd / sqrt(n), .groups = "drop")
show_table(raw_summary, "Observed soybean 100-seed weight: mean, SD and SE (g/100 seeds)", digits = 2)
```

| site_year | weed_trt                         |   n | raw_mean | raw_sd | raw_se |
|:----------|:---------------------------------|----:|---------:|-------:|-------:|
| V_2023    | Rolled, no control               |   4 |    18.83 |   0.27 |   0.13 |
| V_2023    | Rolled, mowing                   |   4 |    19.31 |   0.33 |   0.17 |
| V_2023    | Rolled, high-residue cultivation |   4 |    20.11 |   0.57 |   0.28 |
| V_2023    | Tilled, mowing                   |   4 |    19.78 |   0.52 |   0.26 |
| V_2023    | Tilled, cultivation              |   4 |    19.83 |   0.29 |   0.14 |
| O2E_2024  | Rolled, no control               |   4 |    20.47 |   0.24 |   0.12 |
| O2E_2024  | Rolled, mowing                   |   4 |    20.55 |   0.27 |   0.14 |
| O2E_2024  | Rolled, high-residue cultivation |   4 |    20.62 |   0.33 |   0.16 |
| O2E_2024  | Tilled, mowing                   |   4 |    21.42 |   0.70 |   0.35 |
| O2E_2024  | Tilled, cultivation              |   4 |    21.45 |   0.79 |   0.39 |
| O2W_2024  | Rolled, no control               |   4 |    20.98 |   0.37 |   0.19 |
| O2W_2024  | Rolled, mowing                   |   4 |    21.00 |   0.58 |   0.29 |
| O2W_2024  | Rolled, high-residue cultivation |   4 |    21.03 |   0.61 |   0.30 |
| O2W_2024  | Tilled, mowing                   |   4 |    21.01 |   0.98 |   0.49 |
| O2W_2024  | Tilled, cultivation              |   4 |    22.01 |   0.27 |   0.13 |

Observed soybean 100-seed weight: mean, SD and SE (g/100 seeds)

``` r
observed_seed_weight_fig <- seed_weight_dat |>
  mutate(treatment_code = factor(treatment_codes[as.integer(weed_trt)],
                                 levels = treatment_codes)) |>
  ggplot(aes(treatment_code, seed_weight)) +
  geom_point(aes(color = treatment_code),
             position = position_jitter(width = 0.08, height = 0, seed = 123),
             size = 2.5, alpha = 0.8) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3.8,
               color = "black") +
  facet_wrap(~ site_year, nrow = 1,
             labeller = labeller(site_year = experiment_labels)) +
  scale_color_manual(values = treatment_colors, guide = "none") +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = "Management system", y = "Soybean 100-seed weight (g/100 seeds at 13% moisture)",
       caption = "Colored points are subplot observations; black diamonds are treatment means.") +
  theme_classic(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 13),
        plot.caption = element_text(size = 10, hjust = 0))

observed_seed_weight_fig
```

![](soybean_seed_revised_files/figure-gfm/observed-figure-1.png)<!-- -->

``` r
ggsave(file.path(fig_dir, "observed_by_site_year.png"),
       observed_seed_weight_fig, width = 11, height = 5, dpi = 300, bg = "white")
```

# Primary model

The initial linear mixed-effects model included management system,
site-year, and their interaction as fixed effects, with random
intercepts for blocks within site-years and whole plots within blocks to
account for the split-plot experimental design.

Both random-effect variance components were estimated at zero, resulting
in a singular fit. Reduced models retaining either random effect
independently also produced singular fits. A linear model with the same
fixed effects produced identical coefficient estimates, standard errors,
and residual variance.

The linear model was selected for estimated means and supporting
pooled-error tests, retaining the management system-by-site-year
interaction. Primary omnibus and final pairwise inference use separate
split-plot error strata.

``` r
# Full split-plot mixed-effects model
seed_weight_mod_full <- lmer(
  seed_weight ~ weed_trt * site_year +
    (1 | block_id) + (1 | main_plot_id),
  data = seed_weight_dat,
  REML = TRUE
)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
# Reduced model retaining whole-plot random intercept
seed_weight_mod_wp <- lmer(
  seed_weight ~ weed_trt * site_year +
    (1 | main_plot_id),
  data = seed_weight_dat,
  REML = TRUE
)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
# Reduced model retaining block random intercept
seed_weight_mod_block <- lmer(
  seed_weight ~ weed_trt * site_year +
    (1 | block_id),
  data = seed_weight_dat,
  REML = TRUE
)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
# Selected linear model
seed_weight_mod <- lm(
  seed_weight ~ weed_trt * site_year,
  data = seed_weight_dat
)

summary(seed_weight_mod)
```

    ## 
    ## Call:
    ## lm(formula = seed_weight ~ weed_trt * site_year, data = seed_weight_dat)
    ## 
    ## Residuals:
    ##      Min       1Q   Median       3Q      Max 
    ## -1.36207 -0.25826 -0.03736  0.28807  0.98994 
    ## 
    ## Coefficients:
    ##                      Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)          20.56025    0.06737 305.198  < 2e-16 ***
    ## weed_trt1            -0.46758    0.13473  -3.470 0.001158 ** 
    ## weed_trt2            -0.27002    0.13473  -2.004 0.051101 .  
    ## weed_trt3             0.02739    0.13473   0.203 0.839798    
    ## weed_trt4             0.17419    0.13473   1.293 0.202673    
    ## site_year1           -0.98697    0.09527 -10.360  1.7e-13 ***
    ## site_year2            0.34248    0.09527   3.595 0.000802 ***
    ## weed_trt1:site_year1 -0.27596    0.19054  -1.448 0.154472    
    ## weed_trt2:site_year1  0.01140    0.19054   0.060 0.952563    
    ## weed_trt3:site_year1  0.51284    0.19054   2.691 0.009952 ** 
    ## weed_trt4:site_year1  0.02912    0.19054   0.153 0.879223    
    ## weed_trt1:site_year2  0.03683    0.19054   0.193 0.847603    
    ## weed_trt2:site_year2 -0.08027    0.19054  -0.421 0.675569    
    ## weed_trt3:site_year2 -0.30728    0.19054  -1.613 0.113811    
    ## weed_trt4:site_year2  0.33831    0.19054   1.776 0.082573 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 0.5218 on 45 degrees of freedom
    ## Multiple R-squared:  0.7709, Adjusted R-squared:  0.6996 
    ## F-statistic: 10.81 on 14 and 45 DF,  p-value: 3.834e-10

## Variance components and model selection

Compare estimated variance components and singularity across the
candidate models. Both random-effect variances were estimated at zero,
including when fitted independently. The residual variance was identical
across all four models, supporting the selection of the simpler linear
model, subject to the split-plot sensitivity analysis.

``` r
variance_table <- tibble(
  model = c(
    "Full mixed model",
    "Whole-plot only",
    "Block only",
    "Linear model"
  ),
  block_variance = c(
    as.numeric(VarCorr(seed_weight_mod_full)$block_id),
    NA_real_,
    as.numeric(VarCorr(seed_weight_mod_block)$block_id),
    NA_real_
  ),
  main_plot_variance = c(
    as.numeric(VarCorr(seed_weight_mod_full)$main_plot_id),
    as.numeric(VarCorr(seed_weight_mod_wp)$main_plot_id),
    NA_real_,
    NA_real_
  ),
  residual_variance = c(
    sigma(seed_weight_mod_full)^2,
    sigma(seed_weight_mod_wp)^2,
    sigma(seed_weight_mod_block)^2,
    sigma(seed_weight_mod)^2
  ),
  singular = c(
    isSingular(seed_weight_mod_full),
    isSingular(seed_weight_mod_wp),
    isSingular(seed_weight_mod_block),
    NA
  )
)

stopifnot(all(variance_table$block_variance[!is.na(variance_table$block_variance)] < 1e-8),
          all(variance_table$main_plot_variance[!is.na(variance_table$main_plot_variance)] < 1e-8))

show_table(
  variance_table,
  "Variance components and singularity across candidate models",
  digits = 4
)
```

| model | block_variance | main_plot_variance | residual_variance | singular |
|:---|---:|---:|---:|:---|
| Full mixed model | 0 | 0 | 0.2723 | TRUE |
| Whole-plot only | NA | 0 | 0.2723 | TRUE |
| Block only | 0 | NA | 0.2723 | TRUE |
| Linear model | NA | NA | 0.2723 | NA |

Variance components and singularity across candidate models

``` r
readr::write_csv(
  variance_table,
  file.path(tab_dir, "variance_components.csv")
)
```

# Residual diagnostics

Evaluate residual normality and variance homogeneity for the selected
linear model, including potential differences in residual variability
among site-years. Site-year summaries are descriptive and do not
constitute a formal test of equal variances.

Observations with relatively large residuals were checked against the
original measurements and retained.

``` r
par(mfrow = c(1, 2))
plot(fitted(seed_weight_mod), resid(seed_weight_mod),
     xlab = "Fitted seed weight (g/100 seeds)", ylab = "Residual",
     main = "Residuals vs fitted")
abline(h = 0, lty = 2)
qqnorm(resid(seed_weight_mod), main = "Normal Q-Q plot")
qqline(resid(seed_weight_mod))
```

![](soybean_seed_revised_files/figure-gfm/residual-diagnostics-1.png)<!-- -->

``` r
par(mfrow = c(1, 1))

seed_weight_residuals <- seed_weight_dat |>
  mutate(residual = resid(seed_weight_mod))

residual_by_site_year <- seed_weight_residuals |>
  group_by(site_year) |>
  summarise(n = n(), residual_sd = sd(residual),
            residual_min = min(residual), residual_max = max(residual),
            .groups = "drop")
show_table(residual_by_site_year, digits = 2,
             caption = "Residual variation by site-year (g/100 seeds)")
```

| site_year |   n | residual_sd | residual_min | residual_max |
|:----------|----:|------------:|-------------:|-------------:|
| V_2023    |  20 |        0.37 |        -0.52 |         0.74 |
| O2E_2024  |  20 |        0.46 |        -1.16 |         0.99 |
| O2W_2024  |  20 |        0.54 |        -1.36 |         0.97 |

Residual variation by site-year (g/100 seeds)

``` r
seed_weight_residuals |>
  ggplot(aes(site_year, residual)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 123),
             alpha = 0.65) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
  scale_x_discrete(labels = experiment_labels) +
  labs(x = NULL, y = "Model residual (g/100 seeds)") +
  theme_classic(base_size = 16)
```

![](soybean_seed_revised_files/figure-gfm/residual-diagnostics-2.png)<!-- -->

# Split-plot ANOVA

Because both random-effect variances were estimated at zero, the
selected linear model pools the experimental error strata. The
conventional split-plot ANOVA retains separate error strata and provides
the primary omnibus tests.

``` r
seed_weight_aov <- aov(
  seed_weight ~ weed_trt * site_year +
    Error(block_id / termination_method),
  data = seed_weight_dat
)

summary(seed_weight_aov)
```

    ## 
    ## Error: block_id
    ##           Df Sum Sq Mean Sq F value   Pr(>F)    
    ## site_year  2 30.136  15.068   87.99 1.24e-06 ***
    ## Residuals  9  1.541   0.171                     
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Error: block_id:termination_method
    ##                    Df Sum Sq Mean Sq F value  Pr(>F)   
    ## weed_trt            1  5.044   5.044  13.771 0.00484 **
    ## weed_trt:site_year  2  0.650   0.325   0.888 0.44467   
    ## Residuals           9  3.296   0.366                   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Error: Within
    ##                    Df Sum Sq Mean Sq F value Pr(>F)  
    ## weed_trt            3  2.275  0.7585   2.762 0.0614 .
    ## weed_trt:site_year  6  3.123  0.5205   1.895 0.1183  
    ## Residuals          27  7.416  0.2747                 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

The split-plot ANOVA separates the between-system management component
from the within-system management component. Their tests need not agree
with the pooled-error omnibus test. Interpret the two strata separately.

# Tests and overall estimates

For comparison, evaluate the fixed effects of management system,
site-year, and their interaction using pooled-error Type III F-tests.
Retain the interaction when estimating overall treatment means, with
equal weighting across site-years.

``` r
seed_weight_anova <- car::Anova(seed_weight_mod, type = 3)

anova_table <- as.data.frame(seed_weight_anova) |>
  tibble::rownames_to_column("Effect") |>
  filter(Effect != "(Intercept)")

show_table(
  anova_table,
  "Type III fixed-effect tests (pooled error)",
  digits = 3
)
```

| Effect             | Sum Sq |  Df | F value | Pr(\>F) |
|:-------------------|-------:|----:|--------:|:--------|
| weed_trt           |  7.319 |   4 |   6.720 | \<0.001 |
| site_year          | 30.136 |   2 |  55.336 | \<0.001 |
| weed_trt:site_year |  3.773 |   8 |   1.732 | 0.117   |
| Residuals          | 12.253 |  45 |      NA | NA      |

Type III fixed-effect tests (pooled error)

``` r
readr::write_csv(
  anova_table,
  file.path(tab_dir, "primary_model_anova.csv")
)
```

# Estimated means and planned comparisons

Estimated marginal means are calculated from the selected linear model,
weighting the three site-years equally.

Hypothesis-driven comparisons evaluate the effects of inter-row mowing
and cultivation within termination systems (TIC vs. TIM, RIM vs. RNO,
and RIC vs. RNO). These comparisons follow those used in the soybean
yield analysis.

Two exploratory comparisons evaluate differences between rolled and
tilled management packages and between the two systems receiving
inter-row mowing. The management-package comparison is not a pure effect
of termination method because different weed-management treatments are
represented in each system.

The following contrasts and confidence intervals use the pooled
linear-model error and are preliminary. Final comparisons use separate
split-plot error strata below. These biological comparisons were carried
forward from the yield analysis, not established as prespecified for
seed weight. All tests are unadjusted, with pointwise 95% confidence
intervals.

``` r
emm_trt <- emmeans(seed_weight_mod, ~ weed_trt, weights = "equal")
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
emm_sy <- emmeans(seed_weight_mod, ~ weed_trt | site_year)

# Estimated marginal means
trt_table <- as_tibble(confint(emm_trt, level = 0.95, adjust = "none"))
sy_table <- as_tibble(confint(emm_sy, level = 0.95, adjust = "none"))

show_table(
  trt_table,
  "Model-estimated seed weight by treatment (g/100 seeds, 13% moisture)",
  digits = 2
)
```

| weed_trt                         | emmean |   SE |  df | lower.CL | upper.CL |
|:---------------------------------|-------:|-----:|----:|---------:|---------:|
| Rolled, no control               |  20.09 | 0.15 |  45 |    19.79 |    20.40 |
| Rolled, mowing                   |  20.29 | 0.15 |  45 |    19.99 |    20.59 |
| Rolled, high-residue cultivation |  20.59 | 0.15 |  45 |    20.28 |    20.89 |
| Tilled, mowing                   |  20.73 | 0.15 |  45 |    20.43 |    21.04 |
| Tilled, cultivation              |  21.10 | 0.15 |  45 |    20.79 |    21.40 |

Model-estimated seed weight by treatment (g/100 seeds, 13% moisture)

``` r
show_table(
  sy_table,
  "Model-estimated seed weight by site-year and treatment",
  digits = 2
)
```

| weed_trt                         | site_year | emmean |   SE |  df | lower.CL | upper.CL |
|:---------------------------------|:----------|-------:|-----:|----:|---------:|---------:|
| Rolled, no control               | V_2023    |  18.83 | 0.26 |  45 |    18.30 |    19.36 |
| Rolled, mowing                   | V_2023    |  19.31 | 0.26 |  45 |    18.79 |    19.84 |
| Rolled, high-residue cultivation | V_2023    |  20.11 | 0.26 |  45 |    19.59 |    20.64 |
| Tilled, mowing                   | V_2023    |  19.78 | 0.26 |  45 |    19.25 |    20.30 |
| Tilled, cultivation              | V_2023    |  19.83 | 0.26 |  45 |    19.31 |    20.36 |
| Rolled, no control               | O2E_2024  |  20.47 | 0.26 |  45 |    19.95 |    21.00 |
| Rolled, mowing                   | O2E_2024  |  20.55 | 0.26 |  45 |    20.03 |    21.08 |
| Rolled, high-residue cultivation | O2E_2024  |  20.62 | 0.26 |  45 |    20.10 |    21.15 |
| Tilled, mowing                   | O2E_2024  |  21.42 | 0.26 |  45 |    20.89 |    21.94 |
| Tilled, cultivation              | O2E_2024  |  21.45 | 0.26 |  45 |    20.93 |    21.98 |
| Rolled, no control               | O2W_2024  |  20.98 | 0.26 |  45 |    20.45 |    21.50 |
| Rolled, mowing                   | O2W_2024  |  21.00 | 0.26 |  45 |    20.48 |    21.53 |
| Rolled, high-residue cultivation | O2W_2024  |  21.03 | 0.26 |  45 |    20.50 |    21.55 |
| Tilled, mowing                   | O2W_2024  |  21.01 | 0.26 |  45 |    20.49 |    21.54 |
| Tilled, cultivation              | O2W_2024  |  22.01 | 0.26 |  45 |    21.48 |    22.53 |

Model-estimated seed weight by site-year and treatment

``` r
# Hypothesis-driven comparisons
planned_seed_weight_contrasts <- contrast(
  emm_trt,
  method = hypothesis_comparisons
)

planned_seed_weight_table <- as_tibble(summary(
  planned_seed_weight_contrasts,
  infer = c(TRUE, TRUE),
  adjust = "none"
))

show_table(
  planned_seed_weight_table,
  "Hypothesis-driven seed weight comparisons (unadjusted)",
  digits = 3
)
```

| contrast  | estimate |    SE |  df | lower.CL | upper.CL | t.ratio | p.value |
|:----------|---------:|------:|----:|---------:|---------:|--------:|:--------|
| TIC - TIM |    0.362 | 0.213 |  45 |   -0.067 |    0.791 |   1.698 | 0.096   |
| RIM - RNO |    0.198 | 0.213 |  45 |   -0.232 |    0.627 |   0.927 | 0.359   |
| RIC - RNO |    0.495 | 0.213 |  45 |    0.066 |    0.924 |   2.323 | 0.025   |

Hypothesis-driven seed weight comparisons (unadjusted)

``` r
# Rolled vs tilled management packages
system_contrast <- contrast(emm_trt, package_comparisons[1])

system_table <- as_tibble(summary(
  system_contrast,
  infer = TRUE,
  level = 0.95,
  adjust = "none"
))

show_table(
  system_table,
  "Exploratory rolled vs tilled packages (unadjusted)",
  digits = 3
)
```

| contrast | estimate | SE | df | lower.CL | upper.CL | t.ratio | p.value |
|:---|---:|---:|---:|---:|---:|---:|:---|
| Rolled minus tilled packages | -0.592 | 0.138 | 45 | -0.869 | -0.315 | -4.304 | \<0.001 |

Exploratory rolled vs tilled packages (unadjusted)

``` r
# Rolled vs tilled with inter-row mowing
mowing_contrast <- contrast(emm_trt, package_comparisons[2])

mowing_table <- as_tibble(summary(
  mowing_contrast,
  infer = TRUE,
  level = 0.95,
  adjust = "none"
))

show_table(
  mowing_table,
  "Exploratory rolled vs tilled mowing (unadjusted)",
  digits = 3
)
```

| contrast | estimate | SE | df | lower.CL | upper.CL | t.ratio | p.value |
|:---|---:|---:|---:|---:|---:|---:|:---|
| Rolled mowing minus tilled mowing | -0.444 | 0.213 | 45 | -0.873 | -0.015 | -2.085 | 0.043 |

Exploratory rolled vs tilled mowing (unadjusted)

``` r
# Export tables
readr::write_csv(
  trt_table,
  file.path(tab_dir, "treatment_model_means.csv")
)
```

# Preliminary pooled-error Fisher’s LSD comparisons

Because the overall management effect was significant and the
management-by-site-year interaction was not significant, protected
Fisher’s LSD comparisons are conducted using estimated marginal means
averaged equally across site-years.

These pooled-error compact letter displays (CLDs) are retained for
comparison only; final figures and Table 2 use the design-based CLDs.
Letter a is assigned to the highest estimated mean group. Treatment
simple effects by site-year are retained for reference, but
site-year-specific pairwise comparisons are not conducted.

``` r
alpha <- 0.05

p_trt <- seed_weight_anova["weed_trt", "Pr(>F)"]
p_sy <- seed_weight_anova["site_year", "Pr(>F)"]
p_int <- seed_weight_anova["weed_trt:site_year", "Pr(>F)"]

overall_lsd <- p_trt < alpha && p_int >= alpha

# Overall Fisher's LSD comparisons and CLDs
if (overall_lsd) {
  overall_pairs <- as_tibble(summary(
    pairs(emm_trt, adjust = "none"),
    infer = TRUE
  ))

  overall_cld <- multcomp::cld(
    emm_trt,
    adjust = "none",
    Letters = letters,
    reversed = TRUE,
    alpha = alpha
  ) |>
    as_tibble() |>
    mutate(cld = trimws(.group))

  show_table(
    overall_pairs,
    "Preliminary pooled-error Fisher LSD",
    digits = 3
  )

  show_table(
    overall_cld,
    "Preliminary pooled-error CLDs",
    digits = 3
  )

}
```

| weed_trt                         | emmean |    SE |  df | lower.CL | upper.CL | .group | cld |
|:---------------------------------|-------:|------:|----:|---------:|---------:|:-------|:----|
| Tilled, cultivation              | 21.096 | 0.151 |  45 |   20.793 |   21.400 | a      | a   |
| Tilled, mowing                   | 20.734 | 0.151 |  45 |   20.431 |   21.038 | ab     | ab  |
| Rolled, high-residue cultivation | 20.588 | 0.151 |  45 |   20.284 |   20.891 | bc     | bc  |
| Rolled, mowing                   | 20.290 | 0.151 |  45 |   19.987 |   20.594 | cd     | cd  |
| Rolled, no control               | 20.093 | 0.151 |  45 |   19.789 |   20.396 | d      | d   |

Preliminary pooled-error CLDs

``` r
# Treatment simple effects by site-year
simple_tests <- as_tibble(
  joint_tests(seed_weight_mod, by = "site_year")
)

show_table(
  simple_tests,
  "Treatment simple effects by site-year",
  digits = 3
)
```

| model term | site_year | df1 | df2 | F.ratio | p.value |
|:-----------|:----------|----:|----:|--------:|:--------|
| weed_trt   | V_2023    |   4 |  45 |   3.745 | 0.010   |
| weed_trt   | O2E_2024  |   4 |  45 |   3.489 | 0.015   |
| weed_trt   | O2W_2024  |   4 |  45 |   2.950 | 0.030   |

Treatment simple effects by site-year

# Contrast sensitivity analysis

Evaluate whether retaining separate whole-plot and subplot error strata
changes the treatment comparisons obtained from the selected linear
model. Contrast estimates remain unchanged, but standard errors and
degrees of freedom are calculated using the appropriate error mean
squares from the split-plot ANOVA.

This analysis includes all ten pairwise treatment comparisons and the
rolled-versus-tilled management-package comparison. The calculation uses
the balanced design with three rolled and two tilled subplots per block
and equal site-year weights. Within-system contrasts use subplot error;
cross-system contrasts use both whole-plot and subplot error when
needed, with approximate Satterthwaite degrees of freedom.

``` r
# Extract error mean squares and degrees of freedom
aov_results <- summary(seed_weight_aov)

wp_error <- aov_results[["Error: block_id:termination_method"]][[1]]
sp_error <- aov_results[["Error: Within"]][[1]]

ms_wp <- wp_error["Residuals", "Mean Sq"]
ms_sp <- sp_error["Residuals", "Mean Sq"]

df_wp <- wp_error["Residuals", "Df"]
df_sp <- sp_error["Residuals", "Df"]

n_blocks <- n_distinct(seed_weight_dat$block_id)

# Treatment order follows emm_trt
systems <- c("Rolled", "Rolled", "Rolled", "Tilled", "Tilled")

stopifnot(
  identical(as.character(trt_table$weed_trt), as.character(trt_levels)),
  length(systems) == nrow(trt_table),
  all(table(seed_weight_dat$block_id, seed_weight_dat$weed_trt) == 1)
)

# Calculate contrast uncertainty using separate error strata
split_plot_test <- function(w, contrast_name) {

  # Partition contrast coefficients between error strata
  wp_weights <- ave(w, systems, FUN = mean)

  v_wp <- ms_wp * sum(wp_weights^2) / n_blocks
  v_sp <- ms_sp * sum((w - wp_weights)^2) / n_blocks

  se <- sqrt(v_wp + v_sp)

  # Satterthwaite degrees of freedom
  df <- (v_wp + v_sp)^2 /
    (v_wp^2 / df_wp + v_sp^2 / df_sp)

  estimate <- sum(w * trt_table$emmean)
  t_ratio <- estimate / se

  # Corresponding pooled-error test
  pooled_se <- sigma(seed_weight_mod) *
    sqrt(sum(w^2) / n_blocks)

  pooled_p <- 2 * pt(
    -abs(estimate / pooled_se),
    df = df.residual(seed_weight_mod)
  )

  tibble(
    contrast = contrast_name,
    estimate = estimate,
    pooled_SE = pooled_se,
    pooled_p = pooled_p,
    split_plot_SE = se,
    split_plot_df = df,
    lower.CL = estimate - qt(0.975, df) * se,
    upper.CL = estimate + qt(0.975, df) * se,
    split_plot_p = 2 * pt(-abs(t_ratio), df),
    conclusion_changed =
      (pooled_p < alpha) != (split_plot_p < alpha)
  )
}

# All ten pairwise treatment comparisons
pair_indices <- combn(seq_along(trt_levels), 2)

sensitivity_table <- bind_rows(
  lapply(seq_len(ncol(pair_indices)), function(i) {

    idx <- pair_indices[, i]

    w <- numeric(length(trt_levels))
    w[idx] <- c(1, -1)

    split_plot_test(
      w,
      paste(treatment_codes[idx], collapse = " - ")
    )
  })
)

# Add rolled-versus-tilled management-package comparison
sensitivity_table <- bind_rows(
  sensitivity_table,
  split_plot_test(
    c(1/3, 1/3, 1/3, -1/2, -1/2),
    "Rolled minus tilled packages"
  )
)

show_table(
  sensitivity_table,
  "Contrast sensitivity to split-plot error structure",
  digits = 3
)
```

| contrast | estimate | pooled_SE | pooled_p | split_plot_SE | split_plot_df | lower.CL | upper.CL | split_plot_p | conclusion_changed |
|:---|---:|---:|:---|---:|---:|---:|---:|:---|:---|
| RNO - RIM | -0.198 | 0.213 | 0.359 | 0.214 | 27.000 | -0.637 | 0.241 | 0.364 | FALSE |
| RNO - RIC | -0.495 | 0.213 | 0.025 | 0.214 | 27.000 | -0.934 | -0.056 | 0.029 | FALSE |
| RNO - TIM | -0.642 | 0.213 | 0.004 | 0.228 | 27.656 | -1.110 | -0.174 | 0.009 | FALSE |
| RNO - TIC | -1.004 | 0.213 | \<0.001 | 0.228 | 27.656 | -1.472 | -0.536 | \<0.001 | FALSE |
| RIM - RIC | -0.297 | 0.213 | 0.170 | 0.214 | 27.000 | -0.736 | 0.142 | 0.176 | FALSE |
| RIM - TIM | -0.444 | 0.213 | 0.043 | 0.228 | 27.656 | -0.912 | 0.024 | 0.062 | TRUE |
| RIM - TIC | -0.806 | 0.213 | \<0.001 | 0.228 | 27.656 | -1.274 | -0.338 | 0.001 | FALSE |
| RIC - TIM | -0.147 | 0.213 | 0.494 | 0.228 | 27.656 | -0.615 | 0.321 | 0.526 | FALSE |
| RIC - TIC | -0.509 | 0.213 | 0.021 | 0.228 | 27.656 | -0.977 | -0.041 | 0.034 | FALSE |
| TIM - TIC | -0.362 | 0.213 | 0.096 | 0.214 | 27.000 | -0.801 | 0.077 | 0.102 | FALSE |
| Rolled minus tilled packages | -0.592 | 0.138 | \<0.001 | 0.159 | 9.000 | -0.953 | -0.231 | 0.005 | FALSE |

Contrast sensitivity to split-plot error structure

``` r
readr::write_csv(
  sensitivity_table,
  file.path(tab_dir, "split_plot_contrast_sensitivity.csv")
)
```

## Design-based treatment CLDs

Display overall letters only when both management components are
significant, neither interaction component is significant, and the
pooled omnibus protection rule holds. This is a conservative display
rule, not a new joint omnibus test. Pairwise tests are unadjusted. If
the rule fails, NA means letters are withheld, not that all treatments
are equivalent.

``` r
# Remove whitespace from ANOVA row names
rownames(wp_error) <- trimws(rownames(wp_error))
rownames(sp_error) <- trimws(rownames(sp_error))

# Extract design-based p-values
p_wp_trt <- wp_error["weed_trt", "Pr(>F)"]
p_sp_trt <- sp_error["weed_trt", "Pr(>F)"]

p_wp_int <- wp_error["weed_trt:site_year", "Pr(>F)"]
p_sp_int <- sp_error["weed_trt:site_year", "Pr(>F)"]

# Verify that all required p-values were extracted
stopifnot(
  !anyNA(c(p_wp_trt, p_sp_trt, p_wp_int, p_sp_int))
)

# Determine eligibility for protected LSD
design_lsd <- overall_lsd &&
  p_wp_trt < alpha &&
  p_sp_trt < alpha &&
  p_wp_int >= alpha &&
  p_sp_int >= alpha

design_lsd
```

    ## [1] FALSE

``` r
split_plot_cld <- trt_table |>
  select(weed_trt, emmean) |>
  mutate(cld = NA_character_)

if (design_lsd) {
  # Design-based compact letter displays
  cld_order <- trt_table |>
    arrange(desc(emmean)) |>
    pull(weed_trt) |>
    as.character()

  ordered_codes <- treatment_codes[
    match(cld_order, trt_levels)
  ]

  p_matrix <- matrix(
    1,
    nrow = length(ordered_codes),
    ncol = length(ordered_codes),
    dimnames = list(ordered_codes, ordered_codes)
  )

  for (i in seq_len(ncol(pair_indices))) {
    idx <- pair_indices[, i]
    codes <- treatment_codes[idx]

    p_matrix[codes[1], codes[2]] <-
      sensitivity_table$split_plot_p[i]

    p_matrix[codes[2], codes[1]] <-
      sensitivity_table$split_plot_p[i]
  }

  split_letters <- multcompView::multcompLetters(
    p_matrix,
    threshold = alpha,
    Letters = letters
  )$Letters

  split_plot_cld <- trt_table |>
    mutate(
      treatment = treatment_codes[
        match(as.character(weed_trt), trt_levels)
      ],
      cld = unname(split_letters[treatment])
    ) |>
    arrange(desc(emmean)) |>
    select(weed_trt, emmean, cld)
}

show_table(split_plot_cld, "Design-based split-plot CLDs", digits = 3)
```

| weed_trt                         | emmean | cld |
|:---------------------------------|-------:|:----|
| Rolled, no control               | 20.093 | NA  |
| Rolled, mowing                   | 20.290 | NA  |
| Rolled, high-residue cultivation | 20.588 | NA  |
| Tilled, mowing                   | 20.734 | NA  |
| Tilled, cultivation              | 21.096 | NA  |

Design-based split-plot CLDs

## Design-based site-year CLDs

``` r
# Design-based site-year compact letter displays

block_aov <- summary(seed_weight_aov)[["Error: block_id"]][[1]]

ms_block <- block_aov["Residuals", "Mean Sq"]
df_block <- block_aov["Residuals", "Df"]
p_site_year <- block_aov["site_year", "Pr(>F)"]

# Overall observed site-year means
sy_means <- seed_weight_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean_seed_weight = mean(seed_weight),
    .groups = "drop"
  ) |>
  arrange(desc(mean_seed_weight))

# Protected Fisher's LSD comparisons
# Block-stratum MS is on the original subplot scale (20 records/site-year).
site_year_lsd <- p_site_year < alpha && p_int >= alpha
site_year_cld <- sy_means |>
  select(site_year, mean_seed_weight) |>
  mutate(cld = NA_character_)

if (site_year_lsd) {

  sy_indices <- combn(seq_len(nrow(sy_means)), 2)

  site_year_pairs <- bind_rows(
    lapply(seq_len(ncol(sy_indices)), function(i) {

      idx <- sy_indices[, i]
      estimate <- sy_means$mean_seed_weight[idx[1]] -
        sy_means$mean_seed_weight[idx[2]]
      se <- sqrt(ms_block * sum(1 / sy_means$n[idx]))

      tibble(
        contrast = paste(sy_means$site_year[idx], collapse = " - "),
        estimate = estimate,
        SE = se,
        df = df_block,
        lower.CL = estimate - qt(0.975, df_block) * se,
        upper.CL = estimate + qt(0.975, df_block) * se,
        p.value = 2 * pt(-abs(estimate / se), df_block)
      )
    })
  )

  # Generate site-year CLDs
  sy_names <- as.character(sy_means$site_year)

  sy_p_matrix <- matrix(
    1,
    nrow = length(sy_names),
    ncol = length(sy_names),
    dimnames = list(sy_names, sy_names)
  )

  for (i in seq_len(ncol(sy_indices))) {
    idx <- sy_indices[, i]
    sy_p_matrix[idx[1], idx[2]] <- site_year_pairs$p.value[i]
    sy_p_matrix[idx[2], idx[1]] <- site_year_pairs$p.value[i]
  }

  sy_letters <- multcompView::multcompLetters(
    sy_p_matrix,
    threshold = alpha,
    Letters = letters
  )$Letters

  site_year_cld <- sy_means |>
    mutate(cld = unname(sy_letters[as.character(site_year)])) |>
    select(site_year, mean_seed_weight, cld)

  show_table(
    site_year_pairs,
    "Design-based Fisher LSD comparisons among site-years",
    digits = 3
  ) |> print()

  show_table(
    site_year_cld,
    "Design-based site-year CLDs",
    digits = 3
  ) |> print()

  readr::write_csv(
    site_year_pairs,
    file.path(tab_dir, "site_year_lsd.csv")
  )

}
```

    ## 
    ## 
    ## Table: Design-based Fisher LSD comparisons among site-years
    ## 
    ## |contrast            | estimate|    SE| df| lower.CL| upper.CL|p.value |
    ## |:-------------------|--------:|-----:|--:|--------:|--------:|:-------|
    ## |O2W_2024 - O2E_2024 |    0.302| 0.131|  9|    0.006|    0.598|0.046   |
    ## |O2W_2024 - V_2023   |    1.631| 0.131|  9|    1.335|    1.927|<0.001  |
    ## |O2E_2024 - V_2023   |    1.329| 0.131|  9|    1.033|    1.625|<0.001  |
    ## 
    ## 
    ## Table: Design-based site-year CLDs
    ## 
    ## |site_year | mean_seed_weight|cld |
    ## |:---------|----------------:|:---|
    ## |O2W_2024  |           21.205|a   |
    ## |O2E_2024  |           20.903|b   |
    ## |V_2023    |           19.573|c   |

# Seed weight by site-year

Observed means and raw standard errors summarize soybean 100-seed weight
across management systems within each site-year. Protected Fisher’s LSD
comparisons among site-years use the block-level error stratum from the
split-plot ANOVA. Compact letter displays assign letter a to the highest
mean group.

``` r
# Calculate observed means and raw SE
site_year_fig_df <- seed_weight_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean_seed_weight = mean(seed_weight),
    SE = sd(seed_weight) / sqrt(n),
    .groups = "drop"
  )

# Join design-based site-year CLDs
if (site_year_lsd) {
  site_year_fig_df <- site_year_fig_df |>
    left_join(
      site_year_cld |> select(site_year, cld),
      by = "site_year"
    )
} else {
  site_year_fig_df <- site_year_fig_df |>
    mutate(cld = NA_character_)
}

# Use three colors from the existing project palette
site_year_cols <- setNames(
  unname(fill_cols)[1:3],
  levels(seed_weight_dat$site_year)
)

# Figure: observed means ± raw SE
site_year_fig <- ggplot(
  site_year_fig_df,
  aes(site_year, mean_seed_weight, fill = site_year)
) +
  geom_col(
    width = 0.65,
    color = "black",
    linewidth = 0.3
  ) +
  geom_errorbar(
    aes(
      ymin = mean_seed_weight - SE,
      ymax = mean_seed_weight + SE
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_text(
    aes(y = mean_seed_weight + SE, label = cld),
    vjust = -0.5, size = 6, na.rm = TRUE
  ) +
  scale_fill_manual(
    values = site_year_cols,
    guide = "none"
  ) +
  scale_x_discrete(labels = experiment_labels) +
  scale_y_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    x = "Site-year",
    y = "Soybean 100-seed weight (g)",
    caption = paste(
      "Observed means ± 1 raw SE, adjusted to 13% moisture.",
      if (site_year_lsd)
        "Different letters indicate design-based Fisher's LSD differences (p < 0.05)."
      else ""
    )
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      margin = margin(r = 8)
    ),
    plot.caption = element_text(
      size = 10,
      hjust = 0
    )
  )

site_year_fig
```

![](soybean_seed_revised_files/figure-gfm/site-year-figure-1.png)<!-- -->

``` r
# Save figure
ggsave(
  file.path(fig_dir, "site_year_raw_means.png"),
  site_year_fig,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

# Export observed means, raw SE, and CLDs
readr::write_csv(
  site_year_fig_df,
  file.path(tab_dir, "site_year_raw_means.csv")
)
```

# Overall management-system means

Observed means and raw standard errors summarize soybean 100-seed weight
across the three site-years. Because replication is balanced, each
site-year contributes equally to the overall observed means.

Compact letter displays, when eligible, are derived from the
design-based split-plot pairwise comparisons rather than the
pooled-error linear model. Letters are withheld when the conservative
display rule fails.

``` r
# Calculate observed treatment means and raw SE
trt_fig_df <- seed_weight_dat |>
  group_by(weed_trt) |>
  summarise(
    n = n(),
    raw_mean = mean(seed_weight),
    raw_sd = sd(seed_weight),
    raw_se = raw_sd / sqrt(n),
    .groups = "drop"
  ) |>
  left_join(
    split_plot_cld |> select(weed_trt, cld),
    by = "weed_trt"
  ) |>
  mutate(
    treatment_code = factor(
      treatment_codes[match(weed_trt, trt_levels)],
      levels = treatment_codes
    )
  )

# Figure: observed means ± raw SE
treatment_fig <- ggplot(
  trt_fig_df,
  aes(treatment_code, raw_mean, fill = treatment_code)
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.3
  ) +
  geom_errorbar(
    aes(
      ymin = raw_mean - raw_se,
      ymax = raw_mean + raw_se
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_text(
    aes(y = raw_mean + raw_se, label = cld),
    vjust = -0.5, size = 6, na.rm = TRUE
  ) +
  scale_fill_manual(
    values = treatment_colors,
    guide = "none"
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    x = "Management system",
    y = "Soybean 100-seed weight (g)",
    caption = paste(
      "Observed means ± 1 raw SE, adjusted to 13% moisture.",
      if (design_lsd)
        "Different letters indicate design-based Fisher's LSD differences (p < 0.05)."
      else ""
    )
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    plot.caption = element_text(size = 10, hjust = 0)
  )

treatment_fig
```

![](soybean_seed_revised_files/figure-gfm/overall-treatment-figure-1.png)<!-- -->

``` r
# Save figure
ggsave(
  file.path(fig_dir, "treatment_raw_means.png"),
  treatment_fig,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)
```

# Management-system means within site-years

Observed means and raw standard errors illustrate management-system
responses within each site-year. Because the management-by-site-year
interaction was not significant, treatment comparisons focus on overall
means across site-years. No within-site-year significance letters are
displayed.

``` r
# Prepare observed means and raw SE
sy_fig_df <- raw_summary |>
  mutate(
    treatment_code = factor(
      treatment_codes[match(weed_trt, trt_levels)],
      levels = treatment_codes
    )
  )

# Figure: observed means ± raw SE within site-years
sy_treatment_fig <- ggplot(
  sy_fig_df,
  aes(treatment_code, raw_mean, fill = treatment_code)
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.3
  ) +
  geom_errorbar(
    aes(
      ymin = raw_mean - raw_se,
      ymax = raw_mean + raw_se
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ site_year,
    nrow = 1,
    labeller = labeller(site_year = experiment_labels)
  ) +
  scale_fill_manual(
    values = treatment_colors,
    guide = "none"
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Management system",
    y = "Soybean 100-seed weight (g)",
    caption = "Observed means ± 1 raw SE, adjusted to 13% moisture."
  ) +
  theme_classic(base_size = 16) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.caption = element_text(
      size = 10,
      hjust = 0
    )
  )

sy_treatment_fig
```

![](soybean_seed_revised_files/figure-gfm/treatment-by-site-year-figure-1.png)<!-- -->

``` r
# Save figure
ggsave(
  file.path(fig_dir, "treatment_raw_means_by_site_year.png"),
  sy_treatment_fig,
  width = 11,
  height = 5,
  dpi = 300,
  bg = "white"
)

# Export observed means and raw SE
readr::write_csv(
  sy_fig_df,
  file.path(tab_dir, "site_year_treatment_raw_means_se.csv")
)
```

# Manuscript Table 2

Observed means and raw SE are calculated across the three equally
represented site-years. The raw SE describes the subplot observations
and is not a design-adjusted inferential SE. Letters use the
design-based pairwise tests. The table uses the same summaries and
letters as the overall treatment figure.

``` r
seed_weight_table2 <- trt_fig_df |>
  transmute(
    management_system = as.character(treatment_code),
    n,
    mean_g_100 = raw_mean,
    sd_g_100 = raw_sd,
    se_g_100 = raw_se,
    cld
  )

show_table(seed_weight_table2,
           "Manuscript Table 2: observed seed weight and design-based CLDs",
           digits = 2)
```

| management_system |   n | mean_g_100 | sd_g_100 | se_g_100 | cld |
|:------------------|----:|-----------:|---------:|---------:|:----|
| RNO               |  12 |      20.09 |     0.99 |     0.29 | NA  |
| RIM               |  12 |      20.29 |     0.84 |     0.24 | NA  |
| RIC               |  12 |      20.59 |     0.61 |     0.18 | NA  |
| TIM               |  12 |      20.73 |     1.00 |     0.29 | NA  |
| TIC               |  12 |      21.10 |     1.07 |     0.31 | NA  |

Manuscript Table 2: observed seed weight and design-based CLDs

``` r
readr::write_csv(seed_weight_table2,
                 file.path(tab_dir, "treatment_raw_means_se_for_manuscript.csv"))
```

# Results summary

The design-based split-plot ANOVA detected a between-system management
component (p = 0.00484), but not a within-system management component (p
= 0.0614). Neither interaction component was significant (whole plot p =
0.445; subplot p = 0.118). Site-year differed using the block error
stratum (p \< 0.001). The pooled-error management test was significant,
but the conservative design-based CLD rule was not met. No overall
management letters are displayed; this does not imply absence of all
treatment differences.

Both random-effect variances were estimated at zero, including in the
reduced models. The linear model provides estimates and supporting
pooled-error tests; the separate split-plot strata provide primary
inference. Of the ten pairwise comparisons, 1 changed nominal
significance when separating the error strata.

The exploratory, unadjusted design-based RIC versus RNO contrast
indicated higher seed weight under RIC (p = 0.029). The RIM versus RNO
and TIC versus TIM comparisons were not significant. The rolled versus
tilled mowing comparison was significant only under pooled-error
inference; RIC versus TIC remained significant with separate error
strata. These individual comparisons are not protected post-hoc findings
under the display rule.

The rolled management packages had lower seed weight than the tilled
packages (difference -0.592 g per 100 seeds; design-based p = 0.005).
This exploratory comparison concerns the tested packages rather than an
isolated termination effect. Site-year inference is limited to these
three environments. The moisture correction assumes near-zero initial
moisture rather than measured initial moisture.

# Appendix: sensitivity to original randomized assignments

Restore the eight original labels without changing seed weights or
whole-plot membership. Use the same design-based error strata and
pooled-error reference. Compare effect estimates, uncertainty and
nominal significance; the primary analysis and its conservative CLD rule
remain unchanged.

``` r
dev <- readr::read_csv(here("data", "raw", "treatment_deviations.csv"),
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE)
ids <- seed_weight_dat |>
  transmute(site_year = as.character(site_year), plot = as.character(plot),
            treatment = as.character(treatment))
stopifnot(nrow(dev) == 8L, !anyDuplicated(dev[c("site_year", "plot")]),
          !anyDuplicated(ids[c("site_year", "plot")]),
          nrow(anti_join(dev, ids, by = c("site_year", "plot"))) == 0L)
joined <- ids |> left_join(dev, by = c("site_year", "plot"))
affected <- !is.na(joined$treatment_assigned)
stopifnot(sum(affected) == 8L,
          all(joined$treatment[affected] == joined$treatment_implemented[affected]),
          all(joined$treatment[affected] %in% c("RIC", "RNO")),
          all(joined$treatment_assigned[affected] %in% c("RIC", "RNO")),
          all(joined$treatment_assigned[affected] != joined$treatment[affected]))
assigned_seed <- seed_weight_dat |>
  mutate(treatment = coalesce(joined$treatment_assigned, ids$treatment),
         weed_trt = factor(trt_levels[match(treatment, treatment_codes)],
                           levels = trt_levels))
stopifnot(!anyNA(assigned_seed$weed_trt),
          all(table(assigned_seed$block_id, assigned_seed$weed_trt) == 1),
          identical(assigned_seed$seed_weight, seed_weight_dat$seed_weight),
          identical(assigned_seed$main_plot_id, seed_weight_dat$main_plot_id),
          identical(if_else(assigned_seed$treatment %in% c("RNO", "RIM", "RIC"),
                            "Roller-crimper", "Moldboard plow"),
                    as.character(assigned_seed$termination_method)))
show_table(joined[affected, ], "Verified treatment deviations")
```

| site_year | plot | treatment | treatment_assigned | treatment_implemented | reason |
|:---|:---|:---|:---|:---|:---|
| V_2023 | 104 | RNO | RIC | RNO | High-residue cultivation applied to plot 105 instead of 104 |
| V_2023 | 105 | RIC | RNO | RIC | High-residue cultivation applied to plot 105 instead of 104 |
| V_2023 | 401 | RIC | RNO | RIC | High-residue cultivation applied to plot 401 instead of 402 |
| V_2023 | 402 | RNO | RIC | RNO | High-residue cultivation applied to plot 401 instead of 402 |
| O2W_2024 | 401 | RNO | RIC | RNO | High-residue cultivation applied to plot 402 instead of 401 |
| O2W_2024 | 402 | RIC | RNO | RIC | High-residue cultivation applied to plot 402 instead of 401 |
| O2E_2024 | 401 | RNO | RIC | RNO | High-residue cultivation applied to plot 402 instead of 401 |
| O2E_2024 | 402 | RIC | RNO | RIC | High-residue cultivation applied to plot 402 instead of 401 |

Verified treatment deviations

``` r
assigned_full <- update(seed_weight_mod_full, data = assigned_seed)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
assigned_wp <- update(seed_weight_mod_wp, data = assigned_seed)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
assigned_block <- update(seed_weight_mod_block, data = assigned_seed)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
assigned_lm <- update(seed_weight_mod, data = assigned_seed)
assigned_aov <- aov(seed_weight ~ weed_trt * site_year +
                     Error(block_id / termination_method), data = assigned_seed)
assigned_variance <- tibble(
  model = c("Full", "Whole plot only", "Block only", "Linear model"),
  block_variance = c(as.numeric(VarCorr(assigned_full)$block_id), NA_real_,
                     as.numeric(VarCorr(assigned_block)$block_id), NA_real_),
  main_plot_variance = c(as.numeric(VarCorr(assigned_full)$main_plot_id),
                         as.numeric(VarCorr(assigned_wp)$main_plot_id), NA_real_, NA_real_),
  residual_variance = c(sigma(assigned_full)^2, sigma(assigned_wp)^2,
                        sigma(assigned_block)^2, sigma(assigned_lm)^2),
  singular = c(isSingular(assigned_full), isSingular(assigned_wp),
               isSingular(assigned_block), NA))
show_table(assigned_variance, "As-assigned variance components", digits = 4)
```

| model           | block_variance | main_plot_variance | residual_variance | singular |
|:----------------|---------------:|-------------------:|------------------:|:---------|
| Full            |              0 |                  0 |            0.3386 | TRUE     |
| Whole plot only |             NA |                  0 |            0.3386 | TRUE     |
| Block only      |              0 |                 NA |            0.3386 | TRUE     |
| Linear model    |             NA |                 NA |            0.3386 | NA       |

As-assigned variance components

``` r
# Retain the same design-based inference even if variance components change.
summary(assigned_aov)
```

    ## 
    ## Error: block_id
    ##           Df Sum Sq Mean Sq F value   Pr(>F)    
    ## site_year  2 30.136  15.068   87.99 1.24e-06 ***
    ## Residuals  9  1.541   0.171                     
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Error: block_id:termination_method
    ##                    Df Sum Sq Mean Sq F value  Pr(>F)   
    ## weed_trt            1  5.044   5.044  13.771 0.00484 **
    ## weed_trt:site_year  2  0.650   0.325   0.888 0.44467   
    ## Residuals           9  3.296   0.366                   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Error: Within
    ##                    Df Sum Sq Mean Sq F value Pr(>F)
    ## weed_trt            3  0.931  0.3102   0.805  0.502
    ## weed_trt:site_year  6  1.485  0.2474   0.642  0.695
    ## Residuals          27 10.399  0.3851

``` r
strata_tests <- function(fit) {
  z <- summary(fit)
  bind_rows(lapply(c("Error: block_id", "Error: block_id:termination_method",
                     "Error: Within"), function(stratum) {
    a <- as.data.frame(z[[stratum]][[1]])
    tibble(stratum = stratum, effect = trimws(rownames(a)),
           F_value = a[["F value"]], p = a[["Pr(>F)"]]) |>
      filter(effect != "Residuals")
  }))
}
assignment_anova <- strata_tests(seed_weight_aov) |>
  rename(F_implemented = F_value, p_implemented = p) |>
  left_join(strata_tests(assigned_aov) |>
              rename(F_assigned = F_value, p_assigned = p),
            by = c("stratum", "effect")) |>
  mutate(changed_decision = (p_implemented < alpha) != (p_assigned < alpha))
stopifnot(!anyNA(assignment_anova))
show_table(assignment_anova, "Design-based omnibus tests by assignment", digits = 3)
```

| stratum | effect | F_implemented | p_implemented | F_assigned | p_assigned | changed_decision |
|:---|:---|---:|:---|---:|:---|:---|
| Error: block_id | site_year | 87.989 | \<0.001 | 87.989 | \<0.001 | FALSE |
| Error: block_id:termination_method | weed_trt | 13.771 | 0.005 | 13.771 | 0.005 | FALSE |
| Error: block_id:termination_method | weed_trt:site_year | 0.888 | 0.445 | 0.888 | 0.445 | FALSE |
| Error: Within | weed_trt | 2.762 | 0.061 | 0.805 | 0.502 | FALSE |
| Error: Within | weed_trt:site_year | 1.895 | 0.118 | 0.642 | 0.695 | FALSE |

Design-based omnibus tests by assignment

``` r
pooled_tests <- function(fit) {
  a <- as.data.frame(car::Anova(fit, type = 3))
  tibble(effect = rownames(a), p = a[["Pr(>F)"]]) |>
    filter(effect %in% c("weed_trt", "site_year", "weed_trt:site_year"))
}
assignment_pooled <- pooled_tests(seed_weight_mod) |>
  rename(p_implemented = p) |>
  left_join(pooled_tests(assigned_lm) |> rename(p_assigned = p), by = "effect") |>
  mutate(changed_decision = (p_implemented < alpha) != (p_assigned < alpha))
show_table(assignment_pooled, "Supporting pooled tests by assignment", digits = 3)
```

| effect             | p_implemented | p_assigned | changed_decision |
|:-------------------|:--------------|:-----------|:-----------------|
| weed_trt           | \<0.001       | 0.004      | FALSE            |
| site_year          | \<0.001       | \<0.001    | FALSE            |
| weed_trt:site_year | 0.117         | 0.615      | FALSE            |

Supporting pooled tests by assignment

``` r
# Use the same coefficient partition and Satterthwaite calculation as above.
assigned_means <- as.data.frame(emmeans(assigned_lm, ~ weed_trt, weights = "equal"))
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
stopifnot(identical(as.character(assigned_means$weed_trt), trt_levels))
assigned_strata <- summary(assigned_aov)
awp <- assigned_strata[["Error: block_id:termination_method"]][[1]]
asp <- assigned_strata[["Error: Within"]][[1]]
assigned_test <- function(w, contrast_name) {
  ww <- ave(w, systems, FUN = mean)
  vwp <- awp["Residuals", "Mean Sq"] * sum(ww^2) / n_blocks
  vsp <- asp["Residuals", "Mean Sq"] * sum((w - ww)^2) / n_blocks
  se <- sqrt(vwp + vsp)
  df <- (vwp + vsp)^2 / (vwp^2 / awp["Residuals", "Df"] +
                          vsp^2 / asp["Residuals", "Df"])
  est <- sum(w * assigned_means$emmean)
  tibble(contrast = contrast_name, estimate = est, SE = se, df = df,
         lower.CL = est - qt(.975, df) * se,
         upper.CL = est + qt(.975, df) * se,
         p = 2 * pt(-abs(est / se), df))
}
weights_list <- lapply(seq_len(ncol(pair_indices)), function(i) {
  w <- numeric(length(trt_levels)); w[pair_indices[, i]] <- c(1, -1); w
})
names(weights_list) <- apply(pair_indices, 2, function(i) paste(treatment_codes[i], collapse = " - "))
weights_list <- c(weights_list, package_comparisons[1])
assigned_pairs <- purrr::imap_dfr(weights_list, assigned_test)
assignment_pairs <- sensitivity_table |>
  transmute(contrast, estimate_implemented = estimate, SE_implemented = split_plot_SE,
            df_implemented = split_plot_df, lower_implemented = lower.CL,
            upper_implemented = upper.CL, p_implemented = split_plot_p) |>
  left_join(assigned_pairs |>
    rename_with(~ paste0(.x, "_assigned"), -contrast), by = "contrast") |>
  mutate(changed_decision = (p_implemented < alpha) != (p_assigned < alpha))
stopifnot(!anyNA(assignment_pairs))
show_table(assignment_pairs, "Design-based contrasts by assignment", digits = 3)
```

| contrast | estimate_implemented | SE_implemented | df_implemented | lower_implemented | upper_implemented | p_implemented | estimate_assigned | SE_assigned | df_assigned | lower.CL_assigned | upper.CL_assigned | p_assigned | changed_decision |
|:---|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|:---|:---|
| RNO - RIM | -0.198 | 0.214 | 27.000 | -0.637 | 0.241 | 0.364 | -0.022 | 0.253 | 27.000 | -0.542 | 0.498 | 0.931 | FALSE |
| RNO - RIC | -0.495 | 0.214 | 27.000 | -0.934 | -0.056 | 0.029 | -0.144 | 0.253 | 27.000 | -0.664 | 0.375 | 0.573 | TRUE |
| RNO - TIM | -0.642 | 0.228 | 27.656 | -1.110 | -0.174 | 0.009 | -0.466 | 0.251 | 31.934 | -0.977 | 0.044 | 0.072 | TRUE |
| RNO - TIC | -1.004 | 0.228 | 27.656 | -1.472 | -0.536 | \<0.001 | -0.828 | 0.251 | 31.934 | -1.339 | -0.317 | 0.002 | FALSE |
| RIM - RIC | -0.297 | 0.214 | 27.000 | -0.736 | 0.142 | 0.176 | -0.122 | 0.253 | 27.000 | -0.642 | 0.398 | 0.634 | FALSE |
| RIM - TIM | -0.444 | 0.228 | 27.656 | -0.912 | 0.024 | 0.062 | -0.444 | 0.251 | 31.934 | -0.955 | 0.067 | 0.086 | FALSE |
| RIM - TIC | -0.806 | 0.228 | 27.656 | -1.274 | -0.338 | 0.001 | -0.806 | 0.251 | 31.934 | -1.317 | -0.295 | 0.003 | FALSE |
| RIC - TIM | -0.147 | 0.228 | 27.656 | -0.615 | 0.321 | 0.526 | -0.322 | 0.251 | 31.934 | -0.833 | 0.189 | 0.208 | FALSE |
| RIC - TIC | -0.509 | 0.228 | 27.656 | -0.977 | -0.041 | 0.034 | -0.684 | 0.251 | 31.934 | -1.195 | -0.173 | 0.010 | FALSE |
| TIM - TIC | -0.362 | 0.214 | 27.000 | -0.801 | 0.077 | 0.102 | -0.362 | 0.253 | 27.000 | -0.882 | 0.158 | 0.165 | FALSE |
| Rolled minus tilled packages | -0.592 | 0.159 | 9.000 | -0.953 | -0.231 | 0.005 | -0.592 | 0.159 | 9.000 | -0.953 | -0.231 | 0.005 | FALSE |

Design-based contrasts by assignment

``` r
# Same display rule, evaluated separately for the assignment sensitivity.
assigned_p <- function(stratum, effect) {
  out <- assignment_anova$p_assigned[assignment_anova$stratum == stratum &
                                       assignment_anova$effect == effect]
  stopifnot(length(out) == 1L); out
}
assigned_pool_p <- function(effect) assignment_pooled$p_assigned[assignment_pooled$effect == effect]
assigned_lsd <- assigned_pool_p("weed_trt") < alpha &&
  assigned_pool_p("weed_trt:site_year") >= alpha &&
  assigned_p("Error: block_id:termination_method", "weed_trt") < alpha &&
  assigned_p("Error: Within", "weed_trt") < alpha &&
  assigned_p("Error: block_id:termination_method", "weed_trt:site_year") >= alpha &&
  assigned_p("Error: Within", "weed_trt:site_year") >= alpha
cld_eligibility <- tibble(assignment = c("Implemented", "Assigned"),
                          eligible = c(design_lsd, assigned_lsd))
show_table(cld_eligibility, "Overall treatment CLD eligibility")
```

| assignment  | eligible |
|:------------|:---------|
| Implemented | FALSE    |
| Assigned    | FALSE    |

Overall treatment CLD eligibility

``` r
# Site-year means and block stratum are invariant to these within-whole-plot swaps.
assigned_block_aov <- assigned_strata[["Error: block_id"]][[1]]
stopifnot(isTRUE(all.equal(as.numeric(assigned_block_aov["Residuals", "Mean Sq"]),
                           as.numeric(ms_block))),
          isTRUE(all.equal(as.numeric(assigned_block_aov["site_year", "Pr(>F)"]),
                           as.numeric(p_site_year))))
sens_dir <- file.path(tab_dir, "assignment_sensitivity")
dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(assigned_variance, file.path(sens_dir, "variance_components.csv"))
readr::write_csv(assignment_anova, file.path(sens_dir, "design_based_omnibus.csv"))
readr::write_csv(assignment_pooled, file.path(sens_dir, "pooled_omnibus.csv"))
readr::write_csv(assignment_pairs, file.path(sens_dir, "design_based_contrasts.csv"))
readr::write_csv(cld_eligibility, file.path(sens_dir, "cld_eligibility.csv"))
```

``` r
old_par <- par(mfrow = c(1, 2))
plot(fitted(assigned_lm), resid(assigned_lm), xlab = "Fitted seed weight",
     ylab = "Residual", main = "As assigned: residuals vs fitted")
abline(h = 0, lty = 2)
qqnorm(resid(assigned_lm), main = "As assigned: normal Q-Q")
qqline(resid(assigned_lm))
```

![](soybean_seed_revised_files/figure-gfm/assignment-diagnostics-1.png)<!-- -->

``` r
par(old_par)
```

The as-assigned analysis is a sensitivity check, not a replacement for
the implemented management analysis. Unchanged significance decisions do
not establish equivalent effects. The primary dataset and outputs are
unchanged.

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
    ## [19] codetools_0.2-20    carData_3.0-5       htmltools_0.5.8.1  
    ## [22] yaml_2.3.10         Formula_1.2-5       car_3.1-3          
    ## [25] crayon_1.5.3        pillar_1.11.1       nloptr_2.2.1       
    ## [28] MASS_7.3-65         reformulas_0.4.4    abind_1.4-8        
    ## [31] boot_1.3-32         multcomp_1.4-29     nlme_3.1-168       
    ## [34] tidyselect_1.2.1    digest_0.6.37       mvtnorm_1.3-3      
    ## [37] stringi_1.8.7       labeling_0.4.3      splines_4.5.2      
    ## [40] rprojroot_2.1.1     fastmap_1.2.0       grid_4.5.2         
    ## [43] cli_3.6.5           magrittr_2.0.4      survival_3.8-3     
    ## [46] TH.data_1.1-4       withr_3.0.2         scales_1.4.0       
    ## [49] bit64_4.6.0-1       timechange_0.3.0    estimability_1.5.1 
    ## [52] rmarkdown_2.30      bit_4.6.0           ragg_1.5.0         
    ## [55] zoo_1.8-14          hms_1.1.4           coda_0.19-4.1      
    ## [58] evaluate_1.0.5      knitr_1.50          rbibutils_2.3      
    ## [61] rlang_1.1.6         Rcpp_1.1.0          xtable_1.8-4       
    ## [64] glue_1.8.0          vroom_1.6.6         rstudioapi_0.17.1  
    ## [67] minqa_1.2.8         R6_2.6.1            multcompView_0.1-10
    ## [70] systemfonts_1.3.1
