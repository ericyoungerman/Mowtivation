Soybean crop biomass
================

- [Question and experimental design](#question-and-experimental-design)
- [Analysis overview](#analysis-overview)
- [Setup](#setup)
- [Import and validate](#import-and-validate)
- [Prepare subplot observations](#prepare-subplot-observations)
- [Describe the observations](#describe-the-observations)
- [Fit the primary model](#fit-the-primary-model)
- [Evaluate random-effects
  structure](#evaluate-random-effects-structure)
- [Sensitivity to the random-effects
  structure](#sensitivity-to-the-random-effects-structure)
- [Check model assumptions](#check-model-assumptions)
- [Test management system, site-year, and their
  interaction](#test-management-system-site-year-and-their-interaction)
- [Estimated marginal means](#estimated-marginal-means)
- [Hypothesis-aligned management
  comparisons](#hypothesis-aligned-management-comparisons)
- [Fisher’s LSD and letter groups](#fishers-lsd-and-letter-groups)
- [Observed means and SE for manuscript Table
  2](#observed-means-and-se-for-manuscript-table-2)
- [Model-estimated biomass figures](#model-estimated-biomass-figures)
- [Alternative figures: observed means and descriptive
  SEs](#alternative-figures-observed-means-and-descriptive-ses)
- [Site-year comparisons](#site-year-comparisons)
- [Results summary](#results-summary)
- [Appendix: sensitivity to residual
  variance](#appendix-sensitivity-to-residual-variance)
- [Appendix: sensitivity to original randomized
  assignments](#appendix-sensitivity-to-original-randomized-assignments)
- [Reproducibility and remaining
  limitations](#reproducibility-and-remaining-limitations)

# Question and experimental design

Did soybean aboveground biomass differ among five management systems,
and did system differences vary among experiments (site-years)?

The experiment evaluated five management systems in a split-plot design
across three site-years, with four blocks per site-year (60 subplot
observations). Cereal rye termination method was assigned to whole plots
within blocks: moldboard plowing (tilled) or roller-crimping (rolled).
Within tilled whole plots, subplots received cultivation (TIC) or mowing
(TIM). Within rolled whole plots, subplots received no supplemental weed
control (RNO), mowing (RIM), or high-residue cultivation (RIC). One
soybean biomass observation was collected per subplot. Thus, subplots
are the observational units, while comparisons between systems with
different termination methods depend on whole-plot replication. The five
systems are not a fully crossed factorial treatment.

Four reciprocal RIC/RNO treatment swaps occurred within rolled whole
plots: two in Field V in 2023 and one in each 2024 field. The primary
analysis uses management as implemented. The eight affected plot records
are documented in `data/raw/treatment_deviations.csv`. Replication and
whole-plot assignments are unchanged, but subplot assignments depart
from the original randomization. A separate sensitivity analysis
reconstructs the original randomized assignments. RIC received only one
late cultivation event in 2023 rather than the intended repeated
cultivations, which is also relevant to interpretation.

# Analysis overview

This analysis evaluates aboveground soybean crop biomass (kg/ha) across
three site-years. Management system and its interaction with site-year
are included as fixed effects. The random-effects structure reflects the
split-plot randomization, with termination methods assigned to whole
plots and management systems evaluated at the subplot level. Comparisons
between termination methods must therefore account for whole-plot
replication.

Observed means and variability describe the field measurements.
Model-based estimated marginal means, standard errors, and comparisons
provide inference while accounting for the experimental design. Figures
using both approaches are retained for transparent reporting.

# Setup

``` r
library(tidyverse)
library(here)
library(conflicted)
library(WrensBookshelf)
library(lmerTest)
library(emmeans)
# multcomp supplies cld(); multcompView supplies its letter-display algorithm.
# nlme is used via explicit namespace calls in the variance sensitivity check.
for (pkg in c("multcomp", "multcompView", "nlme")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required package is not installed: ", pkg)
  }
}

conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::select)

method_levels <- c("Roller-crimper", "Moldboard plow")
treatment_levels <- c("RNO", "RIM", "RIC", "TIM", "TIC")
treatment_labels <- c(
  RNO = "Rolled,\nno control",
  RIM = "Rolled,\nmowing",
  RIC = "Rolled,\nhigh-residue cultivation",
  TIM = "Tilled,\nmowing",
  TIC = "Tilled,\ncultivation"
)

experiment_labels <- c(
  V_2023 = "2023 – Field V",
  O2E_2024 = "2024 – Field O2 East",
  O2W_2024 = "2024 – Field O2 West"
)

experiment_colors <- setNames(
  WrensBookshelf::WB_brewer(
    name = "WhatWellBuild", n = 5, type = "discrete"
  )[c(1, 3, 5)],
  names(experiment_labels)
)
method_lookup <- c(
  RNO = "Roller-crimper", RIM = "Roller-crimper",
  RIC = "Roller-crimper", TIM = "Moldboard plow",
  TIC = "Moldboard plow"
)

treatment_colors <- setNames(
  WrensBookshelf::WB_brewer(name = "WhatWellBuild", n = 5, type = "discrete"),
  treatment_levels
)

theme_set(theme_classic(base_size = 16))
figure_caption_theme <- theme(
  plot.caption = element_text(size = 10, hjust = 0, lineheight = 1.1)
)
lsd_caption <- paste(
  "Letters: mixed-model Fisher's LSD comparisons at α = 0.05.",
  "Shared letters indicate no significant difference detected, not statistical equivalence.",
  sep = "\n"
)

# Plain tables render in both HTML and GitHub Markdown.
show_table <- function(x, caption, digits = 1) {
  knitr::kable(x, digits = digits, caption = caption)
}

# Use the same degrees-of-freedom method in ANOVA and estimated means.
emm_options(lmer.df = "satterthwaite")

fmt_biomass <- function(x) formatC(x, format = "f", digits = 0, big.mark = ",")
fmt_p <- function(x) {
  if (x < 0.001) "< 0.001" else
    paste("=", formatC(x, format = "f", digits = 3))
}

tab_dir <- here("output", "tables", "soybean_crop_biomass")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
```

# Import and validate

The processed dataset is generated separately in `data_prep.Rmd`; this
analysis uses its biomass values in kg/ha without additional
conversions. Checks require one record per treatment in each of four
blocks within each site-year and ensure that the response is finite and
nonnegative.

``` r
processed_file <- here("data", "processed", "combined_processed.rds")
processed_data <- readRDS(processed_file)
# Identify the exact input without repeating preparation or unit conversions.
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
required <- c(
  "site_year", "block", "treatment", "bean_biomass_kg_ha"
)

missing_columns <- setdiff(required, names(processed_data))

if (length(missing_columns)) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}

plot_data <- processed_data |>
  select(all_of(required)) |>
  mutate(across(c(site_year, block, treatment), as.character))

if (anyNA(plot_data[c("site_year", "block", "treatment")]) ||
    any(vapply(
      plot_data[c("site_year", "block", "treatment")],
      function(x) any(trimws(x) == ""),
      logical(1)
    ))) {
  stop("Missing or blank site-year, block, or treatment identifiers.")
}

if (!setequal(unique(plot_data$site_year), names(experiment_labels))) {
  stop("Site-year identifiers do not match experiment_labels.")
}

if (!setequal(unique(plot_data$treatment), treatment_levels)) {
  stop("Treatment identifiers do not match treatment_levels.")
}

y <- plot_data$bean_biomass_kg_ha

if (!is.numeric(y) || any(!is.finite(y)) || any(y < 0)) {
  stop("Biomass must contain finite, nonnegative numeric values with no missing data.")
}

plot_counts <- plot_data |>
  count(site_year, block, treatment)

block_counts <- plot_counts |>
  count(site_year, block, name = "n_treatments")

experiment_counts <- block_counts |>
  count(site_year, name = "n_blocks")

if (any(plot_counts$n != 1L) ||
    any(block_counts$n_treatments != 5L) ||
    any(experiment_counts$n_blocks != 4L)) {
  stop(
    "Expected one record per treatment, five treatments per block, ",
    "and four blocks per site-year."
  )
}

plot_data <- plot_data |>
  mutate(
    site_year = factor(site_year, levels = names(experiment_labels)),
    treatment = factor(treatment, levels = treatment_levels),
    termination_method = factor(
      unname(method_lookup[as.character(treatment)]),
      levels = method_levels
    ),
    block_id = interaction(site_year, block, drop = TRUE),
    main_plot_id = interaction(
      block_id, termination_method, drop = TRUE
    )
  )

validation_summary <- plot_data |>
  group_by(site_year) |>
  summarise(
    plots = n(),
    blocks = n_distinct(block_id),
    main_plots = n_distinct(main_plot_id),
    min_biomass = min(bean_biomass_kg_ha),
    max_biomass = max(bean_biomass_kg_ha),
    .groups = "drop"
  )

show_table(
  validation_summary,
  "Validated records and soybean biomass range (kg/ha)"
)
```

| site_year | plots | blocks | main_plots | min_biomass | max_biomass |
|:----------|------:|-------:|-----------:|------------:|------------:|
| V_2023    |    20 |      4 |          8 |      3997.4 |      6923.5 |
| O2E_2024  |    20 |      4 |          8 |      7159.3 |      9524.1 |
| O2W_2024  |    20 |      4 |          8 |      6446.0 |     10173.1 |

Validated records and soybean biomass range (kg/ha)

# Prepare subplot observations

Each subplot contributes one biomass observation, so no within-subplot
averaging is needed. Sum contrasts support Type III fixed-effect tests
in the model containing the management-system-by-site-year interaction.

``` r
biomass_data <- plot_data

contrasts(biomass_data$treatment) <- contr.sum(5)
contrasts(biomass_data$site_year) <- contr.sum(3)
```

# Describe the observations

The table summarizes observed means and standard deviations for each
management system within each site-year. Standard deviations describe
variation among the four subplot measurements and are not model-based
standard errors.

``` r
biomass_summary <- biomass_data |>
  group_by(site_year, treatment) |>
  summarise(
    n_plots = n(),
    mean_biomass = mean(bean_biomass_kg_ha),
    sd_biomass = sd(bean_biomass_kg_ha),
    .groups = "drop"
  )

show_table(
  biomass_summary,
  "Observed subplot soybean biomass: mean and SD (kg/ha)"
)
```

| site_year | treatment | n_plots | mean_biomass | sd_biomass |
|:----------|:----------|--------:|-------------:|-----------:|
| V_2023    | RNO       |       4 |       4731.6 |      509.9 |
| V_2023    | RIM       |       4 |       4552.4 |      353.6 |
| V_2023    | RIC       |       4 |       5167.6 |     1056.0 |
| V_2023    | TIM       |       4 |       5072.6 |     1072.4 |
| V_2023    | TIC       |       4 |       5637.2 |      883.0 |
| O2E_2024  | RNO       |       4 |       8570.2 |      693.2 |
| O2E_2024  | RIM       |       4 |       8061.0 |      445.9 |
| O2E_2024  | RIC       |       4 |       8239.4 |      939.7 |
| O2E_2024  | TIM       |       4 |       9086.5 |      429.0 |
| O2E_2024  | TIC       |       4 |       8878.4 |      120.2 |
| O2W_2024  | RNO       |       4 |       7791.9 |     1047.3 |
| O2W_2024  | RIM       |       4 |       7593.6 |      426.1 |
| O2W_2024  | RIC       |       4 |       7653.3 |      750.7 |
| O2W_2024  | TIM       |       4 |       9261.5 |      754.3 |
| O2W_2024  | TIC       |       4 |       9544.9 |      682.1 |

Observed subplot soybean biomass: mean and SD (kg/ha)

The exploratory figure displays individual observations and arithmetic
means. It helps reveal site-year differences and differences in observed
spread before fitting the mixed model.

``` r
ggplot(biomass_data, aes(treatment, bean_biomass_kg_ha)) +
  geom_point(
    aes(color = treatment),
    position = position_jitter(width = 0.12, height = 0, seed = 123),
    size = 2.5,
    alpha = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 18,
    size = 4,
    color = "black"
  ) +
  facet_wrap(
    ~site_year,
    labeller = labeller(site_year = experiment_labels)
  ) +
  scale_color_manual(values = treatment_colors, guide = "none") +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(
    x = "Management system",
    y = "Soybean crop biomass (kg/ha)",
    caption = paste(
      "Colored points are subplot observations;",
      "black diamonds are treatment means."
    )
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    plot.caption = element_text(size = 10, hjust = 0)
  )
```

![](soybean_biomass_revised_files/figure-gfm/observed-figure-1.png)<!-- -->

# Fit the primary model

The initial model includes block and termination whole-plot random
intercepts. Management system and site-year, including their
interaction, are fixed effects. The interaction is retained so that
comparisons can be estimated separately by site-year or averaged equally
across site-years, regardless of the interaction p-value. Site-year is
fixed, so inference describes these three observed experiments. Unique
block IDs nest blocks within site-years, and main-plot IDs identify
individual termination main plots within blocks. A whole-plot intercept
models correlation among its subplots. With one observation per subplot,
a separate subplot intercept cannot be distinguished from residual
error. The model assumes homogeneous residual variance.

``` r
biomass_model_full <- lmerTest::lmer(
  bean_biomass_kg_ha ~ treatment * site_year +
    (1 | block_id) + (1 | main_plot_id),
  data = biomass_data,
  REML = TRUE
)
```

# Evaluate random-effects structure

The initial model estimates negligible additional block-level variance
and is not technically singular in the corrected dataset. We retain it
for documentation and use the simpler model with the whole-plot
intercept as before. The latter preserves within-whole-plot correlation.
The sensitivity check below evaluates whether dropping the block
intercept changes inference.

``` r
show_table(
  as.data.frame(lme4::VarCorr(biomass_model_full)) |>
    transmute(component = grp, variance = vcov, SD = sdcor),
  "Variance components for initial biomass model", digits = 1
)
```

| component    | variance |    SD |
|:-------------|---------:|------:|
| main_plot_id | 212015.3 | 460.5 |
| block_id     |      0.0 |   0.1 |
| Residual     | 323488.4 | 568.8 |

Variance components for initial biomass model

``` r
cat("Initial model singular:", lme4::isSingular(biomass_model_full), "\n")
```

    ## Initial model singular: FALSE

``` r
biomass_model <- lmerTest::lmer(
  bean_biomass_kg_ha ~ treatment * site_year +
    (1 | main_plot_id),
  data = biomass_data,
  REML = TRUE
)

cat(
  "Biomass model singular:",
  lme4::isSingular(biomass_model, tol = 1e-4),
  "\n"
)
```

    ## Biomass model singular: FALSE

# Sensitivity to the random-effects structure

The initial model includes a block intercept whose estimated variance is
near zero. To check whether omitting it changes inference, compare the
treatment estimated marginal means and their SEs from both models,
averaging site-years equally. We also compare all pairwise treatment
contrasts. This is a sensitivity check, not a new model-selection test.
Subsequent results continue to use the simpler `biomass_model`.

``` r
full_emm <- emmeans(biomass_model_full, ~ treatment, weights = "equal")
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
simple_emm <- emmeans(biomass_model, ~ treatment, weights = "equal")
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
sensitivity_means <- as.data.frame(summary(full_emm)) |>
  select(treatment, full_mean = emmean, full_SE = SE, full_df = df) |>
  left_join(
    as.data.frame(summary(simple_emm)) |>
      select(treatment, simple_mean = emmean, simple_SE = SE, simple_df = df),
    by = "treatment"
  ) |>
  mutate(
    mean_difference = simple_mean - full_mean,
    SE_difference = simple_SE - full_SE
  )

show_table(
  sensitivity_means,
  "Treatment EMM sensitivity to the random-effects structure (kg/ha)",
  digits = 2
)
```

| treatment | full_mean | full_SE | full_df | simple_mean | simple_SE | simple_df | mean_difference | SE_difference |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| RNO | 7031.20 | 211.25 | 36.3 | 7031.20 | 211.25 | 36.3 | 0 | 0 |
| RIM | 6735.67 | 211.25 | 36.3 | 6735.67 | 211.25 | 36.3 | 0 | 0 |
| RIC | 7020.12 | 211.25 | 36.3 | 7020.12 | 211.25 | 36.3 | 0 | 0 |
| TIM | 7806.88 | 211.25 | 36.3 | 7806.87 | 211.25 | 36.3 | 0 | 0 |
| TIC | 8020.17 | 211.25 | 36.3 | 8020.17 | 211.25 | 36.3 | 0 | 0 |

Treatment EMM sensitivity to the random-effects structure (kg/ha)

``` r
full_pairs <- as.data.frame(summary(pairs(full_emm, adjust = "none"))) |>
  select(contrast, full_estimate = estimate, full_SE = SE,
         full_df = df, full_p = p.value)
simple_pairs <- as.data.frame(summary(pairs(simple_emm, adjust = "none"))) |>
  select(contrast, simple_estimate = estimate, simple_SE = SE,
         simple_df = df, simple_p = p.value)

sensitivity_pairs <- full_pairs |>
  left_join(simple_pairs, by = "contrast") |>
  mutate(
    estimate_difference = simple_estimate - full_estimate,
    SE_difference = simple_SE - full_SE
  )

show_table(
  sensitivity_pairs,
  "Pairwise treatment-contrast sensitivity (kg/ha; unadjusted p-values)",
  digits = 4
)
```

| contrast | full_estimate | full_SE | full_df | full_p | simple_estimate | simple_SE | simple_df | simple_p | estimate_difference | SE_difference |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RNO - RIM | 295.5333 | 232.1954 | 27.3466 | 0.2138 | 295.5333 | 232.1925 | 27.3471 | 0.2138 | 0 | -0.0029 |
| RNO - RIC | 11.0833 | 232.1954 | 27.3466 | 0.9623 | 11.0833 | 232.1925 | 27.3471 | 0.9623 | 0 | -0.0029 |
| RNO - TIM | -775.6750 | 298.7484 | 36.3026 | 0.0135 | -775.6750 | 298.7507 | 36.3007 | 0.0135 | 0 | 0.0023 |
| RNO - TIC | -988.9667 | 298.7484 | 36.3026 | 0.0021 | -988.9667 | 298.7507 | 36.3007 | 0.0021 | 0 | 0.0023 |
| RIM - RIC | -284.4500 | 232.1954 | 27.3466 | 0.2310 | -284.4500 | 232.1925 | 27.3471 | 0.2310 | 0 | -0.0029 |
| RIM - TIM | -1071.2083 | 298.7484 | 36.3026 | 0.0010 | -1071.2083 | 298.7507 | 36.3007 | 0.0010 | 0 | 0.0023 |
| RIM - TIC | -1284.5000 | 298.7484 | 36.3026 | 0.0001 | -1284.5000 | 298.7507 | 36.3007 | 0.0001 | 0 | 0.0023 |
| RIC - TIM | -786.7583 | 298.7484 | 36.3026 | 0.0123 | -786.7583 | 298.7507 | 36.3007 | 0.0123 | 0 | 0.0023 |
| RIC - TIC | -1000.0500 | 298.7484 | 36.3026 | 0.0019 | -1000.0500 | 298.7507 | 36.3007 | 0.0019 | 0 | 0.0023 |
| TIM - TIC | -213.2917 | 232.1954 | 27.3466 | 0.3663 | -213.2917 | 232.1925 | 27.3471 | 0.3663 | 0 | -0.0029 |

Pairwise treatment-contrast sensitivity (kg/ha; unadjusted p-values)

``` r
# Compare both reporting procedures, using the same families in each model.
sensitivity_decisions <- tibble(
  procedure = c("Fisher's LSD (unadjusted)", "Tukey (ten comparisons)"),
  changed_decisions = vapply(c("none", "tukey"), function(adjustment) {
    full_p <- as.data.frame(summary(pairs(full_emm, adjust = adjustment)))$p.value
    simple_p <- as.data.frame(summary(pairs(simple_emm, adjust = adjustment)))$p.value
    sum((full_p < 0.05) != (simple_p < 0.05))
  }, integer(1))
)
show_table(sensitivity_decisions, "Changes in pairwise decisions at α = 0.05", digits = 0)
```

| procedure                 | changed_decisions |
|:--------------------------|------------------:|
| Fisher’s LSD (unadjusted) |                 0 |
| Tukey (ten comparisons)   |                 0 |

Changes in pairwise decisions at α = 0.05

The initial model’s estimated block variance was 1.48e-02. Dropping that
intercept changes pooled treatment means by at most 2.73e-12 kg/ha and
pairwise contrast SEs by at most 2.92e-03 kg/ha. There are 0 changed
decisions across the two comparison procedures. These checks assess
numerical stability, not whether blocking was unnecessary in the design.
EMMs are compared using means, SEs, and degrees of freedom; p-values
test treatment differences rather than whether an individual biomass
mean differs from zero.

# Check model assumptions

Variance components quantify the remaining between-whole-plot and
residual variation **after accounting for the fixed effects**. They do
not measure the amount of biomass variation caused by termination
method. The plots assess residual spread and approximate normality; they
do not prove the assumptions.

``` r
variance_table <- as.data.frame(lme4::VarCorr(biomass_model)) |>
  transmute(
    component = grp,
    variance = vcov,
    SD = sdcor
  )

show_table(
  variance_table,
  "Variance components for soybean biomass (kg/ha)",
  digits = 1
)
```

| component    | variance |    SD |
|:-------------|---------:|------:|
| main_plot_id | 212031.7 | 460.5 |
| Residual     | 323480.2 | 568.8 |

Variance components for soybean biomass (kg/ha)

``` r
cat(
  "Singular fit:",
  lme4::isSingular(biomass_model, tol = 1e-4),
  "\n"
)
```

    ## Singular fit: FALSE

``` r
diag_data <- biomass_data |>
  mutate(
    fitted = fitted(biomass_model),
    residual = residuals(biomass_model)
  )
```

``` r
ggplot(diag_data, aes(fitted, residual, color = site_year)) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_point(size = 2.5) +
  scale_x_continuous(labels = scales::label_comma()) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(
    x = "Fitted soybean biomass (kg/ha)",
    y = "Residual (kg/ha)",
    color = "Site-year"
  )
```

![](soybean_biomass_revised_files/figure-gfm/residual-diagnostics-1.png)<!-- -->

``` r
ggplot(diag_data, aes(sample = residual)) +
  stat_qq() +
  stat_qq_line() +
  labs(
    x = "Theoretical normal quantile",
    y = "Residual quantile"
  )
```

![](soybean_biomass_revised_files/figure-gfm/residual-diagnostics-2.png)<!-- -->

``` r
ggplot(diag_data, aes(site_year, residual, color = treatment)) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_point(
    position = position_jitter(width = 0.08, height = 0, seed = 123),
    size = 2.5
  ) +
  scale_color_manual(values = treatment_colors) +
  scale_x_discrete(labels = experiment_labels) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(
    x = NULL,
    y = "Residual (kg/ha)",
    color = "Management system"
  )
```

![](soybean_biomass_revised_files/figure-gfm/residual-diagnostics-3.png)<!-- -->

# Test management system, site-year, and their interaction

Type III tests use Satterthwaite degrees of freedom with sum contrasts.
The management-system test addresses mean differences averaged over the
three site-years; the interaction assesses evidence that those
differences vary across site-years.

``` r
biomass_anova <- anova(
  biomass_model,
  type = 3,
  ddf = "Satterthwaite"
)

show_table(
  as.data.frame(biomass_anova) |>
    tibble::rownames_to_column("term"),
  "Type III ANOVA for soybean biomass",
  digits = 3
)
```

| term                |   Sum Sq |    Mean Sq | NumDF |  DenDF | F value | Pr(\>F) |
|:--------------------|---------:|-----------:|------:|-------:|--------:|--------:|
| treatment           |  6370908 |  1592727.0 |     4 | 33.429 |   4.924 |   0.003 |
| site_year           | 58348567 | 29174283.3 |     2 | 17.483 |  90.189 |   0.000 |
| treatment:site_year |  2906749 |   363343.6 |     8 | 33.429 |   1.123 |   0.373 |

Type III ANOVA for soybean biomass

``` r
readr::write_csv(as.data.frame(biomass_anova) |> tibble::rownames_to_column("term"),
                 file.path(tab_dir, "primary_model_anova.csv"))
```

The management-system test gave F = 4.924 (p = 0.003), and the site-year
test gave F = 90.189 (p \< 0.001). The interaction gave F = 1.123 (p =
0.373). A nonsignificant interaction does not establish identical system
effects. The interaction remains in the model regardless of this test.

# Estimated marginal means

Model-based means average the three site-years equally. Because the
design is balanced, these may coincide closely with the observed
treatment means. Model-based SEs reflect the covariance structure and
should not be confused with the descriptive SEs calculated from raw
subplot observations.

``` r
biomass_emm <- simple_emm

biomass_emm_table <- as.data.frame(summary(biomass_emm)) |>
  select(treatment, emmean, SE, df, lower.CL, upper.CL)

show_table(
  biomass_emm_table,
  "Estimated marginal mean soybean biomass by management system (kg/ha)",
  digits = 1
)
```

| treatment | emmean |    SE |   df | lower.CL | upper.CL |
|:----------|-------:|------:|-----:|---------:|---------:|
| RNO       | 7031.2 | 211.2 | 36.3 |   6602.9 |   7459.5 |
| RIM       | 6735.7 | 211.2 | 36.3 |   6307.4 |   7164.0 |
| RIC       | 7020.1 | 211.2 | 36.3 |   6591.8 |   7448.4 |
| TIM       | 7806.9 | 211.2 | 36.3 |   7378.6 |   8235.2 |
| TIC       | 8020.2 | 211.2 | 36.3 |   7591.9 |   8448.5 |

Estimated marginal mean soybean biomass by management system (kg/ha)

``` r
readr::write_csv(biomass_emm_table,
                 file.path(tab_dir, "treatment_model_means.csv"))
```

The following estimates retain the interaction and describe each
site-year separately. SEs come from the primary common-variance mixed
model. No additional site-year-specific pairwise tests are introduced.

``` r
biomass_cell_emm <- emmeans(biomass_model, ~ treatment | site_year)
biomass_cell_table <- as.data.frame(summary(biomass_cell_emm)) |>
  mutate(site_year = unname(experiment_labels[as.character(site_year)]),
         `Estimated mean ± SE (kg/ha)` = sprintf("%.0f ± %.0f", emmean, SE)) |>
  select(site_year, treatment, `Estimated mean ± SE (kg/ha)`) |>
  pivot_wider(names_from = treatment, values_from = `Estimated mean ± SE (kg/ha)`)
show_table(biomass_cell_table, "Model-estimated treatment means ± SE within site-year (kg/ha)")
```

| site_year            | RNO        | RIM        | RIC        | TIM        | TIC        |
|:---------------------|:-----------|:-----------|:-----------|:-----------|:-----------|
| 2023 – Field V       | 4732 ± 366 | 4552 ± 366 | 5168 ± 366 | 5073 ± 366 | 5637 ± 366 |
| 2024 – Field O2 East | 8570 ± 366 | 8061 ± 366 | 8239 ± 366 | 9086 ± 366 | 8878 ± 366 |
| 2024 – Field O2 West | 7792 ± 366 | 7594 ± 366 | 7653 ± 366 | 9261 ± 366 | 9545 ± 366 |

Model-estimated treatment means ± SE within site-year (kg/ha)

``` r
readr::write_csv(as.data.frame(summary(biomass_cell_emm)),
                 file.path(tab_dir, "site_year_treatment_model_means.csv"))
```

# Hypothesis-aligned management comparisons

The original experiment specified three primary comparisons for **weed
biomass and grain yield**: TIC versus TIM, RIM versus RNO, and RIC
versus RNO. Soybean crop biomass is a supporting response, so the same
three comparisons are presented here to aid interpretation, not as
additional primary hypotheses. The pooled estimated marginal means
weight site-years equally. Unadjusted, two-sided pairwise contrasts are
reported as LSD-style tests, consistent with the general post-hoc
approach below. These do not control family-wise error.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC.
biomass_targeted <- emmeans::contrast(
  biomass_emm,
  method = list(
    "TIC - TIM" = c(0, 0, 0, -1, 1),
    "RIM - RNO" = c(-1, 1, 0, 0, 0),
    "RIC - RNO" = c(-1, 0, 1, 0, 0)
  )
)
biomass_targeted_table <- as.data.frame(
  summary(biomass_targeted, infer = c(TRUE, TRUE), adjust = "none")
) |>
  dplyr::select(contrast, estimate, SE, df, lower.CL, upper.CL, t.ratio, p.value)
show_table(biomass_targeted_table,
           "Hypothesis-aligned soybean biomass comparisons (unadjusted)", digits = 3)
```

| contrast  | estimate |      SE |     df | lower.CL | upper.CL | t.ratio | p.value |
|:----------|---------:|--------:|-------:|---------:|---------:|--------:|--------:|
| TIC - TIM |  213.292 | 232.193 | 27.347 | -262.845 |  689.429 |   0.919 |   0.366 |
| RIM - RNO | -295.533 | 232.193 | 27.347 | -771.670 |  180.604 |  -1.273 |   0.214 |
| RIC - RNO |  -11.083 | 232.193 | 27.347 | -487.220 |  465.054 |  -0.048 |   0.962 |

Hypothesis-aligned soybean biomass comparisons (unadjusted)

``` r
readr::write_csv(biomass_targeted_table,
                 file.path(tab_dir, "hypothesis_aligned_comparisons_unadjusted.csv"))
```

# Fisher’s LSD and letter groups

Fisher’s LSD-style pairwise comparisons are based on unadjusted tests of
model-estimated treatment means. The significant overall
management-system ANOVA provides the omnibus test for the current
protected-LSD interpretation. The CLD assigns `a` to the highest
estimated mean. Because the code computes pairwise comparisons
regardless of the omnibus result, if the ANOVA changes in a future data
update, the LSD interpretation and figure letters must be revisited.
Protected LSD does not control family-wise error across all ten
comparisons. Shared letters indicate a difference was not detected,
**not** that treatments are equivalent.

``` r
# Fisher's LSD: unadjusted pairwise comparisons.
crop_biomass_lsd <- pairs(biomass_emm, adjust = "none")

show_table(
  as.data.frame(summary(crop_biomass_lsd)) |>
    select(contrast, estimate, SE, df, t.ratio, p.value),
  "Fisher's LSD comparisons among management systems (kg/ha)",
  digits = 3
)
```

| contrast  |  estimate |      SE |     df | t.ratio | p.value |
|:----------|----------:|--------:|-------:|--------:|--------:|
| RNO - RIM |   295.533 | 232.193 | 27.347 |   1.273 |   0.214 |
| RNO - RIC |    11.083 | 232.193 | 27.347 |   0.048 |   0.962 |
| RNO - TIM |  -775.675 | 298.751 | 36.301 |  -2.596 |   0.014 |
| RNO - TIC |  -988.967 | 298.751 | 36.301 |  -3.310 |   0.002 |
| RIM - RIC |  -284.450 | 232.193 | 27.347 |  -1.225 |   0.231 |
| RIM - TIM | -1071.208 | 298.751 | 36.301 |  -3.586 |   0.001 |
| RIM - TIC | -1284.500 | 298.751 | 36.301 |  -4.300 |   0.000 |
| RIC - TIM |  -786.758 | 298.751 | 36.301 |  -2.633 |   0.012 |
| RIC - TIC | -1000.050 | 298.751 | 36.301 |  -3.347 |   0.002 |
| TIM - TIC |  -213.292 | 232.193 | 27.347 |  -0.919 |   0.366 |

Fisher’s LSD comparisons among management systems (kg/ha)

``` r
# Compact letter display, ordered from highest to lowest biomass.
crop_biomass_cld <- multcomp::cld(
  biomass_emm,
  adjust = "none",
  Letters = letters,
  sort = TRUE,
  reversed = TRUE
) |>
  as.data.frame() |>
  mutate(
    .group = gsub("\\s+", "", .group),
    treatment = factor(treatment, levels = treatment_levels)
  )

show_table(
  crop_biomass_cld |>
    select(treatment, emmean, SE, .group),
  "Fisher's LSD groupings for soybean crop biomass",
  digits = 1
)
```

|     | treatment | emmean |    SE | .group |
|:----|:----------|-------:|------:|:-------|
| 2   | TIC       | 8020.2 | 211.2 | a      |
| 3   | TIM       | 7806.9 | 211.2 | a      |
| 1   | RNO       | 7031.2 | 211.2 | b      |
| 4   | RIC       | 7020.1 | 211.2 | b      |
| 5   | RIM       | 6735.7 | 211.2 | b      |

Fisher’s LSD groupings for soybean crop biomass

``` r
readr::write_csv(as.data.frame(summary(crop_biomass_lsd)) |>
                   select(contrast, estimate, SE, df, t.ratio, p.value),
                 file.path(tab_dir, "treatment_comparisons_fisher_lsd.csv"))
```

# Observed means and SE for manuscript Table 2

The following table reports observed soybean aboveground biomass means
and standard errors across the three site-years for each management
system. With four subplot observations per site-year, each system
contributes 12 observations. These descriptive SEs pool site-year and
within-site-year variation; they are not the model-based precision of
treatment comparisons. Letters are from the mixed-model Fisher’s LSD
comparisons above, not tests of the raw SEs.

``` r
biomass_manuscript_summary <- biomass_data |>
  group_by(treatment) |>
  summarise(
    n = n(),
    mean_biomass = mean(bean_biomass_kg_ha),
    sd_biomass = sd(bean_biomass_kg_ha),
    se_biomass = sd_biomass / sqrt(n),
    .groups = "drop"
  ) |>
  left_join(
    crop_biomass_cld |>
      select(treatment, .group),
    by = "treatment"
  ) |>
  arrange(treatment)

show_table(
  biomass_manuscript_summary,
  "Observed soybean crop biomass by management system: mean ± SE (kg/ha); model-based LSD letters",
  digits = 1
)
```

| treatment |   n | mean_biomass | sd_biomass | se_biomass | .group |
|:----------|----:|-------------:|-----------:|-----------:|:-------|
| RNO       |  12 |       7031.2 |     1869.7 |      539.7 | b      |
| RIM       |  12 |       6735.7 |     1666.6 |      481.1 | b      |
| RIC       |  12 |       7020.1 |     1622.6 |      468.4 | b      |
| TIM       |  12 |       7806.9 |     2145.3 |      619.3 | a      |
| TIC       |  12 |       8020.2 |     1876.6 |      541.7 | a      |

Observed soybean crop biomass by management system: mean ± SE (kg/ha);
model-based LSD letters

``` r
readr::write_csv(
  biomass_manuscript_summary,
  file.path(tab_dir, "treatment_raw_means_se_for_manuscript.csv")
)
```

# Model-estimated biomass figures

The first figure shows management-system estimated marginal means with
model-based SEs and model-derived Fisher’s LSD groupings. Its error bars
reflect precision under the fitted model, not the observed
within-treatment spread. The interaction remains in the model when means
are averaged over site-years.

``` r
crop_biomass_treatment_data <- crop_biomass_cld |>
  mutate(label_y = emmean + SE + 250)

crop_biomass_treatment_fig <- ggplot(
  crop_biomass_treatment_data,
  aes(x = treatment, y = emmean, fill = treatment)
) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(ymin = emmean - SE, ymax = emmean + SE),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_text(
    aes(y = label_y, label = .group),
    size = 6,
    color = "black"
  ) +
  scale_fill_manual(values = treatment_colors, guide = "none") +
  scale_x_discrete(labels = treatment_labels) +
  scale_y_continuous(
    labels = scales::label_comma(),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Management system",
    y = "Soybean crop biomass (kg/ha)",
    caption = paste("Model-estimated means, averaged equally across site-years; error bars: ±1 model-based SE.",
                    lsd_caption, sep = "\n")
  ) +
  theme_classic(base_size = 16) + figure_caption_theme

crop_biomass_treatment_fig
```

![](soybean_biomass_revised_files/figure-gfm/crop-biomass-treatment-figure-1.png)<!-- -->

``` r
dir.create(here("figures", "soybean_crop_biomass"), showWarnings = FALSE, recursive = TRUE)
ggsave(
  here("figures", "soybean_crop_biomass", "treatment_model.png"),
  plot = crop_biomass_treatment_fig,
  width = 9, height = 6, dpi = 300, bg = "white"
)
```

# Alternative figures: observed means and descriptive SEs

These figures show arithmetic means and descriptive SEs calculated from
the observations. They reuse the **model-derived** Fisher’s LSD letters
rather than testing differences using raw SEs. The error bars and
letters thus represent different quantities. For a given management
system, the 12 observations come from distinct whole plots across three
site-years. Its descriptive SE pools site-year differences with
within-site-year variation and does not represent the precision of an
equally weighted, site-year-adjusted treatment mean.

``` r
crop_biomass_treatment_raw <- biomass_data |>
  group_by(treatment) |>
  summarise(
    n = n(),
    mean_biomass = mean(bean_biomass_kg_ha),
    sd_biomass = sd(bean_biomass_kg_ha),
    se_biomass = sd_biomass / sqrt(n),
    .groups = "drop"
  ) |>
  left_join(
    crop_biomass_cld |>
      select(treatment, .group),
    by = "treatment"
  ) |>
  mutate(label_y = mean_biomass + se_biomass + 250)

crop_biomass_treatment_raw_fig <- ggplot(
  crop_biomass_treatment_raw,
  aes(x = treatment, y = mean_biomass, fill = treatment)
) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(
      ymin = mean_biomass - se_biomass,
      ymax = mean_biomass + se_biomass
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_text(
    aes(y = label_y, label = .group),
    size = 6
  ) +
  scale_fill_manual(values = treatment_colors, guide = "none") +
  scale_x_discrete(labels = treatment_labels) +
  scale_y_continuous(
    labels = scales::label_comma(),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Management system",
    y = "Soybean crop biomass (kg/ha)",
    caption = paste("Observed arithmetic means; error bars: ±1 descriptive SE (SD/√12), pooling site-years.",
                    "Letters compare model-estimated means averaged equally across site-years.",
                    lsd_caption, sep = "\n")
  ) +
  theme_classic(base_size = 16) + figure_caption_theme

crop_biomass_treatment_raw_fig
```

![](soybean_biomass_revised_files/figure-gfm/crop-biomass-treatment-raw-figure-1.png)<!-- -->

``` r
ggsave(
  here("figures", "soybean_crop_biomass", "treatment_raw.png"),
  plot = crop_biomass_treatment_raw_fig,
  width = 9, height = 6, dpi = 300, bg = "white"
)
```

# Site-year comparisons

Site-year estimated marginal means average equally across the five
management systems. Fisher’s LSD letters summarize model-based
comparisons among the three experiments; these should be understood as
comparisons among the observed site-years rather than an isolated causal
effect of calendar year.

``` r
crop_biomass_year_emm <- emmeans(
  biomass_model,
  ~ site_year,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
crop_biomass_year_lsd <- pairs(
  crop_biomass_year_emm,
  adjust = "none"
)

show_table(
  as.data.frame(summary(crop_biomass_year_lsd)) |>
    select(contrast, estimate, SE, df, t.ratio, p.value),
  "Fisher's LSD comparisons among site-years (kg/ha)",
  digits = 3
)
```

| contrast            |  estimate |      SE |     df | t.ratio | p.value |
|:--------------------|----------:|--------:|-------:|--------:|--------:|
| V_2023 - O2E_2024   | -3534.830 | 295.764 | 17.483 | -11.952 |   0.000 |
| V_2023 - O2W_2024   | -3336.745 | 295.764 | 17.483 | -11.282 |   0.000 |
| O2E_2024 - O2W_2024 |   198.085 | 295.764 | 17.483 |   0.670 |   0.512 |

Fisher’s LSD comparisons among site-years (kg/ha)

``` r
crop_biomass_year_data <- multcomp::cld(
  crop_biomass_year_emm,
  adjust = "none",
  Letters = letters,
  sort = TRUE,
  reversed = TRUE
) |>
  as.data.frame() |>
  mutate(
    site_year = factor(site_year, levels = names(experiment_labels)),
    .group = gsub("\\s+", "", .group),
    label_y = emmean + SE + 250
  )

crop_biomass_year_fig <- ggplot(
  crop_biomass_year_data,
  aes(x = site_year, y = emmean, fill = site_year)
) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(ymin = emmean - SE, ymax = emmean + SE),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_text(
    aes(y = label_y, label = .group),
    size = 6
  ) +
  scale_fill_manual(values = experiment_colors, guide = "none") +
  scale_x_discrete(labels = experiment_labels) +
  scale_y_continuous(
    labels = scales::label_comma(),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Site-year",
    y = "Soybean crop biomass (kg/ha)",
    caption = paste("Model-estimated means, averaged equally across five systems; error bars: ±1 model-based SE.",
                    lsd_caption, sep = "\n")
  ) +
  theme_classic(base_size = 16) + figure_caption_theme

crop_biomass_year_fig
```

![](soybean_biomass_revised_files/figure-gfm/crop-biomass-site-year-figure-1.png)<!-- -->

``` r
ggsave(
  here("figures", "soybean_crop_biomass", "site_year_model.png"),
  plot = crop_biomass_year_fig,
  width = 9, height = 6, dpi = 300, bg = "white"
)

readr::write_csv(as.data.frame(summary(crop_biomass_year_emm)),
                 file.path(tab_dir, "site_year_model_means.csv"))
readr::write_csv(as.data.frame(summary(crop_biomass_year_lsd)) |>
                   select(contrast, estimate, SE, df, t.ratio, p.value),
                 file.path(tab_dir, "site_year_comparisons_fisher_lsd.csv"))
```

For comparison, the observed site-year figure uses the 20 subplot values
per experiment. Its descriptive SE ignores within-whole-plot
correlation, so it should not be interpreted as design-adjusted
precision for testing site-year differences.

``` r
crop_biomass_year_raw <- biomass_data |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean_biomass = mean(bean_biomass_kg_ha),
    sd_biomass = sd(bean_biomass_kg_ha),
    se_biomass = sd_biomass / sqrt(n),
    .groups = "drop"
  ) |>
  left_join(
    crop_biomass_year_data |>
      select(site_year, .group),
    by = "site_year"
  ) |>
  mutate(label_y = mean_biomass + se_biomass + 250)

crop_biomass_year_raw_fig <- ggplot(
  crop_biomass_year_raw,
  aes(x = site_year, y = mean_biomass, fill = site_year)
) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(
      ymin = mean_biomass - se_biomass,
      ymax = mean_biomass + se_biomass
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_text(
    aes(y = label_y, label = .group),
    size = 6
  ) +
  scale_fill_manual(values = experiment_colors, guide = "none") +
  scale_x_discrete(labels = experiment_labels) +
  scale_y_continuous(
    labels = scales::label_comma(),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Site-year",
    y = "Soybean crop biomass (kg/ha)",
    caption = paste("Observed arithmetic means; error bars: ±1 descriptive SE (SD/√20), ignoring whole-plot correlation.",
                    "Letters compare model-estimated site-year means averaged equally across five systems.",
                    lsd_caption, sep = "\n")
  ) +
  theme_classic(base_size = 16) + figure_caption_theme

crop_biomass_year_raw_fig
```

![](soybean_biomass_revised_files/figure-gfm/crop-biomass-site-year-raw-figure-1.png)<!-- -->

``` r
ggsave(
  here("figures", "soybean_crop_biomass", "site_year_raw.png"),
  plot = crop_biomass_year_raw_fig,
  width = 9, height = 6, dpi = 300, bg = "white"
)
```

# Results summary

Across the three observed site-years, soybean crop biomass differed
among the five management systems (p = 0.003) and among site-years (p \<
0.001). There was no statistically significant treatment-by-site-year
interaction (p = 0.373), but the model retains it to estimate system
means within individual site-years.

Estimated means were RNO: 7,031; RIM: 6,736; RIC: 7,020; TIM: 7,807;
TIC: 8,020 kg/ha. The tilled systems generally had higher biomass than
the roller-crimped systems. Fisher’s LSD detected differences in 6 of
the ten pairwise management-system comparisons. The three
hypothesis-aligned comparisons are reported separately as unadjusted
contrasts, but soybean biomass was not one of the original primary
hypothesis outcomes. These system comparisons do not isolate the causal
contribution of termination method because the five systems are not a
fully crossed factorial.

Biomass was lower in 2023 Field V than in either 2024 experiment; the
two 2024 site-years did not differ by LSD (p = 0.512). These are
comparisons among observed experiments, not isolated effects of calendar
year. The primary comparisons use implemented management labels. The
RIC/RNO swaps represent departures from subplot randomization; the
as-assigned sensitivity analysis below assesses their influence on
inference.

Differences in soybean establishment, competition from living cereal
rye, planting conditions, and residue effects are possible explanations,
not mechanisms demonstrated by this biomass analysis. Greater crop
biomass does not necessarily imply greater grain yield; interpret these
results alongside establishment, weed biomass, and grain-yield analyses.

# Appendix: sensitivity to residual variance

The primary model assumes one residual variance across site-years.
Conditional residual plots assess spread and normality but do not prove
these assumptions. This check retains the treatment-by-site-year
interaction and whole-plot random intercept while allowing residual SD
to differ among site-years. It does not change treatment assignments or
replace the primary model.

``` r
# Fit both versions with the same engine and fixed effects. Their REML
# likelihoods are comparable because only the covariance structure changes.
# Pass contrasts through nlme's argument, rather than factor attributes:
# this avoids contrast-attribute warnings when emmeans reconstructs its grid.
variance_data <- biomass_data
contrasts(variance_data$treatment) <- NULL
contrasts(variance_data$site_year) <- NULL
variance_equal <- nlme::lme(
  fixed = bean_biomass_kg_ha ~ treatment * site_year,
  random = ~ 1 | main_plot_id,
  data = variance_data, method = "REML",
  contrasts = list(treatment = contr.sum(5), site_year = contr.sum(3))
)
variance_by_year <- nlme::lme(
  fixed = bean_biomass_kg_ha ~ treatment * site_year,
  random = ~ 1 | main_plot_id,
  weights = nlme::varIdent(form = ~ 1 | site_year),
  data = variance_data, method = "REML",
  contrasts = list(treatment = contr.sum(5), site_year = contr.sum(3))
)
variance_comparison <- as.data.frame(anova(variance_equal, variance_by_year))
show_table(variance_comparison |>
             select(-call) |> tibble::rownames_to_column("model"),
           "Common versus site-year-specific residual variance (REML)", digits = 3)
```

| model            | Model |  df |     AIC |     BIC |   logLik | Test   | L.Ratio | p-value |
|:-----------------|------:|----:|--------:|--------:|---------:|:-------|--------:|--------:|
| variance_equal   |     1 |  17 | 791.377 | 822.090 | -378.688 |        |      NA |      NA |
| variance_by_year |     2 |  19 | 793.435 | 827.762 | -377.718 | 1 vs 2 |   1.942 |   0.379 |

Common versus site-year-specific residual variance (REML)

``` r
residual_sd_ratios <- coef(variance_by_year$modelStruct$varStruct,
                          unconstrained = FALSE, allCoef = TRUE)
show_table(
  tibble(site_year = unname(experiment_labels[names(residual_sd_ratios)]),
         residual_SD_ratio = unname(residual_sd_ratios)),
  "Residual SD ratios relative to 2023 Field V", digits = 3
)
```

| site_year            | residual_SD_ratio |
|:---------------------|------------------:|
| 2023 – Field V       |             1.000 |
| 2024 – Field O2 East |             0.649 |
| 2024 – Field O2 West |             0.775 |

Residual SD ratios relative to 2023 Field V

``` r
variance_equal_emm <- emmeans(variance_equal, ~ treatment, weights = "equal")
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
variance_year_emm <- emmeans(variance_by_year, ~ treatment, weights = "equal")
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
variance_sensitivity <- as.data.frame(summary(pairs(variance_equal_emm, adjust = "none"))) |>
  select(contrast, common_estimate = estimate, common_SE = SE,
         common_df = df, common_p = p.value) |>
  left_join(
    as.data.frame(summary(pairs(variance_year_emm, adjust = "none"))) |>
      select(contrast, unequal_estimate = estimate, unequal_SE = SE,
             unequal_df = df, unequal_p = p.value),
    by = "contrast"
  )
show_table(variance_sensitivity,
           "Pooled contrast sensitivity to residual variance (kg/ha; unadjusted p-values)",
           digits = 4)
```

| contrast | common_estimate | common_SE | common_df | common_p | unequal_estimate | unequal_SE | unequal_df | unequal_p |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| RNO - RIM | 295.5333 | 232.1931 | 24 | 0.2153 | 295.5333 | 234.6705 | 24 | 0.2200 |
| RNO - RIC | 11.0833 | 232.1931 | 24 | 0.9623 | 11.0833 | 234.6705 | 24 | 0.9627 |
| RNO - TIM | -775.6750 | 298.7503 | 24 | 0.0158 | -775.6750 | 296.6945 | 24 | 0.0152 |
| RNO - TIC | -988.9667 | 298.7503 | 24 | 0.0029 | -988.9667 | 296.6945 | 24 | 0.0028 |
| RIM - RIC | -284.4500 | 232.1931 | 24 | 0.2324 | -284.4500 | 234.6705 | 24 | 0.2373 |
| RIM - TIM | -1071.2083 | 298.7503 | 24 | 0.0015 | -1071.2083 | 296.6945 | 24 | 0.0014 |
| RIM - TIC | -1284.5000 | 298.7503 | 24 | 0.0002 | -1284.5000 | 296.6945 | 24 | 0.0002 |
| RIC - TIM | -786.7583 | 298.7503 | 24 | 0.0146 | -786.7583 | 296.6945 | 24 | 0.0140 |
| RIC - TIC | -1000.0500 | 298.7503 | 24 | 0.0027 | -1000.0500 | 296.6945 | 24 | 0.0025 |
| TIM - TIC | -213.2917 | 232.1931 | 24 | 0.3674 | -213.2917 | 234.6705 | 24 | 0.3724 |

Pooled contrast sensitivity to residual variance (kg/ha; unadjusted
p-values)

``` r
# Pooled SEs can remain stable while site-year-specific precision changes.
variance_cell_se <- bind_rows(
  as.data.frame(emmeans(variance_equal, ~ treatment | site_year)) |>
    mutate(model = "Common residual variance"),
  as.data.frame(emmeans(variance_by_year, ~ treatment | site_year)) |>
    mutate(model = "Residual variance by site-year")
) |>
  group_by(site_year, model) |>
  summarise(min_SE = min(SE), max_SE = max(SE), .groups = "drop") |>
  mutate(site_year = unname(experiment_labels[as.character(site_year)]))
show_table(variance_cell_se, "Range of treatment-mean SEs within each site-year (kg/ha)")
```

| site_year            | model                          | min_SE | max_SE |
|:---------------------|:-------------------------------|-------:|-------:|
| 2023 – Field V       | Common residual variance       |  365.9 |  365.9 |
| 2023 – Field V       | Residual variance by site-year |  414.8 |  414.8 |
| 2024 – Field O2 East | Common residual variance       |  365.9 |  365.9 |
| 2024 – Field O2 East | Residual variance by site-year |  317.9 |  317.9 |
| 2024 – Field O2 West | Common residual variance       |  365.9 |  365.9 |
| 2024 – Field O2 West | Residual variance by site-year |  350.7 |  350.7 |

Range of treatment-mean SEs within each site-year (kg/ha)

The residual-variance comparison gave p = 0.379; AIC was 791.38 for
common variance and 793.44 for unequal variance. There were 0 changed
pooled LSD decisions between these two sensitivity fits. Their
unadjusted p-values use nlme/emmeans containment degrees of freedom
rather than the primary model’s Satterthwaite approximation; compare
covariance assumptions within this pair of fits rather than attributing
every difference from the primary analysis to unequal variance.

These data provide limited evidence for different residual variances and
no compelling reason to replace the primary common-variance model. This
does not establish equal variances. Pooled comparisons can be stable
while uncertainty within individual site-years changes, as the SE table
shows. No additional site-year-specific pairwise comparisons are
performed.

# Appendix: sensitivity to original randomized assignments

The primary analysis remains as implemented. Restore the original
randomized labels for all eight affected records using the same
deviation log as the weed biomass analysis. Refit the same primary model
and compare omnibus tests, the three hypothesis-aligned contrasts, and
all ten pooled pairwise comparisons. This assesses sensitivity to
assignment rather than comparing with the earlier partially corrected
dataset. The original response values, whole-plot IDs, and replication
are retained. All comparison p-values are unadjusted.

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
          all(assigned_ids$treatment_assigned[affected] != assigned_ids$treatment[affected]),
          identical(as.character(biomass_data$treatment), ids$treatment),
          identical(as.character(biomass_data$site_year), ids$site_year),
          identical(as.character(biomass_data$block), ids$block))
assigned_data <- biomass_data |>
  mutate(treatment = factor(coalesce(assigned_ids$treatment_assigned, ids$treatment),
                            levels = treatment_levels))
contrasts(assigned_data$treatment) <- contr.sum(5)
contrasts(assigned_data$site_year) <- contr.sum(3)
stopifnot(all(count(assigned_data, site_year, block, treatment)$n == 1L),
          identical(unname(method_lookup[as.character(assigned_data$treatment)]),
                    as.character(assigned_data$termination_method)))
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
assigned_model <- update(biomass_model, data = assigned_data)
print(lme4::VarCorr(assigned_model))
```

    ##  Groups       Name        Std.Dev.
    ##  main_plot_id (Intercept) 463.29  
    ##  Residual                 562.84

``` r
cat("As-assigned model singular:", lme4::isSingular(assigned_model), "\n")
```

    ## As-assigned model singular: FALSE

``` r
assigned_messages <- assigned_model@optinfo$conv$lme4$messages
if (length(assigned_messages)) print(assigned_messages)
assigned_anova <- anova(assigned_model, type = 3, ddf = "Satterthwaite")
assignment_anova <- as.data.frame(biomass_anova) |>
  tibble::rownames_to_column("term") |>
  transmute(term, implemented_F = `F value`, implemented_p = `Pr(>F)`) |>
  left_join(as.data.frame(assigned_anova) |>
    tibble::rownames_to_column("term") |>
    transmute(term, assigned_F = `F value`, assigned_p = `Pr(>F)`), by = "term") |>
  mutate(changed_decision = (implemented_p < 0.05) != (assigned_p < 0.05))
show_table(assignment_anova, "Omnibus tests by treatment assignment", digits = 4)
```

| term | implemented_F | implemented_p | assigned_F | assigned_p | changed_decision |
|:---|---:|---:|---:|---:|:---|
| treatment | 4.9237 | 0.0031 | 5.2861 | 0.0021 | FALSE |
| site_year | 90.1888 | 0.0000 | 90.1793 | 0.0000 | FALSE |
| treatment:site_year | 1.1232 | 0.3734 | 1.0344 | 0.4306 | FALSE |

Omnibus tests by treatment assignment

``` r
assigned_emm <- emmeans(assigned_model, ~ treatment, weights = "equal")
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
compare_assignment <- function(implemented, assigned) {
  as.data.frame(summary(implemented, infer = c(TRUE, TRUE), adjust = "none")) |>
    select(contrast, implemented_estimate = estimate,
           implemented_lower = lower.CL, implemented_upper = upper.CL,
           implemented_p = p.value) |>
    left_join(as.data.frame(summary(assigned, infer = c(TRUE, TRUE), adjust = "none")) |>
      select(contrast, assigned_estimate = estimate,
             assigned_lower = lower.CL, assigned_upper = upper.CL,
             assigned_p = p.value), by = "contrast") |>
    mutate(changed_decision = (implemented_p < 0.05) != (assigned_p < 0.05))
}
assigned_targeted <- emmeans::contrast(assigned_emm, method = list(
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0)))
assignment_targeted <- compare_assignment(biomass_targeted, assigned_targeted)
assignment_pairs <- compare_assignment(crop_biomass_lsd, pairs(assigned_emm, adjust = "none"))
show_table(assignment_targeted, "Hypothesis-aligned contrasts by assignment (kg/ha; 95% CI)", digits = 4)
```

| contrast | implemented_estimate | implemented_lower | implemented_upper | implemented_p | assigned_estimate | assigned_lower | assigned_upper | assigned_p | changed_decision |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| TIC - TIM | 213.2917 | -262.8453 | 689.4286 | 0.3663 | 213.2917 | -257.9085 | 684.4918 | 0.3614 | FALSE |
| RIM - RNO | -295.5333 | -771.6703 | 180.6036 | 0.2138 | -425.0167 | -896.2168 | 46.1835 | 0.0752 | FALSE |
| RIC - RNO | -11.0833 | -487.2203 | 465.0536 | 0.9623 | -270.0500 | -741.2501 | 201.1501 | 0.2500 | FALSE |

Hypothesis-aligned contrasts by assignment (kg/ha; 95% CI)

``` r
show_table(assignment_pairs, "Pooled pairwise contrasts by assignment (kg/ha; 95% CI)", digits = 4)
```

| contrast | implemented_estimate | implemented_lower | implemented_upper | implemented_p | assigned_estimate | assigned_lower | assigned_upper | assigned_p | changed_decision |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| RNO - RIM | 295.5333 | -180.6036 | 771.6703 | 0.2138 | 425.0167 | -46.1835 | 896.2168 | 0.0752 | FALSE |
| RNO - RIC | 11.0833 | -465.0536 | 487.2203 | 0.9623 | 270.0500 | -201.1501 | 741.2501 | 0.2500 | FALSE |
| RNO - TIM | -775.6750 | -1381.3953 | -169.9547 | 0.0135 | -646.1917 | -1249.7637 | -42.6196 | 0.0366 | FALSE |
| RNO - TIC | -988.9667 | -1594.6869 | -383.2464 | 0.0021 | -859.4833 | -1463.0554 | -255.9113 | 0.0065 | FALSE |
| RIM - RIC | -284.4500 | -760.5869 | 191.6869 | 0.2310 | -154.9667 | -626.1668 | 316.2335 | 0.5057 | FALSE |
| RIM - TIM | -1071.2083 | -1676.9286 | -465.4881 | 0.0010 | -1071.2083 | -1674.7804 | -467.6363 | 0.0010 | FALSE |
| RIM - TIC | -1284.5000 | -1890.2203 | -678.7797 | 0.0001 | -1284.5000 | -1888.0721 | -680.9279 | 0.0001 | FALSE |
| RIC - TIM | -786.7583 | -1392.4786 | -181.0381 | 0.0123 | -916.2417 | -1519.8137 | -312.6696 | 0.0040 | FALSE |
| RIC - TIC | -1000.0500 | -1605.7703 | -394.3297 | 0.0019 | -1129.5333 | -1733.1054 | -525.9613 | 0.0005 | FALSE |
| TIM - TIC | -213.2917 | -689.4286 | 262.8453 | 0.3663 | -213.2917 | -684.4918 | 257.9085 | 0.3614 | FALSE |

Pooled pairwise contrasts by assignment (kg/ha; 95% CI)

``` r
sens_dir <- file.path(tab_dir, "assignment_sensitivity")
dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(assignment_anova, file.path(sens_dir, "omnibus_tests.csv"))
readr::write_csv(assignment_targeted, file.path(sens_dir, "hypothesis_aligned_comparisons.csv"))
readr::write_csv(assignment_pairs, file.path(sens_dir, "pairwise_comparisons.csv"))
```

There were 0 changed omnibus decisions, 0 changed hypothesis-aligned
decisions, and 0 changed pooled pairwise decisions at the nominal 0.05
threshold. The pairwise comparisons are unadjusted; protected-LSD
interpretation requires a significant omnibus treatment test. Review
effect estimates and intervals as well as threshold crossings. These
results do not replace the primary as-implemented analysis.

``` r
old_par <- par(mfrow = c(1, 2))
plot(fitted(assigned_model), resid(assigned_model),
     xlab = "Fitted biomass (kg/ha)", ylab = "Residual (kg/ha)",
     main = "As assigned: residuals vs fitted")
abline(h = 0, lty = 2)
qqnorm(resid(assigned_model), main = "As assigned: normal Q-Q")
qqline(resid(assigned_model))
```

![](soybean_biomass_revised_files/figure-gfm/assignment-sensitivity-diagnostics-1.png)<!-- -->

``` r
par(old_par)
```

# Reproducibility and remaining limitations

The processed data contain one implemented treatment per block for each
management system. The deviation log documents the original and
implemented labels for eight plot records. The sensitivity analysis
verifies these records against the processed data and restores the
original assignments in a separate analysis dataset. Neither the
processed data nor the primary results are modified by this check. The
deviations do not change whole-plot grouping.

The analysis uses the processed RDS directly. Packages include
tidyverse, here, conflicted, WrensBookshelf, lmerTest/lme4, emmeans,
multcomp, multcompView, nlme, knitr, and rmarkdown; the session below
records their environment. Render from the repository with these
dependencies installed. Four final PNGs are exported to `figures/` using
the existing filenames and dimensions.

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
    ##  [4] Matrix_1.7-4         WrensBookshelf_0.1.0 conflicted_1.2.0    
    ##  [7] here_1.0.2           lubridate_1.9.4      forcats_1.0.1       
    ## [10] stringr_1.5.2        dplyr_1.1.4          purrr_1.1.0         
    ## [13] readr_2.1.5          tidyr_1.3.1          tibble_3.3.0        
    ## [16] ggplot2_4.0.0        tidyverse_2.0.0     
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
    ## [28] boot_1.3-32         multcomp_1.4-29     nlme_3.1-168       
    ## [31] tidyselect_1.2.1    digest_0.6.37       mvtnorm_1.3-3      
    ## [34] stringi_1.8.7       labeling_0.4.3      splines_4.5.2      
    ## [37] rprojroot_2.1.1     fastmap_1.2.0       grid_4.5.2         
    ## [40] cli_3.6.5           magrittr_2.0.4      survival_3.8-3     
    ## [43] TH.data_1.1-4       withr_3.0.2         scales_1.4.0       
    ## [46] bit64_4.6.0-1       timechange_0.3.0    estimability_1.5.1 
    ## [49] rmarkdown_2.30      bit_4.6.0           ragg_1.5.0         
    ## [52] zoo_1.8-14          hms_1.1.4           memoise_2.0.1      
    ## [55] coda_0.19-4.1       evaluate_1.0.5      knitr_1.50         
    ## [58] rbibutils_2.3       rlang_1.1.6         Rcpp_1.1.0         
    ## [61] xtable_1.8-4        glue_1.8.0          vroom_1.6.6        
    ## [64] rstudioapi_0.17.1   minqa_1.2.8         R6_2.6.1           
    ## [67] systemfonts_1.3.1   multcompView_0.1-10
