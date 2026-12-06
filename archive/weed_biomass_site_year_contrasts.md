Weed biomass
================

- [Question and experimental design](#question-and-experimental-design)
- [Analysis overview](#analysis-overview)
- [Setup](#setup)
- [Import and validate](#import-and-validate)
- [Total weed biomass](#total-weed-biomass)
  - [Observed summaries](#observed-summaries)
  - [Primary Tweedie model](#primary-tweedie-model)
  - [Model diagnostics](#model-diagnostics)
  - [Management effects and hypothesis-driven
    comparisons](#management-effects-and-hypothesis-driven-comparisons)
- [Inter-row weed biomass](#inter-row-weed-biomass)
  - [Observed summaries](#observed-summaries-1)
  - [Split-plot Tweedie model and
    diagnostics](#split-plot-tweedie-model-and-diagnostics)
  - [Joint tests, estimates, and
    contrasts](#joint-tests-estimates-and-contrasts)
  - [Dispersion sensitivity](#dispersion-sensitivity)
  - [Inter-row weed biomass figure](#inter-row-weed-biomass-figure)
- [In-row weed biomass: descriptive
  only](#in-row-weed-biomass-descriptive-only)
- [Combined observed weed biomass
  figure](#combined-observed-weed-biomass-figure)
- [Manuscript Table 3](#manuscript-table-3)
- [Interpretation and limitations](#interpretation-and-limitations)
- [Supplementary analysis: 2023 Field
  V](#supplementary-analysis-2023-field-v)
  - [Paired whole-plot cropping system
    contrasts](#paired-whole-plot-cropping-system-contrasts)
  - [Split-plot ANOVA](#split-plot-anova)
  - [Field V observed weed biomass
    figures](#field-v-observed-weed-biomass-figures)
  - [Field V candidate manuscript
    figures](#field-v-candidate-manuscript-figures)
  - [Interpretation](#interpretation)
- [Supplementary exploratory analysis: cropping system contrasts across
  site-years](#supplementary-exploratory-analysis-cropping-system-contrasts-across-site-years)
  - [Block-level differences and site-year
    contrasts](#block-level-differences-and-site-year-contrasts)
  - [Cropping system contrast figure across
    site-years](#cropping-system-contrast-figure-across-site-years)
- [Reproducibility](#reproducibility)

# Question and experimental design

Did weed biomass differ among five soybean management systems, and did
system responses vary among site-years? Total weed biomass is the
primary outcome. Inter-row weed biomass is a secondary modeled outcome,
while in-row biomass is reported descriptively because exploratory
inferential models were unstable or showed residual problems.

The experiment included three site-years and four blocks per site-year.
Cereal rye termination was assigned to whole plots within blocks:
rolled-crimped (rolled) or moldboard-plowed (tilled). Within rolled
whole plots, management subplots received no supplemental weed control
(RNO), inter-row mowing (RIM), or high-residue cultivation (RIC). Within
tilled whole plots, subplots received mowing (TIM) or cultivation (TIC).
Thus, the five systems are not a fully crossed factorial. Comparisons
involving different termination methods require whole-plot replication;
comparisons within a termination method use subplot replication.

In 2023, an operations error involved the RNO and RIC subplots in one
block. As previously documented, a subplot assigned to RNO received
high-residue cultivation. The primary analysis retains the original
randomized treatment labels. RIC received one late cultivation rather
than the intended repeated cultivation schedule; interpretation accounts
for this implementation deviation.

The original randomized layout was reused across three physically
separate field areas. Independent randomization across site-years cannot
be assumed. Model-based inference assumes independent errors at
corresponding positions across fields and no systematic association
between treatment placement and unmodeled field gradients after
accounting for the design. This limitation will be discussed with Matt
before manuscript finalization.

# Analysis overview

Total weed biomass is the primary response, analyzed with a split-plot
Tweedie GLMM with site-year-specific dispersion. Inter-row weed biomass
is a secondary response analyzed with a full treatment × site-year
Tweedie GLMM and site-year-specific dispersion; the common-dispersion
fit is a sensitivity check. In-row biomass is summarized descriptively
because exploratory inferential fits were unstable or showed residual
problems.

The three original hypothesis-driven comparisons are TIC versus TIM, RIM
versus RNO, and RIC versus RNO. Because the treatment × site-year
interactions are retained, these contrasts are estimated within
site-years. They use unadjusted, two-sided Wald tests; exploratory
all-pairs comparisons are used to annotate figures and manuscript Table
3 with compact-letter displays (CLDs). These CLDs are unadjusted, not
familywise-error controlled, and do not establish equivalence.

Observed means and SEs describe measurements, while estimated means and
tests come from the fitted models. All zone biomass values are expressed
per hectare of the **entire 0.5 m² quadrat**, so in-row and inter-row
components sum to total weed biomass.

# Setup

``` r
library(tidyverse)
library(here)
library(conflicted)
library(glmmTMB)
library(DHARMa)
library(emmeans)
library(WrensBookshelf)

conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::select)

method_levels <- c("Roller-crimper", "Moldboard plow")
treatment_levels <- c("RNO", "RIM", "RIC", "TIM", "TIC")
experiment_labels <- c(
  V_2023 = "2023 Field V",
  O2E_2024 = "2024 Field O2 East",
  O2W_2024 = "2024 Field O2 West"
)
method_lookup <- c(
  RNO = "Roller-crimper", RIM = "Roller-crimper",
  RIC = "Roller-crimper", TIM = "Moldboard plow", TIC = "Moldboard plow"
)
treatment_colors <- setNames(
  WrensBookshelf::WB_brewer(name = "WhatWellBuild", n = 5, type = "discrete"),
  treatment_levels
)
theme_set(theme_classic(base_size = 16))
show_table <- function(x, caption, digits = 1) {
  # Format p-values for display only; CSV exports retain numeric precision.
  p_cols <- intersect(names(x), c("p.value", "Pr(>Chisq)", "primary_p", "common_p"))
  for (nm in p_cols) {
    x[[nm]] <- ifelse(
      is.na(x[[nm]]), NA_character_,
      ifelse(x[[nm]] < 0.001, "<0.001", sprintf("%.3f", x[[nm]]))
    )
  }
  knitr::kable(x, caption = caption, digits = digits)
}

tab_dir <- here("output", "tables", "weed_biomass")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
```

# Import and validate

The processed data are assumed already converted to kg/ha. Do not
convert these quantities again. Check the source and units against
`data_prep.Rmd`. The independent audit confirmed that the combined
workbook reconciled two 2023 Field V totals using their original zone
masses: plot 103 (RIM), 3.92 to 7.84 g, and plot 303 (RIC), 20.92 to
28.41 g. The zone masses were unchanged. The processed totals already
reflect these reconciliations; no additional correction is applied here.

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
| data/processed/combined_processed.rds | 961d925f8e3687b4b7fdf68df99c66b8 |

Processed-data provenance

``` r
responses <- c(
  "weed_biomass_kg_ha",
  "inrow_weed_biomass_kg_ha",
  "interrow_weed_biomass_kg_ha"
)
required <- c("site_year", "block", "treatment", responses)
missing_columns <- setdiff(required, names(processed_data))
if (length(missing_columns)) {
  stop("Missing processed-data columns: ", paste(missing_columns, collapse = ", "),
       ". Confirm the names and units in data_prep.Rmd before proceeding.")
}

weed_data <- processed_data |>
  select(all_of(required)) |>
  mutate(across(c(site_year, block, treatment), as.character))

if (anyNA(weed_data[c("site_year", "block", "treatment")]) ||
    any(vapply(weed_data[c("site_year", "block", "treatment")],
               function(x) any(trimws(x) == ""), logical(1)))) {
  stop("Missing or blank experimental identifiers.")
}
if (!setequal(unique(weed_data$site_year), names(experiment_labels))) {
  stop("Site-year codes do not match experiment_labels.")
}
if (!setequal(unique(weed_data$treatment), treatment_levels)) {
  stop("Treatment codes do not match treatment_levels.")
}
for (response in responses) {
  y <- weed_data[[response]]
  if (!is.numeric(y) || anyNA(y) || any(!is.finite(y)) || any(y < 0)) {
    stop(response, " must contain finite, nonnegative values without missing data.")
  }
}

plot_counts <- weed_data |> count(site_year, block, treatment)
block_counts <- plot_counts |> count(site_year, block, name = "n_treatments")
experiment_counts <- block_counts |> count(site_year, name = "n_blocks")
if (any(plot_counts$n != 1L) || any(block_counts$n_treatments != 5L) ||
    any(experiment_counts$n_blocks != 4L)) {
  stop("Expected one subplot per treatment and four blocks in each site-year.")
}

weed_data <- weed_data |>
  mutate(
    site_year = factor(site_year, levels = names(experiment_labels)),
    treatment = factor(treatment, levels = treatment_levels),
    termination_method = factor(
      unname(method_lookup[as.character(treatment)]), levels = method_levels
    ),
    block_id = interaction(site_year, block, drop = TRUE),
    main_plot_id = interaction(block_id, termination_method, drop = TRUE)
  )

show_table(
  weed_data |>
    group_by(site_year) |>
    summarise(
      n_plots = n(), n_blocks = n_distinct(block_id),
      n_main_plots = n_distinct(main_plot_id),
      zero_total = sum(weed_biomass_kg_ha == 0),
      .groups = "drop"
    ),
  "Validated weed biomass observations"
)
```

| site_year | n_plots | n_blocks | n_main_plots | zero_total |
|:----------|--------:|---------:|-------------:|-----------:|
| V_2023    |      20 |        4 |            8 |          0 |
| O2E_2024  |      20 |        4 |            8 |          4 |
| O2W_2024  |      20 |        4 |            8 |          3 |

Validated weed biomass observations

``` r
# The two zone components must sum to total biomass on the same area basis.
zone_discrepancy <- with(
  weed_data,
  weed_biomass_kg_ha - inrow_weed_biomass_kg_ha - interrow_weed_biomass_kg_ha
)
stopifnot(max(abs(zone_discrepancy)) < 1e-5)
```

# Total weed biomass

## Observed summaries

``` r
total_summary <- weed_data |>
  group_by(site_year, treatment) |>
  summarise(
    n_plots = n(),
    n_zeros = sum(weed_biomass_kg_ha == 0),
    mean_biomass = mean(weed_biomass_kg_ha),
    sd_biomass = sd(weed_biomass_kg_ha),
    .groups = "drop"
  )
show_table(total_summary, "Observed total weed biomass (kg/ha)")
```

| site_year | treatment | n_plots | n_zeros | mean_biomass | sd_biomass |
|:----------|:----------|--------:|--------:|-------------:|-----------:|
| V_2023    | RNO       |       4 |       0 |        419.6 |      381.2 |
| V_2023    | RIM       |       4 |       0 |        257.8 |      141.5 |
| V_2023    | RIC       |       4 |       0 |        463.4 |      108.4 |
| V_2023    | TIM       |       4 |       0 |       1184.3 |      309.7 |
| V_2023    | TIC       |       4 |       0 |        853.7 |      307.1 |
| O2E_2024  | RNO       |       4 |       2 |        124.8 |      224.3 |
| O2E_2024  | RIM       |       4 |       0 |         24.2 |       28.9 |
| O2E_2024  | RIC       |       4 |       2 |          2.3 |        2.8 |
| O2E_2024  | TIM       |       4 |       0 |        132.8 |      167.7 |
| O2E_2024  | TIC       |       4 |       0 |         93.7 |      172.5 |
| O2W_2024  | RNO       |       4 |       0 |        247.2 |      444.5 |
| O2W_2024  | RIM       |       4 |       0 |         87.8 |      138.8 |
| O2W_2024  | RIC       |       4 |       2 |        272.2 |      353.9 |
| O2W_2024  | TIM       |       4 |       0 |        195.0 |       78.9 |
| O2W_2024  | TIC       |       4 |       1 |         12.2 |       22.6 |

Observed total weed biomass (kg/ha)

## Primary Tweedie model

The model retains block and termination whole-plot intercepts for the
split-plot design, even if estimated variance components approach zero.
A near-zero estimate is a boundary estimate, not proof that whole-plot
uncertainty is negligible; including random intercepts does not by
itself calibrate asymptotic tests for four blocks per site-year. Sum
contrasts support joint Type III tests. The site-year dispersion model
is retained after the initial common-dispersion model showed
heterogeneous dispersion.

``` r
contrasts(weed_data$treatment) <- contr.sum(5)
contrasts(weed_data$site_year) <- contr.sum(3)

total_weed_model_full <- glmmTMB(
  weed_biomass_kg_ha ~ treatment * site_year +
    (1 | block_id) + (1 | main_plot_id),
  family = tweedie(link = "log"),
  data = weed_data
)

weed_model_disp <- glmmTMB(
  weed_biomass_kg_ha ~ treatment * site_year +
    (1 | block_id) + (1 | main_plot_id),
  dispformula = ~ site_year,
  family = tweedie(link = "log"),
  data = weed_data
)

show_table(
  as.data.frame(AIC(total_weed_model_full, weed_model_disp)) |>
    tibble::rownames_to_column("model"),
  "Comparison of Tweedie dispersion specifications", digits = 2
)
```

| model                 |  df |    AIC |
|:----------------------|----:|-------:|
| total_weed_model_full |  19 | 720.12 |
| weed_model_disp       |  21 | 707.90 |

Comparison of Tweedie dispersion specifications

``` r
anova(total_weed_model_full, weed_model_disp)
```

    ## Data: weed_data
    ## Models:
    ## total_weed_model_full: weed_biomass_kg_ha ~ treatment * site_year + (1 | block_id) + , zi=~0, disp=~1
    ## total_weed_model_full:     (1 | main_plot_id), zi=~0, disp=~site_year
    ## weed_model_disp: weed_biomass_kg_ha ~ treatment * site_year + (1 | block_id) + , zi=~0, disp=~1
    ## weed_model_disp:     (1 | main_plot_id), zi=~0, disp=~site_year
    ##                       Df    AIC    BIC  logLik deviance  Chisq Chi Df
    ## total_weed_model_full 19 720.12 759.92 -341.06   682.12              
    ## weed_model_disp       21 707.90 751.88 -332.95   665.90 16.229      2
    ##                       Pr(>Chisq)    
    ## total_weed_model_full               
    ## weed_model_disp        0.0002992 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

## Model diagnostics

Simulation-based checks and convergence are reported for the retained
model. With only four blocks per site-year, asymptotic Wald tests (df =
Inf) and particularly borderline comparisons across termination systems
warrant caution. Estimated variance components near zero are reported,
not interpreted as proof of negligible whole-plot uncertainty.

``` r
stopifnot(weed_model_disp$fit$convergence == 0L)
stopifnot(isTRUE(weed_model_disp$sdr$pdHess))
cat("Optimizer message:", weed_model_disp$fit$message, "\n")
```

    ## Optimizer message: relative convergence (4)

``` r
print(VarCorr(weed_model_disp))
```

    ## 
    ## Conditional model:
    ##  Groups       Name        Std.Dev.  
    ##  block_id     (Intercept) 2.9423e-05
    ##  main_plot_id (Intercept) 3.8893e-05

``` r
print(glmmTMB::family_params(weed_model_disp))
```

    ## Tweedie power 
    ##      1.738035

``` r
set.seed(123)
total_weed_resid <- DHARMa::simulateResiduals(weed_model_disp, n = 1000)
plot(total_weed_resid)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/total-weed-model-checks-1.png)<!-- -->

``` r
DHARMa::testDispersion(total_weed_resid)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/total-weed-model-checks-2.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.70205, p-value = 0.488
    ## alternative hypothesis: two.sided

``` r
DHARMa::testZeroInflation(total_weed_resid)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/total-weed-model-checks-3.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 0.91027, p-value = 0.954
    ## alternative hypothesis: two.sided

``` r
DHARMa::testUniformity(total_weed_resid)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/total-weed-model-checks-4.png)<!-- -->

    ## 
    ##  Exact one-sample Kolmogorov-Smirnov test
    ## 
    ## data:  simulationOutput$scaledResiduals
    ## D = 0.064, p-value = 0.9534
    ## alternative hypothesis: two-sided

``` r
DHARMa::plotResiduals(total_weed_resid, form = weed_data$site_year)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/total-weed-model-checks-5.png)<!-- -->

## Management effects and hypothesis-driven comparisons

The Type III tests assess treatment, site-year, and their interaction.
The three original hypothesis-driven comparisons are evaluated within
site-years using unadjusted, two-sided Wald tests. The contrasts are
specified in the same direction as the soybean biomass Rmd. Model
estimates are ratios after back-transformation because the Tweedie
models use a log link. These tests do not control the familywise error
rate, and tests involving different termination methods rely on
whole-plot replication.

``` r
total_weed_anova <- car::Anova(weed_model_disp, type = 3, component = "cond")
show_table(as.data.frame(total_weed_anova) |>
             tibble::rownames_to_column("Effect"),
           "Total weed biomass: Type III tests", digits = 3)
```

| Effect              |   Chisq |  Df | Pr(\>Chisq) |
|:--------------------|--------:|----:|:------------|
| (Intercept)         | 845.201 |   1 | \<0.001     |
| treatment           |  14.321 |   4 | 0.006       |
| site_year           |  66.700 |   2 | \<0.001     |
| treatment:site_year |  21.439 |   8 | 0.006       |

Total weed biomass: Type III tests

``` r
total_weed_emm <- emmeans::emmeans(
  weed_model_disp, ~ treatment | site_year, component = "cond"
)
show_table(
  as.data.frame(summary(total_weed_emm, type = "response")),
  "Estimated total weed biomass by treatment and site-year", digits = 2
)
```

| treatment | site_year | response |     SE |  df | asymp.LCL | asymp.UCL |
|:----------|:----------|---------:|-------:|----:|----------:|----------:|
| RNO       | V_2023    |   419.55 | 102.84 | Inf |    259.49 |    678.33 |
| RIM       | V_2023    |   257.75 |  67.35 | Inf |    154.45 |    430.13 |
| RIC       | V_2023    |   463.35 | 112.11 | Inf |    288.37 |    744.51 |
| TIM       | V_2023    |  1184.35 | 253.42 | Inf |    778.65 |   1801.43 |
| TIC       | V_2023    |   853.72 | 190.68 | Inf |    551.06 |   1322.62 |
| RNO       | O2E_2024  |   124.75 |  82.21 | Inf |     34.28 |    453.95 |
| RIM       | O2E_2024  |    24.22 |  19.79 | Inf |      4.89 |    120.10 |
| RIC       | O2E_2024  |     2.27 |   2.53 | Inf |      0.26 |     20.17 |
| TIM       | O2E_2024  |   132.85 |  86.83 | Inf |     36.90 |    478.33 |
| TIC       | O2E_2024  |    93.73 |  64.13 | Inf |     24.52 |    358.29 |
| RNO       | O2W_2024  |   247.20 | 162.09 | Inf |     68.37 |    893.72 |
| RIM       | O2W_2024  |    87.77 |  65.92 | Inf |     20.14 |    382.47 |
| RIC       | O2W_2024  |   272.25 | 176.28 | Inf |     76.53 |    968.52 |
| TIM       | O2W_2024  |   195.00 | 131.90 | Inf |     51.79 |    734.18 |
| TIC       | O2W_2024  |    12.15 |  11.82 | Inf |      1.80 |     81.81 |

Estimated total weed biomass by treatment and site-year

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC.
hypothesis_contrast_weights <- list(
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0)
)
stopifnot(identical(levels(weed_data$treatment), treatment_levels))
total_weed_contrasts <- emmeans::contrast(
  total_weed_emm, method = hypothesis_contrast_weights, by = "site_year"
)
total_weed_targeted_table <- as.data.frame(summary(
  total_weed_contrasts, type = "response", infer = c(TRUE, TRUE), adjust = "none"
))
show_table(total_weed_targeted_table,
           "Hypothesis-driven total weed biomass comparisons (unadjusted)", digits = 3)
```

| contrast  | site_year | ratio |    SE |  df | asymp.LCL | asymp.UCL | null | z.ratio | p.value |
|:----------|:----------|------:|------:|----:|----------:|----------:|-----:|--------:|:--------|
| TIC / TIM | V_2023    | 0.721 | 0.223 | Inf |     0.393 |     1.322 |    1 |  -1.058 | 0.290   |
| RIM / RNO | V_2023    | 0.614 | 0.220 | Inf |     0.304 |     1.240 |    1 |  -1.360 | 0.174   |
| RIC / RNO | V_2023    | 1.104 | 0.380 | Inf |     0.562 |     2.169 |    1 |   0.288 | 0.773   |
| TIC / TIM | O2E_2024  | 0.705 | 0.668 | Inf |     0.110 |     4.507 |    1 |  -0.369 | 0.712   |
| RIM / RNO | O2E_2024  | 0.194 | 0.204 | Inf |     0.025 |     1.519 |    1 |  -1.562 | 0.118   |
| RIC / RNO | O2E_2024  | 0.018 | 0.024 | Inf |     0.001 |     0.230 |    1 |  -3.095 | 0.002   |
| TIC / TIM | O2W_2024  | 0.062 | 0.074 | Inf |     0.006 |     0.636 |    1 |  -2.342 | 0.019   |
| RIM / RNO | O2W_2024  | 0.355 | 0.354 | Inf |     0.050 |     2.506 |    1 |  -1.039 | 0.299   |
| RIC / RNO | O2W_2024  | 1.101 | 1.015 | Inf |     0.181 |     6.704 |    1 |   0.105 | 0.917   |

Hypothesis-driven total weed biomass comparisons (unadjusted)

``` r
readr::write_csv(as.data.frame(total_weed_anova) |>
                   tibble::rownames_to_column("Effect"),
                 file.path(tab_dir, "total_model_anova.csv"))
readr::write_csv(as.data.frame(summary(total_weed_emm, type = "response")),
                 file.path(tab_dir, "total_site_year_treatment_model_means.csv"))
readr::write_csv(total_weed_targeted_table,
                 file.path(tab_dir, "total_hypothesis_aligned_comparisons_unadjusted.csv"))

# Descriptive model-based marginal summaries, averaged equally across factors.
# Interpret these in the context of the treatment × site-year interaction.
total_site_year_means <- emmeans::emmeans(
  weed_model_disp, ~ site_year, component = "cond", weights = "equal"
)
total_treatment_means <- emmeans::emmeans(
  weed_model_disp, ~ treatment, component = "cond", weights = "equal"
)
readr::write_csv(as.data.frame(summary(total_site_year_means, type = "response")),
                 file.path(tab_dir, "total_site_year_model_means.csv"))
readr::write_csv(as.data.frame(summary(total_treatment_means, type = "response")),
                 file.path(tab_dir, "total_treatment_model_means.csv"))
```

# Inter-row weed biomass

## Observed summaries

``` r
# Observed inter-row weed biomass

interrow_summary <- weed_data |>
  group_by(site_year, treatment) |>
  summarise(
    n_plots = n(),
    n_zeros = sum(interrow_weed_biomass_kg_ha == 0),
    mean_biomass = mean(interrow_weed_biomass_kg_ha),
    sd_biomass = sd(interrow_weed_biomass_kg_ha),
    .groups = "drop"
  )

show_table(
  interrow_summary,
  "Observed inter-row weed biomass (kg/ha)"
)
```

| site_year | treatment | n_plots | n_zeros | mean_biomass | sd_biomass |
|:----------|:----------|--------:|--------:|-------------:|-----------:|
| V_2023    | RNO       |       4 |       0 |        395.3 |      388.2 |
| V_2023    | RIM       |       4 |       0 |        131.9 |       55.3 |
| V_2023    | RIC       |       4 |       0 |        293.3 |      171.4 |
| V_2023    | TIM       |       4 |       0 |        522.1 |      258.7 |
| V_2023    | TIC       |       4 |       2 |          3.8 |        7.0 |
| O2E_2024  | RNO       |       4 |       2 |        124.8 |      224.3 |
| O2E_2024  | RIM       |       4 |       0 |         24.1 |       29.0 |
| O2E_2024  | RIC       |       4 |       2 |          1.7 |        2.8 |
| O2E_2024  | TIM       |       4 |       1 |        116.0 |      162.0 |
| O2E_2024  | TIC       |       4 |       2 |         30.4 |       58.0 |
| O2W_2024  | RNO       |       4 |       0 |        220.8 |      391.8 |
| O2W_2024  | RIM       |       4 |       0 |         22.8 |       23.9 |
| O2W_2024  | RIC       |       4 |       2 |        214.5 |      347.9 |
| O2W_2024  | TIM       |       4 |       0 |        146.0 |       57.1 |
| O2W_2024  | TIC       |       4 |       2 |          0.5 |        0.7 |

Observed inter-row weed biomass (kg/ha)

``` r
# Number of zero observations by site-year
interrow_zeros <- weed_data |>
  group_by(site_year) |>
  summarise(
    n_plots = n(),
    n_zeros = sum(interrow_weed_biomass_kg_ha == 0),
    percent_zeros = 100 * n_zeros / n_plots,
    .groups = "drop"
  )

show_table(
  interrow_zeros,
  "Inter-row weed biomass: zero observations"
)
```

| site_year | n_plots | n_zeros | percent_zeros |
|:----------|--------:|--------:|--------------:|
| V_2023    |      20 |       2 |            10 |
| O2E_2024  |      20 |       7 |            35 |
| O2W_2024  |      20 |       4 |            20 |

Inter-row weed biomass: zero observations

## Split-plot Tweedie model and diagnostics

The primary treatment × site-year Tweedie model allows dispersion to
vary by site-year. The independent audit found moderate likelihood
support for this structure (AIC 610.28 versus 613.36; likelihood-ratio p
= 0.0291), with clean convergence and satisfactory simulation
diagnostics in both fits. BIC slightly favored pooling. Model selection
is based on the variance structure, not the significance of individual
contrasts. The common-dispersion model is retained for sensitivity
analysis.

``` r
interrow_weed_model_full <- glmmTMB(
  interrow_weed_biomass_kg_ha ~
    treatment * site_year +
    (1 | block_id) +
    (1 | main_plot_id),
  family = tweedie(link = "log"),
  data = weed_data
)

interrow_weed_model_disp <- update(
  interrow_weed_model_full, dispformula = ~ site_year
)

show_table(
  as.data.frame(AIC(interrow_weed_model_full, interrow_weed_model_disp)) |>
    tibble::rownames_to_column("model"),
  "Inter-row Tweedie dispersion comparison", digits = 2
)
```

| model                    |  df |    AIC |
|:-------------------------|----:|-------:|
| interrow_weed_model_full |  19 | 613.36 |
| interrow_weed_model_disp |  21 | 610.28 |

Inter-row Tweedie dispersion comparison

``` r
BIC(interrow_weed_model_full, interrow_weed_model_disp)
```

    ##                          df      BIC
    ## interrow_weed_model_full 19 653.1514
    ## interrow_weed_model_disp 21 654.2654

``` r
anova(interrow_weed_model_full, interrow_weed_model_disp)
```

    ## Data: weed_data
    ## Models:
    ## interrow_weed_model_full: interrow_weed_biomass_kg_ha ~ treatment * site_year + (1 | block_id) + , zi=~0, disp=~1
    ## interrow_weed_model_full:     (1 | main_plot_id), zi=~0, disp=~site_year
    ## interrow_weed_model_disp: interrow_weed_biomass_kg_ha ~ treatment * site_year + (1 | block_id) + , zi=~0, disp=~1
    ## interrow_weed_model_disp:     (1 | main_plot_id), zi=~0, disp=~site_year
    ##                          Df    AIC    BIC  logLik deviance  Chisq Chi Df
    ## interrow_weed_model_full 19 613.36 653.15 -287.68   575.36              
    ## interrow_weed_model_disp 21 610.28 654.27 -284.14   568.28 7.0747      2
    ##                          Pr(>Chisq)  
    ## interrow_weed_model_full             
    ## interrow_weed_model_disp    0.02909 *
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
# Check both the primary and supporting fits.
for (fit in list(interrow_weed_model_full, interrow_weed_model_disp)) {
  stopifnot(fit$fit$convergence == 0L, isTRUE(fit$sdr$pdHess))
  print(VarCorr(fit))
}
```

    ## 
    ## Conditional model:
    ##  Groups       Name        Std.Dev.  
    ##  block_id     (Intercept) 0.38928987
    ##  main_plot_id (Intercept) 0.00022519
    ## 
    ## Conditional model:
    ##  Groups       Name        Std.Dev.  
    ##  block_id     (Intercept) 4.1154e-01
    ##  main_plot_id (Intercept) 8.1679e-05

``` r
print(glmmTMB::family_params(interrow_weed_model_disp))
```

    ## Tweedie power 
    ##      1.661854

``` r
show_table(
  weed_data |>
    mutate(dispersion = predict(interrow_weed_model_disp, type = "disp")) |>
    distinct(site_year, dispersion),
  "Primary inter-row dispersion by site-year", digits = 3
)
```

| site_year | dispersion |
|:----------|-----------:|
| V_2023    |      2.930 |
| O2W_2024  |      6.958 |
| O2E_2024  |      8.930 |

Primary inter-row dispersion by site-year

``` r
# Residual diagnostics for inter-row weed biomass

set.seed(123)

interrow_sim_disp <- DHARMa::simulateResiduals(
  fittedModel = interrow_weed_model_disp,
  n = 1000
)

# Standard DHARMa diagnostic plots
plot(interrow_sim_disp)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/interrow-weed-diagnostics-1.png)<!-- -->

``` r
# Formal diagnostic tests
DHARMa::testDispersion(interrow_sim_disp)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/interrow-weed-diagnostics-2.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.87379, p-value = 0.99
    ## alternative hypothesis: two.sided

``` r
DHARMa::testZeroInflation(interrow_sim_disp)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/interrow-weed-diagnostics-3.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 0.97393, p-value = 1
    ## alternative hypothesis: two.sided

``` r
DHARMa::testUniformity(interrow_sim_disp)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/interrow-weed-diagnostics-4.png)<!-- -->

    ## 
    ##  Asymptotic one-sample Kolmogorov-Smirnov test
    ## 
    ## data:  simulationOutput$scaledResiduals
    ## D = 0.1, p-value = 0.586
    ## alternative hypothesis: two-sided

``` r
# Residuals grouped by site-year
DHARMa::plotResiduals(
  interrow_sim_disp,
  form = weed_data$site_year
)
```

![](weed_biomass_site_year_contrasts_files/figure-gfm/interrow-weed-diagnostics-5.png)<!-- -->

## Joint tests, estimates, and contrasts

The Type III tests and within-site-year marginal means come from the
retained Tweedie GLMM. The same three original hypothesis-driven
contrasts are reported using unadjusted, two-sided Wald tests,
consistent with total weed biomass. These are ratios on the response
scale; comparisons across termination methods warrant caution with four
blocks per site-year.

``` r
# Fixed-effect tests for inter-row weed biomass

interrow_weed_anova <- car::Anova(
  interrow_weed_model_disp, type = 3, component = "cond"
)
show_table(
  as.data.frame(interrow_weed_anova) |>
    tibble::rownames_to_column("Effect"),
  "Inter-row weed biomass: Type III tests", digits = 3
)
```

| Effect              |   Chisq |  Df | Pr(\>Chisq) |
|:--------------------|--------:|----:|:------------|
| (Intercept)         | 250.710 |   1 | \<0.001     |
| treatment           |  46.483 |   4 | \<0.001     |
| site_year           |   9.171 |   2 | 0.010       |
| treatment:site_year |  21.655 |   8 | 0.006       |

Inter-row weed biomass: Type III tests

``` r
# Estimated marginal means within each site-year
interrow_weed_emm <- emmeans::emmeans(
  interrow_weed_model_disp,
  ~ treatment | site_year,
  component = "cond"
)

readr::write_csv(as.data.frame(interrow_weed_anova) |>
                   tibble::rownames_to_column("Effect"),
                 file.path(tab_dir, "interrow_model_anova.csv"))
readr::write_csv(as.data.frame(summary(interrow_weed_emm, type = "response")),
                 file.path(tab_dir, "interrow_site_year_treatment_model_means.csv"))
# Additional marginal summaries for the working results table; no new tests.
interrow_site_year_means <- emmeans::emmeans(
  interrow_weed_model_disp, ~ site_year, component = "cond", weights = "equal"
)
interrow_treatment_means <- emmeans::emmeans(
  interrow_weed_model_disp, ~ treatment, component = "cond", weights = "equal"
)
readr::write_csv(as.data.frame(summary(interrow_site_year_means, type = "response")),
                 file.path(tab_dir, "interrow_site_year_model_means.csv"))
readr::write_csv(as.data.frame(summary(interrow_treatment_means, type = "response")),
                 file.path(tab_dir, "interrow_treatment_model_means.csv"))
```

``` r
# Reuse the same three hypothesis-driven contrasts and treatment order.
interrow_contrasts <- emmeans::contrast(
  interrow_weed_emm, method = hypothesis_contrast_weights, by = "site_year"
)
interrow_targeted_table <- as.data.frame(summary(
  interrow_contrasts, type = "response", adjust = "none", infer = c(TRUE, TRUE)
))
show_table(interrow_targeted_table,
           "Hypothesis-driven inter-row weed biomass comparisons (unadjusted)",
           digits = 3)
```

| contrast  | site_year | ratio |    SE |  df | asymp.LCL | asymp.UCL | null | z.ratio | p.value |
|:----------|:----------|------:|------:|----:|----------:|----------:|-----:|--------:|:--------|
| TIC / TIM | V_2023    | 0.006 | 0.005 | Inf |     0.001 |     0.028 |    1 |  -6.535 | \<0.001 |
| RIM / RNO | V_2023    | 0.390 | 0.195 | Inf |     0.146 |     1.039 |    1 |  -1.884 | 0.060   |
| RIC / RNO | V_2023    | 0.841 | 0.393 | Inf |     0.336 |     2.103 |    1 |  -0.370 | 0.711   |
| TIC / TIM | O2E_2024  | 0.218 | 0.248 | Inf |     0.024 |     2.020 |    1 |  -1.341 | 0.180   |
| RIM / RNO | O2E_2024  | 0.223 | 0.252 | Inf |     0.024 |     2.049 |    1 |  -1.326 | 0.185   |
| RIC / RNO | O2E_2024  | 0.016 | 0.024 | Inf |     0.001 |     0.323 |    1 |  -2.692 | 0.007   |
| TIC / TIM | O2W_2024  | 0.003 | 0.004 | Inf |     0.000 |     0.066 |    1 |  -3.630 | \<0.001 |
| RIM / RNO | O2W_2024  | 0.106 | 0.103 | Inf |     0.016 |     0.708 |    1 |  -2.316 | 0.021   |
| RIC / RNO | O2W_2024  | 0.994 | 0.798 | Inf |     0.206 |     4.793 |    1 |  -0.008 | 0.994   |

Hypothesis-driven inter-row weed biomass comparisons (unadjusted)

``` r
readr::write_csv(interrow_targeted_table,
                 file.path(tab_dir, "interrow_hypothesis_aligned_comparisons_unadjusted.csv"))
```

## Dispersion sensitivity

Compare the same unadjusted within-site-year Wald contrasts under both
models. The audit found that only Field V RIM versus TIM changed nominal
significance; the estimated ratio was nearly unchanged. These
comparisons are exploratory and asymptotic, with only four blocks per
site-year.

``` r
interrow_common_emm <- emmeans::emmeans(
  interrow_weed_model_full, ~ treatment | site_year, component = "cond"
)
interrow_pair_table <- function(emm) {
  as.data.frame(summary(pairs(emm, by = "site_year", adjust = "none"),
                        type = "response", infer = c(TRUE, TRUE)))
}
interrow_primary_pairs <- interrow_pair_table(interrow_weed_emm)
interrow_common_pairs <- interrow_pair_table(interrow_common_emm)
interrow_dispersion_sensitivity <- interrow_primary_pairs |>
  select(site_year, contrast, primary_p = p.value) |>
  left_join(
    interrow_common_pairs |> select(site_year, contrast, common_p = p.value),
    by = c("site_year", "contrast")
  ) |>
  mutate(decision_changed = (primary_p < 0.05) != (common_p < 0.05))
stopifnot(nrow(interrow_dispersion_sensitivity) == 30L,
          !anyNA(interrow_dispersion_sensitivity))
show_table(interrow_dispersion_sensitivity |> filter(decision_changed),
           "Pairwise decisions sensitive to dispersion structure", digits = 4)
```

| site_year | contrast  | primary_p | common_p | decision_changed |
|:----------|:----------|:----------|:---------|:-----------------|
| V_2023    | RIM / TIM | 0.006     | 0.053    | TRUE             |

Pairwise decisions sensitive to dispersion structure

``` r
readr::write_csv(interrow_primary_pairs,
                 file.path(tab_dir, "interrow_site_year_pairs_unadjusted.csv"))
readr::write_csv(interrow_dispersion_sensitivity,
                 file.path(tab_dir, "interrow_dispersion_sensitivity.csv"))
```

## Inter-row weed biomass figure

Bars and error bars show observed arithmetic means ± SE (four plots per
management system and site-year). Lowercase letters come from unadjusted
pairwise comparisons of model-estimated inter-row biomass within
site-years. Shared letters indicate no detected difference, not
equivalence.

``` r
# Observed means and SE, matching the other Mowtivation figures.
interrow_fig_data <- weed_data |>
  group_by(site_year, treatment) |>
  summarise(
    mean_biomass = mean(interrow_weed_biomass_kg_ha),
    se_biomass = sd(interrow_weed_biomass_kg_ha) / sqrt(n()),
    .groups = "drop"
  ) |>
  mutate(
    lower_se = pmax(0, mean_biomass - se_biomass),
    upper_se = mean_biomass + se_biomass
  )

# Unadjusted model-based pairwise CLDs (no multiplicity adjustment).
# The a group is assigned to the highest estimated treatment mean.
interrow_weed_cld <- multcomp::cld(
  interrow_weed_emm,
  by = "site_year",
  adjust = "none",
  alpha = 0.05,
  Letters = letters,
  reversed = TRUE
) |>
  as.data.frame() |>
  transmute(
    site_year,
    treatment,
    cld = trimws(.group)
  )

# Export the same within-site-year letters already used on the figure.
readr::write_csv(interrow_weed_cld,
                 file.path(tab_dir, "interrow_site_year_treatment_cld_unadjusted.csv"))

interrow_fig_data <- interrow_fig_data |>
  left_join(interrow_weed_cld, by = c("site_year", "treatment")) |>
  mutate(
    cld_y = mean_biomass + se_biomass +
      0.05 * max(mean_biomass + se_biomass, na.rm = TRUE)
  )

interrow_weed_fig <- ggplot(
  interrow_fig_data,
  aes(x = treatment, y = mean_biomass, fill = treatment)
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.3
  ) +
  geom_errorbar(
    aes(ymin = lower_se, ymax = upper_se),
    width = 0.18,
    linewidth = 0.65
  ) +
  geom_text(
    aes(y = cld_y, label = cld),
    size = 4.5,
    fontface = "bold"
  ) +
  facet_wrap(
    ~ site_year,
    nrow = 1,
    labeller = labeller(
      site_year = experiment_labels
    )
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
    y = expression("Inter-row weed biomass (kg " * ha^{-1} * ")")
  ) +
  theme_classic(base_size = 16) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 14
    ),
    axis.text.x = element_text(
      size = 14,
      margin = margin(t = 8)
    ),
    axis.text.y = element_text(size = 13),
    axis.title = element_text(size = 16),
    panel.spacing = grid::unit(1.2, "lines")
  )

interrow_weed_fig
```

<img src="weed_biomass_site_year_contrasts_files/figure-gfm/interrow-weed-final-figure-1.png" width="100%" />

``` r
dir.create(here::here("figures", "weed_biomass"), showWarnings = FALSE, recursive = TRUE)
ggsave(
  filename = here::here(
    "figures", "weed_biomass",
    "interrow_raw_means.png"
  ),
  plot = interrow_weed_fig,
  width = 12,
  height = 6.5,
  dpi = 300,
  bg = "white"
)
```

# In-row weed biomass: descriptive only

Initial five-system Tweedie fits had unstable coefficients for the
all-zero RNO group in O2 East; reduced interaction models imposed
constant within-method ratios and did not reproduce some O2 West
observations. Whole-plot Tweedie averages showed underdispersion (DHARMa
p = 0.046), and a log1p linear mixed sensitivity analysis had
appreciable tail departures. The independent audit confirmed 18 exact
zeros, sparse positive observations in several cells, and unstable or
scale-sensitive inference across candidate models. With four blocks per
cell, no defensible five-system letter display was identified. In-row
biomass remains descriptive, without significance letters.

The matched-system whole-plot summary averages RIM/RIC and TIM/TIC
separately, excluding RNO because it has no matched tilled counterpart.
It is descriptive and respects termination as a whole-plot treatment.

``` r
# Whole-plot summaries for matched management systems

inrow_main_plot <- weed_data |>
  filter(treatment %in% c("RIM", "RIC", "TIM", "TIC")) |>
  mutate(
    termination = factor(
      if_else(
        treatment %in% c("RIM", "RIC"),
        "Rolled",
        "Tilled"
      ),
      levels = c("Rolled", "Tilled")
    )
  ) |>
  group_by(
    site_year,
    block_id,
    main_plot_id,
    termination
  ) |>
  summarise(
    mean_inrow_biomass = mean(
      inrow_weed_biomass_kg_ha
    ),
    .groups = "drop"
  )

# Confirm number of whole plots
inrow_main_plot |>
  count(site_year, termination)
```

    ## # A tibble: 6 × 3
    ##   site_year termination     n
    ##   <fct>     <fct>       <int>
    ## 1 V_2023    Rolled          4
    ## 2 V_2023    Tilled          4
    ## 3 O2E_2024  Rolled          4
    ## 4 O2E_2024  Tilled          4
    ## 5 O2W_2024  Rolled          4
    ## 6 O2W_2024  Tilled          4

``` r
# Descriptive summaries by termination system
inrow_main_plot |>
  group_by(site_year, termination) |>
  summarise(
    n = n(),
    mean_biomass = mean(mean_inrow_biomass),
    sd_biomass = sd(mean_inrow_biomass),
    .groups = "drop"
  )
```

    ## # A tibble: 6 × 5
    ##   site_year termination     n mean_biomass sd_biomass
    ##   <fct>     <fct>       <int>        <dbl>      <dbl>
    ## 1 V_2023    Rolled          4      148.        90.2  
    ## 2 V_2023    Tilled          4      756.       191.   
    ## 3 O2E_2024  Rolled          4        0.338      0.522
    ## 4 O2E_2024  Tilled          4       40.1       53.0  
    ## 5 O2W_2024  Rolled          4       61.4      114.   
    ## 6 O2W_2024  Tilled          4       30.3       10.4

``` r
inrow_summary <- weed_data |>
  group_by(site_year, treatment) |>
  summarise(
    n_plots = n(),
    n_zeros = sum(inrow_weed_biomass_kg_ha == 0),
    mean_biomass = mean(inrow_weed_biomass_kg_ha),
    sd_biomass = sd(inrow_weed_biomass_kg_ha),
    .groups = "drop"
  )
show_table(inrow_summary, "Observed in-row weed biomass (kg/ha)")
```

| site_year | treatment | n_plots | n_zeros | mean_biomass | sd_biomass |
|:----------|:----------|--------:|--------:|-------------:|-----------:|
| V_2023    | RNO       |       4 |       0 |         24.2 |        8.2 |
| V_2023    | RIM       |       4 |       0 |        125.9 |      107.3 |
| V_2023    | RIC       |       4 |       0 |        170.1 |      126.5 |
| V_2023    | TIM       |       4 |       0 |        662.2 |      342.3 |
| V_2023    | TIC       |       4 |       0 |        849.9 |      310.7 |
| O2E_2024  | RNO       |       4 |       4 |          0.0 |        0.0 |
| O2E_2024  | RIM       |       4 |       3 |          0.1 |        0.2 |
| O2E_2024  | RIC       |       4 |       3 |          0.6 |        1.1 |
| O2E_2024  | TIM       |       4 |       0 |         16.9 |       10.0 |
| O2E_2024  | TIC       |       4 |       1 |         63.4 |      114.5 |
| O2W_2024  | RNO       |       4 |       3 |         26.4 |       52.9 |
| O2W_2024  | RIM       |       4 |       1 |         65.0 |      122.8 |
| O2W_2024  | RIC       |       4 |       2 |         57.7 |      105.3 |
| O2W_2024  | TIM       |       4 |       0 |         49.0 |       35.1 |
| O2W_2024  | TIC       |       4 |       1 |         11.7 |       21.9 |

Observed in-row weed biomass (kg/ha)

# Combined observed weed biomass figure

The stacked treatment colors show observed arithmetic mean contributions
from inter-row (darker) and in-row (lighter). Their sum equals observed
total weed biomass. Error bars show the **observed total arithmetic mean
± SE** (four plots per treatment/site-year). Lowercase letters summarize
**unadjusted model-based pairwise Wald tests** of total weed biomass
within each site-year. These letters apply to total biomass only, not to
the components; shared letters do not establish equivalence. The SE bars
are descriptive plot-to-plot variation, not model-based uncertainty for
treatment contrasts.

``` r
lighten_color <- function(color, amount = 0.55) {
  rgb <- grDevices::col2rgb(color) / 255
  light <- rgb + (1 - rgb) * amount

  grDevices::rgb(
    light[1, ],
    light[2, ],
    light[3, ]
  )
}

zone_colors <- c(
  setNames(
    treatment_colors,
    paste0(names(treatment_colors), "_Inter-row")
  ),
  setNames(
    vapply(
      treatment_colors,
      lighten_color,
      character(1)
    ),
    paste0(names(treatment_colors), "_In-row")
  )
)


weed_zone_means <- weed_data |>
  group_by(site_year, treatment) |>
  summarise(
    inrow = mean(inrow_weed_biomass_kg_ha),
    interrow = mean(interrow_weed_biomass_kg_ha),
    total_mean = mean(weed_biomass_kg_ha),
    total_se = sd(weed_biomass_kg_ha) / sqrt(n()),
    n_plots = n(),
    .groups = "drop"
  )

# Convert zone means to long format for stacked bars
weed_zone_plot_data <- weed_zone_means |>
  select(site_year, treatment, inrow, interrow) |>
  pivot_longer(
    cols = c(inrow, interrow),
    names_to = "zone",
    values_to = "mean_biomass"
  ) |>
  mutate(
    zone = factor(
      zone,
      levels = c("inrow", "interrow"),
      labels = c("In-row", "Inter-row")
    ),
    treatment_zone = paste(treatment, zone, sep = "_")
  )


# Reuse total_weed_emm calculated above.

# Requires multcomp and multcompView packages.
# CLDs use unadjusted pairwise Wald tests within site-year.
total_weed_cld <- multcomp::cld(
  total_weed_emm,
  by = "site_year",
  adjust = "none",
  alpha = 0.05,
  Letters = letters,
  reversed = TRUE
) |>
  as.data.frame() |>
  transmute(
    site_year,
    treatment,
    cld = trimws(.group)
  )

# Export the unadjusted within-site-year pairwise tests and letters.
readr::write_csv(
  as.data.frame(summary(pairs(total_weed_emm, by = "site_year", adjust = "none"),
                        type = "response", infer = c(TRUE, TRUE))),
  file.path(tab_dir, "total_site_year_pairs_unadjusted.csv")
)
readr::write_csv(total_weed_cld,
                 file.path(tab_dir, "total_site_year_treatment_cld_unadjusted.csv"))

# Position letters above observed mean + SE
weed_annotations <- weed_zone_means |>
  left_join(
    total_weed_cld,
    by = c("site_year", "treatment")
  ) |>
  mutate(
    cld_y = total_mean + total_se + 65
  )


combined_weed_model_fig <- ggplot() +

  # Observed in-row and inter-row biomass
  geom_col(
    data = weed_zone_plot_data,
    aes(
      x = treatment,
      y = mean_biomass,
      fill = treatment_zone
    ),
    width = 0.7,
    color = "black",
    linewidth = 0.3
  ) +

  # Observed total weed biomass ± SE
  geom_errorbar(
    data = weed_zone_means,
    aes(
      x = treatment,
      ymin = pmax(0, total_mean - total_se),
      ymax = total_mean + total_se
    ),
    width = 0.18,
    linewidth = 0.65,
    color = "black"
  ) +

  # Total weed biomass significance groupings
  geom_text(
    data = weed_annotations,
    aes(
      x = treatment,
      y = cld_y,
      label = cld
    ),
    size = 4.5,
    fontface = "bold"
  ) +

  facet_wrap(
    ~ site_year,
    nrow = 1,
    labeller = labeller(
      site_year = experiment_labels
    )
  ) +

  scale_fill_manual(
    name = NULL,
    values = zone_colors,
    breaks = c("RNO_Inter-row", "RNO_In-row"),
    labels = c("Inter-row", "In-row"),
    guide = guide_legend(
      nrow = 1,
      override.aes = list(fill = c("#737373", "#D6D6D6"), colour = "black")
    )
  ) +

  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12))
  ) +

  labs(
    x = "Management system",
    y = expression("Total weed biomass (kg " * ha^{-1} * ")")
  ) +

  theme_classic(base_size = 16) +

  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 14
    ),
    axis.text.x = element_text(
      size = 14,
      margin = margin(t = 8)
    ),
    axis.text.y = element_text(size = 13),
    axis.title = element_text(size = 16),
    legend.position = "bottom",
    legend.text = element_text(size = 13),
    panel.spacing = grid::unit(1.2, "lines")
  )

combined_weed_model_fig
```

<img src="weed_biomass_site_year_contrasts_files/figure-gfm/weed-biomass-combined-final-1.png" width="100%" />

``` r
# Save figure
dir.create(here::here("figures", "weed_biomass"), showWarnings = FALSE, recursive = TRUE)
ggsave(
  filename = here::here(
    "figures", "weed_biomass",
    "combined_raw_means.png"
  ),
  plot = combined_weed_model_fig,
  width = 12,
  height = 6.5,
  dpi = 300,
  bg = "white"
)
```

# Manuscript Table 3

Observed means and SEs use four subplots per management system and
site-year. Total and inter-row letters use their respective primary
Tweedie models; in-row biomass is descriptive only. All biomass values
are whole-quadrat area-weighted contributions in kg/ha.

``` r
weed_table3 <- weed_zone_means |>
  select(site_year, treatment, n_plots, total_mean, total_se, inrow, interrow) |>
  rename(inrow_mean = inrow, interrow_mean = interrow) |>
  left_join(
    inrow_summary |> transmute(site_year, treatment,
                               inrow_se = sd_biomass / sqrt(n_plots)),
    by = c("site_year", "treatment")
  ) |>
  left_join(
    interrow_summary |> transmute(site_year, treatment,
                                  interrow_se = sd_biomass / sqrt(n_plots)),
    by = c("site_year", "treatment")
  ) |>
  left_join(total_weed_cld |> rename(total_cld = cld),
            by = c("site_year", "treatment")) |>
  left_join(interrow_weed_cld |> rename(interrow_cld = cld),
            by = c("site_year", "treatment")) |>
  select(site_year, treatment, n_plots, total_mean, total_se, total_cld,
         inrow_mean, inrow_se, interrow_mean, interrow_se, interrow_cld) |>
  arrange(site_year, treatment)
stopifnot(nrow(weed_table3) == 15L, all(weed_table3$n_plots == 4L),
          !anyNA(weed_table3),
          max(abs(with(weed_table3, total_mean - inrow_mean - interrow_mean))) < 1e-5)
show_table(weed_table3, "Manuscript Table 3: observed weed biomass means, SEs and CLDs (kg/ha)", digits = 2)
```

| site_year | treatment | n_plots | total_mean | total_se | total_cld | inrow_mean | inrow_se | interrow_mean | interrow_se | interrow_cld |
|:---|:---|---:|---:|---:|:---|---:|---:|---:|---:|:---|
| V_2023 | RNO | 4 | 419.55 | 190.58 | c | 24.23 | 4.10 | 395.32 | 194.09 | ab |
| V_2023 | RIM | 4 | 257.75 | 70.76 | c | 125.85 | 53.67 | 131.90 | 27.64 | b |
| V_2023 | RIC | 4 | 463.35 | 54.21 | bc | 170.05 | 63.25 | 293.30 | 85.68 | ab |
| V_2023 | TIM | 4 | 1184.35 | 154.87 | a | 662.20 | 171.14 | 522.15 | 129.35 | a |
| V_2023 | TIC | 4 | 853.72 | 153.53 | ab | 849.88 | 155.34 | 3.85 | 3.52 | c |
| O2E_2024 | RNO | 4 | 124.75 | 112.13 | a | 0.00 | 0.00 | 124.75 | 112.13 | a |
| O2E_2024 | RIM | 4 | 24.23 | 14.43 | ab | 0.12 | 0.12 | 24.10 | 14.49 | ab |
| O2E_2024 | RIC | 4 | 2.28 | 1.42 | b | 0.55 | 0.55 | 1.72 | 1.41 | b |
| O2E_2024 | TIM | 4 | 132.85 | 83.84 | a | 16.85 | 4.99 | 116.00 | 81.02 | a |
| O2E_2024 | TIC | 4 | 93.73 | 86.24 | a | 63.35 | 57.27 | 30.38 | 29.02 | ab |
| O2W_2024 | RNO | 4 | 247.20 | 222.27 | a | 26.45 | 26.45 | 220.75 | 195.91 | a |
| O2W_2024 | RIM | 4 | 87.78 | 69.41 | ab | 65.03 | 61.41 | 22.75 | 11.97 | b |
| O2W_2024 | RIC | 4 | 272.25 | 176.97 | a | 57.70 | 52.66 | 214.55 | 173.94 | a |
| O2W_2024 | TIM | 4 | 195.00 | 39.43 | a | 48.98 | 17.54 | 146.02 | 28.54 | a |
| O2W_2024 | TIC | 4 | 12.15 | 11.29 | b | 11.70 | 10.97 | 0.45 | 0.33 | c |

Manuscript Table 3: observed weed biomass means, SEs and CLDs (kg/ha)

``` r
readr::write_csv(weed_table3, file.path(tab_dir, "weed_biomass_table3.csv"))
```

# Interpretation and limitations

Treatment × site-year interactions support presenting the three planned
comparisons within site-years. The observed stacked figure displays
arithmetic means and SE, with letters derived from unadjusted pairwise
tests on the model-estimated total biomass means. The observed inter-row
figure has separate letters based on the inter-row model. Figure letters
are exploratory and do not establish equivalence.

The three original, hypothesis-driven contrasts are reported separately
for total and inter-row weed biomass. The unadjusted Wald p-values and
confidence intervals should be interpreted cautiously because there are
four blocks per site-year and comparisons across termination methods
depend on main-plot replication. The current models retain both block
and main-plot random intercepts, including when variance estimates
approach the boundary.

The primary inter-row model uses site-year-specific dispersion, with the
common-dispersion model retained as a sensitivity check. The total model
is unchanged. Use the current
`*_hypothesis_aligned_comparisons_unadjusted.csv` exports for the three
original contrasts; older `*_planned_comparisons_holm.csv` files refer
to a different contrast family and are not regenerated here. The
documented 2023 implementation deviation and reconciled totals are
retained without relabeling or changing processed observations.

# Supplementary analysis: 2023 Field V

Field V (2023) was selected after observing substantially greater weed
biomass than in either 2024 field. This exploratory analysis examines
where the observed weed biomass difference between cropping systems
occurred. Field V was selected post hoc based on greater observed weed
biomass, not an independent measure of initial weed pressure. This
site-year-specific analysis does not replace the primary analyses or
establish a weed-pressure interaction.

For each response, average the included subplots within each termination
whole plot and calculate tilled minus rolled-crimped differences within
each of the four blocks. The reference comparison includes TIM and TIC
versus RNO, RIM and RIC. Because the supplemental management systems
differ between termination methods, this is a contrast of the tested
cropping systems, not an isolated termination effect. Paired t tests use
four block differences (3 error df), with unadjusted, pointwise 95%
confidence intervals. The raw-scale analysis is the reference; excluding
RNO and applying a square-root transformation to individual subplot
values **before** whole-plot averaging are sensitivity checks. With four
blocks, normality of the paired differences is difficult to assess. The
model-based tests rely on assumptions about those differences and are
not exact randomization tests. The original allocation rules have not
been confirmed for an exact test.

## Paired whole-plot cropping system contrasts

``` r
field_v <- weed_data |>
  filter(site_year == "V_2023")
stopifnot(nrow(field_v) == 20L, n_distinct(field_v$block_id) == 4L)

field_v_response_labels <- c(
  weed_biomass_kg_ha = "Total",
  inrow_weed_biomass_kg_ha = "In-row",
  interrow_weed_biomass_kg_ha = "Inter-row"
)

field_v_long <- field_v |>
  select(block_id, main_plot_id, treatment, all_of(names(field_v_response_labels))) |>
  pivot_longer(
    cols = all_of(names(field_v_response_labels)),
    names_to = "response", values_to = "biomass"
  ) |>
  mutate(
    response = factor(unname(field_v_response_labels[response]),
                      levels = c("Total", "In-row", "Inter-row")),
    package = if_else(treatment %in% c("TIM", "TIC"), "tilled", "rolled")
  )

field_v_package_contrast <- function(dat, exclude_rno = FALSE, sqrt_scale = FALSE) {
  if (exclude_rno) dat <- filter(dat, treatment != "RNO")
  whole_plots <- dat |>
    mutate(value = if (sqrt_scale) sqrt(biomass) else biomass) |>
    group_by(response, block_id, main_plot_id, package) |>
    summarise(package_mean = mean(value), n_subplots = n(), .groups = "drop")
  stopifnot(nrow(whole_plots) == 24L,
            all(whole_plots$n_subplots == ifelse(
              whole_plots$package == "tilled" | exclude_rno, 2L, 3L)))
  pairs <- whole_plots |>
    select(response, block_id, package, package_mean) |>
    pivot_wider(names_from = package, values_from = package_mean) |>
    mutate(difference = tilled - rolled)
  stopifnot(nrow(pairs) == 12L, !anyNA(pairs))
  pairs |>
    group_by(response) |>
    group_modify(~ {
      stopifnot(nrow(.x) == 4L)
      test <- t.test(.x$tilled, .x$rolled, paired = TRUE, conf.level = 0.95)
      tibble(
        n_blocks = nrow(.x),
        tilled_mean = mean(.x$tilled),
        rolled_mean = mean(.x$rolled),
        difference = mean(.x$difference),
        SE = sd(.x$difference) / sqrt(nrow(.x)),
        df = unname(test$parameter),
        lower_CL = unname(test$conf.int[1]),
        upper_CL = unname(test$conf.int[2]),
        p.value = test$p.value
      )
    }) |>
    ungroup() |>
    mutate(
      rolled_package = if (exclude_rno) "RIM, RIC" else "RNO, RIM, RIC",
      scale = if (sqrt_scale) "Square root" else "Raw",
      .before = 1
    )
}

field_v_contrasts <- bind_rows(
  field_v_package_contrast(field_v_long),
  field_v_package_contrast(field_v_long, exclude_rno = TRUE),
  field_v_package_contrast(field_v_long, sqrt_scale = TRUE),
  field_v_package_contrast(field_v_long, exclude_rno = TRUE, sqrt_scale = TRUE)
)

# Raw total differences must equal the sum of the zone differences.
field_v_additivity <- field_v_contrasts |>
  filter(scale == "Raw") |>
  select(rolled_package, response, difference) |>
  pivot_wider(names_from = response, values_from = difference)
stopifnot(all(abs(field_v_additivity$Total - field_v_additivity$`In-row` -
                    field_v_additivity$`Inter-row`) < 1e-5))

field_v_tab_dir <- file.path(tab_dir, "field_v_supplement")
dir.create(field_v_tab_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(field_v_contrasts,
                 file.path(field_v_tab_dir, "field_v_package_contrasts.csv"))

show_table(field_v_contrasts |> filter(scale == "Raw") |> select(-scale),
           "Field V: paired cropping system contrasts (tilled minus rolled-crimped; kg ha⁻¹)", digits = 3)
```

| rolled_package | response | n_blocks | tilled_mean | rolled_mean | difference | SE | df | lower_CL | upper_CL | p.value |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| RNO, RIM, RIC | Total | 4 | 1019.037 | 380.217 | 638.821 | 86.223 | 3 | 364.419 | 913.222 | 0.005 |
| RNO, RIM, RIC | In-row | 4 | 756.038 | 106.708 | 649.329 | 66.917 | 3 | 436.370 | 862.288 | 0.002 |
| RNO, RIM, RIC | Inter-row | 4 | 263.000 | 273.508 | -10.508 | 38.557 | 3 | -133.214 | 112.197 | 0.803 |
| RIM, RIC | Total | 4 | 1019.037 | 360.550 | 658.487 | 63.698 | 3 | 455.771 | 861.204 | 0.002 |
| RIM, RIC | In-row | 4 | 756.038 | 147.950 | 608.088 | 54.372 | 3 | 435.050 | 781.125 | 0.002 |
| RIM, RIC | Inter-row | 4 | 263.000 | 212.600 | 50.400 | 50.608 | 3 | -110.656 | 211.456 | 0.393 |

Field V: paired cropping system contrasts (tilled minus rolled-crimped;
kg ha⁻¹)

``` r
show_table(field_v_contrasts |> filter(scale == "Square root") |> select(-scale),
           "Field V: square-root sensitivity (transformed subplot values; not kg/ha)", digits = 3)
```

| rolled_package | response | n_blocks | tilled_mean | rolled_mean | difference | SE | df | lower_CL | upper_CL | p.value |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| RNO, RIM, RIC | Total | 4 | 31.552 | 18.511 | 13.040 | 1.711 | 3 | 7.595 | 18.486 | 0.005 |
| RNO, RIM, RIC | In-row | 4 | 26.976 | 9.002 | 17.974 | 0.532 | 3 | 16.281 | 19.667 | \<0.001 |
| RNO, RIM, RIC | Inter-row | 4 | 11.780 | 14.968 | -3.188 | 1.491 | 3 | -7.933 | 1.557 | 0.122 |
| RIM, RIC | Total | 4 | 31.552 | 18.489 | 13.063 | 0.869 | 3 | 10.297 | 15.828 | \<0.001 |
| RIM, RIC | In-row | 4 | 26.976 | 11.072 | 15.904 | 0.908 | 3 | 13.013 | 18.794 | \<0.001 |
| RIM, RIC | Inter-row | 4 | 11.780 | 13.757 | -1.977 | 1.508 | 3 | -6.776 | 2.822 | 0.281 |

Field V: square-root sensitivity (transformed subplot values; not kg/ha)

## Split-plot ANOVA

The exploratory Field V analysis separates cropping system (whole plot)
from weed management within cropping system (subplot). The whole-plot F
test is exactly the squared paired t statistic for the full cropping
system comparison above (1 and 3 df). This gives equal weight to the two
whole plots in each block, regardless of their different numbers of
subplots.

For the subplot test, subtract each whole-plot mean from its subplot
values. The treatment means of these centered observations represent
within-cropping-system management deviations. The joint treatment sum of
squares has 3 df (2 in the rolled-crimped system and 1 in the tilled
system); the remaining within-whole-plot residual sum of squares has 9
df. The F test pools subplot error across the cropping systems and
assumes independent, approximately normal subplot errors with common
variance before centering. The test does not identify individual
management differences or a common mowing effect. Repeat on square-root
transformed subplot values as a sensitivity check. All tests are
exploratory and unadjusted; four blocks limit assessment of the
assumptions.

``` r
field_v_split_plot_anova <- function(dat, sqrt_scale = FALSE) {
  dat |>
    mutate(value = if (sqrt_scale) sqrt(biomass) else biomass) |>
    group_by(response) |>
    group_modify(~ {
      d <- .x
      stopifnot(nrow(d) == 20L, !anyNA(d$value),
                n_distinct(d$block_id) == 4L,
                n_distinct(d$main_plot_id) == 8L,
                n_distinct(d$treatment) == 5L,
                all(count(d, treatment)$n == 4L),
                all(count(d, block_id, treatment)$n == 1L))
      wp <- d |>
        group_by(block_id, main_plot_id, package) |>
        summarise(wp_mean = mean(value), n = n(), .groups = "drop")
      stopifnot(nrow(wp) == 8L,
                all(wp$n == ifelse(wp$package == "tilled", 2L, 3L)),
                all(count(wp, block_id, package)$n == 1L))
      paired <- wp |>
        select(block_id, package, wp_mean) |>
        pivot_wider(names_from = package, values_from = wp_mean)
      whole_test <- t.test(paired$tilled, paired$rolled, paired = TRUE)
      f_whole <- unname(whole_test$statistic)^2

      centered <- d |>
        group_by(block_id, main_plot_id) |>
        mutate(centered_value = value - mean(value)) |>
        ungroup() |>
        group_by(package, treatment) |>
        mutate(treatment_deviation = mean(centered_value)) |>
        ungroup()
      ss_management <- sum(centered$treatment_deviation^2)
      ss_error <- sum((centered$centered_value -
                         centered$treatment_deviation)^2)
      df_management <- 3L
      df_error <- 9L
      f_subplot <- (ss_management / df_management) / (ss_error / df_error)

      tibble(
        effect = c("Cropping system (whole plot)",
                   "Weed management within cropping system (subplot)"),
        numerator_df = c(1L, df_management),
        denominator_df = c(3L, df_error),
        F_value = c(f_whole, f_subplot),
        p.value = pf(F_value, numerator_df, denominator_df, lower.tail = FALSE)
      )
    }) |>
    ungroup() |>
    mutate(scale = if (sqrt_scale) "Square root" else "Raw", .before = 1)
}

field_v_anova <- bind_rows(
  field_v_split_plot_anova(field_v_long),
  field_v_split_plot_anova(field_v_long, sqrt_scale = TRUE)
)

# Verify the whole-plot tests against the existing full cropping system contrasts.
field_v_anova_check <- field_v_anova |>
  filter(effect == "Cropping system (whole plot)") |>
  select(scale, response, anova_p = p.value) |>
  left_join(
    field_v_contrasts |>
      filter(rolled_package == "RNO, RIM, RIC") |>
      select(scale, response, paired_p = p.value),
    by = c("scale", "response")
  )
stopifnot(nrow(field_v_anova_check) == 6L,
          all(abs(field_v_anova_check$anova_p - field_v_anova_check$paired_p) < 1e-10))

readr::write_csv(field_v_anova,
                 file.path(field_v_tab_dir, "field_v_split_plot_anova.csv"))
show_table(field_v_anova |> filter(scale == "Raw") |> select(-scale),
           "Field V: split-plot ANOVA (raw scale)", digits = 4)
```

| response | effect | numerator_df | denominator_df | F_value | p.value |
|:---|:---|---:|---:|---:|:---|
| Total | Cropping system (whole plot) | 1 | 3 | 54.8918 | 0.005 |
| Total | Weed management within cropping system (subplot) | 3 | 9 | 1.1125 | 0.394 |
| In-row | Cropping system (whole plot) | 1 | 3 | 94.1584 | 0.002 |
| In-row | Weed management within cropping system (subplot) | 3 | 9 | 0.7366 | 0.556 |
| Inter-row | Cropping system (whole plot) | 1 | 3 | 0.0743 | 0.803 |
| Inter-row | Weed management within cropping system (subplot) | 3 | 9 | 5.5516 | 0.020 |

Field V: split-plot ANOVA (raw scale)

``` r
show_table(field_v_anova |> filter(scale == "Square root") |> select(-scale),
           "Field V: split-plot ANOVA (square-root sensitivity)", digits = 4)
```

| response | effect | numerator_df | denominator_df | F_value | p.value |
|:---|:---|---:|---:|---:|:---|
| Total | Cropping system (whole plot) | 1 | 3 | 58.0789 | 0.005 |
| Total | Weed management within cropping system (subplot) | 3 | 9 | 1.0151 | 0.430 |
| In-row | Cropping system (whole plot) | 1 | 3 | 1141.5654 | \<0.001 |
| In-row | Weed management within cropping system (subplot) | 3 | 9 | 1.8967 | 0.201 |
| Inter-row | Cropping system (whole plot) | 1 | 3 | 4.5722 | 0.122 |
| Inter-row | Weed management within cropping system (subplot) | 3 | 9 | 10.7348 | 0.002 |

Field V: split-plot ANOVA (square-root sensitivity)

## Field V observed weed biomass figures

These supplementary figures reproduce the observed Field V summaries
using the established treatment colors, order and theme. Bars show
arithmetic means and error bars show SE (four subplots per management
system). The stacked figure uses the SE of the total subplot biomass,
not the sum of the zone SEs. All values are expressed per hectare of the
whole quadrat. The separate zone figures share a y-axis scale to
facilitate comparison. No new treatment-level CLDs are assigned:
inference for this supplement is limited to the cropping system
contrasts and omnibus tests above. The primary figures and Table 3
retain their original letters.

``` r
# Reuse the summaries and color mapping from the primary stacked figure.
field_v_total_means <- weed_zone_means |> filter(site_year == "V_2023")
field_v_stack <- weed_zone_plot_data |> filter(site_year == "V_2023")

field_v_total_fig <- ggplot() +
  geom_col(data = field_v_stack,
           aes(treatment, mean_biomass, fill = treatment_zone),
           width = 0.7, color = "black", linewidth = 0.3) +
  geom_errorbar(data = field_v_total_means,
                aes(treatment, ymin = pmax(0, total_mean - total_se),
                    ymax = total_mean + total_se),
                width = 0.18, linewidth = 0.7) +
  scale_fill_manual(
    name = NULL,
    values = zone_colors,
    breaks = c("RNO_Inter-row", "RNO_In-row"),
    labels = c("Inter-row", "In-row"),
    guide = guide_legend(
      nrow = 1,
      override.aes = list(fill = c("#737373", "#D6D6D6"), colour = "black")
    )
  ) +
  scale_x_discrete(limits = treatment_levels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Management system",
       y = expression("Total weed biomass (kg " * ha^{-1} * ")")) +
  theme_classic(base_size = 16) +
  theme(legend.position = "bottom")

field_v_zone_summary <- field_v_long |>
  filter(response != "Total") |>
  group_by(response, treatment) |>
  summarise(mean_biomass = mean(biomass),
            se_biomass = sd(biomass) / sqrt(n()), .groups = "drop")
field_v_zone_max <- max(field_v_zone_summary$mean_biomass + field_v_zone_summary$se_biomass)

field_v_zone_fig <- function(response_name) {
  ggplot(filter(field_v_zone_summary, response == response_name),
         aes(treatment, mean_biomass, fill = paste(treatment, response, sep = "_"))) +
    geom_col(width = 0.7, color = "black", linewidth = 0.3) +
    geom_errorbar(aes(ymin = pmax(0, mean_biomass - se_biomass),
                      ymax = mean_biomass + se_biomass),
                  width = 0.18, linewidth = 0.65) +
    scale_fill_manual(values = zone_colors, guide = "none") +
    scale_x_discrete(limits = treatment_levels) +
    scale_y_continuous(limits = c(0, field_v_zone_max),
                       expand = expansion(mult = c(0, 0.12))) +
    labs(x = "Management system",
         y = bquote(.(response_name) ~ "weed biomass (kg" ~ ha^{-1} * ")")) +
    theme_classic(base_size = 16)
}

field_v_interrow_fig <- field_v_zone_fig("Inter-row")
field_v_inrow_fig <- field_v_zone_fig("In-row")
field_v_total_fig
```

<img src="weed_biomass_site_year_contrasts_files/figure-gfm/field-v-supplement-figures-1.png" width="100%" />

``` r
field_v_interrow_fig
```

<img src="weed_biomass_site_year_contrasts_files/figure-gfm/field-v-supplement-figures-2.png" width="100%" />

``` r
field_v_inrow_fig
```

<img src="weed_biomass_site_year_contrasts_files/figure-gfm/field-v-supplement-figures-3.png" width="100%" />

``` r
field_v_fig_dir <- here("figures", "weed_biomass", "field_v_supplement")
dir.create(field_v_fig_dir, recursive = TRUE, showWarnings = FALSE)
field_v_figures <- list(total_stacked = field_v_total_fig,
                        interrow = field_v_interrow_fig, inrow = field_v_inrow_fig)
for (nm in names(field_v_figures)) {
  ggsave(file.path(field_v_fig_dir, paste0("field_v_", nm, ".png")),
         plot = field_v_figures[[nm]], width = 8, height = 6,
         dpi = 300, bg = "white")
}
```

## Field V candidate manuscript figures

The two-panel figure shows observed zone means ± SE with the raw-scale
whole-plot and joint subplot omnibus P-values. The P-values apply to the
panel as a whole, not to individual bars. The contrast figure shows the
existing full-system paired differences and pointwise 95% confidence
intervals, not SEs. Both are exploratory Field V outputs.

``` r
field_v_panel_data <- field_v_zone_summary |>
  mutate(treatment_zone = paste(treatment, response, sep = "_"),
         response = factor(response, levels = c("In-row", "Inter-row")))

# Use the fitted ANOVA output, not hard-coded P-values.
field_v_panel_p <- field_v_anova |>
  filter(scale == "Raw", response != "Total") |>
  mutate(
    response = factor(response, levels = c("In-row", "Inter-row")),
    effect_label = if_else(effect == "Cropping system (whole plot)",
                           "Cropping system", "Within-system weed management"),
    p_label = paste0(effect_label, ": P ",
                     if_else(p.value < 0.001, "< 0.001",
                             paste0("= ", sprintf("%.3f", p.value))))
  ) |>
  select(response, effect_label, p_label) |>
  pivot_wider(names_from = effect_label, values_from = p_label) |>
  mutate(label = paste(`Cropping system`, `Within-system weed management`, sep = "\n"),
         treatment = factor("RNO", levels = treatment_levels),
         y = 1.31 * field_v_zone_max)

field_v_two_panel_fig <- ggplot(
  field_v_panel_data,
  aes(treatment, mean_biomass, fill = treatment_zone)
) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = pmax(0, mean_biomass - se_biomass),
                    ymax = mean_biomass + se_biomass),
                width = 0.18, linewidth = 0.65) +
  geom_text(data = field_v_panel_p,
            aes(x = treatment, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1,
            size = 4, lineheight = 1.1) +
  facet_wrap(~ response, nrow = 1,
             labeller = as_labeller(c("In-row" = "A. In-row",
                                      "Inter-row" = "B. Inter-row"))) +
  scale_fill_manual(values = zone_colors, guide = "none") +
  scale_x_discrete(limits = treatment_levels) +
  scale_y_continuous(limits = c(0, 1.35 * field_v_zone_max),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Management system",
       y = expression("Weed biomass (kg " * ha^{-1} * ")")) +
  theme_classic(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 14, margin = margin(t = 8)),
        axis.text.y = element_text(size = 13),
        panel.spacing = grid::unit(1.2, "lines"))

field_v_contrast_plot_data <- field_v_contrasts |>
  filter(scale == "Raw", rolled_package == "RNO, RIM, RIC") |>
  mutate(
    response = factor(
      response,
      levels = c("Inter-row", "In-row", "Total")
    )
  )

field_v_contrast_fig <- ggplot(
  field_v_contrast_plot_data,
  aes(x = difference, y = response)
) +
  # Subtle directional shading
  annotate(
    "rect",
    xmin = -Inf, xmax = 0,
    ymin = -Inf, ymax = Inf,
    fill = "#2860A5", alpha = 0.05
  ) +
  annotate(
    "rect",
    xmin = 0, xmax = Inf,
    ymin = -Inf, ymax = Inf,
    fill = "#F8AD80", alpha = 0.08
  ) +
  # Reference line
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50",
    linewidth = 0.6
  ) +
  # Confidence intervals
  geom_segment(
    aes(x = lower_CL, xend = upper_CL, yend = response),
    linewidth = 0.8
  ) +
  geom_point(size = 3.5) +
  # Directional labels
  annotate(
    "text",
    x = -150, y = 3.65,
    label = "More weeds in\nrolled-crimped",
    size = 4
  ) +
  annotate(
    "text",
    x = 500, y = 3.65,
    label = "More weeds in\ntilled",
    size = 4
  ) +
  scale_x_continuous(
    breaks = seq(-250, 1000, by = 250),
    limits = c(-250, 1000)
  ) +
  scale_y_discrete(
    expand = expansion(add = c(0.5, 0.95))
  ) +
  labs(
    x = expression(
      "Tilled minus rolled-crimped (kg " * ha^{-1} * ")"
    ),
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.text = element_text(size = 16),
    axis.title.x = element_text(
      size = 18,
      margin = margin(t = 12)
    ),
    axis.text.y = element_text(
      margin = margin(r = 8)
    )
  )
field_v_two_panel_fig
```

<img src="weed_biomass_site_year_contrasts_files/figure-gfm/field-v-candidate-figures-1.png" width="100%" />

``` r
field_v_contrast_fig
```

<img src="weed_biomass_site_year_contrasts_files/figure-gfm/field-v-candidate-figures-2.png" width="100%" />

``` r
ggsave(file.path(field_v_fig_dir, "field_v_two_panel.png"),
       plot = field_v_two_panel_fig, width = 12, height = 6.5,
       dpi = 300, bg = "white")
ggsave(file.path(field_v_fig_dir, "field_v_cropping_system_contrasts.png"),
       plot = field_v_contrast_fig, width = 8, height = 4.5,
       dpi = 300, bg = "white")
```

``` r
field_v_zone_shares <- field_v_total_means |>
  transmute(treatment, total_mean, inrow, interrow,
            inrow_percent = 100 * inrow / total_mean,
            interrow_percent = 100 * interrow / total_mean)
show_table(field_v_zone_shares,
           "Field V: observed biomass contributions and percentage shares", digits = 2)
```

| treatment | total_mean |  inrow | interrow | inrow_percent | interrow_percent |
|:----------|-----------:|-------:|---------:|--------------:|-----------------:|
| RNO       |     419.55 |  24.23 |   395.32 |          5.77 |            94.23 |
| RIM       |     257.75 | 125.85 |   131.90 |         48.83 |            51.17 |
| RIC       |     463.35 | 170.05 |   293.30 |         36.70 |            63.30 |
| TIM       |    1184.35 | 662.20 |   522.15 |         55.91 |            44.09 |
| TIC       |     853.72 | 849.88 |     3.85 |         99.55 |             0.45 |

Field V: observed biomass contributions and percentage shares

``` r
readr::write_csv(field_v_zone_shares,
                 file.path(field_v_tab_dir, "field_v_zone_shares.csv"))
```

## Interpretation

The independent audit found greater total and in-row biomass in the
tilled cropping system than in the rolled-crimped cropping system. The
inter-row contrast was much smaller and its confidence interval spanned
zero. Excluding RNO and transforming subplot values before whole-plot
averaging preserved the nominal significance decisions for all three
responses, although the direction of the inter-row estimate was
sensitive to the management systems included and the analysis scale. On
the raw scale, the in-row contribution accounts for most or all of the
estimated total difference. More than 99% of observed TIC total biomass
was in-row, compared with approximately 56% for TIM. These are
descriptive shares of observed mean total biomass, not evidence of weeds
moving between zones. The comparisons are exploratory, unadjusted,
limited to Field V, and do not establish a five-system ranking or
equivalence of inter-row biomass. The raw-scale subplot omnibus test
detected differences in inter-row biomass within cropping systems (P =
0.020), but not in total or in-row biomass. The whole-plot tests
detected differences in total and in-row biomass, but not inter-row
biomass. The square-root sensitivity analysis retained all six
significance decisions. The subplot test is joint across cropping
systems; it does not establish differences within both systems
separately or identify which individual practices differ.
Nonsignificance does not establish equivalence. The primary
across-site-year models, Table 3 and their CLDs remain unchanged.

# Supplementary exploratory analysis: cropping system contrasts across site-years

To evaluate the consistency of the Field V cropping system differences
across observed environments, extend the same raw-scale, block-paired
comparison to all three site-years. Within each block, average RNO, RIM
and RIC for the rolled-crimped system and TIM and TIC for the tilled
system. Each site-year contributes four paired differences per response.
This extension was motivated by the observed results and is exploratory.
The individual 95% confidence intervals and two-sided paired t tests are
unadjusted. With only four blocks, normality of paired differences is
difficult to assess, particularly in the low-biomass 2024 fields. A
difference in nominal significance between site-years is not a test of a
site-year interaction. No pooling of block differences across
site-years, additional subplot ANOVA or change to the primary models is
made.

## Block-level differences and site-year contrasts

``` r
all_site_year_whole_plots <- weed_data |>
  select(site_year, block_id, main_plot_id, treatment,
         all_of(names(field_v_response_labels))) |>
  pivot_longer(
    cols = all_of(names(field_v_response_labels)),
    names_to = "response", values_to = "biomass"
  ) |>
  mutate(
    response = factor(unname(field_v_response_labels[response]),
                      levels = c("Total", "In-row", "Inter-row")),
    cropping_system = if_else(treatment %in% c("TIM", "TIC"),
                              "tilled", "rolled")
  ) |>
  group_by(site_year, response, block_id, main_plot_id, cropping_system) |>
  summarise(whole_plot_mean = mean(biomass), n_subplots = n(),
            .groups = "drop")

stopifnot(nrow(all_site_year_whole_plots) == 72L,
          all(all_site_year_whole_plots$n_subplots ==
                ifelse(all_site_year_whole_plots$cropping_system == "tilled", 2L, 3L)))

all_site_year_pairs <- all_site_year_whole_plots |>
  select(site_year, response, block_id, cropping_system, whole_plot_mean) |>
  pivot_wider(names_from = cropping_system, values_from = whole_plot_mean) |>
  mutate(difference = tilled - rolled) |>
  arrange(site_year, response, block_id)

stopifnot(nrow(all_site_year_pairs) == 36L, !anyNA(all_site_year_pairs),
          all(is.finite(all_site_year_pairs$difference)))

# Verify additivity at the block level, before calculating uncertainty.
all_site_year_additivity <- all_site_year_pairs |>
  select(site_year, block_id, response, difference) |>
  pivot_wider(names_from = response, values_from = difference)
stopifnot(all(abs(all_site_year_additivity$Total -
                    all_site_year_additivity$`In-row` -
                    all_site_year_additivity$`Inter-row`) < 1e-5))

all_site_year_contrasts <- all_site_year_pairs |>
  group_by(site_year, response) |>
  group_modify(~ {
    n_blocks <- nrow(.x)
    stopifnot(n_blocks == 4L)
    estimate <- mean(.x$difference)
    se <- sd(.x$difference) / sqrt(n_blocks)
    df <- n_blocks - 1L
    # A constant set of differences cannot support a conventional t test.
    # Retain the estimate, flag the group and omit its inferential quantities.
    valid_se <- is.finite(se) && se > 0 &&
      se > 10 * .Machine$double.eps * max(abs(estimate), 1)
    critical <- qt(0.975, df = df)
    tibble(
      n_blocks = n_blocks,
      tilled_mean = mean(.x$tilled),
      rolled_mean = mean(.x$rolled),
      difference = estimate,
      SE = se,
      df = df,
      lower_CL = if (valid_se) estimate - critical * se else NA_real_,
      upper_CL = if (valid_se) estimate + critical * se else NA_real_,
      p.value = if (valid_se) 2 * pt(-abs(estimate / se), df = df) else NA_real_,
      status = if (valid_se) "Estimated" else "Constant differences: inference unavailable"
    )
  }) |>
  ungroup()

stopifnot(nrow(all_site_year_contrasts) == 9L)

# Confirm that the extension exactly reproduces the original Field V results
# to numerical tolerance, for the same treatment set and analysis scale.
contrast_check_cols <- c("difference", "SE", "df", "lower_CL", "upper_CL", "p.value")
field_v_reference <- field_v_contrasts |>
  filter(scale == "Raw", rolled_package == "RNO, RIM, RIC") |>
  arrange(response) |>
  select(all_of(contrast_check_cols))
field_v_reproduced <- all_site_year_contrasts |>
  filter(site_year == "V_2023") |>
  arrange(response) |>
  select(all_of(contrast_check_cols))
stopifnot(isTRUE(all.equal(as.matrix(field_v_reference),
                           as.matrix(field_v_reproduced), tolerance = 1e-8)))

all_site_year_tab_dir <- file.path(tab_dir, "site_year_contrasts")
dir.create(all_site_year_tab_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(all_site_year_pairs,
                 file.path(all_site_year_tab_dir, "block_paired_differences.csv"))
readr::write_csv(all_site_year_contrasts,
                 file.path(all_site_year_tab_dir, "cropping_system_contrasts.csv"))

show_table(all_site_year_contrasts,
           "Exploratory cropping system contrasts by site-year (tilled minus rolled-crimped; kg ha⁻¹)",
           digits = 3)
```

| site_year | response | n_blocks | tilled_mean | rolled_mean | difference | SE | df | lower_CL | upper_CL | p.value | status |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|
| V_2023 | Total | 4 | 1019.037 | 380.217 | 638.821 | 86.223 | 3 | 364.419 | 913.222 | 0.005 | Estimated |
| V_2023 | In-row | 4 | 756.038 | 106.708 | 649.329 | 66.917 | 3 | 436.370 | 862.288 | 0.002 | Estimated |
| V_2023 | Inter-row | 4 | 263.000 | 273.508 | -10.508 | 38.557 | 3 | -133.214 | 112.197 | 0.803 | Estimated |
| O2E_2024 | Total | 4 | 113.287 | 50.417 | 62.871 | 42.334 | 3 | -71.853 | 197.595 | 0.234 | Estimated |
| O2E_2024 | In-row | 4 | 40.100 | 0.225 | 39.875 | 26.315 | 3 | -43.870 | 123.620 | 0.227 | Estimated |
| O2E_2024 | Inter-row | 4 | 73.188 | 50.192 | 22.996 | 56.921 | 3 | -158.151 | 204.142 | 0.713 | Estimated |
| O2W_2024 | Total | 4 | 103.575 | 202.408 | -98.833 | 131.583 | 3 | -517.589 | 319.922 | 0.507 | Estimated |
| O2W_2024 | In-row | 4 | 30.338 | 49.725 | -19.388 | 42.200 | 3 | -153.688 | 114.913 | 0.677 | Estimated |
| O2W_2024 | Inter-row | 4 | 73.238 | 152.683 | -79.446 | 100.358 | 3 | -398.831 | 239.940 | 0.486 | Estimated |

Exploratory cropping system contrasts by site-year (tilled minus
rolled-crimped; kg ha⁻¹)

``` r
show_table(all_site_year_pairs,
           "Individual block-level cropping system differences (kg ha⁻¹)", digits = 2)
```

| site_year | response  | block_id   | rolled |  tilled | difference |
|:----------|:----------|:-----------|-------:|--------:|-----------:|
| V_2023    | Total     | V_2023.1   | 511.70 |  951.85 |     440.15 |
| V_2023    | Total     | V_2023.2   | 468.57 | 1102.55 |     633.98 |
| V_2023    | Total     | V_2023.3   | 245.37 |  865.50 |     620.13 |
| V_2023    | Total     | V_2023.4   | 295.23 | 1156.25 |     861.02 |
| V_2023    | In-row    | V_2023.1   |  14.03 |  499.75 |     485.72 |
| V_2023    | In-row    | V_2023.2   | 140.07 |  871.45 |     731.38 |
| V_2023    | In-row    | V_2023.3   | 126.03 |  724.20 |     598.17 |
| V_2023    | In-row    | V_2023.4   | 146.70 |  928.75 |     782.05 |
| V_2023    | Inter-row | V_2023.1   | 497.67 |  452.10 |     -45.57 |
| V_2023    | Inter-row | V_2023.2   | 328.50 |  231.10 |     -97.40 |
| V_2023    | Inter-row | V_2023.3   | 119.33 |  141.30 |      21.97 |
| V_2023    | Inter-row | V_2023.4   | 148.53 |  227.50 |      78.97 |
| O2E_2024  | Total     | O2E_2024.1 |   3.00 |   30.85 |      27.85 |
| O2E_2024  | Total     | O2E_2024.2 |   2.03 |  191.65 |     189.62 |
| O2E_2024  | Total     | O2E_2024.3 | 159.27 |  178.25 |      18.98 |
| O2E_2024  | Total     | O2E_2024.4 |  37.37 |   52.40 |      15.03 |
| O2E_2024  | In-row    | O2E_2024.1 |   0.00 |   13.25 |      13.25 |
| O2E_2024  | In-row    | O2E_2024.2 |   0.17 |   14.25 |      14.08 |
| O2E_2024  | In-row    | O2E_2024.3 |   0.73 |  119.55 |     118.82 |
| O2E_2024  | In-row    | O2E_2024.4 |   0.00 |   13.35 |      13.35 |
| O2E_2024  | Inter-row | O2E_2024.1 |   3.00 |   17.60 |      14.60 |
| O2E_2024  | Inter-row | O2E_2024.2 |   1.87 |  177.40 |     175.53 |
| O2E_2024  | Inter-row | O2E_2024.3 | 158.53 |   58.70 |     -99.83 |
| O2E_2024  | Inter-row | O2E_2024.4 |  37.37 |   39.05 |       1.68 |
| O2W_2024  | Total     | O2W_2024.1 |   0.97 |  120.90 |     119.93 |
| O2W_2024  | Total     | O2W_2024.2 |   1.37 |  121.80 |     120.43 |
| O2W_2024  | Total     | O2W_2024.3 | 516.70 |  109.70 |    -407.00 |
| O2W_2024  | Total     | O2W_2024.4 | 290.60 |   61.90 |    -228.70 |
| O2W_2024  | In-row    | O2W_2024.1 |   0.17 |   20.55 |      20.38 |
| O2W_2024  | In-row    | O2W_2024.2 |   0.00 |   31.50 |      31.50 |
| O2W_2024  | In-row    | O2W_2024.3 | 190.07 |   44.45 |    -145.62 |
| O2W_2024  | In-row    | O2W_2024.4 |   8.67 |   24.85 |      16.18 |
| O2W_2024  | Inter-row | O2W_2024.1 |   0.80 |  100.35 |      99.55 |
| O2W_2024  | Inter-row | O2W_2024.2 |   1.37 |   90.30 |      88.93 |
| O2W_2024  | Inter-row | O2W_2024.3 | 326.63 |   65.25 |    -261.38 |
| O2W_2024  | Inter-row | O2W_2024.4 | 281.93 |   37.05 |    -244.88 |

Individual block-level cropping system differences (kg ha⁻¹)

## Cropping system contrast figure across site-years

The figure uses the same directional shading as the Field V contrast
figure, with a common horizontal scale. Points represent raw-scale mean
paired differences; lines are individual 95% t confidence intervals. A
point without an interval (if any) indicates that the interval could not
be estimated. The axis limits expand if needed so no confidence interval
is truncated.

``` r
all_site_year_contrast_plot_data <- all_site_year_contrasts |>
  mutate(response = factor(response, levels = c("Inter-row", "In-row", "Total")))

contrast_extent <- range(c(-250, 1000,
                           all_site_year_contrast_plot_data$difference,
                           all_site_year_contrast_plot_data$lower_CL,
                           all_site_year_contrast_plot_data$upper_CL), na.rm = TRUE)
contrast_xlim <- c(floor(contrast_extent[1] / 250) * 250,
                   ceiling(contrast_extent[2] / 250) * 250)

# Directional labels appear once, at the top of the first panel.
contrast_direction_labels <- tibble(
  site_year = factor(names(experiment_labels)[1], levels = names(experiment_labels)),
  x = c(contrast_xlim[1] / 2, contrast_xlim[2] / 2),
  y = 3.75,
  label = c("More weeds in\nrolled-crimped", "More weeds in\ntilled")
)

all_site_year_contrast_fig <- ggplot(
  all_site_year_contrast_plot_data, aes(x = difference, y = response)
) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf,
           fill = "#2860A5", alpha = 0.05) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = "#F8AD80", alpha = 0.08) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.6) +
  geom_segment(data = filter(all_site_year_contrast_plot_data, !is.na(lower_CL)),
               aes(x = lower_CL, xend = upper_CL, yend = response), linewidth = 0.8) +
  geom_point(size = 3.5) +
  geom_text(data = contrast_direction_labels, 
          aes(x = x, y = y, label = label),
          inherit.aes = FALSE, size = 5,
          lineheight = 0.95) +
  facet_wrap(~ site_year, ncol = 1, labeller = labeller(site_year = experiment_labels)) +
  scale_x_continuous(breaks = seq(contrast_xlim[1], contrast_xlim[2], by = 250),
                     limits = contrast_xlim) +
  scale_y_discrete(expand = expansion(add = c(0.5, 1.1))) +
  labs(x = expression("Tilled minus rolled-crimped (kg " * ha^{-1} * ")"), y = NULL) +
  theme_classic(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 18),
        axis.text = element_text(size = 16),
        axis.title.x = element_text(size = 18, margin = margin(t = 12)),
        axis.text.y = element_text(margin = margin(r = 8)),
        panel.spacing = grid::unit(1.2, "lines"))

all_site_year_contrast_fig
```

<img src="weed_biomass_site_year_contrasts_files/figure-gfm/all-site-year-contrast-figure-1.png" width="100%" />

``` r
all_site_year_fig_dir <- here("figures", "weed_biomass", "site_year_contrasts")
dir.create(all_site_year_fig_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(all_site_year_fig_dir, "cropping_system_contrasts_by_site_year.png"),
       plot = all_site_year_contrast_fig, width = 9, height = 9,
       dpi = 300, bg = "white")
```

# Reproducibility

Package versions and R session information for this analysis run:

``` r
utils::sessionInfo()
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
    ##  [1] WrensBookshelf_0.1.0 emmeans_1.11.2-8     DHARMa_0.4.7        
    ##  [4] glmmTMB_1.1.15.2     conflicted_1.2.0     here_1.0.2          
    ##  [7] lubridate_1.9.4      forcats_1.0.1        stringr_1.5.2       
    ## [10] dplyr_1.1.4          purrr_1.1.0          readr_2.1.5         
    ## [13] tidyr_1.3.1          tibble_3.3.0         ggplot2_4.0.0       
    ## [16] tidyverse_2.0.0     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] Rdpack_2.6.4        sandwich_3.1-1      rlang_1.1.6        
    ##  [4] magrittr_2.0.4      multcomp_1.4-29     otel_0.2.0         
    ##  [7] compiler_4.5.2      mgcv_1.9-3          systemfonts_1.3.1  
    ## [10] vctrs_0.6.5         pkgconfig_2.0.3     crayon_1.5.3       
    ## [13] fastmap_1.2.0       labeling_0.4.3      utf8_1.2.6         
    ## [16] promises_1.4.0      rmarkdown_2.30      tzdb_0.5.0         
    ## [19] nloptr_2.2.1        ragg_1.5.0          bit_4.6.0          
    ## [22] xfun_0.61           cachem_1.1.0        later_1.4.4        
    ## [25] RTMB_2.0            parallel_4.5.2      R6_2.6.1           
    ## [28] gap.datasets_0.0.6  stringi_1.8.7       qgam_2.0.0         
    ## [31] RColorBrewer_1.1-3  car_3.1-3           boot_1.3-32        
    ## [34] numDeriv_2016.8-1.1 estimability_1.5.1  Rcpp_1.1.0         
    ## [37] iterators_1.0.14    knitr_1.50          zoo_1.8-14         
    ## [40] httpuv_1.6.16       Matrix_1.7-4        splines_4.5.2      
    ## [43] timechange_0.3.0    tidyselect_1.2.1    rstudioapi_0.17.1  
    ## [46] abind_1.4-8         yaml_2.3.10         doParallel_1.0.17  
    ## [49] TMB_1.9.25          codetools_0.2-20    lattice_0.22-7     
    ## [52] plyr_1.8.9          shiny_1.11.1        withr_3.0.2        
    ## [55] S7_0.2.0            coda_0.19-4.1       evaluate_1.0.5     
    ## [58] survival_3.8-3      pillar_1.11.1       gap_1.6            
    ## [61] carData_3.0-5       foreach_1.5.2       reformulas_0.4.4   
    ## [64] generics_0.1.4      vroom_1.6.6         rprojroot_2.1.1    
    ## [67] hms_1.1.4           scales_1.4.0        minqa_1.2.8        
    ## [70] xtable_1.8-4        glue_1.8.0          tools_4.5.2        
    ## [73] lme4_1.1-37         mvtnorm_1.3-3       grid_4.5.2         
    ## [76] rbibutils_2.3       nlme_3.1-168        Formula_1.2-5      
    ## [79] cli_3.6.5           textshaping_1.0.4   gtable_0.3.6       
    ## [82] digest_0.6.37       TH.data_1.1-4       farver_2.1.2       
    ## [85] memoise_2.0.1       htmltools_0.5.8.1   lifecycle_1.0.4    
    ## [88] multcompView_0.1-10 mime_0.13           bit64_4.6.0-1      
    ## [91] MASS_7.3-65
