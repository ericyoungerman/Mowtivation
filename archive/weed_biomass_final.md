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
- [Supplementary sensitivity: original randomized
  assignments](#supplementary-sensitivity-original-randomized-assignments)
  - [Interpretation](#interpretation-1)
- [Supplementary reassessment: in-row weed
  biomass](#supplementary-reassessment-in-row-weed-biomass)
  - [Interpretation](#interpretation-2)
- [Reproducibility](#reproducibility)

# Question and experimental design

Did weed biomass differ among five soybean management systems, and did
system responses vary among site-years? Total weed biomass is the
primary outcome. Inter-row weed biomass is a secondary modeled outcome,
while in-row biomass is summarized descriptively because the
corrected-data reassessment did not resolve model instability.

The experiment included three site-years and four blocks per site-year.
Cereal rye termination was assigned to whole plots within blocks:
rolled-crimped (rolled) or moldboard-plowed (tilled). Within rolled
whole plots, management subplots received no supplemental weed control
(RNO), inter-row mowing (RIM), or high-residue cultivation (RIC). Within
tilled whole plots, subplots received mowing (TIM) or cultivation (TIC).
Thus, the five systems are not a fully crossed factorial. Comparisons
involving different termination methods require whole-plot replication;
comparisons within a termination method use subplot replication.

Four reciprocal RIC/RNO treatment swaps occurred within rolled whole
plots: two in Field V in 2023 and one in each 2024 field. The primary
analysis uses management as implemented; the eight affected plot records
are documented in `data/raw/treatment_deviations.csv`. Replication and
whole-plot assignments are unchanged. A separate sensitivity analysis
reconstructs original randomized assignments. The previously documented
late, single RIC cultivation in 2023 is also relevant to interpretation.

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
problems. The corrected-data reassessment confirmed that neither
candidate in-row model supports reliable inference across all
treatment-by-site-year cells. The as-assigned sensitivity analysis and
in-row reassessment are reported separately below.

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
library(here)
```

    ## here() starts at /Users/ey239/Github/Mowtivation

``` r
library(conflicted)
library(glmmTMB)
library(DHARMa)
```

    ## This is DHARMa 0.4.7. For overview type '?DHARMa'. For recent changes, type news(package = 'DHARMa')

``` r
library(emmeans)
```

    ## Welcome to emmeans.
    ## Caution: You lose important information if you filter this package's results.
    ## See '? untidy'

``` r
library(WrensBookshelf)

conflicts_prefer(dplyr::filter)
```

    ## [conflicted] Will prefer dplyr::filter over any other package.

``` r
conflicts_prefer(dplyr::select)
```

    ## [conflicted] Will prefer dplyr::select over any other package.

``` r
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
| data/processed/combined_processed.rds | 47c3f8580412ddc012033b8fe3b4dc58 |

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
| O2E_2024  | RNO       |       4 |       2 |        116.5 |      229.0 |
| O2E_2024  | RIM       |       4 |       0 |         24.2 |       28.9 |
| O2E_2024  | RIC       |       4 |       2 |         10.6 |       19.0 |
| O2E_2024  | TIM       |       4 |       0 |        132.8 |      167.7 |
| O2E_2024  | TIC       |       4 |       0 |         93.7 |      172.5 |
| O2W_2024  | RNO       |       4 |       0 |        414.5 |      482.2 |
| O2W_2024  | RIM       |       4 |       0 |         87.8 |      138.8 |
| O2W_2024  | RIC       |       4 |       2 |        104.9 |      164.0 |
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
| total_weed_model_full |  19 | 721.14 |
| weed_model_disp       |  21 | 709.37 |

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
    ## total_weed_model_full 19 721.14 760.93 -341.57   683.14              
    ## weed_model_disp       21 709.37 753.35 -333.69   667.37 15.769      2
    ##                       Pr(>Chisq)    
    ## total_weed_model_full               
    ## weed_model_disp        0.0003766 ***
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
    ##  block_id     (Intercept) 3.4876e-05
    ##  main_plot_id (Intercept) 4.1560e-05

``` r
print(glmmTMB::family_params(weed_model_disp))
```

    ## Tweedie power 
    ##      1.733518

``` r
set.seed(123)
total_weed_resid <- DHARMa::simulateResiduals(weed_model_disp, n = 1000)
plot(total_weed_resid)
```

![](weed_biomass_final_files/figure-gfm/recovered-011-1.png)<!-- -->

``` r
DHARMa::testDispersion(total_weed_resid)
```

![](weed_biomass_final_files/figure-gfm/recovered-012-1.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.6295, p-value = 0.326
    ## alternative hypothesis: two.sided

``` r
DHARMa::testZeroInflation(total_weed_resid)
```

![](weed_biomass_final_files/figure-gfm/recovered-013-1.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 0.90276, p-value = 0.966
    ## alternative hypothesis: two.sided

``` r
DHARMa::testUniformity(total_weed_resid)
```

![](weed_biomass_final_files/figure-gfm/recovered-014-1.png)<!-- -->

    ## 
    ##  Exact one-sample Kolmogorov-Smirnov test
    ## 
    ## data:  simulationOutput$scaledResiduals
    ## D = 0.062, p-value = 0.9642
    ## alternative hypothesis: two-sided

``` r
DHARMa::plotResiduals(total_weed_resid, form = weed_data$site_year)
```

![](weed_biomass_final_files/figure-gfm/recovered-015-1.png)<!-- -->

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
| (Intercept)         | 902.778 |   1 | \<0.001     |
| treatment           |  14.550 |   4 | 0.006       |
| site_year           |  60.866 |   2 | \<0.001     |
| treatment:site_year |  17.493 |   8 | 0.025       |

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
| RNO       | V_2023    |   419.55 | 102.78 | Inf |    259.57 |    678.12 |
| RIM       | V_2023    |   257.75 |  67.38 | Inf |    154.41 |    430.24 |
| RIC       | V_2023    |   463.35 | 112.02 | Inf |    288.49 |    744.21 |
| TIM       | V_2023    |  1184.35 | 252.67 | Inf |    779.62 |   1799.18 |
| TIC       | V_2023    |   853.72 | 190.25 | Inf |    551.60 |   1321.32 |
| RNO       | O2E_2024  |   116.48 |  81.17 | Inf |     29.72 |    456.51 |
| RIM       | O2E_2024  |    24.22 |  20.81 | Inf |      4.50 |    130.48 |
| RIC       | O2E_2024  |    10.55 |  10.13 | Inf |      1.61 |     69.21 |
| TIM       | O2E_2024  |   132.85 |  90.98 | Inf |     34.71 |    508.47 |
| TIC       | O2E_2024  |    93.72 |  67.24 | Inf |     22.97 |    382.38 |
| RNO       | O2W_2024  |   414.52 | 244.41 | Inf |    130.52 |   1316.50 |
| RIM       | O2W_2024  |    87.77 |  63.64 | Inf |     21.19 |    363.55 |
| RIC       | O2W_2024  |   104.92 |  74.29 | Inf |     26.19 |    420.31 |
| TIM       | O2W_2024  |   195.00 | 127.13 | Inf |     54.34 |    699.77 |
| TIC       | O2W_2024  |    12.15 |  11.47 | Inf |      1.91 |     77.24 |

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
| TIC / TIM | V_2023    | 0.721 | 0.222 | Inf |     0.394 |     1.320 |    1 |  -1.061 | 0.289   |
| RIM / RNO | V_2023    | 0.614 | 0.220 | Inf |     0.304 |     1.240 |    1 |  -1.360 | 0.174   |
| RIC / RNO | V_2023    | 1.104 | 0.380 | Inf |     0.563 |     2.168 |    1 |   0.289 | 0.773   |
| TIC / TIM | O2E_2024  | 0.705 | 0.700 | Inf |     0.101 |     4.928 |    1 |  -0.352 | 0.725   |
| RIM / RNO | O2E_2024  | 0.208 | 0.230 | Inf |     0.024 |     1.818 |    1 |  -1.419 | 0.156   |
| RIC / RNO | O2E_2024  | 0.091 | 0.107 | Inf |     0.009 |     0.926 |    1 |  -2.025 | 0.043   |
| TIC / TIM | O2W_2024  | 0.062 | 0.071 | Inf |     0.007 |     0.590 |    1 |  -2.420 | 0.016   |
| RIM / RNO | O2W_2024  | 0.212 | 0.198 | Inf |     0.034 |     1.322 |    1 |  -1.661 | 0.097   |
| RIC / RNO | O2W_2024  | 0.253 | 0.233 | Inf |     0.042 |     1.540 |    1 |  -1.491 | 0.136   |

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
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
total_treatment_means <- emmeans::emmeans(
  weed_model_disp, ~ treatment, component = "cond", weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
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
| O2E_2024  | RNO       |       4 |       2 |        116.5 |      229.0 |
| O2E_2024  | RIM       |       4 |       0 |         24.1 |       29.0 |
| O2E_2024  | RIC       |       4 |       2 |         10.0 |       19.3 |
| O2E_2024  | TIM       |       4 |       1 |        116.0 |      162.0 |
| O2E_2024  | TIC       |       4 |       2 |         30.4 |       58.0 |
| O2W_2024  | RNO       |       4 |       0 |        384.2 |      443.4 |
| O2W_2024  | RIM       |       4 |       0 |         22.8 |       23.9 |
| O2W_2024  | RIC       |       4 |       2 |         51.1 |       63.2 |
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
vary by site-year. The corrected data support this structure by AIC and
the likelihood-ratio test; BIC is nearly identical for the two fits. See
the dynamically generated comparisons below. Model selection is based on
the variance structure, not the significance of individual contrasts.
The common-dispersion model is retained for sensitivity analysis.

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
| interrow_weed_model_full |  19 | 611.97 |
| interrow_weed_model_disp |  21 | 607.80 |

Inter-row Tweedie dispersion comparison

``` r
BIC(interrow_weed_model_full, interrow_weed_model_disp)
```

    ##                          df      BIC
    ## interrow_weed_model_full 19 651.7597
    ## interrow_weed_model_disp 21 651.7844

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
    ## interrow_weed_model_full 19 611.97 651.76 -286.98   573.97              
    ## interrow_weed_model_disp 21 607.80 651.78 -282.90   565.80 8.1639      2
    ##                          Pr(>Chisq)  
    ## interrow_weed_model_full             
    ## interrow_weed_model_disp    0.01687 *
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
    ##  block_id     (Intercept) 0.38672098
    ##  main_plot_id (Intercept) 0.00038434
    ## 
    ## Conditional model:
    ##  Groups       Name        Std.Dev.  
    ##  block_id     (Intercept) 0.00024411
    ##  main_plot_id (Intercept) 0.94092888

``` r
print(glmmTMB::family_params(interrow_weed_model_disp))
```

    ## Tweedie power 
    ##      1.576616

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
| V_2023    |      4.171 |
| O2W_2024  |      3.123 |
| O2E_2024  |     10.611 |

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

![](weed_biomass_final_files/figure-gfm/recovered-028-1.png)<!-- -->

``` r
# Formal diagnostic tests
DHARMa::testDispersion(interrow_sim_disp)
```

![](weed_biomass_final_files/figure-gfm/recovered-029-1.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.20051, p-value = 0.326
    ## alternative hypothesis: two.sided

``` r
DHARMa::testZeroInflation(interrow_sim_disp)
```

![](weed_biomass_final_files/figure-gfm/recovered-030-1.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 0.99862, p-value = 1
    ## alternative hypothesis: two.sided

``` r
DHARMa::testUniformity(interrow_sim_disp)
```

![](weed_biomass_final_files/figure-gfm/recovered-031-1.png)<!-- -->

    ## 
    ##  Asymptotic one-sample Kolmogorov-Smirnov test
    ## 
    ## data:  simulationOutput$scaledResiduals
    ## D = 0.083667, p-value = 0.795
    ## alternative hypothesis: two-sided

``` r
# Residuals grouped by site-year
DHARMa::plotResiduals(
  interrow_sim_disp,
  form = weed_data$site_year
)
```

![](weed_biomass_final_files/figure-gfm/recovered-032-1.png)<!-- -->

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
| (Intercept)         | 151.563 |   1 | \<0.001     |
| treatment           |  62.893 |   4 | \<0.001     |
| site_year           |   8.732 |   2 | 0.013       |
| treatment:site_year |  23.027 |   8 | 0.003       |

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
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
interrow_treatment_means <- emmeans::emmeans(
  interrow_weed_model_disp, ~ treatment, component = "cond", weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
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
| TIC / TIM | V_2023    | 0.006 | 0.005 | Inf |     0.001 |     0.031 |    1 |  -5.931 | \<0.001 |
| RIM / RNO | V_2023    | 0.404 | 0.191 | Inf |     0.160 |     1.021 |    1 |  -1.916 | 0.055   |
| RIC / RNO | V_2023    | 0.858 | 0.375 | Inf |     0.364 |     2.022 |    1 |  -0.350 | 0.726   |
| TIC / TIM | O2E_2024  | 0.261 | 0.288 | Inf |     0.030 |     2.265 |    1 |  -1.218 | 0.223   |
| RIM / RNO | O2E_2024  | 0.290 | 0.329 | Inf |     0.031 |     2.680 |    1 |  -1.091 | 0.275   |
| RIC / RNO | O2E_2024  | 0.108 | 0.142 | Inf |     0.008 |     1.410 |    1 |  -1.698 | 0.090   |
| TIC / TIM | O2W_2024  | 0.003 | 0.004 | Inf |     0.000 |     0.029 |    1 |  -5.220 | \<0.001 |
| RIM / RNO | O2W_2024  | 0.072 | 0.043 | Inf |     0.023 |     0.229 |    1 |  -4.470 | \<0.001 |
| RIC / RNO | O2W_2024  | 0.130 | 0.068 | Inf |     0.047 |     0.362 |    1 |  -3.910 | \<0.001 |

Hypothesis-driven inter-row weed biomass comparisons (unadjusted)

``` r
readr::write_csv(interrow_targeted_table,
                 file.path(tab_dir, "interrow_hypothesis_aligned_comparisons_unadjusted.csv"))
```

## Dispersion sensitivity

Compare the same unadjusted within-site-year Wald contrasts under both
models. The table below identifies comparisons whose nominal
significance changes with the dispersion specification; this includes
four comparisons in the corrected run. These comparisons are exploratory
and asymptotic, with only four blocks per site-year.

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
| V_2023    | RIM / TIM | 0.099     | 0.045    | TRUE             |
| O2E_2024  | RNO / RIC | 0.090     | 0.032    | TRUE             |
| O2E_2024  | RIC / TIM | 0.067     | 0.015    | TRUE             |
| O2W_2024  | RIC / TIM | 0.030     | 0.152    | TRUE             |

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

![](weed_biomass_final_files/figure-gfm/recovered-039-1.png)<!-- -->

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
biomass remains descriptive, without significance letters. The
reassessment with corrected treatment labels confirmed the persistent
all-zero RNO cell in O2 East and unstable log-scale estimates under both
dispersion specifications.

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
    ## 5 O2W_2024  Rolled          4       59.4      115.   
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
| O2W_2024  | RNO       |       4 |       2 |         30.3 |       50.8 |
| O2W_2024  | RIM       |       4 |       1 |         65.0 |      122.8 |
| O2W_2024  | RIC       |       4 |       3 |         53.8 |      107.7 |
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

![](weed_biomass_final_files/figure-gfm/recovered-044-1.png)<!-- -->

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
| V_2023 | RNO | 4 | 419.55 | 190.58 | c | 24.23 | 4.10 | 395.32 | 194.09 | a |
| V_2023 | RIM | 4 | 257.75 | 70.76 | c | 125.85 | 53.67 | 131.90 | 27.64 | a |
| V_2023 | RIC | 4 | 463.35 | 54.21 | bc | 170.05 | 63.25 | 293.30 | 85.68 | a |
| V_2023 | TIM | 4 | 1184.35 | 154.87 | a | 662.20 | 171.14 | 522.15 | 129.35 | a |
| V_2023 | TIC | 4 | 853.72 | 153.53 | ab | 849.88 | 155.34 | 3.85 | 3.52 | b |
| O2E_2024 | RNO | 4 | 116.47 | 114.52 | a | 0.00 | 0.00 | 116.47 | 114.52 | a |
| O2E_2024 | RIM | 4 | 24.23 | 14.43 | ab | 0.12 | 0.12 | 24.10 | 14.49 | a |
| O2E_2024 | RIC | 4 | 10.55 | 9.51 | b | 0.55 | 0.55 | 10.00 | 9.67 | a |
| O2E_2024 | TIM | 4 | 132.85 | 83.84 | a | 16.85 | 4.99 | 116.00 | 81.02 | a |
| O2E_2024 | TIC | 4 | 93.73 | 86.24 | ab | 63.35 | 57.27 | 30.38 | 29.02 | a |
| O2W_2024 | RNO | 4 | 414.52 | 241.09 | a | 30.32 | 25.42 | 384.20 | 221.70 | a |
| O2W_2024 | RIM | 4 | 87.78 | 69.41 | ab | 65.03 | 61.41 | 22.75 | 11.97 | b |
| O2W_2024 | RIC | 4 | 104.93 | 82.02 | ab | 53.83 | 53.83 | 51.10 | 31.61 | b |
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
retains its original specification. The primary inter-row residual plot
showed an upper-quantile deviation, although the combined adjusted
quantile test was nonsignificant. Four pairwise decisions were sensitive
to dispersion specification. These findings warrant caution when
interpreting individual inter-row contrasts. Use the current
`*_hypothesis_aligned_comparisons_unadjusted.csv` exports for the three
original contrasts; older `*_planned_comparisons_holm.csv` files refer
to a different contrast family and are not regenerated here. The
documented implementation deviations are reflected in the processed
treatment labels; reconciled biomass totals are unchanged.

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
contrasts and omnibus tests above. The primary figures and Table 3 use
letters from the updated primary models.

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

![](weed_biomass_final_files/figure-gfm/recovered-052-1.png)<!-- -->

``` r
field_v_interrow_fig
```

![](weed_biomass_final_files/figure-gfm/recovered-053-1.png)<!-- -->

``` r
field_v_inrow_fig
```

![](weed_biomass_final_files/figure-gfm/recovered-054-1.png)<!-- -->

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

![](weed_biomass_final_files/figure-gfm/recovered-056-1.png)<!-- -->

``` r
field_v_contrast_fig
```

![](weed_biomass_final_files/figure-gfm/recovered-057-1.png)<!-- -->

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
across-site-year models, Table 3 and their CLDs are generated separately
using the corrected data.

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

![](weed_biomass_final_files/figure-gfm/recovered-063-1.png)<!-- -->

``` r
all_site_year_fig_dir <- here("figures", "weed_biomass", "site_year_contrasts")
dir.create(all_site_year_fig_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(all_site_year_fig_dir, "cropping_system_contrasts_by_site_year.png"),
       plot = all_site_year_contrast_fig, width = 9, height = 9,
       dpi = 300, bg = "white")
```

# Supplementary sensitivity: original randomized assignments

The primary analyses remain as implemented. Reconstruct the eight
original assignments using the deviation log, without changing the
processed data. Fit the same primary models, including
site-year-specific dispersion. Compare omnibus tests and all three
planned contrasts, emphasizing ratios, intervals and changes in nominal
significance. This is not a comparison with the earlier partially
corrected dataset. Results are saved separately.

``` r
dev <- readr::read_csv(here("data", "raw", "treatment_deviations.csv"),
  col_types = readr::cols(.default = readr::col_character()), show_col_types = FALSE)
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
          identical(as.character(weed_data$treatment), ids$treatment),
          identical(as.character(weed_data$site_year), ids$site_year),
          identical(as.character(weed_data$block), ids$block))
assigned_data <- weed_data |>
  mutate(treatment = factor(coalesce(assigned_ids$treatment_assigned, ids$treatment),
                            levels = treatment_levels))
contrasts(assigned_data$treatment) <- contr.sum(5)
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
# Use a separate output directory and retain failed fits as explicit warnings.
sens_dir <- file.path(tab_dir, "assignment_sensitivity")
dir.create(sens_dir, recursive = TRUE, showWarnings = FALSE)
fit_ok <- function(fit) {
  !inherits(fit, "error") && isTRUE(fit$fit$convergence == 0L) &&
    isTRUE(fit$sdr$pdHess)
}
assignment_compare <- function(primary, response) {
  assigned <- tryCatch(update(primary, data = assigned_data), error = identity)
  if (!fit_ok(assigned)) {
    warning(response, ": assigned model failed convergence/Hessian checks; no comparison reported")
    if (inherits(assigned, "error")) print(conditionMessage(assigned))
    return(invisible(NULL))
  }
  print(VarCorr(assigned))
  set.seed(123)
  sim <- DHARMa::simulateResiduals(assigned, n = 1000)
  plot(sim)
  print(DHARMa::testDispersion(sim))
  print(DHARMa::testZeroInflation(sim))
  omnibus <- function(fit) as.data.frame(car::Anova(fit, type = 3, component = "cond")) |>
    tibble::rownames_to_column("effect") |>
    transmute(effect, chisq = Chisq, p = `Pr(>Chisq)`)
  tests <- left_join(omnibus(primary), omnibus(assigned), by = "effect",
                     suffix = c("_implemented", "_assigned")) |>
    mutate(decision_changed = (p_implemented < 0.05) != (p_assigned < 0.05))
  target <- function(fit) {
    emm <- emmeans::emmeans(fit, ~ treatment | site_year, component = "cond")
    as.data.frame(summary(emmeans::contrast(emm, method = hypothesis_contrast_weights,
      by = "site_year"), type = "response", infer = c(TRUE, TRUE), adjust = "none")) |>
      select(site_year, contrast, ratio, asymp.LCL, asymp.UCL, p.value)
  }
  comparisons <- left_join(target(primary), target(assigned), by = c("site_year", "contrast"),
                           suffix = c("_implemented", "_assigned")) |>
    mutate(decision_changed = (p.value_implemented < 0.05) != (p.value_assigned < 0.05))
  print(knitr::kable(tests, digits = 4, caption = paste(response, "assignment sensitivity: omnibus tests")))
  print(knitr::kable(comparisons, digits = 4, caption = paste(response, "assignment sensitivity: planned contrasts")))
  readr::write_csv(tests, file.path(sens_dir, paste0(response, "_omnibus.csv")))
  readr::write_csv(comparisons, file.path(sens_dir, paste0(response, "_contrasts.csv")))
  invisible(assigned)
}
assigned_total <- assignment_compare(weed_model_disp, "total")
```

    ## 
    ## Conditional model:
    ##  Groups       Name        Std.Dev.  
    ##  block_id     (Intercept) 1.2645e-04
    ##  main_plot_id (Intercept) 4.9141e-05

![](weed_biomass_final_files/figure-gfm/assignment-sensitivity-models-1.png)<!-- -->![](weed_biomass_final_files/figure-gfm/assignment-sensitivity-models-2.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.70852, p-value = 0.532
    ## alternative hypothesis: two.sided

![](weed_biomass_final_files/figure-gfm/assignment-sensitivity-models-3.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 0.90451, p-value = 0.954
    ## alternative hypothesis: two.sided
    ## 
    ## 
    ## 
    ## Table: total assignment sensitivity: omnibus tests
    ## 
    ## |effect              | chisq_implemented| p_implemented| chisq_assigned| p_assigned|decision_changed |
    ## |:-------------------|-----------------:|-------------:|--------------:|----------:|:----------------|
    ## |(Intercept)         |          902.7780|        0.0000|       849.0929|     0.0000|FALSE            |
    ## |treatment           |           14.5497|        0.0057|        13.2008|     0.0103|FALSE            |
    ## |site_year           |           60.8657|        0.0000|        67.0071|     0.0000|FALSE            |
    ## |treatment:site_year |           17.4928|        0.0254|        23.8620|     0.0024|FALSE            |
    ## 
    ## 
    ## Table: total assignment sensitivity: planned contrasts
    ## 
    ## |site_year |contrast  | ratio_implemented| asymp.LCL_implemented| asymp.UCL_implemented| p.value_implemented| ratio_assigned| asymp.LCL_assigned| asymp.UCL_assigned| p.value_assigned|decision_changed |
    ## |:---------|:---------|-----------------:|---------------------:|---------------------:|-------------------:|--------------:|------------------:|------------------:|----------------:|:----------------|
    ## |V_2023    |TIC / TIM |            0.7208|                0.3938|                1.3196|              0.2887|         0.7208|             0.4075|             1.2751|           0.2607|FALSE            |
    ## |V_2023    |RIM / RNO |            0.6143|                0.3044|                1.2398|              0.1739|         0.8010|             0.4090|             1.5688|           0.5177|FALSE            |
    ## |V_2023    |RIC / RNO |            1.1044|                0.5625|                2.1682|              0.7730|         1.7438|             0.9201|             3.3051|           0.0883|FALSE            |
    ## |O2E_2024  |TIC / TIM |            0.7055|                0.1010|                4.9282|              0.7250|         0.7055|             0.1108|             4.4934|           0.7119|FALSE            |
    ## |O2E_2024  |RIM / RNO |            0.2080|                0.0238|                1.8183|              0.1558|         0.1942|             0.0249|             1.5154|           0.1180|FALSE            |
    ## |O2E_2024  |RIC / RNO |            0.0906|                0.0089|                0.9260|              0.0429|         0.0182|             0.0014|             0.2303|           0.0020|FALSE            |
    ## |O2W_2024  |TIC / TIM |            0.0623|                0.0066|                0.5900|              0.0155|         0.0623|             0.0061|             0.6347|           0.0191|FALSE            |
    ## |O2W_2024  |RIM / RNO |            0.2117|                0.0339|                1.3222|              0.0967|         0.3551|             0.0505|             2.4984|           0.2983|FALSE            |
    ## |O2W_2024  |RIC / RNO |            0.2531|                0.0416|                1.5403|              0.1359|         1.1013|             0.1815|             6.6815|           0.9164|FALSE            |

``` r
assigned_interrow <- assignment_compare(interrow_weed_model_disp, "interrow")
```

    ## 
    ## Conditional model:
    ##  Groups       Name        Std.Dev.  
    ##  block_id     (Intercept) 4.6741e-01
    ##  main_plot_id (Intercept) 7.7282e-05

![](weed_biomass_final_files/figure-gfm/assignment-sensitivity-models-4.png)<!-- -->![](weed_biomass_final_files/figure-gfm/assignment-sensitivity-models-5.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.8026, p-value = 0.994
    ## alternative hypothesis: two.sided

![](weed_biomass_final_files/figure-gfm/assignment-sensitivity-models-6.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 0.96798, p-value = 1
    ## alternative hypothesis: two.sided
    ## 
    ## 
    ## 
    ## Table: interrow assignment sensitivity: omnibus tests
    ## 
    ## |effect              | chisq_implemented| p_implemented| chisq_assigned| p_assigned|decision_changed |
    ## |:-------------------|-----------------:|-------------:|--------------:|----------:|:----------------|
    ## |(Intercept)         |          151.5627|        0.0000|       234.3860|     0.0000|FALSE            |
    ## |treatment           |           62.8933|        0.0000|        44.5823|     0.0000|FALSE            |
    ## |site_year           |            8.7316|        0.0127|         8.1925|     0.0166|FALSE            |
    ## |treatment:site_year |           23.0273|        0.0033|        23.8718|     0.0024|FALSE            |
    ## 
    ## 
    ## Table: interrow assignment sensitivity: planned contrasts
    ## 
    ## |site_year |contrast  | ratio_implemented| asymp.LCL_implemented| asymp.UCL_implemented| p.value_implemented| ratio_assigned| asymp.LCL_assigned| asymp.UCL_assigned| p.value_assigned|decision_changed |
    ## |:---------|:---------|-----------------:|---------------------:|---------------------:|-------------------:|--------------:|------------------:|------------------:|----------------:|:----------------|
    ## |V_2023    |TIC / TIM |            0.0056|                0.0010|                0.0310|              0.0000|         0.0057|             0.0014|             0.0240|           0.0000|FALSE            |
    ## |V_2023    |RIM / RNO |            0.4037|                0.1596|                1.0211|              0.0554|         0.6570|             0.2580|             1.6735|           0.3786|FALSE            |
    ## |V_2023    |RIC / RNO |            0.8581|                0.3641|                2.0220|              0.7264|         2.0646|             0.8875|             4.8029|           0.0924|FALSE            |
    ## |O2E_2024  |TIC / TIM |            0.2612|                0.0301|                2.2647|              0.2231|         0.2091|             0.0229|             1.9138|           0.1660|FALSE            |
    ## |O2E_2024  |RIM / RNO |            0.2901|                0.0314|                2.6799|              0.2753|         0.2305|             0.0256|             2.0791|           0.1910|FALSE            |
    ## |O2E_2024  |RIC / RNO |            0.1081|                0.0083|                1.4102|              0.0896|         0.0161|             0.0008|             0.3327|           0.0075|TRUE             |
    ## |O2W_2024  |TIC / TIM |            0.0035|                0.0004|                0.0292|              0.0000|         0.0026|             0.0001|             0.0647|           0.0003|FALSE            |
    ## |O2W_2024  |RIM / RNO |            0.0724|                0.0229|                0.2290|              0.0000|         0.1069|             0.0163|             0.7020|           0.0199|FALSE            |
    ## |O2W_2024  |RIC / RNO |            0.1301|                0.0468|                0.3617|              0.0001|         0.9984|             0.2103|             4.7403|           0.9984|TRUE             |

## Interpretation

All six omnibus significance decisions (treatment, site-year and their
interaction for each response) were retained under original randomized
assignments. Sixteen of 18 hypothesis-driven contrasts retained their
nominal significance decisions at alpha = 0.05. All RIM/RNO contrasts
retained their direction and significance decisions, although effect
magnitudes varied. The two changed decisions involved inter-row RIC/RNO
comparisons: O2 East (implemented ratio 0.108, P = 0.0896; assigned
ratio 0.016, P = 0.0075) and O2 West (implemented ratio 0.130, P =
0.0001; assigned ratio 0.998, P = 0.9984). Some other RIC/RNO estimates
also changed substantially or reversed direction without a change in
significance. Thus, omnibus conclusions and mowing contrasts were
relatively robust, but cultivation-specific effect estimates were
sensitive to assignment. Both assigned models passed convergence and
Hessian checks; dispersion and zero-inflation tests did not detect
problems. Estimated inter-row random-effect variances changed notably
between assignment approaches. The primary analysis remains as
implemented to reflect actual management, not because of which contrasts
were significant. The sensitivity analysis does not restore
randomization to the primary analysis or establish equivalence of the
two approaches. The original layout reuse and limited replication remain
limitations.

# Supplementary reassessment: in-row weed biomass

Reassess only the two existing Tweedie specifications with corrected
treatment labels. The all-zero O2 East RNO cell persists, so finite
optimizer output alone is not sufficient evidence of estimability.
Inspect link-scale coefficients, standard errors, confidence intervals,
random effects and residual plots. Do not promote either model or
generate CLDs automatically. If instability persists, retain descriptive
in-row results and the existing exploratory whole-plot comparisons.

``` r
inrow_formula <- inrow_weed_biomass_kg_ha ~ treatment * site_year +
  (1 | block_id) + (1 | main_plot_id)
inrow_fits <- list(
  common = tryCatch(glmmTMB(inrow_formula, data = weed_data,
    family = tweedie(link = "log")), error = identity),
  site_year = tryCatch(glmmTMB(inrow_formula, data = weed_data,
    family = tweedie(link = "log"), dispformula = ~ site_year), error = identity)
)
inrow_dir <- file.path(tab_dir, "inrow_reassessment")
dir.create(inrow_dir, recursive = TRUE, showWarnings = FALSE)
for (nm in names(inrow_fits)) {
  fit <- inrow_fits[[nm]]
  cat("\nDispersion specification:", nm, "\n")
  if (inherits(fit, "error")) { print(conditionMessage(fit)); next }
  print(fit$fit$message)
  print(VarCorr(fit))
  print(summary(fit))
  cat("Convergence and Hessian checks passed:", fit_ok(fit), "\n")
  if (!fit_ok(fit)) next
  cat("AIC:", AIC(fit), "\n")
  set.seed(123)
  sim <- DHARMa::simulateResiduals(fit, n = 1000)
  plot(sim)
  print(DHARMa::testDispersion(sim))
  print(DHARMa::testZeroInflation(sim))
  print(DHARMa::testUniformity(sim))
  DHARMa::plotResiduals(sim, form = weed_data$site_year)
  emm <- emmeans::emmeans(fit, ~ treatment | site_year, component = "cond")
  link_means <- as.data.frame(summary(emm, type = "link", infer = c(TRUE, FALSE)))
  print(link_means)
  contrasts_inrow <- as.data.frame(summary(emmeans::contrast(emm,
    method = hypothesis_contrast_weights, by = "site_year"),
    type = "response", infer = c(TRUE, TRUE), adjust = "none"))
  print(contrasts_inrow)
  readr::write_csv(link_means, file.path(inrow_dir, paste0(nm, "_link_means.csv")))
  readr::write_csv(contrasts_inrow, file.path(inrow_dir, paste0(nm, "_exploratory_contrasts.csv")))
}
```

    ## 
    ## Dispersion specification: common 
    ## [1] "relative convergence (4)"
    ## 
    ## Conditional model:
    ##  Groups       Name        Std.Dev.
    ##  block_id     (Intercept) 0.60243 
    ##  main_plot_id (Intercept) 0.57679 
    ##  Family: tweedie  ( log )
    ## Formula:          
    ## inrow_weed_biomass_kg_ha ~ treatment * site_year + (1 | block_id) +  
    ##     (1 | main_plot_id)
    ## Data: weed_data
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     525.5     565.3    -243.8     487.5        41 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups       Name        Variance Std.Dev.
    ##  block_id     (Intercept) 0.3629   0.6024  
    ##  main_plot_id (Intercept) 0.3327   0.5768  
    ## Number of obs: 60, groups:  block_id, 12; main_plot_id, 24
    ## 
    ## Dispersion parameter for tweedie family (): 5.28 
    ## 
    ## Conditional model:
    ##                        Estimate Std. Error z value Pr(>|z|)
    ## (Intercept)              0.5033   798.8278   0.001    0.999
    ## treatment1             -10.7747  3195.3110  -0.003    0.997
    ## treatment2               1.3676   798.8279   0.002    0.999
    ## treatment3               1.7451   798.8279   0.002    0.998
    ## treatment4               3.9068   798.8278   0.005    0.996
    ## site_year1               4.6797   798.8278   0.006    0.995
    ## site_year2              -7.0448  1597.6556  -0.004    0.996
    ## treatment1:site_year1    8.7055  3195.3110   0.003    0.998
    ## treatment2:site_year1   -1.8901   798.8280  -0.002    0.998
    ## treatment3:site_year1   -1.9700   798.8279  -0.002    0.998
    ## treatment4:site_year1   -2.6325   798.8278  -0.003    0.997
    ## treatment1:site_year2  -19.0088  6390.6220  -0.003    0.998
    ## treatment2:site_year2    3.1230  1597.6558   0.002    0.998
    ## treatment3:site_year2    3.8618  1597.6557   0.002    0.998
    ## treatment4:site_year2    5.5547  1597.6556   0.003    0.997
    ## Convergence and Hessian checks passed: TRUE 
    ## AIC: 525.5063

![](weed_biomass_final_files/figure-gfm/inrow-reassessment-1.png)<!-- -->![](weed_biomass_final_files/figure-gfm/inrow-reassessment-2.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.079278, p-value = 0.054
    ## alternative hypothesis: two.sided

![](weed_biomass_final_files/figure-gfm/inrow-reassessment-3.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 1.0315, p-value = 0.956
    ## alternative hypothesis: two.sided

![](weed_biomass_final_files/figure-gfm/inrow-reassessment-4.png)<!-- -->

    ## 
    ##  Asymptotic one-sample Kolmogorov-Smirnov test
    ## 
    ## data:  simulationOutput$scaledResiduals
    ## D = 0.105, p-value = 0.5226
    ## alternative hypothesis: two-sided

![](weed_biomass_final_files/figure-gfm/inrow-reassessment-5.png)<!-- -->

    ## site_year = V_2023:
    ##  treatment    emmean        SE  df  asymp.LCL asymp.UCL
    ##  RNO         3.11384     0.668 Inf      1.804     4.424
    ##  RIM         4.66053     0.558 Inf      3.568     5.753
    ##  RIC         4.95816     0.543 Inf      3.894     6.023
    ##  TIM         6.45725     0.479 Inf      5.519     7.395
    ##  TIC         6.72543     0.471 Inf      5.802     7.649
    ## 
    ## site_year = O2E_2024:
    ##  treatment    emmean        SE  df  asymp.LCL asymp.UCL
    ##  RNO       -36.32501 11982.416 Inf -23521.429 23448.779
    ##  RIM        -2.05086     1.906 Inf     -5.786     1.684
    ##  RIC        -0.93466     1.509 Inf     -3.893     2.023
    ##  TIM         2.91998     0.685 Inf      1.577     4.263
    ##  TIC         3.68295     0.665 Inf      2.380     4.986
    ## 
    ## site_year = O2W_2024:
    ##  treatment    emmean        SE  df  asymp.LCL asymp.UCL
    ##  RNO         2.39711     0.818 Inf      0.794     4.001
    ##  RIM         3.00309     0.799 Inf      1.438     4.568
    ##  RIC         2.72170     0.847 Inf      1.061     4.382
    ##  TIM         3.85296     0.609 Inf      2.660     5.046
    ##  TIC         2.36715     0.789 Inf      0.821     3.914
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95 
    ## site_year = V_2023:
    ##  contrast         ratio           SE  df asymp.LCL asymp.UCL null z.ratio
    ##  TIC / TIM 1.000000e+00 0.000000e+00 Inf 0.6966383         2    1   0.835
    ##  RIM / RNO 5.000000e+00 3.000000e+00 Inf 1.3526209        16    1   2.436
    ##  RIC / RNO 6.000000e+00 4.000000e+00 Inf 1.8716072        21    1   2.969
    ##  p.value
    ##   0.4038
    ##   0.0149
    ##   0.0030
    ## 
    ## site_year = O2E_2024:
    ##  contrast         ratio           SE  df asymp.LCL asymp.UCL null z.ratio
    ##  TIC / TIM 2.000000e+00 2.000000e+00 Inf 0.4808785        10    1   1.000
    ##  RIM / RNO 7.674897e+14 9.196382e+18 Inf 0.0000000       Inf    1   0.003
    ##  RIC / RNO 2.343336e+15 2.807883e+19 Inf 0.0000000       Inf    1   0.003
    ##  p.value
    ##   0.3172
    ##   0.9977
    ##   0.9976
    ## 
    ## site_year = O2W_2024:
    ##  contrast         ratio           SE  df asymp.LCL asymp.UCL null z.ratio
    ##  TIC / TIM 0.000000e+00 0.000000e+00 Inf 0.0449831         1    1  -1.802
    ##  RIM / RNO 2.000000e+00 1.000000e+00 Inf 0.4192496         8    1   0.805
    ##  RIC / RNO 1.000000e+00 1.000000e+00 Inf 0.2976526         6    1   0.414
    ##  p.value
    ##   0.0715
    ##   0.4208
    ##   0.6788
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale 
    ## Tests are performed on the log scale 
    ## 
    ## Dispersion specification: site_year 
    ## [1] "relative convergence (4)"
    ## 
    ## Conditional model:
    ##  Groups       Name        Std.Dev.  
    ##  block_id     (Intercept) 4.5195e-01
    ##  main_plot_id (Intercept) 1.4632e-07
    ##  Family: tweedie  ( log )
    ## Formula:          
    ## inrow_weed_biomass_kg_ha ~ treatment * site_year + (1 | block_id) +  
    ##     (1 | main_plot_id)
    ## Dispersion:                                ~site_year
    ## Data: weed_data
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     521.5     565.5    -239.7     479.5        39 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups       Name        Variance  Std.Dev. 
    ##  block_id     (Intercept) 2.043e-01 4.519e-01
    ##  main_plot_id (Intercept) 2.141e-14 1.463e-07
    ## Number of obs: 60, groups:  block_id, 12; main_plot_id, 24
    ## 
    ## Conditional model:
    ##                         Estimate Std. Error z value Pr(>|z|)
    ## (Intercept)             -0.09776 1011.09450   0.000    1.000
    ## treatment1             -13.98859 4044.37797  -0.003    0.997
    ## treatment2               2.27937 1011.09462   0.002    0.998
    ## treatment3               2.70950 1011.09462   0.003    0.998
    ## treatment4               4.49950 1011.09453   0.004    0.996
    ## site_year1               5.31631 1011.09451   0.005    0.996
    ## site_year2              -8.80277 2022.18902  -0.004    0.997
    ## treatment1:site_year1   11.92207 4044.37797   0.003    0.998
    ## treatment2:site_year1   -2.77195 1011.09463  -0.003    0.998
    ## treatment3:site_year1   -2.89561 1011.09463  -0.003    0.998
    ## treatment4:site_year1   -3.26352 1011.09454  -0.003    0.997
    ## treatment1:site_year2  -25.63604 8088.75594  -0.003    0.997
    ## treatment2:site_year2    4.60660 2022.18918   0.002    0.998
    ## treatment3:site_year2    5.37222 2022.18915   0.003    0.998
    ## treatment4:site_year2    7.30164 2022.18904   0.004    0.997
    ## 
    ## Dispersion model:
    ##             Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)   1.4732     0.2174   6.778 1.22e-11 ***
    ## site_year1   -0.9007     0.3375  -2.669  0.00762 ** 
    ## site_year2    0.1954     0.2860   0.683  0.49441    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## Convergence and Hessian checks passed: TRUE 
    ## AIC: 521.4919

![](weed_biomass_final_files/figure-gfm/inrow-reassessment-6.png)<!-- -->![](weed_biomass_final_files/figure-gfm/inrow-reassessment-7.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.37922, p-value = 0.388
    ## alternative hypothesis: two.sided

![](weed_biomass_final_files/figure-gfm/inrow-reassessment-8.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 0.9863, p-value = 1
    ## alternative hypothesis: two.sided

![](weed_biomass_final_files/figure-gfm/inrow-reassessment-9.png)<!-- -->

    ## 
    ##  Asymptotic one-sample Kolmogorov-Smirnov test
    ## 
    ## data:  simulationOutput$scaledResiduals
    ## D = 0.095667, p-value = 0.6423
    ## alternative hypothesis: two-sided

![](weed_biomass_final_files/figure-gfm/inrow-reassessment-10.png)<!-- -->

    ## site_year = V_2023:
    ##  treatment    emmean        SE  df  asymp.LCL asymp.UCL
    ##  RNO         3.15203     0.433 Inf      2.303     4.001
    ##  RIM         4.72597     0.361 Inf      4.019     5.433
    ##  RIC         5.03244     0.349 Inf      4.348     5.717
    ##  TIM         6.45453     0.303 Inf      5.861     7.048
    ##  TIC         6.72778     0.296 Inf      6.148     7.308
    ## 
    ## site_year = O2E_2024:
    ##  treatment    emmean        SE  df  asymp.LCL asymp.UCL
    ##  RNO       -48.52516 15166.417 Inf -29774.157 29677.107
    ##  RIM        -2.01456     1.693 Inf     -5.332     1.303
    ##  RIC        -0.81880     1.391 Inf     -3.545     1.908
    ##  TIM         2.90062     0.712 Inf      1.505     4.297
    ##  TIC         3.95525     0.661 Inf      2.659     5.251
    ## 
    ## site_year = O2W_2024:
    ##  treatment    emmean        SE  df  asymp.LCL asymp.UCL
    ##  RNO         3.11409     0.926 Inf      1.299     4.929
    ##  RIM         3.83342     0.861 Inf      2.147     5.520
    ##  RIC         3.62160     0.900 Inf      1.857     5.386
    ##  TIM         3.85009     0.760 Inf      2.361     5.339
    ##  TIC         2.52434     0.972 Inf      0.619     4.430
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95 
    ## site_year = V_2023:
    ##  contrast         ratio           SE  df asymp.LCL asymp.UCL null z.ratio
    ##  TIC / TIM 1.000000e+00 0.000000e+00 Inf 0.7615828         2    1   0.982
    ##  RIM / RNO 5.000000e+00 2.000000e+00 Inf 1.9456685        12    1   3.396
    ##  RIC / RNO 7.000000e+00 3.000000e+00 Inf 2.6929579        16    1   4.142
    ##  p.value
    ##   0.3263
    ##   0.0007
    ##   <.0001
    ## 
    ## site_year = O2E_2024:
    ##  contrast         ratio           SE  df asymp.LCL asymp.UCL null z.ratio
    ##  TIC / TIM 3.000000e+00 3.000000e+00 Inf 0.4494257        18    1   1.115
    ##  RIM / RNO 1.582327e+20 2.399824e+24 Inf 0.0000000       Inf    1   0.003
    ##  RIC / RNO 5.231265e+20 7.933955e+24 Inf 0.0000000       Inf    1   0.003
    ##  p.value
    ##   0.2650
    ##   0.9976
    ##   0.9975
    ## 
    ## site_year = O2W_2024:
    ##  contrast         ratio           SE  df asymp.LCL asymp.UCL null z.ratio
    ##  TIC / TIM 0.000000e+00 0.000000e+00 Inf 0.0251322         3    1  -1.102
    ##  RIM / RNO 2.000000e+00 2.000000e+00 Inf 0.2375961        18    1   0.654
    ##  RIC / RNO 2.000000e+00 2.000000e+00 Inf 0.1842126        15    1   0.452
    ##  p.value
    ##   0.2704
    ##   0.5133
    ##   0.6510
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale 
    ## Tests are performed on the log scale

## Interpretation

Both candidate in-row Tweedie models passed optimizer convergence and
positive-definite Hessian checks, but neither resolved the estimation
problem for the all-zero RNO group in O2 East. Its estimated log-scale
means were -36.33 (SE 11,982) under common dispersion and -48.53 (SE
15,166) under site-year-specific dispersion. Contrasts involving this
cell produced extreme ratios with confidence intervals extending from
zero to infinity on the response scale. Global DHARMa tests did not
resolve these coefficient-level problems. With four replicates per cell
and sparse positive observations, neither candidate is retained for
comprehensive five-system inference. In-row biomass is therefore
reported as observed means and SE without CLDs. The existing exploratory
whole-plot cropping-system comparisons remain separate; they do not
establish individual management-system differences. The reassessment
outputs are retained for transparency and are not used in the primary
manuscript table or figures.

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
