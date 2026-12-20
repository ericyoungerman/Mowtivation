Soybean yield analysis
================

- [Research question and experimental
  design](#research-question-and-experimental-design)
- [Setup](#setup)
- [Import data](#import-data)
- [Prepare data](#prepare-data)
- [Verify experimental design](#verify-experimental-design)
- [Fit models](#fit-models)
- [Compare models](#compare-models)
- [Model information](#model-information)
- [Model diagnostics](#model-diagnostics)
  - [Investigate residual variance](#investigate-residual-variance)
- [Variance components and model
  fit](#variance-components-and-model-fit)
- [Fixed-effect tests (ANOVA)](#fixed-effect-tests-anova)
- [Estimated marginal means](#estimated-marginal-means)
  - [Overall treatment means](#overall-treatment-means)
  - [Treatment means within
    site-years](#treatment-means-within-site-years)
  - [Overall site-year means](#overall-site-year-means)
  - [Termination method means](#termination-method-means)
  - [Supplemental weed management
    means](#supplemental-weed-management-means)
- [Pairwise comparisons](#pairwise-comparisons)
  - [Specific contrasts](#specific-contrasts)
- [Additional joint tests (Model B3)](#additional-joint-tests-model-b3)
- [Noninferiority and equivalence
  testing](#noninferiority-and-equivalence-testing)
  - [Sensitivity to the selected
    margin](#sensitivity-to-the-selected-margin)
  - [Individual treatment comparisons against tilled
    cultivation](#individual-treatment-comparisons-against-tilled-cultivation)
- [Raw means](#raw-means)
- [Compact letter displays](#compact-letter-displays)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Figure](#figure)
- [Export results](#export-results)

# Research question and experimental design

How do cereal rye termination method and supplemental weed management
affect soybean yield, and do these effects vary among site-years?

The experiment was conducted as a split-plot randomized complete block
design with three site-years and four blocks per site-year. Cereal rye
termination method was assigned to main plots, and supplemental weed
management was assigned to subplots.

Each rolled main plot contained three subplots, and each tilled main
plot contained two subplots. The five management treatments were equally
replicated across blocks and site-years, but the treatment structure was
not fully factorial because a tilled treatment without supplemental weed
management was not included.

Soybean yield was standardized to 13% moisture, with one yield
observation per subplot, resulting in 60 observations.

Four reciprocal RIC/RNO treatment swaps occurred within rolled main
plots: two in Field V in 2023 and one in each 2024 field. The primary
analysis uses management as implemented. Replication and main-plot
assignments were unchanged, although subplot assignments departed from
the original randomization. A separate sensitivity analysis using the
original randomized assignments is documented in the previous soybean
yield analysis.

Two mixed-model parameterizations are evaluated:

- **Model B1:** Weed management as a five-level fixed effect.
- **Model B3:** Termination method and management tactic as separate
  fixed effects.

Both models retain interactions with site-year and random intercepts for
blocks within site-years and main plots within blocks, regardless of the
estimated variance components.

Model B3 is provisionally designated as the primary analytical
framework, pending confirmation from statistical consulting.

# Setup

``` r
# Packages
library(tidyverse)
library(here)
library(conflicted)
library(WrensBookshelf)
library(lmerTest)
library(performance)
library(multcomp)
library(multcompView)
library(emmeans)

# Function preferences
conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::select)
conflicts_prefer(lmerTest::lmer)

# Consistent degrees-of-freedom method for fixed-effect tests and contrasts
emm_options(lmer.df = "satterthwaite")

# Treatment levels
treatment_levels <- c("RNO", "RIM", "RIC", "TIM", "TIC")

# Site-year levels and labels
experiment_labels <- c(
  V_2023 = "2023 – Field V",
  O2E_2024 = "2024 – Field O2 East",
  O2W_2024 = "2024 – Field O2 West"
)

# Color palette
palette_colors <- WB_brewer(
  name = "WhatWellBuild",
  n = 5,
  type = "discrete"
)

treatment_colors <- setNames(
  palette_colors,
  treatment_levels
)

experiment_colors <- setNames(
  palette_colors[c(1, 3, 5)],
  names(experiment_labels)
)

# Display conventions
theme_set(theme_classic(base_size = 16))
options(scipen = 999)
```

# Import data

``` r
dat <- readRDS(here("data", "processed", "combined_processed.rds"))
glimpse(dat)
```

    ## Rows: 60
    ## Columns: 42
    ## $ id                           <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_20…
    ## $ location                     <fct> V, V, V, V, V, V, V, V, V, V, V, V, V, V,…
    ## $ year                         <int> 2023, 2023, 2023, 2023, 2023, 2023, 2023,…
    ## $ block                        <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,…
    ## $ plot                         <int> 101, 102, 103, 104, 105, 201, 202, 203, 2…
    ## $ treatment                    <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, T…
    ## $ cereal_rye_variety           <chr> "Aroostook", "Aroostook", "Aroostook", "A…
    ## $ bean_emergence               <dbl> 46.5, 42.5, 36.5, 41.0, 41.0, 36.5, 39.0,…
    ## $ bean_biomass                 <dbl> 223.740, 267.460, 217.890, 207.675, 230.2…
    ## $ inrow_weed_biomass           <dbl> 19.000, 30.975, 0.950, 0.660, 0.495, 6.39…
    ## $ interrow_weed_biomass        <dbl> 44.490, 0.720, 6.890, 45.735, 22.025, 19.…
    ## $ weed_biomass                 <dbl> 63.490, 31.695, 7.840, 46.395, 22.520, 25…
    ## $ inrow_mulch_biomass          <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    ## $ interrow_mulch_biomass       <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    ## $ mulch_biomass                <dbl> NA, NA, 285.950, 241.030, 306.640, 370.94…
    ## $ bean_population              <dbl> 34.5, 39.5, 37.5, 35.0, 39.0, 33.5, 34.0,…
    ## $ bean_yield                   <dbl> 417.21, 565.54, 449.93, 412.59, 473.79, 4…
    ## $ seed_weight                  <dbl> 17.1200, 17.4750, 16.7525, 16.1450, 17.04…
    ## $ site_year                    <chr> "V_2023", "V_2023", "V_2023", "V_2023", "…
    ## $ bean_biomass_kg_ha           <dbl> 4474.8, 5349.2, 4357.8, 4153.5, 4605.7, 4…
    ## $ bean_biomass_lb_ac           <dbl> 3992.323, 4772.444, 3887.938, 3705.665, 4…
    ## $ weed_biomass_kg_ha           <dbl> 1269.8, 633.9, 156.8, 927.9, 450.4, 517.1…
    ## $ weed_biomass_lb_ac           <dbl> 1132.888894, 565.552268, 139.893667, 827.…
    ## $ inrow_weed_biomass_kg_ha     <dbl> 380.0, 619.5, 19.0, 13.2, 9.9, 127.9, 28.…
    ## $ inrow_weed_biomass_lb_ac     <dbl> 339.0280200, 552.7048905, 16.9514010, 11.…
    ## $ interrow_weed_biomass_kg_ha  <dbl> 889.8, 14.4, 137.8, 914.7, 440.5, 389.2, …
    ## $ interrow_weed_biomass_lb_ac  <dbl> 793.8608742, 12.8473776, 122.9422662, 816…
    ## $ mulch_biomass_kg_ha          <dbl> NA, NA, 5719.0, 4820.6, 6132.8, 7418.9, 6…
    ## $ mulch_biomass_lb_ac          <dbl> NA, NA, 5102.372, 4300.838, 5471.555, 661…
    ## $ inrow_mulch_biomass_kg_ha    <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    ## $ inrow_mulch_biomass_lb_ac    <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    ## $ interrow_mulch_biomass_kg_ha <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    ## $ interrow_mulch_biomass_lb_ac <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
    ## $ bean_emergence_plants_ha     <dbl> 610236.2, 557742.8, 479002.6, 538057.7, 5…
    ## $ bean_emergence_plants_ac     <dbl> 246954.2, 225710.8, 193845.8, 217744.6, 2…
    ## $ bean_population_plants_ha    <dbl> 452755.9, 518372.7, 492126.0, 459317.6, 5…
    ## $ bean_population_plants_ac    <dbl> 183224.1, 209778.3, 199156.6, 185879.5, 2…
    ## $ bean_yield_adj_lbs_acre      <dbl> 2805.586, 3803.051, 3025.616, 2774.518, 3…
    ## $ bean_yield_adj_bu_acre       <dbl> 46.75977, 63.38419, 50.42694, 46.24197, 5…
    ## $ bean_yield_adj_kg_ha         <dbl> 3144.641, 4262.650, 3391.262, 3109.819, 3…
    ## $ seed_weight_g_100            <dbl> 17.1200, 17.4750, 16.7525, 16.1450, 17.04…
    ## $ seed_weight_13pct_g_100      <dbl> 19.67816, 20.08620, 19.25575, 18.55747, 1…

# Prepare data

``` r
yield_dat <- dat |>
  select(
    bean_yield_adj_kg_ha,
    treatment,
    site_year,
    block,
    plot,
    id
  ) |>
  mutate(
    treatment = factor(treatment, levels = treatment_levels),
    termination_method = factor(str_sub(treatment, 1, 1)),
    supplemental_weed_management = factor(str_sub(treatment, 2, 3)),
    site_year = factor(site_year)
  ) |>
  rename(weed_management = treatment)

glimpse(yield_dat)
```

    ## Rows: 60
    ## Columns: 8
    ## $ bean_yield_adj_kg_ha         <dbl> 3144.641, 4262.650, 3391.262, 3109.819, 3…
    ## $ weed_management              <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, T…
    ## $ site_year                    <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V…
    ## $ block                        <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,…
    ## $ plot                         <int> 101, 102, 103, 104, 105, 201, 202, 203, 2…
    ## $ id                           <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_20…
    ## $ termination_method           <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R,…
    ## $ supplemental_weed_management <fct> IM, IC, IM, NO, IC, IC, NO, IM, IC, IM, I…

``` r
levels(yield_dat$weed_management)
```

    ## [1] "RNO" "RIM" "RIC" "TIM" "TIC"

``` r
levels(yield_dat$termination_method)
```

    ## [1] "R" "T"

``` r
levels(yield_dat$supplemental_weed_management)
```

    ## [1] "IC" "IM" "NO"

# Verify experimental design

``` r
# Verify main-plot structure
yield_dat |>
  count(site_year, block, termination_method)
```

    ## # A tibble: 24 × 4
    ##    site_year block termination_method     n
    ##    <fct>     <fct> <fct>              <int>
    ##  1 O2E_2024  1     R                      3
    ##  2 O2E_2024  1     T                      2
    ##  3 O2E_2024  2     R                      3
    ##  4 O2E_2024  2     T                      2
    ##  5 O2E_2024  3     R                      3
    ##  6 O2E_2024  3     T                      2
    ##  7 O2E_2024  4     R                      3
    ##  8 O2E_2024  4     T                      2
    ##  9 O2W_2024  1     R                      3
    ## 10 O2W_2024  1     T                      2
    ## # ℹ 14 more rows

``` r
# Verify treatment replication within blocks
yield_dat |>
  count(site_year, block, weed_management)
```

    ## # A tibble: 60 × 4
    ##    site_year block weed_management     n
    ##    <fct>     <fct> <fct>           <int>
    ##  1 O2E_2024  1     RNO                 1
    ##  2 O2E_2024  1     RIM                 1
    ##  3 O2E_2024  1     RIC                 1
    ##  4 O2E_2024  1     TIM                 1
    ##  5 O2E_2024  1     TIC                 1
    ##  6 O2E_2024  2     RNO                 1
    ##  7 O2E_2024  2     RIM                 1
    ##  8 O2E_2024  2     RIC                 1
    ##  9 O2E_2024  2     TIM                 1
    ## 10 O2E_2024  2     TIC                 1
    ## # ℹ 50 more rows

``` r
yield_dat |>
  count(site_year, weed_management)
```

    ## # A tibble: 15 × 3
    ##    site_year weed_management     n
    ##    <fct>     <fct>           <int>
    ##  1 O2E_2024  RNO                 4
    ##  2 O2E_2024  RIM                 4
    ##  3 O2E_2024  RIC                 4
    ##  4 O2E_2024  TIM                 4
    ##  5 O2E_2024  TIC                 4
    ##  6 O2W_2024  RNO                 4
    ##  7 O2W_2024  RIM                 4
    ##  8 O2W_2024  RIC                 4
    ##  9 O2W_2024  TIM                 4
    ## 10 O2W_2024  TIC                 4
    ## 11 V_2023    RNO                 4
    ## 12 V_2023    RIM                 4
    ## 13 V_2023    RIC                 4
    ## 14 V_2023    TIM                 4
    ## 15 V_2023    TIC                 4

``` r
# Verify termination method and management tactic combinations
table(yield_dat$termination_method, yield_dat$supplemental_weed_management)
```

    ##    
    ##     IC IM NO
    ##   R 12 12 12
    ##   T 12 12  0

``` r
# Missing data and duplicate subplot IDs
sum(is.na(yield_dat$bean_yield_adj_kg_ha))
```

    ## [1] 0

``` r
sum(is.na(yield_dat$weed_management))
```

    ## [1] 0

``` r
sum(duplicated(yield_dat$id))
```

    ## [1] 0

# Fit models

Both models retain the full design-based random-effects structure and
interactions with site-year. Model B3 is expected to be rank deficient
because the tilled treatment without supplemental weed management was
not included.

``` r
# Model B1: Five-level weed management factor
yield_model_b1 <- lmerTest::lmer(
  bean_yield_adj_kg_ha~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = yield_dat,
  REML = TRUE
)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
# Model B3: Separate termination and management tactic factors
yield_model_b3 <- lmerTest::lmer(
bean_yield_adj_kg_ha ~ termination_method * supplemental_weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = yield_dat,
  REML = TRUE
)
```

    ## fixed-effect model matrix is rank deficient so dropping 3 columns / coefficients
    ## boundary (singular) fit: see help('isSingular')

``` r
summary(yield_model_b1)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: 
    ## bean_yield_adj_kg_ha ~ weed_management * site_year + (1 | site_year:block) +  
    ##     (1 | site_year:block:termination_method)
    ##    Data: yield_dat
    ## 
    ## REML criterion at convergence: 696.3
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -2.13287 -0.54884  0.02287  0.62014  2.15035 
    ## 
    ## Random effects:
    ##  Groups                             Name        Variance Std.Dev.
    ##  site_year:block:termination_method (Intercept)  36228   190.3   
    ##  site_year:block                    (Intercept)      0     0.0   
    ##  Residual                                       162066   402.6   
    ## Number of obs: 60, groups:  
    ## site_year:block:termination_method, 24; site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                      Estimate Std. Error       df t value
    ## (Intercept)                           5170.59     222.65    42.78  23.223
    ## weed_managementRIM                    -169.59     284.66    27.54  -0.596
    ## weed_managementRIC                     -79.14     284.66    27.54  -0.278
    ## weed_managementTIM                    -361.79     314.88    42.78  -1.149
    ## weed_managementTIC                    -407.01     314.88    42.78  -1.293
    ## site_yearO2W_2024                     -614.29     314.88    42.78  -1.951
    ## site_yearV_2023                      -1433.48     314.88    42.78  -4.553
    ## weed_managementRIM:site_yearO2W_2024   280.76     402.57    27.54   0.697
    ## weed_managementRIC:site_yearO2W_2024   260.04     402.57    27.54   0.646
    ## weed_managementTIM:site_yearO2W_2024   523.84     445.30    42.78   1.176
    ## weed_managementTIC:site_yearO2W_2024  1138.13     445.30    42.78   2.556
    ## weed_managementRIM:site_yearV_2023     547.15     402.57    27.54   1.359
    ## weed_managementRIC:site_yearV_2023     165.54     402.57    27.54   0.411
    ## weed_managementTIM:site_yearV_2023      45.90     445.30    42.78   0.103
    ## weed_managementTIC:site_yearV_2023     659.87     445.30    42.78   1.482
    ##                                                  Pr(>|t|)    
    ## (Intercept)                          < 0.0000000000000002 ***
    ## weed_managementRIM                                 0.5562    
    ## weed_managementRIC                                 0.7831    
    ## weed_managementTIM                                 0.2569    
    ## weed_managementTIC                                 0.2031    
    ## site_yearO2W_2024                                  0.0576 .  
    ## site_yearV_2023                                 0.0000435 ***
    ## weed_managementRIM:site_yearO2W_2024               0.4914    
    ## weed_managementRIC:site_yearO2W_2024               0.5237    
    ## weed_managementTIM:site_yearO2W_2024               0.2459    
    ## weed_managementTIC:site_yearO2W_2024               0.0142 *  
    ## weed_managementRIM:site_yearV_2023                 0.1851    
    ## weed_managementRIC:site_yearV_2023                 0.6841    
    ## weed_managementTIM:site_yearV_2023                 0.9184    
    ## weed_managementTIC:site_yearV_2023                 0.1457    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## 
    ## Correlation matrix not shown by default, as p = 15 > 12.
    ## Use print(x, correlation=TRUE)  or
    ##     vcov(x)        if you need it

    ## optimizer (nloptwrap) convergence code: 0 (OK)
    ## boundary (singular) fit: see help('isSingular')

``` r
summary(yield_model_b3)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: 
    ## bean_yield_adj_kg_ha ~ termination_method * supplemental_weed_management *  
    ##     site_year + (1 | site_year:block) + (1 | site_year:block:termination_method)
    ##    Data: yield_dat
    ## 
    ## REML criterion at convergence: 696.3
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -2.13287 -0.54884  0.02287  0.62014  2.15035 
    ## 
    ## Random effects:
    ##  Groups                             Name        Variance Std.Dev.
    ##  site_year:block:termination_method (Intercept)  36228   190.3   
    ##  site_year:block                    (Intercept)      0     0.0   
    ##  Residual                                       162066   402.6   
    ## Number of obs: 60, groups:  
    ## site_year:block:termination_method, 24; site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                                                      Estimate
    ## (Intercept)                                                           5091.45
    ## termination_methodT                                                   -327.87
    ## supplemental_weed_managementIM                                         -90.45
    ## supplemental_weed_managementNO                                          79.14
    ## site_yearO2W_2024                                                     -354.25
    ## site_yearV_2023                                                      -1267.95
    ## termination_methodT:supplemental_weed_managementIM                     135.67
    ## termination_methodT:site_yearO2W_2024                                  878.10
    ## termination_methodT:site_yearV_2023                                    494.33
    ## supplemental_weed_managementIM:site_yearO2W_2024                        20.73
    ## supplemental_weed_managementNO:site_yearO2W_2024                      -260.04
    ## supplemental_weed_managementIM:site_yearV_2023                         381.61
    ## supplemental_weed_managementNO:site_yearV_2023                        -165.54
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024  -635.02
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023    -995.58
    ##                                                                      Std. Error
    ## (Intercept)                                                              222.65
    ## termination_methodT                                                      314.88
    ## supplemental_weed_managementIM                                           284.66
    ## supplemental_weed_managementNO                                           284.66
    ## site_yearO2W_2024                                                        314.88
    ## site_yearV_2023                                                          314.88
    ## termination_methodT:supplemental_weed_managementIM                       402.57
    ## termination_methodT:site_yearO2W_2024                                    445.30
    ## termination_methodT:site_yearV_2023                                      445.30
    ## supplemental_weed_managementIM:site_yearO2W_2024                         402.57
    ## supplemental_weed_managementNO:site_yearO2W_2024                         402.57
    ## supplemental_weed_managementIM:site_yearV_2023                           402.57
    ## supplemental_weed_managementNO:site_yearV_2023                           402.57
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024     569.33
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023       569.33
    ##                                                                            df
    ## (Intercept)                                                             42.78
    ## termination_methodT                                                     42.78
    ## supplemental_weed_managementIM                                          27.54
    ## supplemental_weed_managementNO                                          27.54
    ## site_yearO2W_2024                                                       42.78
    ## site_yearV_2023                                                         42.78
    ## termination_methodT:supplemental_weed_managementIM                      27.54
    ## termination_methodT:site_yearO2W_2024                                   42.78
    ## termination_methodT:site_yearV_2023                                     42.78
    ## supplemental_weed_managementIM:site_yearO2W_2024                        27.54
    ## supplemental_weed_managementNO:site_yearO2W_2024                        27.54
    ## supplemental_weed_managementIM:site_yearV_2023                          27.54
    ## supplemental_weed_managementNO:site_yearV_2023                          27.54
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024    27.54
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023      27.54
    ##                                                                      t value
    ## (Intercept)                                                           22.867
    ## termination_methodT                                                   -1.041
    ## supplemental_weed_managementIM                                        -0.318
    ## supplemental_weed_managementNO                                         0.278
    ## site_yearO2W_2024                                                     -1.125
    ## site_yearV_2023                                                       -4.027
    ## termination_methodT:supplemental_weed_managementIM                     0.337
    ## termination_methodT:site_yearO2W_2024                                  1.972
    ## termination_methodT:site_yearV_2023                                    1.110
    ## supplemental_weed_managementIM:site_yearO2W_2024                       0.051
    ## supplemental_weed_managementNO:site_yearO2W_2024                      -0.646
    ## supplemental_weed_managementIM:site_yearV_2023                         0.948
    ## supplemental_weed_managementNO:site_yearV_2023                        -0.411
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024  -1.115
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023    -1.749
    ##                                                                                  Pr(>|t|)
    ## (Intercept)                                                          < 0.0000000000000002
    ## termination_methodT                                                              0.303595
    ## supplemental_weed_managementIM                                                   0.753081
    ## supplemental_weed_managementNO                                                   0.783074
    ## site_yearO2W_2024                                                                0.266836
    ## site_yearV_2023                                                                  0.000227
    ## termination_methodT:supplemental_weed_managementIM                               0.738664
    ## termination_methodT:site_yearO2W_2024                                            0.055107
    ## termination_methodT:site_yearV_2023                                              0.273151
    ## supplemental_weed_managementIM:site_yearO2W_2024                                 0.959308
    ## supplemental_weed_managementNO:site_yearO2W_2024                                 0.523666
    ## supplemental_weed_managementIM:site_yearV_2023                                   0.351406
    ## supplemental_weed_managementNO:site_yearV_2023                                   0.684108
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024             0.274322
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023               0.091480
    ##                                                                         
    ## (Intercept)                                                          ***
    ## termination_methodT                                                     
    ## supplemental_weed_managementIM                                          
    ## supplemental_weed_managementNO                                          
    ## site_yearO2W_2024                                                       
    ## site_yearV_2023                                                      ***
    ## termination_methodT:supplemental_weed_managementIM                      
    ## termination_methodT:site_yearO2W_2024                                .  
    ## termination_methodT:site_yearV_2023                                     
    ## supplemental_weed_managementIM:site_yearO2W_2024                        
    ## supplemental_weed_managementNO:site_yearO2W_2024                        
    ## supplemental_weed_managementIM:site_yearV_2023                          
    ## supplemental_weed_managementNO:site_yearV_2023                          
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024    
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023   .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## 
    ## Correlation matrix not shown by default, as p = 15 > 12.
    ## Use print(x, correlation=TRUE)  or
    ##     vcov(x)        if you need it

    ## fit warnings:
    ## fixed-effect model matrix is rank deficient so dropping 3 columns / coefficients
    ## optimizer (nloptwrap) convergence code: 0 (OK)
    ## boundary (singular) fit: see help('isSingular')

# Compare models

``` r
# Compare fitted values
all.equal(fitted(yield_model_b1), fitted(yield_model_b3))
```

    ## [1] TRUE

``` r
# Compare residuals
all.equal(residuals(yield_model_b1), residuals(yield_model_b3))
```

    ## [1] TRUE

``` r
# Compare variance components
all.equal(
  VarCorr(yield_model_b1),
  VarCorr(yield_model_b3),
  tolerance = 1e-5
)
```

    ## [1] TRUE

# Model information

``` r
yield_model_info <- tibble(
  response = "Soybean yield",
  units = "kg/ha",
  approach = c("B1", "B3"),
  model_type = "Linear mixed-effects model",
  distribution = "Gaussian",
  transformation = "None",
  estimation = "REML",
  formula = c(
    paste(deparse(formula(yield_model_b1)), collapse = " "),
    paste(deparse(formula(yield_model_b3)), collapse = " ")
  ),
  observations = c(nobs(yield_model_b1), nobs(yield_model_b3)),
  site_years = n_distinct(yield_dat$site_year),
  blocks = n_distinct(yield_dat$site_year, yield_dat$block),
  main_plots = n_distinct(
    yield_dat$site_year,
    yield_dat$block,
    yield_dat$termination_method
  ),
  df_method = "Satterthwaite",
  status = c("Reference", "Provisional primary")
)

yield_model_info
```

    ## # A tibble: 2 × 14
    ##   response      units approach model_type distribution transformation estimation
    ##   <chr>         <chr> <chr>    <chr>      <chr>        <chr>          <chr>     
    ## 1 Soybean yield kg/ha B1       Linear mi… Gaussian     None           REML      
    ## 2 Soybean yield kg/ha B3       Linear mi… Gaussian     None           REML      
    ## # ℹ 7 more variables: formula <chr>, observations <int>, site_years <int>,
    ## #   blocks <int>, main_plots <int>, df_method <chr>, status <chr>

# Model diagnostics

Models B1 and B3 produce numerically equivalent fitted values and
residuals. Residual diagnostics are therefore presented for Model B3,
while convergence and singularity are assessed for both models.

``` r
# Residuals versus fitted values
plot(yield_model_b3)
```

![](soybean_yield_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
# Normal Q-Q plot
qqnorm(residuals(yield_model_b3))
qqline(residuals(yield_model_b3), col = "red")
```

![](soybean_yield_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
# Numerical residual diagnostics
yield_normality <- check_normality(yield_model_b3)
yield_heteroscedasticity <- check_heteroscedasticity(yield_model_b3)

yield_normality
```

    ## OK: residuals appear as normally distributed (p = 0.654).

``` r
yield_heteroscedasticity
```

    ## Warning: Heteroscedasticity (non-constant error variance) detected (p < .001).

``` r
# Diagnostic summary
yield_diagnostics <- tibble(
  approach = c("B1", "B3"),
  converged = c(
    as.logical(check_convergence(yield_model_b1)),
    as.logical(check_convergence(yield_model_b3))
  ),
  singular = c(
    isSingular(yield_model_b1),
    isSingular(yield_model_b3)
  ),
  normality_p = as.numeric(yield_normality),
  heteroscedasticity_p = as.numeric(yield_heteroscedasticity)
)

yield_diagnostics
```

    ## # A tibble: 2 × 5
    ##   approach converged singular normality_p heteroscedasticity_p
    ##   <chr>    <lgl>     <lgl>          <dbl>                <dbl>
    ## 1 B1       TRUE      TRUE           0.654                    0
    ## 2 B3       TRUE      TRUE           0.654                    0

## Investigate residual variance

The heteroscedasticity test flagged nonconstant residual variance.
Examine residual spread by site-year and weed management before deciding
whether a different variance structure is warranted.

``` r
yield_resid <- yield_dat |>
  mutate(residuals = residuals(yield_model_b3))

yield_resid |>
  group_by(site_year) |>
  summarise(n = n(), residual_sd = sd(residuals), .groups = "drop")
```

    ## # A tibble: 3 × 3
    ##   site_year     n residual_sd
    ##   <fct>     <int>       <dbl>
    ## 1 O2E_2024     20        359.
    ## 2 O2W_2024     20        260.
    ## 3 V_2023       20        365.

``` r
yield_resid |>
  group_by(weed_management) |>
  summarise(n = n(), residual_sd = sd(residuals), .groups = "drop")
```

    ## # A tibble: 5 × 3
    ##   weed_management     n residual_sd
    ##   <fct>           <int>       <dbl>
    ## 1 RNO                12        304.
    ## 2 RIM                12        369.
    ## 3 RIC                12        278.
    ## 4 TIM                12        317.
    ## 5 TIC                12        403.

``` r
ggplot(yield_resid, aes(x = site_year, y = residuals)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Site-year", y = "Residuals (kg/ha)")
```

![](soybean_yield_analysis_files/figure-gfm/residual-variance-1.png)<!-- -->

``` r
ggplot(yield_resid, aes(x = weed_management, y = residuals)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Weed management", y = "Residuals (kg/ha)")
```

![](soybean_yield_analysis_files/figure-gfm/residual-variance-2.png)<!-- -->

# Variance components and model fit

Variance percentages describe the contribution of the random intercepts
and residual variance, excluding fixed-effect variance.

Marginal R² describes the proportion of variance explained by fixed
effects, whereas conditional R² describes the proportion explained by
fixed and random effects combined.

``` r
# Variance components
yield_var_b1 <- as.data.frame(VarCorr(yield_model_b1)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

yield_var_b3 <- as.data.frame(VarCorr(yield_model_b3)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

yield_var <- bind_rows(
  B1 = yield_var_b1,
  B3 = yield_var_b3,
  .id = "approach"
)

yield_var
```

    ##   approach                                grp        var1 var2      vcov
    ## 1       B1 site_year:block:termination_method (Intercept) <NA>  36227.73
    ## 2       B1                    site_year:block (Intercept) <NA>      0.00
    ## 3       B1                           Residual        <NA> <NA> 162065.56
    ## 4       B3 site_year:block:termination_method (Intercept) <NA>  36227.73
    ## 5       B3                    site_year:block (Intercept) <NA>      0.00
    ## 6       B3                           Residual        <NA> <NA> 162065.56
    ##      sdcor variance_pct
    ## 1 190.3358     18.26977
    ## 2   0.0000      0.00000
    ## 3 402.5737     81.73023
    ## 4 190.3358     18.26977
    ## 5   0.0000      0.00000
    ## 6 402.5737     81.73023

``` r
# Marginal and conditional R-squared
# Set tolerance to zero to include random-effect variances
# despite the zero block-level variance estimate.
yield_r2_b1 <- r2_nakagawa(yield_model_b1, tolerance = 0)
yield_r2_b3 <- r2_nakagawa(yield_model_b3, tolerance = 0)

yield_fit <- tibble(
  approach = c("B1", "B3"),
  marginal_r2 = c(
    yield_r2_b1$R2_marginal,
    yield_r2_b3$R2_marginal
  ),
  conditional_r2 = c(
    yield_r2_b1$R2_conditional,
    yield_r2_b3$R2_conditional
  )
)

yield_fit
```

    ## # A tibble: 2 × 3
    ##   approach marginal_r2 conditional_r2
    ##   <chr>          <dbl>          <dbl>
    ## 1 B1             0.610          0.681
    ## 2 B3             0.610          0.681

# Fixed-effect tests (ANOVA)

Type III fixed-effect tests are conducted using Satterthwaite’s
approximation for denominator degrees of freedom. Models B1 and B3
evaluate different hypotheses within the same estimable treatment-mean
space.

``` r
# Model B1
yield_anova_b1 <- anova(
  yield_model_b1,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  rownames_to_column(var = "effect")

# Model B3
yield_anova_b3 <- anova(
  yield_model_b3,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  rownames_to_column(var = "effect")
```

    ## Missing cells for: termination_methodT:supplemental_weed_managementNO, termination_methodT:supplemental_weed_managementNO:site_yearO2E_2024, termination_methodT:supplemental_weed_managementNO:site_yearO2W_2024, termination_methodT:supplemental_weed_managementNO:site_yearV_2023.  
    ## Interpret type III hypotheses with care.

``` r
# Combine ANOVA results
yield_anova <- bind_rows(
  B1 = yield_anova_b1,
  B3 = yield_anova_b3,
  .id = "approach"
)

yield_anova
```

    ##    approach                                                    effect
    ## 1        B1                                           weed_management
    ## 2        B1                                                 site_year
    ## 3        B1                                 weed_management:site_year
    ## 4        B3                                        termination_method
    ## 5        B3                              supplemental_weed_management
    ## 6        B3                                                 site_year
    ## 7        B3           termination_method:supplemental_weed_management
    ## 8        B3                              termination_method:site_year
    ## 9        B3                    supplemental_weed_management:site_year
    ## 10       B3 termination_method:supplemental_weed_management:site_year
    ##        Sum Sq    Mean Sq NumDF    DenDF    F value          Pr(>F)
    ## 1   884419.76  221104.94     4 31.56393  1.3642932 0.2684968817542
    ## 2  9717888.89 4858944.44     2 17.32939 29.9813513 0.0000023635477
    ## 3  1624793.38  203099.17     8 31.56393  1.2531915 0.3022848103600
    ## 4    45812.93   45812.93     1 24.00644  0.2826815 0.5998350476361
    ## 5   365408.62  182704.31     2 27.54221  1.1273482 0.3383829183162
    ## 6  9962336.96 4981168.48     2 19.35546 30.7355154 0.0000009829858
    ## 7   499055.77  499055.77     1 27.54221  3.0793450 0.0904126724409
    ## 8   582708.47  291354.24     2 24.00644  1.7977554 0.1872667302307
    ## 9   363356.76   90839.19     4 27.54221  0.5605089 0.6932067280127
    ## 10  508148.18  254074.09     2 27.54221  1.5677241 0.2265634076556

# Estimated marginal means

Overall treatment means are averaged equally across site-years. Only the
five observed treatment combinations are retained from Model B3, and
their order is aligned with Model B1.

## Overall treatment means

``` r
# Model B1
yield_means_b1 <- emmeans(
  yield_model_b1,
  ~ weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
yield_means_b3_all <- emmeans(
  yield_model_b3,
  ~ termination_method * supplemental_weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Select and order observed treatments
b3_grid <- as.data.frame(yield_means_b3_all)

b3_treatments <- paste0(
  b3_grid$termination_method,
  b3_grid$supplemental_weed_management
)

yield_means_b3 <- yield_means_b3_all[
  match(treatment_levels, b3_treatments)
]

yield_means_b1
```

    ##  weed_management emmean  SE   df lower.CL upper.CL
    ##  RNO               4488 129 42.8     4229     4747
    ##  RIM               4594 129 42.8     4335     4854
    ##  RIC               4551 129 42.8     4291     4810
    ##  TIM               4316 129 42.8     4057     4575
    ##  TIC               4680 129 42.8     4421     4940
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
yield_means_b3
```

    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  R                  NO                             4488 129 42.8     4229
    ##  R                  IM                             4594 129 42.8     4335
    ##  R                  IC                             4551 129 42.8     4291
    ##  T                  IM                             4316 129 42.8     4057
    ##  T                  IC                             4680 129 42.8     4421
    ##  upper.CL
    ##      4747
    ##      4854
    ##      4810
    ##      4575
    ##      4940
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Treatment means within site-years

``` r
# Model B1
yield_means_interaction_b1 <- emmeans(
  yield_model_b1,
  ~ weed_management | site_year
)

# Model B3
yield_means_interaction_b3_all <- emmeans(
  yield_model_b3,
  ~ termination_method * supplemental_weed_management | site_year
)

# Identify treatment and site-year combinations
b1_grid <- as.data.frame(yield_means_interaction_b1)
b3_interaction_grid <- as.data.frame(yield_means_interaction_b3_all)

b1_keys <- paste(
  b1_grid$site_year,
  b1_grid$weed_management
)

b3_keys <- paste(
  b3_interaction_grid$site_year,
  paste0(
    b3_interaction_grid$termination_method,
    b3_interaction_grid$supplemental_weed_management
  )
)

# Select and order observed treatment combinations
yield_means_interaction_b3 <- yield_means_interaction_b3_all[
  match(b1_keys, b3_keys)
]

yield_means_interaction_b1
```

    ## site_year = O2E_2024:
    ##  weed_management emmean  SE   df lower.CL upper.CL
    ##  RNO               5171 223 42.8     4722     5620
    ##  RIM               5001 223 42.8     4552     5450
    ##  RIC               5091 223 42.8     4642     5541
    ##  TIM               4809 223 42.8     4360     5258
    ##  TIC               4764 223 42.8     4314     5213
    ## 
    ## site_year = O2W_2024:
    ##  weed_management emmean  SE   df lower.CL upper.CL
    ##  RNO               4556 223 42.8     4107     5005
    ##  RIM               4667 223 42.8     4218     5117
    ##  RIC               4737 223 42.8     4288     5186
    ##  TIM               4718 223 42.8     4269     5167
    ##  TIC               5287 223 42.8     4838     5737
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean  SE   df lower.CL upper.CL
    ##  RNO               3737 223 42.8     3288     4186
    ##  RIM               4115 223 42.8     3666     4564
    ##  RIC               3824 223 42.8     3374     4273
    ##  TIM               3421 223 42.8     2972     3870
    ##  TIC               3990 223 42.8     3541     4439
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
summary(yield_means_interaction_b3, by = "site_year")
```

    ## site_year = O2E_2024:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  R                  NO                             5171 223 42.8     4722
    ##  R                  IM                             5001 223 42.8     4552
    ##  R                  IC                             5091 223 42.8     4642
    ##  T                  IM                             4809 223 42.8     4360
    ##  T                  IC                             4764 223 42.8     4314
    ##  upper.CL
    ##      5620
    ##      5450
    ##      5541
    ##      5258
    ##      5213
    ## 
    ## site_year = O2W_2024:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  R                  NO                             4556 223 42.8     4107
    ##  R                  IM                             4667 223 42.8     4218
    ##  R                  IC                             4737 223 42.8     4288
    ##  T                  IM                             4718 223 42.8     4269
    ##  T                  IC                             5287 223 42.8     4838
    ##  upper.CL
    ##      5005
    ##      5117
    ##      5186
    ##      5167
    ##      5737
    ## 
    ## site_year = V_2023:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  R                  NO                             3737 223 42.8     3288
    ##  R                  IM                             4115 223 42.8     3666
    ##  R                  IC                             3824 223 42.8     3374
    ##  T                  IM                             3421 223 42.8     2972
    ##  T                  IC                             3990 223 42.8     3541
    ##  upper.CL
    ##      4186
    ##      4564
    ##      4273
    ##      3870
    ##      4439
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Overall site-year means

Site-year means are calculated by weighting the five observed management
treatments equally. These weights differ from those implicitly used in
the Model B3 Type III site-year test.

``` r
# Model B1
yield_means_site_b1 <- emmeans(
  yield_model_b1,
  ~ site_year,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
yield_means_site_b3 <- contrast(
  yield_means_interaction_b3,
  method = list(
    "Equal treatment weights" = rep(1/5, 5)
  ),
  by = "site_year"
)

yield_means_site_b1
```

    ##  site_year emmean  SE   df lower.CL upper.CL
    ##  O2E_2024    4967 113 17.3     4729     5206
    ##  O2W_2024    4793 113 17.3     4555     5032
    ##  V_2023      3817 113 17.3     3579     4056
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
summary(yield_means_site_b3, infer = c(TRUE, FALSE))
```

    ## site_year = O2E_2024:
    ##  contrast                estimate  SE   df lower.CL upper.CL
    ##  Equal treatment weights     4967 113 17.3     4729     5206
    ## 
    ## site_year = O2W_2024:
    ##  contrast                estimate  SE   df lower.CL upper.CL
    ##  Equal treatment weights     4793 113 17.3     4555     5032
    ## 
    ## site_year = V_2023:
    ##  contrast                estimate  SE   df lower.CL upper.CL
    ##  Equal treatment weights     3817 113 17.3     3579     4056
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Termination method means

Termination method means are calculated by equally weighting the two
shared supplemental weed management categories (IM and IC), with
site-years weighted equally.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
yield_means_term_b3 <- contrast(
  yield_means_b3,
  method = list(
    "Rolled" = c(0, 1/2, 1/2, 0, 0),
    "Tilled" = c(0, 0, 0, 1/2, 1/2)
  ),
  adjust = "none"
)

confint(yield_means_term_b3)
```

    ##  contrast estimate   SE df lower.CL upper.CL
    ##  Rolled       4573 98.9 24     4369     4777
    ##  Tilled       4498 98.9 24     4294     4702
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Supplemental weed management means

Supplemental weed management means are presented within rolled systems,
the only termination method containing all three management tactics.
These descriptive means do not necessarily correspond directly to the
Type III supplemental weed management hypothesis in Model B3.

``` r
yield_means_supp_b3 <- emmeans(
  yield_model_b3,
  ~ supplemental_weed_management,
  at = list(termination_method = "R"),
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
yield_means_supp_b3
```

    ##  supplemental_weed_management emmean  SE   df lower.CL upper.CL
    ##  IC                             4551 129 42.8     4291     4810
    ##  IM                             4594 129 42.8     4335     4854
    ##  NO                             4488 129 42.8     4229     4747
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

# Pairwise comparisons

Pairwise comparisons are conducted without multiplicity adjustment.
Treatment comparisons associated with nonsignificant omnibus tests are
retained for exploratory interpretation.

``` r
# Overall treatment comparisons
yield_pairs_b1 <- pairs(yield_means_b1, adjust = "none")
yield_pairs_b3 <- pairs(yield_means_b3, adjust = "none")

# Treatment comparisons within site-years
yield_pairs_interaction_b1 <- pairs(
  yield_means_interaction_b1,
  by = "site_year",
  adjust = "none"
)

yield_pairs_interaction_b3 <- pairs(
  yield_means_interaction_b3,
  by = "site_year",
  adjust = "none"
)

# Overall site-year comparisons
yield_pairs_site_b1 <- pairs(
  yield_means_site_b1,
  adjust = "none"
)

yield_pairs_site_b3 <- pairs(
  yield_means_site_b3,
  by = NULL,
  adjust = "none"
)

# Display results
yield_pairs_b1
```

    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - RIM   -106.4 164 27.5  -0.647  0.5228
    ##  RNO - RIC    -62.7 164 27.5  -0.382  0.7057
    ##  RNO - TIM    171.9 182 42.8   0.945  0.3497
    ##  RNO - TIC   -192.3 182 42.8  -1.058  0.2960
    ##  RIM - RIC     43.7 164 27.5   0.266  0.7925
    ##  RIM - TIM    278.3 182 42.8   1.531  0.1332
    ##  RIM - TIC    -85.9 182 42.8  -0.473  0.6388
    ##  RIC - TIM    234.6 182 42.8   1.290  0.2038
    ##  RIC - TIC   -129.6 182 42.8  -0.713  0.4798
    ##  TIM - TIC   -364.2 164 27.5  -2.216  0.0351
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
yield_pairs_b3
```

    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - R IM   -106.4 164 27.5  -0.647  0.5228
    ##  R NO - R IC    -62.7 164 27.5  -0.382  0.7057
    ##  R NO - T IM    171.9 182 42.8   0.945  0.3497
    ##  R NO - T IC   -192.3 182 42.8  -1.058  0.2960
    ##  R IM - R IC     43.7 164 27.5   0.266  0.7925
    ##  R IM - T IM    278.3 182 42.8   1.531  0.1332
    ##  R IM - T IC    -85.9 182 42.8  -0.473  0.6388
    ##  R IC - T IM    234.6 182 42.8   1.290  0.2038
    ##  R IC - T IC   -129.6 182 42.8  -0.713  0.4798
    ##  T IM - T IC   -364.2 164 27.5  -2.216  0.0351
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
yield_pairs_interaction_b1
```

    ## site_year = O2E_2024:
    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - RIM    169.6 285 27.5   0.596  0.5562
    ##  RNO - RIC     79.1 285 27.5   0.278  0.7831
    ##  RNO - TIM    361.8 315 42.8   1.149  0.2569
    ##  RNO - TIC    407.0 315 42.8   1.293  0.2031
    ##  RIM - RIC    -90.4 285 27.5  -0.318  0.7531
    ##  RIM - TIM    192.2 315 42.8   0.610  0.5448
    ##  RIM - TIC    237.4 315 42.8   0.754  0.4550
    ##  RIC - TIM    282.6 315 42.8   0.898  0.3744
    ##  RIC - TIC    327.9 315 42.8   1.041  0.3036
    ##  TIM - TIC     45.2 285 27.5   0.159  0.8749
    ## 
    ## site_year = O2W_2024:
    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - RIM   -111.2 285 27.5  -0.391  0.6991
    ##  RNO - RIC   -180.9 285 27.5  -0.635  0.5304
    ##  RNO - TIM   -162.1 315 42.8  -0.515  0.6094
    ##  RNO - TIC   -731.1 315 42.8  -2.322  0.0251
    ##  RIM - RIC    -69.7 285 27.5  -0.245  0.8083
    ##  RIM - TIM    -50.9 315 42.8  -0.162  0.8724
    ##  RIM - TIC   -619.9 315 42.8  -1.969  0.0555
    ##  RIC - TIM     18.8 315 42.8   0.060  0.9526
    ##  RIC - TIC   -550.2 315 42.8  -1.747  0.0877
    ##  TIM - TIC   -569.1 285 27.5  -1.999  0.0556
    ## 
    ## site_year = V_2023:
    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - RIM   -377.6 285 27.5  -1.326  0.1956
    ##  RNO - RIC    -86.4 285 27.5  -0.304  0.7638
    ##  RNO - TIM    315.9 315 42.8   1.003  0.3214
    ##  RNO - TIC   -252.9 315 42.8  -0.803  0.4264
    ##  RIM - RIC    291.2 285 27.5   1.023  0.3153
    ##  RIM - TIM    693.5 315 42.8   2.202  0.0331
    ##  RIM - TIC    124.7 315 42.8   0.396  0.6940
    ##  RIC - TIM    402.3 315 42.8   1.278  0.2083
    ##  RIC - TIC   -166.5 315 42.8  -0.529  0.5998
    ##  TIM - TIC   -568.7 285 27.5  -1.998  0.0557
    ## 
    ## Degrees-of-freedom method: satterthwaite

``` r
yield_pairs_interaction_b3
```

    ## site_year = O2E_2024:
    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - R IM    169.6 285 27.5   0.596  0.5562
    ##  R NO - R IC     79.1 285 27.5   0.278  0.7831
    ##  R NO - T IM    361.8 315 42.8   1.149  0.2569
    ##  R NO - T IC    407.0 315 42.8   1.293  0.2031
    ##  R IM - R IC    -90.4 285 27.5  -0.318  0.7531
    ##  R IM - T IM    192.2 315 42.8   0.610  0.5448
    ##  R IM - T IC    237.4 315 42.8   0.754  0.4550
    ##  R IC - T IM    282.6 315 42.8   0.898  0.3744
    ##  R IC - T IC    327.9 315 42.8   1.041  0.3036
    ##  T IM - T IC     45.2 285 27.5   0.159  0.8749
    ## 
    ## site_year = O2W_2024:
    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - R IM   -111.2 285 27.5  -0.391  0.6991
    ##  R NO - R IC   -180.9 285 27.5  -0.635  0.5304
    ##  R NO - T IM   -162.1 315 42.8  -0.515  0.6094
    ##  R NO - T IC   -731.1 315 42.8  -2.322  0.0251
    ##  R IM - R IC    -69.7 285 27.5  -0.245  0.8083
    ##  R IM - T IM    -50.9 315 42.8  -0.162  0.8724
    ##  R IM - T IC   -619.9 315 42.8  -1.969  0.0555
    ##  R IC - T IM     18.8 315 42.8   0.060  0.9526
    ##  R IC - T IC   -550.2 315 42.8  -1.747  0.0877
    ##  T IM - T IC   -569.1 285 27.5  -1.999  0.0556
    ## 
    ## site_year = V_2023:
    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - R IM   -377.6 285 27.5  -1.326  0.1956
    ##  R NO - R IC    -86.4 285 27.5  -0.304  0.7638
    ##  R NO - T IM    315.9 315 42.8   1.003  0.3214
    ##  R NO - T IC   -252.9 315 42.8  -0.803  0.4264
    ##  R IM - R IC    291.2 285 27.5   1.023  0.3153
    ##  R IM - T IM    693.5 315 42.8   2.202  0.0331
    ##  R IM - T IC    124.7 315 42.8   0.396  0.6940
    ##  R IC - T IM    402.3 315 42.8   1.278  0.2083
    ##  R IC - T IC   -166.5 315 42.8  -0.529  0.5998
    ##  T IM - T IC   -568.7 285 27.5  -1.998  0.0557
    ## 
    ## Degrees-of-freedom method: satterthwaite

``` r
yield_pairs_site_b1
```

    ##  contrast            estimate  SE   df t.ratio p.value
    ##  O2E_2024 - O2W_2024      174 160 17.3   1.085  0.2927
    ##  O2E_2024 - V_2023       1150 160 17.3   7.183  <.0001
    ##  O2W_2024 - V_2023        976 160 17.3   6.097  <.0001
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite

``` r
yield_pairs_site_b3
```

    ##  contrast                                                            estimate
    ##  Equal treatment weights O2E_2024 - Equal treatment weights O2W_2024      174
    ##  Equal treatment weights O2E_2024 - Equal treatment weights V_2023       1150
    ##  Equal treatment weights O2W_2024 - Equal treatment weights V_2023        976
    ##   SE   df t.ratio p.value
    ##  160 17.3   1.085  0.2927
    ##  160 17.3   7.183  <.0001
    ##  160 17.3   6.097  <.0001
    ## 
    ## Degrees-of-freedom method: satterthwaite

## Specific contrasts

Termination methods are compared using both shared management tactics
and all observed treatments. Within-system contrasts address the
original hypotheses regarding supplemental weed management.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
yield_contrast_weights <- list(
  "Tilled - Rolled (shared tactics)" = c(0, -1/2, -1/2, 1/2, 1/2),
  "Tilled - Rolled (all treatments)" = c(-1/3, -1/3, -1/3, 1/2, 1/2),
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0)
)

# Model B1
yield_contrasts_b1 <- contrast(
  yield_means_b1,
  method = yield_contrast_weights,
  adjust = "none"
)

# Model B3
yield_contrasts_b3 <- contrast(
  yield_means_b3,
  method = yield_contrast_weights,
  adjust = "none"
)

# Combine results with confidence intervals and hypothesis tests
yield_contrasts <- bind_rows(
  B1 = as.data.frame(
    summary(yield_contrasts_b1, infer = c(TRUE, TRUE))
  ),
  B3 = as.data.frame(
    summary(yield_contrasts_b3, infer = c(TRUE, TRUE))
  ),
  .id = "approach"
)

yield_contrasts
```

    ##  approach contrast                         estimate       SE    df  lower.CL
    ##  B1       Tilled - Rolled (shared tactics) -74.3273 139.7978 24.01 -362.8516
    ##  B1       Tilled - Rolled (all treatments) -46.1440 131.5010 19.18 -321.2085
    ##  B1       TIC - TIM                        364.1965 164.3500 27.54   27.2885
    ##  B1       RIM - RNO                        106.3828 164.3500 27.54 -230.5252
    ##  B1       RIC - RNO                         62.7167 164.3500 27.54 -274.1913
    ##  B3       Tilled - Rolled (shared tactics) -74.3273 139.7978 24.01 -362.8516
    ##  B3       Tilled - Rolled (all treatments) -46.1440 131.5010 19.18 -321.2085
    ##  B3       TIC - TIM                        364.1965 164.3500 27.54   27.2885
    ##  B3       RIM - RNO                        106.3828 164.3500 27.54 -230.5252
    ##  B3       RIC - RNO                         62.7167 164.3500 27.54 -274.1913
    ##  upper.CL t.ratio p.value
    ##  214.1970  -0.532  0.5998
    ##  228.9205  -0.351  0.7295
    ##  701.1045   2.216  0.0351
    ##  443.2909   0.647  0.5228
    ##  399.6247   0.382  0.7057
    ##  214.1970  -0.532  0.5998
    ##  228.9205  -0.351  0.7295
    ##  701.1045   2.216  0.0351
    ##  443.2909   0.647  0.5228
    ##  399.6247   0.382  0.7057
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

# Additional joint tests (Model B3)

Joint tests evaluate explicitly defined hypotheses using the existing
Model B3 estimated marginal means. Overall management compares the five
observed treatment combinations with site-years weighted equally. The
management-by-site-year joint test evaluates whether those treatment
differences vary among site-years. The site-year joint test weights the
five observed treatments equally. No models are refitted.

``` r
# Overall weed management: four independent treatment contrasts
yield_management_contrasts_b3 <- contrast(
  yield_means_b3,
  method = "consec",
  adjust = "none"
)

yield_management_test_b3 <- test(
  yield_management_contrasts_b3,
  joint = TRUE
)

# Overall site-year: equal treatment weights
yield_site_contrasts_b3 <- contrast(
  yield_means_site_b3,
  method = "consec",
  by = NULL
)

yield_site_test_b3 <- test(
  yield_site_contrasts_b3,
  joint = TRUE
)

# Overall weed management by site-year: differences of treatment contrasts
yield_management_by_site_b3 <- contrast(
  yield_means_interaction_b3,
  method = "consec",
  by = "site_year",
  adjust = "none"
)

yield_management_interaction_b3 <- contrast(
  yield_management_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

yield_management_interaction_test_b3 <- test(
  yield_management_interaction_b3,
  joint = TRUE,
  by = NULL
)

# Combine the three B3 joint tests
yield_joint_tests_b3 <- bind_rows(
  "Overall weed management" = as.data.frame(yield_management_test_b3),
  "Site-year (equal treatment weights)" = as.data.frame(yield_site_test_b3),
  "Overall management × site-year" = as.data.frame(yield_management_interaction_test_b3),
  .id = "effect"
)

# Check the joint hypotheses have their expected degrees of freedom
stopifnot(all(yield_joint_tests_b3$df1 == c(4, 2, 8)))

yield_joint_tests_b3
```

    ##  effect                              df1   df2 F.ratio p.value
    ##  Overall weed management               4 27.54   1.364  0.2719
    ##  Site-year (equal treatment weights)   2 17.33  29.981  <.0001
    ##  Overall management × site-year        8 27.54   1.253  0.3072

# Noninferiority and equivalence testing

Exploratory noninferiority and equivalence tests were conducted to
determine whether soybean yield in rolled systems was agronomically
comparable to yield in tilled systems.

A fixed working margin of 450 kg/ha, representing approximately 10% of a
reference yield of 4,500 kg/ha, was used. This margin is an
agronomically motivated working assumption rather than an independently
validated economic threshold. The margin was revisited after examining
the yield results; therefore, the analyses are exploratory rather than
confirmatory.

The contrast compares the average of the three observed rolled
treatments with the average of the two observed tilled treatments, with
site-years weighted equally. Because supplemental management tactics
differ between systems, this comparison does not isolate the effect of
termination method.

``` r
# Working margin (kg/ha)
margin_kg_ha <- 450

# Treatment order: RNO, RIM, RIC, TIM, TIC
yield_ni_weights <- list(
  "Rolled - Tilled (all treatments)" = c(1/3, 1/3, 1/3, -1/2, -1/2)
)

# Model B1
yield_ni_contrast_b1 <- contrast(
  yield_means_b1,
  method = yield_ni_weights,
  adjust = "none"
)

# Model B3
yield_ni_contrast_b3 <- contrast(
  yield_means_b3,
  method = yield_ni_weights,
  adjust = "none"
)

yield_ni_contrast_b1
```

    ##  contrast                         estimate  SE   df t.ratio p.value
    ##  Rolled - Tilled (all treatments)     46.1 132 19.2   0.351  0.7295
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
yield_ni_contrast_b3
```

    ##  contrast                         estimate  SE   df t.ratio p.value
    ##  Rolled - Tilled (all treatments)     46.1 132 19.2   0.351  0.7295
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
# Noninferiority test: Model B1
yield_ni_b1 <- summary(
  yield_ni_contrast_b1,
  infer = c(TRUE, TRUE),
  level = 0.95,
  side = ">",
  delta = margin_kg_ha,
  adjust = "none"
)

# Noninferiority test: Model B3
yield_ni_b3 <- summary(
  yield_ni_contrast_b3,
  infer = c(TRUE, TRUE),
  level = 0.95,
  side = ">",
  delta = margin_kg_ha,
  adjust = "none"
)

yield_ni_b1
```

    ##  contrast                         estimate  SE   df lower.CL upper.CL t.ratio
    ##  Rolled - Tilled (all treatments)     46.1 132 19.2     -181      Inf   3.773
    ##  p.value
    ##   0.0006
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95 
    ## Statistics are tests of noninferiority with a threshold of 450 
    ## P values are right-tailed

``` r
yield_ni_b3
```

    ##  contrast                         estimate  SE   df lower.CL upper.CL t.ratio
    ##  Rolled - Tilled (all treatments)     46.1 132 19.2     -181      Inf   3.773
    ##  p.value
    ##   0.0006
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95 
    ## Statistics are tests of noninferiority with a threshold of 450 
    ## P values are right-tailed

``` r
# Equivalence test: Model B1
yield_eq_b1 <- summary(
  yield_ni_contrast_b1,
  infer = c(TRUE, TRUE),
  level = 0.90,
  side = "equivalence",
  delta = margin_kg_ha,
  adjust = "none"
)

# Equivalence test: Model B3
yield_eq_b3 <- summary(
  yield_ni_contrast_b3,
  infer = c(TRUE, TRUE),
  level = 0.90,
  side = "equivalence",
  delta = margin_kg_ha,
  adjust = "none"
)

yield_eq_b1
```

    ##  contrast                         estimate  SE   df lower.CL upper.CL t.ratio
    ##  Rolled - Tilled (all treatments)     46.1 132 19.2     -181      273  -3.071
    ##  p.value
    ##   0.0031
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.9 
    ## Statistics are tests of equivalence with a threshold of 450 
    ## P values are left-tailed

``` r
yield_eq_b3
```

    ##  contrast                         estimate  SE   df lower.CL upper.CL t.ratio
    ##  Rolled - Tilled (all treatments)     46.1 132 19.2     -181      273  -3.071
    ##  p.value
    ##   0.0031
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.9 
    ## Statistics are tests of equivalence with a threshold of 450 
    ## P values are left-tailed

## Sensitivity to the selected margin

To assess whether conclusions depend on the selected working margin,
noninferiority and equivalence tests were repeated using margins of 225,
450 and 675 kg/ha, corresponding to approximately 5%, 10% and 15% of the
reference soybean yield of 4,500 kg/ha.

These represent alternative margin scenarios rather than independent
research hypotheses. The fitted models and treatment contrasts remain
unchanged.

``` r
# Reference yield and alternative margins (kg/ha)
reference_yield <- 4500
yield_margins <- c(225, 450, 675)

# Calculate noninferiority and equivalence at each margin
margin_tests <- function(model_contrast) {
  map_dfr(yield_margins, function(margin) {

    ni <- as.data.frame(test(
      model_contrast,
      side = ">",
      delta = margin,
      adjust = "none"
    ))

    eq <- as.data.frame(test(
      model_contrast,
      side = "equivalence",
      delta = margin,
      adjust = "none"
    ))

    tibble(
      margin_kg_ha = margin,
      margin_pct = margin / reference_yield * 100,
      noninferiority_p = ni$p.value,
      equivalence_p = eq$p.value,
      noninferiority_supported = ni$p.value < 0.05,
      equivalence_supported = eq$p.value < 0.05
    )
  })
}

# Apply to both models
yield_margin_sensitivity <- bind_rows(
  B1 = margin_tests(yield_ni_contrast_b1),
  B3 = margin_tests(yield_ni_contrast_b3),
  .id = "approach"
)

yield_margin_sensitivity
```

    ## # A tibble: 6 × 7
    ##   approach margin_kg_ha margin_pct noninferiority_p equivalence_p
    ##   <chr>           <dbl>      <dbl>            <dbl>         <dbl>
    ## 1 B1                225          5        0.0265        0.0948   
    ## 2 B1                450         10        0.000635      0.00312  
    ## 3 B1                675         15        0.0000132     0.0000633
    ## 4 B3                225          5        0.0265        0.0948   
    ## 5 B3                450         10        0.000635      0.00312  
    ## 6 B3                675         15        0.0000132     0.0000633
    ## # ℹ 2 more variables: noninferiority_supported <lgl>,
    ## #   equivalence_supported <lgl>

## Individual treatment comparisons against tilled cultivation

Each management treatment was compared with the tilled cultivation
treatment (TIC) using the fixed equivalence margin of ±450 kg/ha. These
secondary, exploratory comparisons evaluate whether individual
management treatments achieved yields comparable to TIC.

Unadjusted 90% confidence intervals and both unadjusted and
Holm-adjusted equivalence P-values are reported to account for multiple
comparisons against a common reference treatment.

``` r
# Model B1
yield_vs_tic_b1 <- contrast(
  yield_means_b1,
  method = "trt.vs.ctrl",
  ref = which(treatment_levels == "TIC")
)

# Model B3
yield_vs_tic_b3 <- contrast(
  yield_means_b3,
  method = "trt.vs.ctrl",
  ref = which(treatment_levels == "TIC")
)

yield_vs_tic_b1
```

    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - TIC   -192.3 182 42.8  -1.058  0.6516
    ##  RIM - TIC    -85.9 182 42.8  -0.473  0.9398
    ##  RIC - TIC   -129.6 182 42.8  -0.713  0.8463
    ##  TIM - TIC   -364.2 164 27.5  -2.216  0.1137
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## P value adjustment: dunnettx method for 4 tests

``` r
yield_vs_tic_b3
```

    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - T IC   -192.3 182 42.8  -1.058  0.6516
    ##  R IM - T IC    -85.9 182 42.8  -0.473  0.9398
    ##  R IC - T IC   -129.6 182 42.8  -0.713  0.8463
    ##  T IM - T IC   -364.2 164 27.5  -2.216  0.1137
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## P value adjustment: dunnettx method for 4 tests

``` r
# Equivalence tests and multiplicity adjustment
tic_equivalence <- function(model_contrast) {
  as.data.frame(summary(
    model_contrast,
    infer = c(TRUE, TRUE),
    level = 0.90,
    side = "equivalence",
    delta = margin_kg_ha,
    adjust = "none"
  )) |>
    rename(p_equiv = p.value) |>
    mutate(
      p_equiv_holm = p.adjust(p_equiv, method = "holm"),
      equivalence_supported = p_equiv < 0.05,
      equivalence_supported_holm = p_equiv_holm < 0.05
    )
}

# Apply to both models
yield_equivalence_tic <- bind_rows(
  B1 = tic_equivalence(yield_vs_tic_b1),
  B3 = tic_equivalence(yield_vs_tic_b3),
  .id = "approach"
)

yield_equivalence_tic
```

    ##   approach    contrast   estimate       SE       df  lower.CL  upper.CL
    ## 1       B1   RNO - TIC -192.32074 181.7935 42.78282 -497.9627 113.32117
    ## 2       B1   RIM - TIC  -85.93789 181.7935 42.78282 -391.5798 219.70401
    ## 3       B1   RIC - TIC -129.60404 181.7935 42.78282 -435.2460 176.03787
    ## 4       B1   TIM - TIC -364.19653 164.3500 27.54221 -643.9364 -84.45662
    ## 5       B3 R NO - T IC -192.32074 181.7935 42.78282 -497.9627 113.32117
    ## 6       B3 R IM - T IC  -85.93789 181.7935 42.78282 -391.5798 219.70401
    ## 7       B3 R IC - T IC -129.60404 181.7935 42.78282 -435.2460 176.03787
    ## 8       B3 T IM - T IC -364.19653 164.3500 27.54221 -643.9364 -84.45662
    ##      t.ratio    p_equiv p_equiv_holm equivalence_supported
    ## 1 -1.4174282 0.08179991    0.1635998                 FALSE
    ## 2 -2.0026133 0.02579113    0.1031645                  TRUE
    ## 3 -1.7624169 0.04257109    0.1277133                  TRUE
    ## 4 -0.5220776 0.30289509    0.3028951                 FALSE
    ## 5 -1.4174282 0.08179991    0.1635998                 FALSE
    ## 6 -2.0026133 0.02579113    0.1031645                  TRUE
    ## 7 -1.7624169 0.04257109    0.1277133                  TRUE
    ## 8 -0.5220776 0.30289509    0.3028951                 FALSE
    ##   equivalence_supported_holm
    ## 1                      FALSE
    ## 2                      FALSE
    ## 3                      FALSE
    ## 4                      FALSE
    ## 5                      FALSE
    ## 6                      FALSE
    ## 7                      FALSE
    ## 8                      FALSE

# Raw means

Arithmetic means, standard deviations and standard errors are calculated
from the observed subplot data. These descriptive summaries are shared
by Models B1 and B3.

``` r
# Overall site-year means
yield_raw_site <- yield_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(bean_yield_adj_kg_ha),
    sd = sd(bean_yield_adj_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Overall treatment means
yield_raw <- yield_dat |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_yield_adj_kg_ha),
    sd = sd(bean_yield_adj_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Treatment means within site-years
yield_raw_interaction <- yield_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_yield_adj_kg_ha),
    sd = sd(bean_yield_adj_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Termination method means (shared tactics only)
yield_raw_term <- yield_dat |>
  filter(supplemental_weed_management %in% c("IM", "IC")) |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    mean = mean(bean_yield_adj_kg_ha),
    sd = sd(bean_yield_adj_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Supplemental management means within rolled systems
yield_raw_supp <- yield_dat |>
  filter(termination_method == "R") |>
  group_by(supplemental_weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_yield_adj_kg_ha),
    sd = sd(bean_yield_adj_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

yield_raw_site
```

    ## # A tibble: 3 × 5
    ##   site_year     n  mean    sd    se
    ##   <fct>     <int> <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20 4967.  441.  98.5
    ## 2 O2W_2024     20 4793.  419.  93.7
    ## 3 V_2023       20 3817.  504. 113.

``` r
yield_raw
```

    ## # A tibble: 5 × 5
    ##   weed_management     n  mean    sd    se
    ##   <fct>           <int> <dbl> <dbl> <dbl>
    ## 1 RNO                12 4488.  722.  209.
    ## 2 RIM                12 4594.  593.  171.
    ## 3 RIC                12 4551.  644.  186.
    ## 4 TIM                12 4316.  756.  218.
    ## 5 TIC                12 4680.  730.  211.

``` r
yield_raw_interaction
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n  mean    sd    se
    ##    <fct>     <fct>           <int> <dbl> <dbl> <dbl>
    ##  1 O2E_2024  RNO                 4 5171.  235.  117.
    ##  2 O2E_2024  RIM                 4 5001.  341.  171.
    ##  3 O2E_2024  RIC                 4 5091.  252.  126.
    ##  4 O2E_2024  TIM                 4 4809.  606.  303.
    ##  5 O2E_2024  TIC                 4 4764.  679.  339.
    ##  6 O2W_2024  RNO                 4 4556.  424.  212.
    ##  7 O2W_2024  RIM                 4 4667.  219.  109.
    ##  8 O2W_2024  RIC                 4 4737.  438.  219.
    ##  9 O2W_2024  TIM                 4 4718.  243.  122.
    ## 10 O2W_2024  TIC                 4 5287.  448.  224.
    ## 11 V_2023    RNO                 4 3737.  547.  273.
    ## 12 V_2023    RIM                 4 4115.  768.  384.
    ## 13 V_2023    RIC                 4 3824.  350.  175.
    ## 14 V_2023    TIM                 4 3421.  252.  126.
    ## 15 V_2023    TIC                 4 3990.  397.  199.

``` r
yield_raw_term
```

    ## # A tibble: 2 × 5
    ##   termination_method     n  mean    sd    se
    ##   <fct>              <int> <dbl> <dbl> <dbl>
    ## 1 R                     24 4573.  606.  124.
    ## 2 T                     24 4498.  750.  153.

``` r
yield_raw_supp
```

    ## # A tibble: 3 × 5
    ##   supplemental_weed_management     n  mean    sd    se
    ##   <fct>                        <int> <dbl> <dbl> <dbl>
    ## 1 IC                              12 4551.  644.  186.
    ## 2 IM                              12 4594.  593.  171.
    ## 3 NO                              12 4488.  722.  209.

# Compact letter displays

Compact letter displays are presented for site-year because the
equal-treatment-weight site-year joint test was significant. Letters are
based on unadjusted model-based pairwise comparisons using Model B3 at
alpha = 0.05.

``` r
# Overall site-year
yield_cld_site <- multcomp::cld(
  yield_means_site_b3,
  by = NULL,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

yield_cld_site
```

    ##  contrast                site_year estimate  SE   df t.ratio p.value .group
    ##  Equal treatment weights O2E_2024      4967 113 17.3  43.881  <.0001  a    
    ##  Equal treatment weights O2W_2024      4793 113 17.3  42.346  <.0001  a    
    ##  Equal treatment weights V_2023        3817 113 17.3  33.723  <.0001   b   
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

# Compare raw and model-based means

Observed arithmetic means and descriptive standard errors are presented
alongside Model B3 estimated marginal means, model-based standard errors
and 95% confidence intervals. Compact letter displays are presented for
site-year only.

Termination method means are restricted to shared management tactics.
Supplemental weed management means are restricted to rolled systems.

``` r
# Overall site-year means
yield_site_year <- yield_raw_site |>
  left_join(
    as.data.frame(confint(yield_means_site_b3)),
    by = "site_year"
  ) |>
  left_join(
    as.data.frame(yield_cld_site) |>
      select(site_year, .group),
    by = "site_year"
  ) |>
  rename(
    raw_mean = mean,
    raw_sd = sd,
    raw_se = se,
    model_mean = estimate,
    model_se = SE,
    lower_ci = lower.CL,
    upper_ci = upper.CL,
    cld = .group
  ) |>
  mutate(cld = str_trim(cld))

# Overall treatment means
yield_management <- yield_raw |>
  left_join(
    as.data.frame(yield_means_b3) |>
      mutate(
        weed_management = factor(
          paste0(termination_method, supplemental_weed_management),
          levels = treatment_levels
        )
      ),
    by = "weed_management"
  ) |>
  rename(
    raw_mean = mean,
    raw_sd = sd,
    raw_se = se,
    model_mean = emmean,
    model_se = SE,
    lower_ci = lower.CL,
    upper_ci = upper.CL
  )

# Treatment means within site-years
yield_interaction <- yield_raw_interaction |>
  left_join(
    as.data.frame(yield_means_interaction_b3) |>
      mutate(
        weed_management = factor(
          paste0(termination_method, supplemental_weed_management),
          levels = treatment_levels
        )
      ),
    by = c("site_year", "weed_management")
  ) |>
  rename(
    raw_mean = mean,
    raw_sd = sd,
    raw_se = se,
    model_mean = emmean,
    model_se = SE,
    lower_ci = lower.CL,
    upper_ci = upper.CL
  )

# Termination method means (shared tactics)
yield_termination <- yield_raw_term |>
  mutate(
    termination_method = recode(
      as.character(termination_method),
      R = "Rolled",
      T = "Tilled"
    )
  ) |>
  left_join(
    as.data.frame(confint(yield_means_term_b3)),
    by = c("termination_method" = "contrast")
  ) |>
  rename(
    raw_mean = mean,
    raw_sd = sd,
    raw_se = se,
    model_mean = estimate,
    model_se = SE,
    lower_ci = lower.CL,
    upper_ci = upper.CL
  )

# Supplemental management means within rolled systems
yield_supplemental <- yield_raw_supp |>
  left_join(
    as.data.frame(confint(yield_means_supp_b3)),
    by = "supplemental_weed_management"
  ) |>
  rename(
    raw_mean = mean,
    raw_sd = sd,
    raw_se = se,
    model_mean = emmean,
    model_se = SE,
    lower_ci = lower.CL,
    upper_ci = upper.CL
  )

yield_site_year
```

    ## # A tibble: 3 × 12
    ##   site_year     n raw_mean raw_sd raw_se contrast      model_mean model_se    df
    ##   <fct>     <int>    <dbl>  <dbl>  <dbl> <fct>              <dbl>    <dbl> <dbl>
    ## 1 O2E_2024     20    4967.   441.   98.5 Equal treatm…      4967.     113.  17.3
    ## 2 O2W_2024     20    4793.   419.   93.7 Equal treatm…      4793.     113.  17.3
    ## 3 V_2023       20    3817.   504.  113.  Equal treatm…      3817.     113.  17.3
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
yield_management
```

    ## # A tibble: 5 × 12
    ##   weed_management     n raw_mean raw_sd raw_se termination_method
    ##   <fct>           <int>    <dbl>  <dbl>  <dbl> <fct>             
    ## 1 RNO                12    4488.   722.   209. R                 
    ## 2 RIM                12    4594.   593.   171. R                 
    ## 3 RIC                12    4551.   644.   186. R                 
    ## 4 TIM                12    4316.   756.   218. T                 
    ## 5 TIC                12    4680.   730.   211. T                 
    ## # ℹ 6 more variables: supplemental_weed_management <fct>, model_mean <dbl>,
    ## #   model_se <dbl>, df <dbl>, lower_ci <dbl>, upper_ci <dbl>

``` r
yield_interaction
```

    ## # A tibble: 15 × 13
    ##    site_year weed_management     n raw_mean raw_sd raw_se termination_method
    ##    <fct>     <fct>           <int>    <dbl>  <dbl>  <dbl> <fct>             
    ##  1 O2E_2024  RNO                 4    5171.   235.   117. R                 
    ##  2 O2E_2024  RIM                 4    5001.   341.   171. R                 
    ##  3 O2E_2024  RIC                 4    5091.   252.   126. R                 
    ##  4 O2E_2024  TIM                 4    4809.   606.   303. T                 
    ##  5 O2E_2024  TIC                 4    4764.   679.   339. T                 
    ##  6 O2W_2024  RNO                 4    4556.   424.   212. R                 
    ##  7 O2W_2024  RIM                 4    4667.   219.   109. R                 
    ##  8 O2W_2024  RIC                 4    4737.   438.   219. R                 
    ##  9 O2W_2024  TIM                 4    4718.   243.   122. T                 
    ## 10 O2W_2024  TIC                 4    5287.   448.   224. T                 
    ## 11 V_2023    RNO                 4    3737.   547.   273. R                 
    ## 12 V_2023    RIM                 4    4115.   768.   384. R                 
    ## 13 V_2023    RIC                 4    3824.   350.   175. R                 
    ## 14 V_2023    TIM                 4    3421.   252.   126. T                 
    ## 15 V_2023    TIC                 4    3990.   397.   199. T                 
    ## # ℹ 6 more variables: supplemental_weed_management <fct>, model_mean <dbl>,
    ## #   model_se <dbl>, df <dbl>, lower_ci <dbl>, upper_ci <dbl>

``` r
yield_termination
```

    ## # A tibble: 2 × 10
    ##   termination_method     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <chr>              <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 Rolled                24    4573.   606.   124.      4573.     98.9  24.0
    ## 2 Tilled                24    4498.   750.   153.      4498.     98.9  24.0
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

``` r
yield_supplemental
```

    ## # A tibble: 3 × 10
    ##   supplemental_weed_man…¹     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <fct>                   <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 IC                         12    4551.   644.   186.      4551.     129.  42.8
    ## 2 IM                         12    4594.   593.   171.      4594.     129.  42.8
    ## 3 NO                         12    4488.   722.   209.      4488.     129.  42.8
    ## # ℹ abbreviated name: ¹​supplemental_weed_management
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

# Figure

Bars show observed arithmetic means ± descriptive SE across the five
weed management treatments, pooled across site-years. Compact letter
displays are omitted because the overall management treatment effect was
not significant.

``` r
yield_fig <- ggplot(
  yield_management,
  aes(x = weed_management, y = raw_mean, fill = weed_management)
) +
  geom_col() +
  geom_errorbar(
    aes(ymin = raw_mean - raw_se, ymax = raw_mean + raw_se),
    width = 0.2
  ) +
  scale_fill_manual(values = treatment_colors, guide = "none") +
  labs(
    x = "Weed management system",
    y = expression("Soybean yield (kg " * ha^{-1} * ")")
  )

yield_fig
```

![](soybean_yield_analysis_files/figure-gfm/yield-figure-1.png)<!-- -->

``` r
ggsave(
  filename = here("working", "soybean_yield.png"),
  plot = yield_fig,
  width = 7,
  height = 5,
  dpi = 300,
  bg = "white"
)
```

# Export results

Model information, diagnostics, variance components, fixed-effect tests,
model fit, pairwise comparisons, specific contrasts, noninferiority,
equivalence and margin sensitivity results are exported for both model
parameterizations.

The three additional joint tests are exported together for Model B3.
Combined raw and model-based mean tables are presented using Model B3.
The corresponding means, pairwise comparisons and specific contrasts
from Model B1 have been verified to agree for soybean yield.

``` r
# Combine overall treatment comparisons
yield_pairs_all <- bind_rows(
  B1 = as.data.frame(yield_pairs_b1),
  B3 = as.data.frame(yield_pairs_b3),
  .id = "approach"
)

# Combine site-year comparisons
yield_pairs_site_all <- bind_rows(
  B1 = as.data.frame(yield_pairs_site_b1),
  B3 = as.data.frame(yield_pairs_site_b3),
  .id = "approach"
)

# Combine treatment comparisons within site-years
yield_pairs_interaction_all <- bind_rows(
  B1 = as.data.frame(yield_pairs_interaction_b1),
  B3 = as.data.frame(yield_pairs_interaction_b3),
  .id = "approach"
)

# Combine noninferiority results
yield_ni_all <- bind_rows(
  B1 = as.data.frame(yield_ni_b1),
  B3 = as.data.frame(yield_ni_b3),
  .id = "approach"
) |>
  mutate(
    margin_kg_ha = margin_kg_ha,
    noninferiority_supported = p.value < 0.05
  ) |>
  select(-upper.CL)

# Combine equivalence results
yield_eq_all <- bind_rows(
  B1 = as.data.frame(yield_eq_b1),
  B3 = as.data.frame(yield_eq_b3),
  .id = "approach"
) |>
  mutate(
    margin_kg_ha = margin_kg_ha,
    equivalence_supported = p.value < 0.05
  )

# Export results
writexl::write_xlsx(
  list(
    "Model information" = yield_model_info,
    "Diagnostics" = yield_diagnostics,
    "Variance components" = yield_var,
    "ANOVA" = yield_anova,
    "Model fit" = yield_fit,
    "Site-year means" = yield_site_year,
    "Management means" = yield_management,
    "Interaction means" = yield_interaction,
    "Termination means" = yield_termination,
    "Supplemental means" = yield_supplemental,
    "Site-year comparisons" = yield_pairs_site_all,
    "Management comparisons" = yield_pairs_all,
    "Interaction comparisons" = yield_pairs_interaction_all,
    "Specific contrasts" = yield_contrasts,
    "Joint tests B3" = yield_joint_tests_b3,
    "Noninferiority" = yield_ni_all,
    "Equivalence" = yield_eq_all,
    "Margin sensitivity" = yield_margin_sensitivity,
    "Equivalence vs TIC" = yield_equivalence_tic |>
      mutate(margin_kg_ha = margin_kg_ha)
  ),
  path = here("working", "soybean_yield_results.xlsx")
)
```
