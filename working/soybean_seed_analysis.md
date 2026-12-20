Soybean 100-seed weight analysis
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
- [Raw means](#raw-means)
- [Compact letter displays](#compact-letter-displays)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Figure](#figure)
- [Export results](#export-results)

# Research question and experimental design

How do cereal rye termination method and supplemental weed management
affect soybean 100-seed weight, and do these effects vary among
site-years?

The experiment was conducted as a split-plot randomized complete block
design with three site-years and four blocks per site-year. Cereal rye
termination method was assigned to main plots, and supplemental weed
management was assigned to subplots.

Each rolled main plot contained three subplots, and each tilled main
plot contained two subplots. The five management treatments were equally
replicated across blocks and site-years, but the treatment structure was
not fully factorial because a tilled treatment without supplemental weed
management was not included.

Soybean 100-seed weight was adjusted to 13% moisture using an assumed
near-zero initial moisture content, which was not measured.

The analysis uses management as implemented. Sensitivity to the original
randomized treatment assignments was evaluated in the previous soybean
seed weight analysis.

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
seed_dat <- dat |>
  select(
    seed_weight_13pct_g_100,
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

glimpse(seed_dat)
```

    ## Rows: 60
    ## Columns: 8
    ## $ seed_weight_13pct_g_100      <dbl> 19.67816, 20.08620, 19.25575, 18.55747, 1…
    ## $ weed_management              <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, T…
    ## $ site_year                    <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V…
    ## $ block                        <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,…
    ## $ plot                         <int> 101, 102, 103, 104, 105, 201, 202, 203, 2…
    ## $ id                           <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_20…
    ## $ termination_method           <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R,…
    ## $ supplemental_weed_management <fct> IM, IC, IM, NO, IC, IC, NO, IM, IC, IM, I…

``` r
levels(seed_dat$weed_management)
```

    ## [1] "RNO" "RIM" "RIC" "TIM" "TIC"

``` r
levels(seed_dat$termination_method)
```

    ## [1] "R" "T"

``` r
levels(seed_dat$supplemental_weed_management)
```

    ## [1] "IC" "IM" "NO"

# Verify experimental design

``` r
# Verify main-plot structure
seed_dat |>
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
seed_dat |>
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
seed_dat |>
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
table(seed_dat$termination_method, seed_dat$supplemental_weed_management)
```

    ##    
    ##     IC IM NO
    ##   R 12 12 12
    ##   T 12 12  0

``` r
# Missing data and duplicate subplot IDs
sum(is.na(seed_dat$seed_weight_13pct_g_100))
```

    ## [1] 0

``` r
sum(is.na(seed_dat$weed_management))
```

    ## [1] 0

``` r
sum(duplicated(seed_dat$id))
```

    ## [1] 0

``` r
summary(seed_dat$seed_weight_13pct_g_100)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   18.56   19.87   20.59   20.56   21.07   22.41

# Fit models

Both models retain the full design-based random-effects structure and
interactions with site-year. Model B3 is expected to be rank deficient
because the tilled treatment without supplemental weed management was
not included.

``` r
# Model B1: Five-level weed management factor
seed_model_b1 <- lmerTest::lmer(
  seed_weight_13pct_g_100~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = seed_dat,
  REML = TRUE
)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
# Model B3: Separate termination and management tactic factors
seed_model_b3 <- lmerTest::lmer(
seed_weight_13pct_g_100 ~ termination_method * supplemental_weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = seed_dat,
  REML = TRUE
)
```

    ## fixed-effect model matrix is rank deficient so dropping 3 columns / coefficients
    ## boundary (singular) fit: see help('isSingular')

``` r
summary(seed_model_b1)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: seed_weight_13pct_g_100 ~ weed_management * site_year + (1 |  
    ##     site_year:block) + (1 | site_year:block:termination_method)
    ##    Data: seed_dat
    ## 
    ## REML criterion at convergence: 90
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -2.61022 -0.49492 -0.07159  0.55206  1.89709 
    ## 
    ## Random effects:
    ##  Groups                             Name        Variance Std.Dev.
    ##  site_year:block:termination_method (Intercept) 0.0000   0.0000  
    ##  site_year:block                    (Intercept) 0.0000   0.0000  
    ##  Residual                                       0.2723   0.5218  
    ## Number of obs: 60, groups:  
    ## site_year:block:termination_method, 24; site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                       Estimate Std. Error        df t value
    ## (Intercept)                          20.471981   0.260911 45.000000  78.464
    ## weed_managementRIM                    0.080460   0.368983 45.000000   0.218
    ## weed_managementRIC                    0.150862   0.368983 45.000000   0.409
    ## weed_managementTIM                    0.943247   0.368983 45.000000   2.556
    ## weed_managementTIC                    0.979167   0.368983 45.000000   2.654
    ## site_yearO2W_2024                     0.504310   0.368983 45.000000   1.367
    ## site_yearV_2023                      -1.642241   0.368983 45.000000  -4.451
    ## weed_managementRIM:site_yearO2W_2024 -0.053161   0.521821 45.000000  -0.102
    ## weed_managementRIC:site_yearO2W_2024 -0.100575   0.521821 45.000000  -0.193
    ## weed_managementTIM:site_yearO2W_2024 -0.908046   0.521821 45.000000  -1.740
    ## weed_managementTIC:site_yearO2W_2024  0.050287   0.521821 45.000000   0.096
    ## weed_managementRIM:site_yearV_2023    0.404454   0.521821 45.000000   0.775
    ## weed_managementRIC:site_yearV_2023    1.132902   0.521821 45.000000   2.171
    ## weed_managementTIM:site_yearV_2023    0.003592   0.521821 45.000000   0.007
    ## weed_managementTIC:site_yearV_2023    0.022989   0.521821 45.000000   0.044
    ##                                                  Pr(>|t|)    
    ## (Intercept)                          < 0.0000000000000002 ***
    ## weed_managementRIM                                 0.8284    
    ## weed_managementRIC                                 0.6846    
    ## weed_managementTIM                                 0.0140 *  
    ## weed_managementTIC                                 0.0110 *  
    ## site_yearO2W_2024                                  0.1785    
    ## site_yearV_2023                                 0.0000558 ***
    ## weed_managementRIM:site_yearO2W_2024               0.9193    
    ## weed_managementRIC:site_yearO2W_2024               0.8480    
    ## weed_managementTIM:site_yearO2W_2024               0.0887 .  
    ## weed_managementTIC:site_yearO2W_2024               0.9237    
    ## weed_managementRIM:site_yearV_2023                 0.4423    
    ## weed_managementRIC:site_yearV_2023                 0.0352 *  
    ## weed_managementTIM:site_yearV_2023                 0.9945    
    ## weed_managementTIC:site_yearV_2023                 0.9651    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## 
    ## Correlation matrix not shown by default, as p = 15 > 12.
    ## Use print(x, correlation=TRUE)  or
    ##     vcov(x)        if you need it

    ## optimizer (nloptwrap) convergence code: 0 (OK)
    ## boundary (singular) fit: see help('isSingular')

``` r
summary(seed_model_b3)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: 
    ## seed_weight_13pct_g_100 ~ termination_method * supplemental_weed_management *  
    ##     site_year + (1 | site_year:block) + (1 | site_year:block:termination_method)
    ##    Data: seed_dat
    ## 
    ## REML criterion at convergence: 90
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -2.61022 -0.49492 -0.07159  0.55206  1.89709 
    ## 
    ## Random effects:
    ##  Groups                             Name        Variance Std.Dev.
    ##  site_year:block:termination_method (Intercept) 0.0000   0.0000  
    ##  site_year:block                    (Intercept) 0.0000   0.0000  
    ##  Residual                                       0.2723   0.5218  
    ## Number of obs: 60, groups:  
    ## site_year:block:termination_method, 24; site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                                                      Estimate
    ## (Intercept)                                                          20.62284
    ## termination_methodT                                                   0.82830
    ## supplemental_weed_managementIM                                       -0.07040
    ## supplemental_weed_managementNO                                       -0.15086
    ## site_yearO2W_2024                                                     0.40374
    ## site_yearV_2023                                                      -0.50934
    ## termination_methodT:supplemental_weed_managementIM                    0.03448
    ## termination_methodT:site_yearO2W_2024                                 0.15086
    ## termination_methodT:site_yearV_2023                                  -1.10991
    ## supplemental_weed_managementIM:site_yearO2W_2024                      0.04741
    ## supplemental_weed_managementNO:site_yearO2W_2024                      0.10057
    ## supplemental_weed_managementIM:site_yearV_2023                       -0.72845
    ## supplemental_weed_managementNO:site_yearV_2023                       -1.13290
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024 -1.00575
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023    0.70905
    ##                                                                      Std. Error
    ## (Intercept)                                                             0.26091
    ## termination_methodT                                                     0.36898
    ## supplemental_weed_managementIM                                          0.36898
    ## supplemental_weed_managementNO                                          0.36898
    ## site_yearO2W_2024                                                       0.36898
    ## site_yearV_2023                                                         0.36898
    ## termination_methodT:supplemental_weed_managementIM                      0.52182
    ## termination_methodT:site_yearO2W_2024                                   0.52182
    ## termination_methodT:site_yearV_2023                                     0.52182
    ## supplemental_weed_managementIM:site_yearO2W_2024                        0.52182
    ## supplemental_weed_managementNO:site_yearO2W_2024                        0.52182
    ## supplemental_weed_managementIM:site_yearV_2023                          0.52182
    ## supplemental_weed_managementNO:site_yearV_2023                          0.52182
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024    0.73797
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023      0.73797
    ##                                                                            df
    ## (Intercept)                                                          45.00000
    ## termination_methodT                                                  45.00000
    ## supplemental_weed_managementIM                                       45.00000
    ## supplemental_weed_managementNO                                       45.00000
    ## site_yearO2W_2024                                                    45.00000
    ## site_yearV_2023                                                      45.00000
    ## termination_methodT:supplemental_weed_managementIM                   45.00000
    ## termination_methodT:site_yearO2W_2024                                45.00000
    ## termination_methodT:site_yearV_2023                                  45.00000
    ## supplemental_weed_managementIM:site_yearO2W_2024                     45.00000
    ## supplemental_weed_managementNO:site_yearO2W_2024                     45.00000
    ## supplemental_weed_managementIM:site_yearV_2023                       45.00000
    ## supplemental_weed_managementNO:site_yearV_2023                       45.00000
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024 45.00000
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023   45.00000
    ##                                                                      t value
    ## (Intercept)                                                           79.042
    ## termination_methodT                                                    2.245
    ## supplemental_weed_managementIM                                        -0.191
    ## supplemental_weed_managementNO                                        -0.409
    ## site_yearO2W_2024                                                      1.094
    ## site_yearV_2023                                                       -1.380
    ## termination_methodT:supplemental_weed_managementIM                     0.066
    ## termination_methodT:site_yearO2W_2024                                  0.289
    ## termination_methodT:site_yearV_2023                                   -2.127
    ## supplemental_weed_managementIM:site_yearO2W_2024                       0.091
    ## supplemental_weed_managementNO:site_yearO2W_2024                       0.193
    ## supplemental_weed_managementIM:site_yearV_2023                        -1.396
    ## supplemental_weed_managementNO:site_yearV_2023                        -2.171
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024  -1.363
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023     0.961
    ##                                                                                 Pr(>|t|)
    ## (Intercept)                                                          <0.0000000000000002
    ## termination_methodT                                                               0.0297
    ## supplemental_weed_managementIM                                                    0.8495
    ## supplemental_weed_managementNO                                                    0.6846
    ## site_yearO2W_2024                                                                 0.2797
    ## site_yearV_2023                                                                   0.1743
    ## termination_methodT:supplemental_weed_managementIM                                0.9476
    ## termination_methodT:site_yearO2W_2024                                             0.7738
    ## termination_methodT:site_yearV_2023                                               0.0389
    ## supplemental_weed_managementIM:site_yearO2W_2024                                  0.9280
    ## supplemental_weed_managementNO:site_yearO2W_2024                                  0.8480
    ## supplemental_weed_managementIM:site_yearV_2023                                    0.1696
    ## supplemental_weed_managementNO:site_yearV_2023                                    0.0352
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024              0.1797
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023                0.3418
    ##                                                                         
    ## (Intercept)                                                          ***
    ## termination_methodT                                                  *  
    ## supplemental_weed_managementIM                                          
    ## supplemental_weed_managementNO                                          
    ## site_yearO2W_2024                                                       
    ## site_yearV_2023                                                         
    ## termination_methodT:supplemental_weed_managementIM                      
    ## termination_methodT:site_yearO2W_2024                                   
    ## termination_methodT:site_yearV_2023                                  *  
    ## supplemental_weed_managementIM:site_yearO2W_2024                        
    ## supplemental_weed_managementNO:site_yearO2W_2024                        
    ## supplemental_weed_managementIM:site_yearV_2023                          
    ## supplemental_weed_managementNO:site_yearV_2023                       *  
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024    
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023      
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
all.equal(fitted(seed_model_b1), fitted(seed_model_b3))
```

    ## [1] TRUE

``` r
# Compare residuals
all.equal(residuals(seed_model_b1), residuals(seed_model_b3))
```

    ## [1] TRUE

``` r
# Compare variance components
all.equal(
  VarCorr(seed_model_b1),
  VarCorr(seed_model_b3),
  tolerance = 1e-5
)
```

    ## [1] TRUE

# Model information

``` r
seed_model_info <- tibble(
  response = "Soybean 100-seed weight",
  units = "g/100 seeds",
  approach = c("B1", "B3"),
  model_type = "Linear mixed-effects model",
  distribution = "Gaussian",
  transformation = "None",
  estimation = "REML",
  formula = c(
    paste(deparse(formula(seed_model_b1)), collapse = " "),
    paste(deparse(formula(seed_model_b3)), collapse = " ")
  ),
  observations = c(nobs(seed_model_b1), nobs(seed_model_b3)),
  site_years = n_distinct(seed_dat$site_year),
  blocks = n_distinct(seed_dat$site_year, seed_dat$block),
  main_plots = n_distinct(
    seed_dat$site_year,
    seed_dat$block,
    seed_dat$termination_method
  ),
  df_method = "Satterthwaite",
  status = c("Reference", "Provisional primary")
)

seed_model_info
```

    ## # A tibble: 2 × 14
    ##   response      units approach model_type distribution transformation estimation
    ##   <chr>         <chr> <chr>    <chr>      <chr>        <chr>          <chr>     
    ## 1 Soybean 100-… g/10… B1       Linear mi… Gaussian     None           REML      
    ## 2 Soybean 100-… g/10… B3       Linear mi… Gaussian     None           REML      
    ## # ℹ 7 more variables: formula <chr>, observations <int>, site_years <int>,
    ## #   blocks <int>, main_plots <int>, df_method <chr>, status <chr>

# Model diagnostics

Models B1 and B3 produce numerically equivalent fitted values and
residuals. Residual diagnostics are therefore presented for Model B3,
while convergence and singularity are assessed for both models. Both
random-effect variances were estimated at zero.

``` r
# Residuals versus fitted values
plot(seed_model_b3)
```

![](soybean_seed_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
# Normal Q-Q plot
qqnorm(residuals(seed_model_b3))
qqline(residuals(seed_model_b3), col = "red")
```

![](soybean_seed_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
# Numerical residual diagnostics
seed_normality <- check_normality(seed_model_b3)
seed_heteroscedasticity <- check_heteroscedasticity(seed_model_b3)

seed_normality
```

    ## OK: residuals appear as normally distributed (p = 0.122).

``` r
seed_heteroscedasticity
```

    ## OK: Error variance appears to be homoscedastic (p = 0.731).

``` r
# Diagnostic summary
seed_diagnostics <- tibble(
  approach = c("B1", "B3"),
  converged = c(
    as.logical(check_convergence(seed_model_b1)),
    as.logical(check_convergence(seed_model_b3))
  ),
  singular = c(
    isSingular(seed_model_b1),
    isSingular(seed_model_b3)
  ),
  normality_p = as.numeric(seed_normality),
  heteroscedasticity_p = as.numeric(seed_heteroscedasticity)
)

seed_diagnostics
```

    ## # A tibble: 2 × 5
    ##   approach converged singular normality_p heteroscedasticity_p
    ##   <chr>    <lgl>     <lgl>          <dbl>                <dbl>
    ## 1 B1       TRUE      TRUE           0.122                0.731
    ## 2 B3       TRUE      TRUE           0.122                0.731

# Variance components and model fit

Variance percentages describe the contribution of the random intercepts
and residual variance, excluding fixed-effect variance.

Marginal R² describes the proportion of variance explained by fixed
effects, whereas conditional R² describes the proportion explained by
fixed and random effects combined.

``` r
# Variance components
seed_var_b1 <- as.data.frame(VarCorr(seed_model_b1)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

seed_var_b3 <- as.data.frame(VarCorr(seed_model_b3)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

seed_var <- bind_rows(
  B1 = seed_var_b1,
  B3 = seed_var_b3,
  .id = "approach"
)

seed_var
```

    ##   approach                                grp        var1 var2      vcov
    ## 1       B1 site_year:block:termination_method (Intercept) <NA> 0.0000000
    ## 2       B1                    site_year:block (Intercept) <NA> 0.0000000
    ## 3       B1                           Residual        <NA> <NA> 0.2722974
    ## 4       B3 site_year:block:termination_method (Intercept) <NA> 0.0000000
    ## 5       B3                    site_year:block (Intercept) <NA> 0.0000000
    ## 6       B3                           Residual        <NA> <NA> 0.2722974
    ##       sdcor variance_pct
    ## 1 0.0000000            0
    ## 2 0.0000000            0
    ## 3 0.5218212          100
    ## 4 0.0000000            0
    ## 5 0.0000000            0
    ## 6 0.5218212          100

``` r
# Marginal and conditional R-squared
# Set tolerance to zero to retain both random-effect
# variance estimates despite the singular fit.
seed_r2_b1 <- r2_nakagawa(seed_model_b1, tolerance = 0)
seed_r2_b3 <- r2_nakagawa(seed_model_b3, tolerance = 0)

seed_fit <- tibble(
  approach = c("B1", "B3"),
  marginal_r2 = c(
    seed_r2_b1$R2_marginal,
    seed_r2_b3$R2_marginal
  ),
  conditional_r2 = c(
    seed_r2_b1$R2_conditional,
    seed_r2_b3$R2_conditional
  )
)

seed_fit
```

    ## # A tibble: 2 × 3
    ##   approach marginal_r2 conditional_r2
    ##   <chr>          <dbl>          <dbl>
    ## 1 B1             0.720          0.720
    ## 2 B3             0.720          0.720

# Fixed-effect tests (ANOVA)

Type III fixed-effect tests are conducted using Satterthwaite’s
approximation for denominator degrees of freedom. Models B1 and B3
evaluate different hypotheses within the same estimable treatment-mean
space.

``` r
# Model B1
seed_anova_b1 <- anova(
  seed_model_b1,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  rownames_to_column(var = "effect")

# Model B3
seed_anova_b3 <- anova(
  seed_model_b3,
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
seed_anova <- bind_rows(
  B1 = seed_anova_b1,
  B3 = seed_anova_b3,
  .id = "approach"
)

seed_anova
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
    ##         Sum Sq     Mean Sq NumDF DenDF     F value                Pr(>F)
    ## 1   7.31930083  1.82982521     4    45  6.71995104 0.0002496894226426041
    ## 2  30.13558515 15.06779257     2    45 55.33579273 0.0000000000007457121
    ## 3   3.77325639  0.47165705     8    45  1.73213937 0.1169864684487960521
    ## 4   2.72362998  2.72362998     1    45 10.00240901 0.0027990517532326072
    ## 5   2.26299650  1.13149825     2    45  4.15537660 0.0220774110510047507
    ## 6  31.45708621 15.72854310     2    45 57.76236944 0.0000000000003737552
    ## 7   0.01244814  0.01244814     1    45  0.04571525 0.8316600856386127116
    ## 8   1.14298053  0.57149026     2    45  2.09877238 0.1344480157927368802
    ## 9   1.63785536  0.40946384     4    45  1.50373759 0.2171318609897416596
    ## 10  1.48493861  0.74246931     2    45  2.72668524 0.0762522068361615873

# Estimated marginal means

Overall treatment means are averaged equally across site-years. Only the
five observed treatment combinations are retained from Model B3, and
their order is aligned with Model B1.

## Overall treatment means

``` r
# Model B1
seed_means_b1 <- emmeans(
  seed_model_b1,
  ~ weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
seed_means_b3_all <- emmeans(
  seed_model_b3,
  ~ termination_method * supplemental_weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Select and order observed treatments
b3_grid <- as.data.frame(seed_means_b3_all)

b3_treatments <- paste0(
  b3_grid$termination_method,
  b3_grid$supplemental_weed_management
)

seed_means_b3 <- seed_means_b3_all[
  match(treatment_levels, b3_treatments)
]

seed_means_b1
```

    ##  weed_management emmean    SE df lower.CL upper.CL
    ##  RNO               20.1 0.151 45     19.8     20.4
    ##  RIM               20.3 0.151 45     20.0     20.6
    ##  RIC               20.6 0.151 45     20.3     20.9
    ##  TIM               20.7 0.151 45     20.4     21.0
    ##  TIC               21.1 0.151 45     20.8     21.4
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
seed_means_b3
```

    ##  termination_method supplemental_weed_management emmean    SE df lower.CL
    ##  R                  NO                             20.1 0.151 45     19.8
    ##  R                  IM                             20.3 0.151 45     20.0
    ##  R                  IC                             20.6 0.151 45     20.3
    ##  T                  IM                             20.7 0.151 45     20.4
    ##  T                  IC                             21.1 0.151 45     20.8
    ##  upper.CL
    ##      20.4
    ##      20.6
    ##      20.9
    ##      21.0
    ##      21.4
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Treatment means within site-years

``` r
# Model B1
seed_means_interaction_b1 <- emmeans(
  seed_model_b1,
  ~ weed_management | site_year
)

# Model B3
seed_means_interaction_b3_all <- emmeans(
  seed_model_b3,
  ~ termination_method * supplemental_weed_management | site_year
)

# Identify treatment and site-year combinations
b1_grid <- as.data.frame(seed_means_interaction_b1)
b3_interaction_grid <- as.data.frame(seed_means_interaction_b3_all)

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
seed_means_interaction_b3 <- seed_means_interaction_b3_all[
  match(b1_keys, b3_keys)
]

seed_means_interaction_b1
```

    ## site_year = O2E_2024:
    ##  weed_management emmean    SE df lower.CL upper.CL
    ##  RNO               20.5 0.261 45     19.9     21.0
    ##  RIM               20.6 0.261 45     20.0     21.1
    ##  RIC               20.6 0.261 45     20.1     21.1
    ##  TIM               21.4 0.261 45     20.9     21.9
    ##  TIC               21.5 0.261 45     20.9     22.0
    ## 
    ## site_year = O2W_2024:
    ##  weed_management emmean    SE df lower.CL upper.CL
    ##  RNO               21.0 0.261 45     20.5     21.5
    ##  RIM               21.0 0.261 45     20.5     21.5
    ##  RIC               21.0 0.261 45     20.5     21.6
    ##  TIM               21.0 0.261 45     20.5     21.5
    ##  TIC               22.0 0.261 45     21.5     22.5
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean    SE df lower.CL upper.CL
    ##  RNO               18.8 0.261 45     18.3     19.4
    ##  RIM               19.3 0.261 45     18.8     19.8
    ##  RIC               20.1 0.261 45     19.6     20.6
    ##  TIM               19.8 0.261 45     19.3     20.3
    ##  TIC               19.8 0.261 45     19.3     20.4
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
summary(seed_means_interaction_b3, by = "site_year")
```

    ## site_year = O2E_2024:
    ##  termination_method supplemental_weed_management emmean    SE df lower.CL
    ##  R                  NO                             20.5 0.261 45     19.9
    ##  R                  IM                             20.6 0.261 45     20.0
    ##  R                  IC                             20.6 0.261 45     20.1
    ##  T                  IM                             21.4 0.261 45     20.9
    ##  T                  IC                             21.5 0.261 45     20.9
    ##  upper.CL
    ##      21.0
    ##      21.1
    ##      21.1
    ##      21.9
    ##      22.0
    ## 
    ## site_year = O2W_2024:
    ##  termination_method supplemental_weed_management emmean    SE df lower.CL
    ##  R                  NO                             21.0 0.261 45     20.5
    ##  R                  IM                             21.0 0.261 45     20.5
    ##  R                  IC                             21.0 0.261 45     20.5
    ##  T                  IM                             21.0 0.261 45     20.5
    ##  T                  IC                             22.0 0.261 45     21.5
    ##  upper.CL
    ##      21.5
    ##      21.5
    ##      21.6
    ##      21.5
    ##      22.5
    ## 
    ## site_year = V_2023:
    ##  termination_method supplemental_weed_management emmean    SE df lower.CL
    ##  R                  NO                             18.8 0.261 45     18.3
    ##  R                  IM                             19.3 0.261 45     18.8
    ##  R                  IC                             20.1 0.261 45     19.6
    ##  T                  IM                             19.8 0.261 45     19.3
    ##  T                  IC                             19.8 0.261 45     19.3
    ##  upper.CL
    ##      19.4
    ##      19.8
    ##      20.6
    ##      20.3
    ##      20.4
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Overall site-year means

Site-year means are calculated by weighting the five observed management
treatments equally. These weights differ from those implicitly used in
the Model B3 Type III site-year test.

``` r
# Model B1
seed_means_site_b1 <- emmeans(
  seed_model_b1,
  ~ site_year,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
seed_means_site_b3 <- contrast(
  seed_means_interaction_b3,
  method = list(
    "Equal treatment weights" = rep(1/5, 5)
  ),
  by = "site_year"
)

seed_means_site_b1
```

    ##  site_year emmean    SE df lower.CL upper.CL
    ##  O2E_2024    20.9 0.117 45     20.7     21.1
    ##  O2W_2024    21.2 0.117 45     21.0     21.4
    ##  V_2023      19.6 0.117 45     19.3     19.8
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
summary(seed_means_site_b3, infer = c(TRUE, FALSE))
```

    ## site_year = O2E_2024:
    ##  contrast                estimate    SE df lower.CL upper.CL
    ##  Equal treatment weights     20.9 0.117 45     20.7     21.1
    ## 
    ## site_year = O2W_2024:
    ##  contrast                estimate    SE df lower.CL upper.CL
    ##  Equal treatment weights     21.2 0.117 45     21.0     21.4
    ## 
    ## site_year = V_2023:
    ##  contrast                estimate    SE df lower.CL upper.CL
    ##  Equal treatment weights     19.6 0.117 45     19.3     19.8
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Termination method means

Termination method means are calculated by equally weighting the two
shared supplemental weed management categories (IM and IC), with
site-years weighted equally.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
seed_means_term_b3 <- contrast(
  seed_means_b3,
  method = list(
    "Rolled" = c(0, 1/2, 1/2, 0, 0),
    "Tilled" = c(0, 0, 0, 1/2, 1/2)
  ),
  adjust = "none"
)

confint(seed_means_term_b3)
```

    ##  contrast estimate    SE df lower.CL upper.CL
    ##  Rolled       20.4 0.107 45     20.2     20.7
    ##  Tilled       20.9 0.107 45     20.7     21.1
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
seed_means_supp_b3 <- emmeans(
  seed_model_b3,
  ~ supplemental_weed_management,
  at = list(termination_method = "R"),
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
seed_means_supp_b3
```

    ##  supplemental_weed_management emmean    SE df lower.CL upper.CL
    ##  IC                             20.6 0.151 45     20.3     20.9
    ##  IM                             20.3 0.151 45     20.0     20.6
    ##  NO                             20.1 0.151 45     19.8     20.4
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

# Pairwise comparisons

Overall treatment and site-year comparisons are conducted without
multiplicity adjustment (Fisher’s LSD approach). Within-site-year
pairwise comparisons are not conducted because no significant
interactions with site-year were detected.

``` r
# Overall treatment comparisons
seed_pairs_b1 <- pairs(seed_means_b1, adjust = "none")
seed_pairs_b3 <- pairs(seed_means_b3, adjust = "none")

# Overall site-year comparisons
seed_pairs_site_b1 <- pairs(
  seed_means_site_b1,
  adjust = "none"
)

seed_pairs_site_b3 <- pairs(
  seed_means_site_b3,
  by = NULL,
  adjust = "none"
)

# Display results
seed_pairs_b1
```

    ##  contrast  estimate    SE df t.ratio p.value
    ##  RNO - RIM   -0.198 0.213 45  -0.927  0.3587
    ##  RNO - RIC   -0.495 0.213 45  -2.323  0.0247
    ##  RNO - TIM   -0.642 0.213 45  -3.013  0.0042
    ##  RNO - TIC   -1.004 0.213 45  -4.711  <.0001
    ##  RIM - RIC   -0.297 0.213 45  -1.396  0.1695
    ##  RIM - TIM   -0.444 0.213 45  -2.085  0.0428
    ##  RIM - TIC   -0.806 0.213 45  -3.784  0.0005
    ##  RIC - TIM   -0.147 0.213 45  -0.689  0.4943
    ##  RIC - TIC   -0.509 0.213 45  -2.388  0.0212
    ##  TIM - TIC   -0.362 0.213 45  -1.698  0.0963
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
seed_pairs_b3
```

    ##  contrast    estimate    SE df t.ratio p.value
    ##  R NO - R IM   -0.198 0.213 45  -0.927  0.3587
    ##  R NO - R IC   -0.495 0.213 45  -2.323  0.0247
    ##  R NO - T IM   -0.642 0.213 45  -3.013  0.0042
    ##  R NO - T IC   -1.004 0.213 45  -4.711  <.0001
    ##  R IM - R IC   -0.297 0.213 45  -1.396  0.1695
    ##  R IM - T IM   -0.444 0.213 45  -2.085  0.0428
    ##  R IM - T IC   -0.806 0.213 45  -3.784  0.0005
    ##  R IC - T IM   -0.147 0.213 45  -0.689  0.4943
    ##  R IC - T IC   -0.509 0.213 45  -2.388  0.0212
    ##  T IM - T IC   -0.362 0.213 45  -1.698  0.0963
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
seed_pairs_site_b1
```

    ##  contrast            estimate    SE df t.ratio p.value
    ##  O2E_2024 - O2W_2024   -0.302 0.165 45  -1.830  0.0738
    ##  O2E_2024 - V_2023      1.329 0.165 45   8.057  <.0001
    ##  O2W_2024 - V_2023      1.631 0.165 45   9.887  <.0001
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite

``` r
seed_pairs_site_b3
```

    ##  contrast                                                            estimate
    ##  Equal treatment weights O2E_2024 - Equal treatment weights O2W_2024   -0.302
    ##  Equal treatment weights O2E_2024 - Equal treatment weights V_2023      1.329
    ##  Equal treatment weights O2W_2024 - Equal treatment weights V_2023      1.631
    ##     SE df t.ratio p.value
    ##  0.165 45  -1.830  0.0738
    ##  0.165 45   8.057  <.0001
    ##  0.165 45   9.887  <.0001
    ## 
    ## Degrees-of-freedom method: satterthwaite

## Specific contrasts

Termination methods are compared using both shared management tactics
and all observed treatments. Within-system contrasts address the
original hypotheses regarding supplemental weed management.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
seed_contrast_weights <- list(
  "Tilled - Rolled (shared tactics)" = c(0, -1/2, -1/2, 1/2, 1/2),
  "Tilled - Rolled (all treatments)" = c(-1/3, -1/3, -1/3, 1/2, 1/2),
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0)
)

# Model B1
seed_contrasts_b1 <- contrast(
  seed_means_b1,
  method = seed_contrast_weights,
  adjust = "none"
)

# Model B3
seed_contrasts_b3 <- contrast(
  seed_means_b3,
  method = seed_contrast_weights,
  adjust = "none"
)

# Combine results with confidence intervals and hypothesis tests
seed_contrasts <- bind_rows(
  B1 = as.data.frame(
    summary(seed_contrasts_b1, infer = c(TRUE, TRUE))
  ),
  B3 = as.data.frame(
    summary(seed_contrasts_b3, infer = c(TRUE, TRUE))
  ),
  .id = "approach"
)

seed_contrasts
```

    ##  approach contrast                          estimate        SE df    lower.CL
    ##  B1       Tilled - Rolled (shared tactics) 0.4764128 0.1506368 45  0.17301467
    ##  B1       Tilled - Rolled (all treatments) 0.5918342 0.1375120 45  0.31487091
    ##  B1       TIC - TIM                        0.3618295 0.2130326 45 -0.06724027
    ##  B1       RIM - RNO                        0.1975575 0.2130326 45 -0.23151228
    ##  B1       RIC - RNO                        0.4949712 0.2130326 45  0.06590148
    ##  B3       Tilled - Rolled (shared tactics) 0.4764128 0.1506368 45  0.17301467
    ##  B3       Tilled - Rolled (all treatments) 0.5918342 0.1375120 45  0.31487091
    ##  B3       TIC - TIM                        0.3618295 0.2130326 45 -0.06724027
    ##  B3       RIM - RNO                        0.1975575 0.2130326 45 -0.23151228
    ##  B3       RIC - RNO                        0.4949712 0.2130326 45  0.06590148
    ##   upper.CL t.ratio p.value
    ##  0.7798109   3.163  0.0028
    ##  0.8687976   4.304  0.0001
    ##  0.7908992   1.698  0.0963
    ##  0.6266272   0.927  0.3587
    ##  0.9240410   2.323  0.0247
    ##  0.7798109   3.163  0.0028
    ##  0.8687976   4.304  0.0001
    ##  0.7908992   1.698  0.0963
    ##  0.6266272   0.927  0.3587
    ##  0.9240410   2.323  0.0247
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
seed_management_contrasts_b3 <- contrast(
  seed_means_b3,
  method = "consec",
  adjust = "none"
)

seed_management_test_b3 <- test(
  seed_management_contrasts_b3,
  joint = TRUE
)

# Overall site-year: equal treatment weights
seed_site_contrasts_b3 <- contrast(
  seed_means_site_b3,
  method = "consec",
  by = NULL
)

seed_site_test_b3 <- test(
  seed_site_contrasts_b3,
  joint = TRUE
)

# Overall weed management by site-year: differences of treatment contrasts
seed_management_by_site_b3 <- contrast(
  seed_means_interaction_b3,
  method = "consec",
  by = "site_year",
  adjust = "none"
)

seed_management_interaction_b3 <- contrast(
  seed_management_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

seed_management_interaction_test_b3 <- test(
  seed_management_interaction_b3,
  joint = TRUE,
  by = NULL
)

# Combine the three B3 joint tests
seed_joint_tests_b3 <- bind_rows(
  "Overall weed management" = as.data.frame(seed_management_test_b3),
  "Site-year (equal treatment weights)" = as.data.frame(seed_site_test_b3),
  "Overall management × site-year" = as.data.frame(seed_management_interaction_test_b3),
  .id = "effect"
)

# Check the joint hypotheses have their expected degrees of freedom
stopifnot(all(seed_joint_tests_b3$df1 == c(4, 2, 8)))

seed_joint_tests_b3
```

    ##  effect                              df1 df2 F.ratio p.value
    ##  Overall weed management               4  45   6.720  0.0002
    ##  Site-year (equal treatment weights)   2  45  55.336  <.0001
    ##  Overall management × site-year        8  45   1.732  0.1170

# Raw means

Arithmetic means, standard deviations and standard errors are calculated
from the observed subplot data. These descriptive summaries are shared
by Models B1 and B3.

``` r
# Overall site-year means
seed_raw_site <- seed_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(seed_weight_13pct_g_100),
    sd = sd(seed_weight_13pct_g_100),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Overall treatment means
seed_raw <- seed_dat |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    mean = mean(seed_weight_13pct_g_100),
    sd = sd(seed_weight_13pct_g_100),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Treatment means within site-years
seed_raw_interaction <- seed_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    mean = mean(seed_weight_13pct_g_100),
    sd = sd(seed_weight_13pct_g_100),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Termination method means (shared tactics only)
seed_raw_term <- seed_dat |>
  filter(supplemental_weed_management %in% c("IM", "IC")) |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    mean = mean(seed_weight_13pct_g_100),
    sd = sd(seed_weight_13pct_g_100),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Supplemental management means within rolled systems
seed_raw_supp <- seed_dat |>
  filter(termination_method == "R") |>
  group_by(supplemental_weed_management) |>
  summarise(
    n = n(),
    mean = mean(seed_weight_13pct_g_100),
    sd = sd(seed_weight_13pct_g_100),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Display results
seed_raw_site
```

    ## # A tibble: 3 × 5
    ##   site_year     n  mean    sd    se
    ##   <fct>     <int> <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20  20.9 0.643 0.144
    ## 2 O2W_2024     20  21.2 0.682 0.153
    ## 3 V_2023       20  19.6 0.591 0.132

``` r
seed_raw
```

    ## # A tibble: 5 × 5
    ##   weed_management     n  mean    sd    se
    ##   <fct>           <int> <dbl> <dbl> <dbl>
    ## 1 RNO                12  20.1 0.995 0.287
    ## 2 RIM                12  20.3 0.836 0.241
    ## 3 RIC                12  20.6 0.608 0.175
    ## 4 TIM                12  20.7 1.00  0.289
    ## 5 TIC                12  21.1 1.07  0.308

``` r
seed_raw_interaction
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n  mean    sd    se
    ##    <fct>     <fct>           <int> <dbl> <dbl> <dbl>
    ##  1 O2E_2024  RNO                 4  20.5 0.242 0.121
    ##  2 O2E_2024  RIM                 4  20.6 0.274 0.137
    ##  3 O2E_2024  RIC                 4  20.6 0.325 0.163
    ##  4 O2E_2024  TIM                 4  21.4 0.702 0.351
    ##  5 O2E_2024  TIC                 4  21.5 0.787 0.393
    ##  6 O2W_2024  RNO                 4  21.0 0.375 0.187
    ##  7 O2W_2024  RIM                 4  21.0 0.579 0.289
    ##  8 O2W_2024  RIC                 4  21.0 0.607 0.304
    ##  9 O2W_2024  TIM                 4  21.0 0.981 0.491
    ## 10 O2W_2024  TIC                 4  22.0 0.267 0.133
    ## 11 V_2023    RNO                 4  18.8 0.265 0.133
    ## 12 V_2023    RIM                 4  19.3 0.335 0.167
    ## 13 V_2023    RIC                 4  20.1 0.567 0.284
    ## 14 V_2023    TIM                 4  19.8 0.518 0.259
    ## 15 V_2023    TIC                 4  19.8 0.289 0.144

``` r
seed_raw_term
```

    ## # A tibble: 2 × 5
    ##   termination_method     n  mean    sd    se
    ##   <fct>              <int> <dbl> <dbl> <dbl>
    ## 1 R                     24  20.4 0.731 0.149
    ## 2 T                     24  20.9 1.03  0.210

``` r
seed_raw_supp
```

    ## # A tibble: 3 × 5
    ##   supplemental_weed_management     n  mean    sd    se
    ##   <fct>                        <int> <dbl> <dbl> <dbl>
    ## 1 IC                              12  20.6 0.608 0.175
    ## 2 IM                              12  20.3 0.836 0.241
    ## 3 NO                              12  20.1 0.995 0.287

# Compact letter displays

Letters are based on unadjusted model-based pairwise comparisons using
Model B3 at alpha = 0.05. Shared letters indicate no significant
difference detected, not statistical equivalence. No letters are
assigned to treatment means within site-years because no significant
overall management-by-site-year interaction was detected. Overall
treatment and site-year CLDs correspond to the significant B3 joint
tests. Termination letters correspond to the shared-tactic comparison.

Mean separation remains provisional pending statistical consultation
regarding the singular model fits.

``` r
# Overall site-year
seed_cld_site <- multcomp::cld(
  seed_means_site_b3,
  by = NULL,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

# Overall weed management
seed_cld <- multcomp::cld(
  seed_means_b3,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

# Termination method (shared tactics)
seed_cld_term <- multcomp::cld(
  seed_means_term_b3,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

# Display results
seed_cld_site
```

    ##  contrast                site_year estimate    SE df t.ratio p.value .group
    ##  Equal treatment weights O2W_2024      21.2 0.117 45 181.730  <.0001  a    
    ##  Equal treatment weights O2E_2024      20.9 0.117 45 179.142  <.0001  a    
    ##  Equal treatment weights V_2023        19.6 0.117 45 167.748  <.0001   b   
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
seed_cld
```

    ##  termination_method supplemental_weed_management emmean    SE df lower.CL
    ##  T                  IC                             21.1 0.151 45     20.8
    ##  T                  IM                             20.7 0.151 45     20.4
    ##  R                  IC                             20.6 0.151 45     20.3
    ##  R                  IM                             20.3 0.151 45     20.0
    ##  R                  NO                             20.1 0.151 45     19.8
    ##  upper.CL .group
    ##      21.4  a    
    ##      21.0  ab   
    ##      20.9   bc  
    ##      20.6    cd 
    ##      20.4     d 
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
seed_cld_term
```

    ##  contrast estimate    SE df t.ratio p.value .group
    ##  Tilled       20.9 0.107 45 196.358  <.0001  a    
    ##  Rolled       20.4 0.107 45 191.885  <.0001   b   
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
# Reconstruct treatment codes for joining with raw means
seed_cld <- seed_cld |>
  as.data.frame() |>
  mutate(
    weed_management = factor(
      paste0(termination_method, supplemental_weed_management),
      levels = treatment_levels
    )
  )
```

# Compare raw and model-based means

Observed arithmetic means and descriptive standard errors are presented
alongside Model B3 estimated marginal means, model-based standard errors
and 95% confidence intervals. Compact letter displays are presented for
site-year, overall weed management and termination method.

Termination method means are restricted to shared management tactics.
Supplemental weed management means are restricted to rolled systems.

``` r
# Overall site-year means
seed_site_year <- seed_raw_site |>
  left_join(
    as.data.frame(confint(seed_means_site_b3)),
    by = "site_year"
  ) |>
  left_join(
    as.data.frame(seed_cld_site) |>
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
seed_management <- seed_raw |>
  left_join(
    seed_cld,
    by = "weed_management"
  ) |>
  rename(
    raw_mean = mean,
    raw_sd = sd,
    raw_se = se,
    model_mean = emmean,
    model_se = SE,
    lower_ci = lower.CL,
    upper_ci = upper.CL,
    cld = .group
  ) |>
  mutate(cld = str_trim(cld))

# Treatment means within site-years
seed_interaction <- seed_raw_interaction |>
  left_join(
    as.data.frame(confint(seed_means_interaction_b3)) |>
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
seed_termination <- seed_raw_term |>
  mutate(
    termination_method = recode(
      as.character(termination_method),
      R = "Rolled",
      T = "Tilled"
    )
  ) |>
  left_join(
    as.data.frame(confint(seed_means_term_b3)),
    by = c("termination_method" = "contrast")
  ) |>
  left_join(
    as.data.frame(seed_cld_term) |>
      select(contrast, .group),
    by = c("termination_method" = "contrast")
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

# Supplemental management means within rolled systems
seed_supplemental <- seed_raw_supp |>
  left_join(
    as.data.frame(confint(seed_means_supp_b3)),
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

# Display results
seed_site_year
```

    ## # A tibble: 3 × 12
    ##   site_year     n raw_mean raw_sd raw_se contrast      model_mean model_se    df
    ##   <fct>     <int>    <dbl>  <dbl>  <dbl> <fct>              <dbl>    <dbl> <dbl>
    ## 1 O2E_2024     20     20.9  0.643  0.144 Equal treatm…       20.9    0.117  45.0
    ## 2 O2W_2024     20     21.2  0.682  0.153 Equal treatm…       21.2    0.117  45.0
    ## 3 V_2023       20     19.6  0.591  0.132 Equal treatm…       19.6    0.117  45.0
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
seed_management
```

    ## # A tibble: 5 × 13
    ##   weed_management     n raw_mean raw_sd raw_se termination_method
    ##   <fct>           <int>    <dbl>  <dbl>  <dbl> <fct>             
    ## 1 RNO                12     20.1  0.995  0.287 R                 
    ## 2 RIM                12     20.3  0.836  0.241 R                 
    ## 3 RIC                12     20.6  0.608  0.175 R                 
    ## 4 TIM                12     20.7  1.00   0.289 T                 
    ## 5 TIC                12     21.1  1.07   0.308 T                 
    ## # ℹ 7 more variables: supplemental_weed_management <fct>, model_mean <dbl>,
    ## #   model_se <dbl>, df <dbl>, lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
seed_interaction
```

    ## # A tibble: 15 × 13
    ##    site_year weed_management     n raw_mean raw_sd raw_se termination_method
    ##    <fct>     <fct>           <int>    <dbl>  <dbl>  <dbl> <fct>             
    ##  1 O2E_2024  RNO                 4     20.5  0.242  0.121 R                 
    ##  2 O2E_2024  RIM                 4     20.6  0.274  0.137 R                 
    ##  3 O2E_2024  RIC                 4     20.6  0.325  0.163 R                 
    ##  4 O2E_2024  TIM                 4     21.4  0.702  0.351 T                 
    ##  5 O2E_2024  TIC                 4     21.5  0.787  0.393 T                 
    ##  6 O2W_2024  RNO                 4     21.0  0.375  0.187 R                 
    ##  7 O2W_2024  RIM                 4     21.0  0.579  0.289 R                 
    ##  8 O2W_2024  RIC                 4     21.0  0.607  0.304 R                 
    ##  9 O2W_2024  TIM                 4     21.0  0.981  0.491 T                 
    ## 10 O2W_2024  TIC                 4     22.0  0.267  0.133 T                 
    ## 11 V_2023    RNO                 4     18.8  0.265  0.133 R                 
    ## 12 V_2023    RIM                 4     19.3  0.335  0.167 R                 
    ## 13 V_2023    RIC                 4     20.1  0.567  0.284 R                 
    ## 14 V_2023    TIM                 4     19.8  0.518  0.259 T                 
    ## 15 V_2023    TIC                 4     19.8  0.289  0.144 T                 
    ## # ℹ 6 more variables: supplemental_weed_management <fct>, model_mean <dbl>,
    ## #   model_se <dbl>, df <dbl>, lower_ci <dbl>, upper_ci <dbl>

``` r
seed_termination
```

    ## # A tibble: 2 × 11
    ##   termination_method     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <chr>              <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 Rolled                24     20.4  0.731  0.149       20.4    0.107  45.0
    ## 2 Tilled                24     20.9  1.03   0.210       20.9    0.107  45.0
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
seed_supplemental
```

    ## # A tibble: 3 × 10
    ##   supplemental_weed_man…¹     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <fct>                   <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 IC                         12     20.6  0.608  0.175       20.6    0.151  45.0
    ## 2 IM                         12     20.3  0.836  0.241       20.3    0.151  45.0
    ## 3 NO                         12     20.1  0.995  0.287       20.1    0.151  45.0
    ## # ℹ abbreviated name: ¹​supplemental_weed_management
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

# Figure

Bars show observed arithmetic means ± descriptive SE across the five
weed management treatments, pooled across site-years. Lowercase letters
summarize unadjusted model-based pairwise comparisons using Model B3 at
alpha = 0.05. Mean separation is provisional pending statistical
consultation.

``` r
seed_fig <- ggplot(
  seed_management,
  aes(x = weed_management, y = raw_mean, fill = weed_management)
) +
  geom_col() +
  geom_errorbar(
    aes(ymin = raw_mean - raw_se, ymax = raw_mean + raw_se),
    width = 0.2
  ) +
  geom_text(
    aes(label = cld, y = raw_mean + raw_se + 0.7),
    size = 5
  ) +
  scale_fill_manual(values = treatment_colors, guide = "none") +
  labs(
    x = "Weed management system",
    y = "Soybean 100-seed weight (g)"
  )

seed_fig
```

![](soybean_seed_analysis_files/figure-gfm/seed-weight-figure-1.png)<!-- -->

``` r
ggsave(
  filename = here("working", "soybean_seed_weight.png"),
  plot = seed_fig,
  width = 7,
  height = 5,
  dpi = 300,
  bg = "white"
)
```

# Export results

Model information, diagnostics, variance components, fixed-effect tests,
model fit, pairwise comparisons and specific contrasts are exported for
both model parameterizations.

The three additional joint tests are exported together for Model B3.
Combined raw and model-based mean tables are presented using Model B3,
including termination method and supplemental weed management summaries.

``` r
# Combine overall treatment comparisons
seed_pairs_all <- bind_rows(
  B1 = as.data.frame(seed_pairs_b1),
  B3 = as.data.frame(seed_pairs_b3),
  .id = "approach"
)

# Combine site-year comparisons
seed_pairs_site_all <- bind_rows(
  B1 = as.data.frame(seed_pairs_site_b1),
  B3 = as.data.frame(seed_pairs_site_b3),
  .id = "approach"
)

# Export results
writexl::write_xlsx(
  list(
    "Model information" = seed_model_info,
    "Diagnostics" = seed_diagnostics,
    "Variance components" = seed_var,
    "ANOVA" = seed_anova,
    "Model fit" = seed_fit,
    "Site-year means" = seed_site_year,
    "Management means" = seed_management,
    "Interaction means" = seed_interaction,
    "Termination means" = seed_termination,
    "Supplemental means" = seed_supplemental,
    "Site-year comparisons" = seed_pairs_site_all,
    "Management comparisons" = seed_pairs_all,
    "Specific contrasts" = seed_contrasts,
    "Joint tests B3" = seed_joint_tests_b3
  ),
  path = here("working", "soybean_seed_weight_results.xlsx")
)
```
