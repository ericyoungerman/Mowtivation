Soybean biomass analysis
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
- [Raw means](#raw-means)
- [Compact letter displays](#compact-letter-displays)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Figure](#figure)
- [Export results](#export-results)

# Research question and experimental design

How do cereal rye termination method and supplemental weed management
affect soybean biomass, and do these effects vary among site-years?

The experiment was conducted as a split-plot randomized complete block
design with three site-years and four blocks per site-year. Cereal rye
termination method was assigned to main plots, and supplemental weed
management was assigned to subplots.

Each rolled main plot contained three subplots, and each tilled main
plot contained two subplots. The five management treatments were equally
replicated across blocks and site-years, but the treatment structure was
not fully factorial because a tilled treatment without supplemental weed
management was not included.

Biomass subsamples were averaged to obtain one observation per subplot,
resulting in 60 observations.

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
bio_dat <- dat |>
  select(
    bean_biomass_kg_ha,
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

glimpse(bio_dat)
```

    ## Rows: 60
    ## Columns: 8
    ## $ bean_biomass_kg_ha           <dbl> 4474.8, 5349.2, 4357.8, 4153.5, 4605.7, 4…
    ## $ weed_management              <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, T…
    ## $ site_year                    <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V…
    ## $ block                        <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,…
    ## $ plot                         <int> 101, 102, 103, 104, 105, 201, 202, 203, 2…
    ## $ id                           <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_20…
    ## $ termination_method           <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R,…
    ## $ supplemental_weed_management <fct> IM, IC, IM, NO, IC, IC, NO, IM, IC, IM, I…

``` r
levels(bio_dat$weed_management)
```

    ## [1] "RNO" "RIM" "RIC" "TIM" "TIC"

``` r
levels(bio_dat$termination_method)
```

    ## [1] "R" "T"

``` r
levels(bio_dat$supplemental_weed_management)
```

    ## [1] "IC" "IM" "NO"

# Verify experimental design

``` r
# Verify main-plot structure
bio_dat |>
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
bio_dat |>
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
bio_dat |>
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
table(bio_dat$termination_method, bio_dat$supplemental_weed_management)
```

    ##    
    ##     IC IM NO
    ##   R 12 12 12
    ##   T 12 12  0

``` r
# Missing data and duplicate subplot IDs
sum(is.na(bio_dat$bean_biomass_kg_ha))
```

    ## [1] 0

``` r
sum(is.na(bio_dat$weed_management))
```

    ## [1] 0

``` r
sum(duplicated(bio_dat$id))
```

    ## [1] 0

# Fit models

Both models retain the full design-based random-effects structure and
interactions with site-year. Model B3 is expected to be rank deficient
because the tilled treatment without supplemental weed management was
not included.

``` r
# Model B1: Five-level weed management factor
bio_model_b1 <- lmerTest::lmer(
  bean_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = bio_dat,
  REML = TRUE
)

# Model B3: Separate termination and management tactic factors
bio_model_b3 <- lmerTest::lmer(
  bean_biomass_kg_ha ~ termination_method * supplemental_weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = bio_dat,
  REML = TRUE
)
```

    ## fixed-effect model matrix is rank deficient so dropping 3 columns / coefficients

``` r
summary(bio_model_b1)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: 
    ## bean_biomass_kg_ha ~ weed_management * site_year + (1 | site_year:block) +  
    ##     (1 | site_year:block:termination_method)
    ##    Data: bio_dat
    ## 
    ## REML criterion at convergence: 736.7
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -1.50327 -0.47661  0.04658  0.52304  1.84207 
    ## 
    ## Random effects:
    ##  Groups                             Name        Variance     Std.Dev.
    ##  site_year:block:termination_method (Intercept) 212015.29140 460.4512
    ##  site_year:block                    (Intercept)      0.01479   0.1216
    ##  Residual                                       323488.36195 568.7604
    ## Number of obs: 60, groups:  
    ## site_year:block:termination_method, 24; site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                      Estimate Std. Error       df t value
    ## (Intercept)                           8570.20     365.89    36.30  23.423
    ## weed_managementRIM                    -509.22     402.17    27.35  -1.266
    ## weed_managementRIC                    -330.75     402.17    27.35  -0.822
    ## weed_managementTIM                     516.30     517.45    36.30   0.998
    ## weed_managementTIC                     308.23     517.45    36.30   0.596
    ## site_yearO2W_2024                     -778.35     517.45    36.30  -1.504
    ## site_yearV_2023                      -3838.65     517.45    36.30  -7.418
    ## weed_managementRIM:site_yearO2W_2024   311.02     568.76    27.35   0.547
    ## weed_managementRIC:site_yearO2W_2024   192.17     568.76    27.35   0.338
    ## weed_managementTIM:site_yearO2W_2024   953.35     731.78    36.30   1.303
    ## weed_managementTIC:site_yearO2W_2024  1444.77     731.78    36.30   1.974
    ## weed_managementRIM:site_yearV_2023     330.05     568.76    27.35   0.580
    ## weed_managementRIC:site_yearV_2023     766.82     568.76    27.35   1.348
    ## weed_managementTIM:site_yearV_2023    -175.23     731.78    36.30  -0.239
    ## weed_managementTIC:site_yearV_2023     597.45     731.78    36.30   0.816
    ##                                                  Pr(>|t|)    
    ## (Intercept)                          < 0.0000000000000002 ***
    ## weed_managementRIM                                  0.216    
    ## weed_managementRIC                                  0.418    
    ## weed_managementTIM                                  0.325    
    ## weed_managementTIC                                  0.555    
    ## site_yearO2W_2024                                   0.141    
    ## site_yearV_2023                             0.00000000888 ***
    ## weed_managementRIM:site_yearO2W_2024                0.589    
    ## weed_managementRIC:site_yearO2W_2024                0.738    
    ## weed_managementTIM:site_yearO2W_2024                0.201    
    ## weed_managementTIC:site_yearO2W_2024                0.056 .  
    ## weed_managementRIM:site_yearV_2023                  0.566    
    ## weed_managementRIC:site_yearV_2023                  0.189    
    ## weed_managementTIM:site_yearV_2023                  0.812    
    ## weed_managementTIC:site_yearV_2023                  0.420    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## 
    ## Correlation matrix not shown by default, as p = 15 > 12.
    ## Use print(x, correlation=TRUE)  or
    ##     vcov(x)        if you need it

``` r
summary(bio_model_b3)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: 
    ## bean_biomass_kg_ha ~ termination_method * supplemental_weed_management *  
    ##     site_year + (1 | site_year:block) + (1 | site_year:block:termination_method)
    ##    Data: bio_dat
    ## 
    ## REML criterion at convergence: 736.7
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -1.50327 -0.47661  0.04658  0.52304  1.84207 
    ## 
    ## Random effects:
    ##  Groups                             Name        Variance     Std.Dev.
    ##  site_year:block:termination_method (Intercept) 212015.29141 460.4512
    ##  site_year:block                    (Intercept)      0.01479   0.1216
    ##  Residual                                       323488.36195 568.7604
    ## Number of obs: 60, groups:  
    ## site_year:block:termination_method, 24; site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                                                      Estimate
    ## (Intercept)                                                           8239.45
    ## termination_methodT                                                    638.98
    ## supplemental_weed_managementIM                                        -178.47
    ## supplemental_weed_managementNO                                         330.75
    ## site_yearO2W_2024                                                     -586.17
    ## site_yearV_2023                                                      -3071.82
    ## termination_methodT:supplemental_weed_managementIM                     386.55
    ## termination_methodT:site_yearO2W_2024                                 1252.60
    ## termination_methodT:site_yearV_2023                                   -169.38
    ## supplemental_weed_managementIM:site_yearO2W_2024                       118.85
    ## supplemental_weed_managementNO:site_yearO2W_2024                      -192.18
    ## supplemental_weed_managementIM:site_yearV_2023                        -436.78
    ## supplemental_weed_managementNO:site_yearV_2023                        -766.83
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024  -610.27
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023    -335.90
    ##                                                                      Std. Error
    ## (Intercept)                                                              365.89
    ## termination_methodT                                                      517.45
    ## supplemental_weed_managementIM                                           402.17
    ## supplemental_weed_managementNO                                           402.17
    ## site_yearO2W_2024                                                        517.45
    ## site_yearV_2023                                                          517.45
    ## termination_methodT:supplemental_weed_managementIM                       568.76
    ## termination_methodT:site_yearO2W_2024                                    731.78
    ## termination_methodT:site_yearV_2023                                      731.78
    ## supplemental_weed_managementIM:site_yearO2W_2024                         568.76
    ## supplemental_weed_managementNO:site_yearO2W_2024                         568.76
    ## supplemental_weed_managementIM:site_yearV_2023                           568.76
    ## supplemental_weed_managementNO:site_yearV_2023                           568.76
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024     804.35
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023       804.35
    ##                                                                            df
    ## (Intercept)                                                             36.30
    ## termination_methodT                                                     36.30
    ## supplemental_weed_managementIM                                          27.35
    ## supplemental_weed_managementNO                                          27.35
    ## site_yearO2W_2024                                                       36.30
    ## site_yearV_2023                                                         36.30
    ## termination_methodT:supplemental_weed_managementIM                      27.35
    ## termination_methodT:site_yearO2W_2024                                   36.30
    ## termination_methodT:site_yearV_2023                                     36.30
    ## supplemental_weed_managementIM:site_yearO2W_2024                        27.35
    ## supplemental_weed_managementNO:site_yearO2W_2024                        27.35
    ## supplemental_weed_managementIM:site_yearV_2023                          27.35
    ## supplemental_weed_managementNO:site_yearV_2023                          27.35
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024    27.35
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023      27.35
    ##                                                                      t value
    ## (Intercept)                                                           22.519
    ## termination_methodT                                                    1.235
    ## supplemental_weed_managementIM                                        -0.444
    ## supplemental_weed_managementNO                                         0.822
    ## site_yearO2W_2024                                                     -1.133
    ## site_yearV_2023                                                       -5.936
    ## termination_methodT:supplemental_weed_managementIM                     0.680
    ## termination_methodT:site_yearO2W_2024                                  1.712
    ## termination_methodT:site_yearV_2023                                   -0.231
    ## supplemental_weed_managementIM:site_yearO2W_2024                       0.209
    ## supplemental_weed_managementNO:site_yearO2W_2024                      -0.338
    ## supplemental_weed_managementIM:site_yearV_2023                        -0.768
    ## supplemental_weed_managementNO:site_yearV_2023                        -1.348
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024  -0.759
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023    -0.418
    ##                                                                                  Pr(>|t|)
    ## (Intercept)                                                          < 0.0000000000000002
    ## termination_methodT                                                                0.2248
    ## supplemental_weed_managementIM                                                     0.6607
    ## supplemental_weed_managementNO                                                     0.4180
    ## site_yearO2W_2024                                                                  0.2647
    ## site_yearV_2023                                                                0.00000082
    ## termination_methodT:supplemental_weed_managementIM                                 0.5024
    ## termination_methodT:site_yearO2W_2024                                              0.0955
    ## termination_methodT:site_yearV_2023                                                0.8183
    ## supplemental_weed_managementIM:site_yearO2W_2024                                   0.8360
    ## supplemental_weed_managementNO:site_yearO2W_2024                                   0.7380
    ## supplemental_weed_managementIM:site_yearV_2023                                     0.4491
    ## supplemental_weed_managementNO:site_yearV_2023                                     0.1886
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024               0.4545
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023                 0.6795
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
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023      
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## 
    ## Correlation matrix not shown by default, as p = 15 > 12.
    ## Use print(x, correlation=TRUE)  or
    ##     vcov(x)        if you need it

    ## fit warnings:
    ## fixed-effect model matrix is rank deficient so dropping 3 columns / coefficients

# Compare models

``` r
# Compare fitted values
all.equal(fitted(bio_model_b1), fitted(bio_model_b3))
```

    ## [1] TRUE

``` r
# Compare residuals
all.equal(residuals(bio_model_b1), residuals(bio_model_b3))
```

    ## [1] TRUE

``` r
# Compare variance components
all.equal(
  VarCorr(bio_model_b1),
  VarCorr(bio_model_b3),
  tolerance = 1e-5
)
```

    ## [1] TRUE

# Model information

``` r
bio_model_info <- tibble(
  response = "Soybean biomass",
  units = "kg/ha",
  approach = c("B1", "B3"),
  model_type = "Linear mixed-effects model",
  distribution = "Gaussian",
  transformation = "None",
  estimation = "REML",
  formula = c(
    paste(deparse(formula(bio_model_b1)), collapse = " "),
    paste(deparse(formula(bio_model_b3)), collapse = " ")
  ),
  observations = c(nobs(bio_model_b1), nobs(bio_model_b3)),
  site_years = n_distinct(bio_dat$site_year),
  blocks = n_distinct(bio_dat$site_year, bio_dat$block),
  main_plots = n_distinct(
    bio_dat$site_year,
    bio_dat$block,
    bio_dat$termination_method
  ),
  df_method = "Satterthwaite",
  status = c("Reference", "Provisional primary")
)

bio_model_info
```

    ## # A tibble: 2 × 14
    ##   response      units approach model_type distribution transformation estimation
    ##   <chr>         <chr> <chr>    <chr>      <chr>        <chr>          <chr>     
    ## 1 Soybean biom… kg/ha B1       Linear mi… Gaussian     None           REML      
    ## 2 Soybean biom… kg/ha B3       Linear mi… Gaussian     None           REML      
    ## # ℹ 7 more variables: formula <chr>, observations <int>, site_years <int>,
    ## #   blocks <int>, main_plots <int>, df_method <chr>, status <chr>

# Model diagnostics

Models B1 and B3 produce numerically equivalent fitted values and
residuals. Residual diagnostics are therefore presented for Model B3,
while convergence and singularity are assessed for both models.

``` r
# Residuals versus fitted values
plot(bio_model_b3)
```

![](soybean_biomass_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
# Normal Q-Q plot
qqnorm(residuals(bio_model_b3))
qqline(residuals(bio_model_b3), col = "red")
```

![](soybean_biomass_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
# Numerical residual diagnostics
bio_normality <- check_normality(bio_model_b3)
bio_heteroscedasticity <- check_heteroscedasticity(bio_model_b3)

# Diagnostic summary
bio_diagnostics <- tibble(
  approach = c("B1", "B3"),
  converged = c(
    as.logical(check_convergence(bio_model_b1)),
    as.logical(check_convergence(bio_model_b3))
  ),
  singular = c(
    isSingular(bio_model_b1),
    isSingular(bio_model_b3)
  ),
  normality_p = as.numeric(bio_normality),
  heteroscedasticity_p = as.numeric(bio_heteroscedasticity)
)

bio_diagnostics
```

    ## # A tibble: 2 × 5
    ##   approach converged singular normality_p heteroscedasticity_p
    ##   <chr>    <lgl>     <lgl>          <dbl>                <dbl>
    ## 1 B1       TRUE      FALSE          0.246                    0
    ## 2 B3       TRUE      FALSE          0.246                    0

## Investigate residual variance

The heteroscedasticity test flagged nonconstant residual variance.
Examine residual spread by site-year and weed management before deciding
whether a different variance structure is warranted.

``` r
bio_resid <- bio_dat |>
  mutate(residuals = residuals(bio_model_b3))

bio_resid |>
  group_by(site_year) |>
  summarise(n = n(), residual_sd = sd(residuals), .groups = "drop")
```

    ## # A tibble: 3 × 3
    ##   site_year     n residual_sd
    ##   <fct>     <int>       <dbl>
    ## 1 O2E_2024     20        355.
    ## 2 O2W_2024     20        419.
    ## 3 V_2023       20        525.

``` r
bio_resid |>
  group_by(weed_management) |>
  summarise(n = n(), residual_sd = sd(residuals), .groups = "drop")
```

    ## # A tibble: 5 × 3
    ##   weed_management     n residual_sd
    ##   <fct>           <int>       <dbl>
    ## 1 RNO                12        433.
    ## 2 RIM                12        335.
    ## 3 RIC                12        534.
    ## 4 TIM                12        494.
    ## 5 TIC                12        410.

``` r
ggplot(bio_resid, aes(x = site_year, y = residuals)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Site-year", y = "Residuals (kg/ha)")
```

![](soybean_biomass_analysis_files/figure-gfm/residual-variance-1.png)<!-- -->

``` r
ggplot(bio_resid, aes(x = weed_management, y = residuals)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Weed management", y = "Residuals (kg/ha)")
```

![](soybean_biomass_analysis_files/figure-gfm/residual-variance-2.png)<!-- -->

# Variance components and model fit

Variance percentages describe the contribution of the random intercepts
and residual variance, excluding fixed-effect variance.

Marginal R² describes the proportion of variance explained by fixed
effects, whereas conditional R² describes the proportion explained by
fixed and random effects combined.

``` r
# Variance components
bio_var_b1 <- as.data.frame(VarCorr(bio_model_b1)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

bio_var_b3 <- as.data.frame(VarCorr(bio_model_b3)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

bio_var <- bind_rows(
  B1 = bio_var_b1,
  B3 = bio_var_b3,
  .id = "approach"
)

bio_var
```

    ##   approach                                grp        var1 var2            vcov
    ## 1       B1 site_year:block:termination_method (Intercept) <NA> 212015.29140310
    ## 2       B1                    site_year:block (Intercept) <NA>      0.01478834
    ## 3       B1                           Residual        <NA> <NA> 323488.36194902
    ## 4       B3 site_year:block:termination_method (Intercept) <NA> 212015.29140941
    ## 5       B3                    site_year:block (Intercept) <NA>      0.01478838
    ## 6       B3                           Residual        <NA> <NA> 323488.36194585
    ##         sdcor    variance_pct
    ## 1 460.4511824 39.591753337437
    ## 2   0.1216073  0.000002761575
    ## 3 568.7603730 60.408243900987
    ## 4 460.4511824 39.591753338380
    ## 5   0.1216075  0.000002761584
    ## 6 568.7603730 60.408243900036

``` r
# Marginal and conditional R-squared
bio_r2_b1 <- r2_nakagawa(bio_model_b1)
bio_r2_b3 <- r2_nakagawa(bio_model_b3)

bio_fit <- tibble(
  approach = c("B1", "B3"),
  marginal_r2 = c(
    bio_r2_b1$R2_marginal,
    bio_r2_b3$R2_marginal
  ),
  conditional_r2 = c(
    bio_r2_b1$R2_conditional,
    bio_r2_b3$R2_conditional
  )
)

bio_fit
```

    ## # A tibble: 2 × 3
    ##   approach marginal_r2 conditional_r2
    ##   <chr>          <dbl>          <dbl>
    ## 1 B1             0.849          0.909
    ## 2 B3             0.849          0.909

# Fixed-effect tests (ANOVA)

Type III fixed-effect tests are conducted using Satterthwaite’s
approximation for denominator degrees of freedom. Models B1 and B3
evaluate different hypotheses within the same estimable treatment-mean
space.

``` r
# Model B1
bio_anova_b1 <- anova(
  bio_model_b1,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  rownames_to_column(var = "effect")

# Model B3
bio_anova_b3 <- anova(
  bio_model_b3,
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
bio_anova <- bind_rows(
  B1 = bio_anova_b1,
  B3 = bio_anova_b3,
  .id = "approach"
)

bio_anova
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
    ##         Sum Sq     Mean Sq NumDF    DenDF     F value             Pr(>F)
    ## 1   6371247.65  1592811.91     4 33.42882  4.92386157 0.0031236814165009
    ## 2  58352327.89 29176163.94     2 17.48405 90.19231408 0.0000000006140763
    ## 3   2906845.72   363355.72     8 33.42882  1.12324200 0.3733573323213545
    ## 4   5569628.04  5569628.04     1 21.42484 17.21739851 0.0004387956507544
    ## 5    931268.17   465634.08     2 27.34659  1.43941526 0.2544680053810712
    ## 6  60631429.42 30315714.71     2 18.67637 93.71500887 0.0000000001828737
    ## 7     15190.54    15190.54     1 27.34659  0.04695853 0.8300512911385487
    ## 8   1536059.67   768029.83     2 21.42484  2.37421164 0.1171275729265866
    ## 9   1169268.18   292317.04     4 27.34659  0.90364007 0.4755238423509709
    ## 10   186848.68    93424.34     2 27.34659  0.28880278 0.7514165966141139

# Estimated marginal means

Overall treatment means are averaged equally across site-years. Only the
five observed treatment combinations are retained from Model B3, and
their order is aligned with Model B1.

## Overall treatment means

``` r
# Model B1
bio_means_b1 <- emmeans(
  bio_model_b1,
  ~ weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
bio_means_b3_all <- emmeans(
  bio_model_b3,
  ~ termination_method * supplemental_weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Select and order observed treatments
b3_grid <- as.data.frame(bio_means_b3_all)

b3_treatments <- paste0(
  b3_grid$termination_method,
  b3_grid$supplemental_weed_management
)

bio_means_b3 <- bio_means_b3_all[
  match(treatment_levels, b3_treatments)
]

bio_means_b1
```

    ##  weed_management emmean  SE   df lower.CL upper.CL
    ##  RNO               7031 211 36.3     6603     7460
    ##  RIM               6736 211 36.3     6307     7164
    ##  RIC               7020 211 36.3     6592     7448
    ##  TIM               7807 211 36.3     7379     8235
    ##  TIC               8020 211 36.3     7592     8448
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
bio_means_b3
```

    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  R                  NO                             7031 211 36.3     6603
    ##  R                  IM                             6736 211 36.3     6307
    ##  R                  IC                             7020 211 36.3     6592
    ##  T                  IM                             7807 211 36.3     7379
    ##  T                  IC                             8020 211 36.3     7592
    ##  upper.CL
    ##      7460
    ##      7164
    ##      7448
    ##      8235
    ##      8448
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Treatment means within site-years

``` r
# Model B1
bio_means_interaction_b1 <- emmeans(
  bio_model_b1,
  ~ weed_management | site_year
)

# Model B3
bio_means_interaction_b3_all <- emmeans(
  bio_model_b3,
  ~ termination_method * supplemental_weed_management | site_year
)

# Identify treatment and site-year combinations
b1_grid <- as.data.frame(bio_means_interaction_b1)
b3_interaction_grid <- as.data.frame(bio_means_interaction_b3_all)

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
bio_means_interaction_b3 <- bio_means_interaction_b3_all[
  match(b1_keys, b3_keys)
]

bio_means_interaction_b1
```

    ## site_year = O2E_2024:
    ##  weed_management emmean  SE   df lower.CL upper.CL
    ##  RNO               8570 366 36.3     7828     9312
    ##  RIM               8061 366 36.3     7319     8803
    ##  RIC               8239 366 36.3     7498     8981
    ##  TIM               9086 366 36.3     8345     9828
    ##  TIC               8878 366 36.3     8137     9620
    ## 
    ## site_year = O2W_2024:
    ##  weed_management emmean  SE   df lower.CL upper.CL
    ##  RNO               7792 366 36.3     7050     8534
    ##  RIM               7594 366 36.3     6852     8335
    ##  RIC               7653 366 36.3     6911     8395
    ##  TIM               9262 366 36.3     8520    10003
    ##  TIC               9545 366 36.3     8803    10287
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean  SE   df lower.CL upper.CL
    ##  RNO               4732 366 36.3     3990     5473
    ##  RIM               4552 366 36.3     3811     5294
    ##  RIC               5168 366 36.3     4426     5909
    ##  TIM               5073 366 36.3     4331     5814
    ##  TIC               5637 366 36.3     4895     6379
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
summary(bio_means_interaction_b3, by = "site_year")
```

    ## site_year = O2E_2024:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  R                  NO                             8570 366 36.3     7828
    ##  R                  IM                             8061 366 36.3     7319
    ##  R                  IC                             8239 366 36.3     7498
    ##  T                  IM                             9086 366 36.3     8345
    ##  T                  IC                             8878 366 36.3     8137
    ##  upper.CL
    ##      9312
    ##      8803
    ##      8981
    ##      9828
    ##      9620
    ## 
    ## site_year = O2W_2024:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  R                  NO                             7792 366 36.3     7050
    ##  R                  IM                             7594 366 36.3     6852
    ##  R                  IC                             7653 366 36.3     6911
    ##  T                  IM                             9262 366 36.3     8520
    ##  T                  IC                             9545 366 36.3     8803
    ##  upper.CL
    ##      8534
    ##      8335
    ##      8395
    ##     10003
    ##     10287
    ## 
    ## site_year = V_2023:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  R                  NO                             4732 366 36.3     3990
    ##  R                  IM                             4552 366 36.3     3811
    ##  R                  IC                             5168 366 36.3     4426
    ##  T                  IM                             5073 366 36.3     4331
    ##  T                  IC                             5637 366 36.3     4895
    ##  upper.CL
    ##      5473
    ##      5294
    ##      5909
    ##      5814
    ##      6379
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Overall site-year means

Site-year means are calculated by weighting the five observed management
treatments equally. These weights differ from those implicitly used in
the Model B3 Type III site-year test.

``` r
# Model B1
bio_means_site_b1 <- emmeans(
  bio_model_b1,
  ~ site_year,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
bio_means_site_b3 <- contrast(
  bio_means_interaction_b3,
  method = list(
    "Equal treatment weights" = rep(1/5, 5)
  ),
  by = "site_year"
)

bio_means_site_b1
```

    ##  site_year emmean  SE   df lower.CL upper.CL
    ##  O2E_2024    8567 209 17.5     8127     9007
    ##  O2W_2024    8369 209 17.5     7929     8809
    ##  V_2023      5032 209 17.5     4592     5473
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
summary(bio_means_site_b3, infer = c(TRUE, FALSE))
```

    ## site_year = O2E_2024:
    ##  contrast                estimate  SE   df lower.CL upper.CL
    ##  Equal treatment weights     8567 209 17.5     8127     9007
    ## 
    ## site_year = O2W_2024:
    ##  contrast                estimate  SE   df lower.CL upper.CL
    ##  Equal treatment weights     8369 209 17.5     7929     8809
    ## 
    ## site_year = V_2023:
    ##  contrast                estimate  SE   df lower.CL upper.CL
    ##  Equal treatment weights     5032 209 17.5     4592     5473
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Termination method means

Termination method means are calculated by equally weighting the two
shared supplemental weed management categories (IM and IC), with
site-years weighted equally.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
bio_means_term_b3 <- contrast(
  bio_means_b3,
  method = list(
    "Rolled" = c(0, 1/2, 1/2, 0, 0),
    "Tilled" = c(0, 0, 0, 1/2, 1/2)
  ),
  adjust = "none"
)

confint(bio_means_term_b3)
```

    ##  contrast estimate  SE   df lower.CL upper.CL
    ##  Rolled       6878 176 21.4     6511     7244
    ##  Tilled       7914 176 21.4     7547     8280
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
bio_means_supp_b3 <- emmeans(
  bio_model_b3,
  ~ supplemental_weed_management,
  at = list(termination_method = "R"),
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
bio_means_supp_b3
```

    ##  supplemental_weed_management emmean  SE   df lower.CL upper.CL
    ##  IC                             7020 211 36.3     6592     7448
    ##  IM                             6736 211 36.3     6307     7164
    ##  NO                             7031 211 36.3     6603     7460
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

# Pairwise comparisons

Pairwise comparisons are conducted without multiplicity adjustment
(Fisher’s LSD approach). Treatment comparisons within site-years are
retained for exploratory interpretation when the interaction is not
significant.

``` r
# Overall treatment comparisons
bio_pairs_b1 <- pairs(bio_means_b1, adjust = "none")
bio_pairs_b3 <- pairs(bio_means_b3, adjust = "none")

# Treatment comparisons within site-years
bio_pairs_interaction_b1 <- pairs(
  bio_means_interaction_b1,
  by = "site_year",
  adjust = "none"
)

bio_pairs_interaction_b3 <- pairs(
  bio_means_interaction_b3,
  by = "site_year",
  adjust = "none"
)

# Overall site-year comparisons
bio_pairs_site_b1 <- pairs(
  bio_means_site_b1,
  adjust = "none"
)

bio_pairs_site_b3 <- pairs(
  bio_means_site_b3,
  by = NULL,
  adjust = "none"
)



# Display results
bio_pairs_b1
```

    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - RIM    295.5 232 27.4   1.273  0.2138
    ##  RNO - RIC     11.1 232 27.4   0.048  0.9623
    ##  RNO - TIM   -775.7 299 36.3  -2.596  0.0135
    ##  RNO - TIC   -989.0 299 36.3  -3.310  0.0021
    ##  RIM - RIC   -284.4 232 27.4  -1.225  0.2310
    ##  RIM - TIM  -1071.2 299 36.3  -3.586  0.0010
    ##  RIM - TIC  -1284.5 299 36.3  -4.300  0.0001
    ##  RIC - TIM   -786.8 299 36.3  -2.634  0.0123
    ##  RIC - TIC  -1000.0 299 36.3  -3.347  0.0019
    ##  TIM - TIC   -213.3 232 27.4  -0.919  0.3663
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
bio_pairs_b3
```

    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - R IM    295.5 232 27.4   1.273  0.2138
    ##  R NO - R IC     11.1 232 27.4   0.048  0.9623
    ##  R NO - T IM   -775.7 299 36.3  -2.596  0.0135
    ##  R NO - T IC   -989.0 299 36.3  -3.310  0.0021
    ##  R IM - R IC   -284.4 232 27.4  -1.225  0.2310
    ##  R IM - T IM  -1071.2 299 36.3  -3.586  0.0010
    ##  R IM - T IC  -1284.5 299 36.3  -4.300  0.0001
    ##  R IC - T IM   -786.8 299 36.3  -2.634  0.0123
    ##  R IC - T IC  -1000.0 299 36.3  -3.347  0.0019
    ##  T IM - T IC   -213.3 232 27.4  -0.919  0.3663
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
bio_pairs_interaction_b1
```

    ## site_year = O2E_2024:
    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - RIM    509.2 402 27.4   1.266  0.2161
    ##  RNO - RIC    330.8 402 27.4   0.822  0.4180
    ##  RNO - TIM   -516.3 517 36.3  -0.998  0.3250
    ##  RNO - TIC   -308.2 517 36.3  -0.596  0.5551
    ##  RIM - RIC   -178.5 402 27.4  -0.444  0.6607
    ##  RIM - TIM  -1025.5 517 36.3  -1.982  0.0551
    ##  RIM - TIC   -817.5 517 36.3  -1.580  0.1228
    ##  RIC - TIM   -847.0 517 36.3  -1.637  0.1103
    ##  RIC - TIC   -639.0 517 36.3  -1.235  0.2248
    ##  TIM - TIC    208.1 402 27.4   0.517  0.6091
    ## 
    ## site_year = O2W_2024:
    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - RIM    198.2 402 27.4   0.493  0.6261
    ##  RNO - RIC    138.6 402 27.4   0.345  0.7331
    ##  RNO - TIM  -1469.7 517 36.3  -2.840  0.0073
    ##  RNO - TIC  -1753.0 517 36.3  -3.388  0.0017
    ##  RIM - RIC    -59.6 402 27.4  -0.148  0.8832
    ##  RIM - TIM  -1667.8 517 36.3  -3.223  0.0027
    ##  RIM - TIC  -1951.2 517 36.3  -3.771  0.0006
    ##  RIC - TIM  -1608.2 517 36.3  -3.108  0.0037
    ##  RIC - TIC  -1891.6 517 36.3  -3.656  0.0008
    ##  TIM - TIC   -283.4 402 27.4  -0.705  0.4871
    ## 
    ## site_year = V_2023:
    ##  contrast  estimate  SE   df t.ratio p.value
    ##  RNO - RIM    179.2 402 27.4   0.446  0.6595
    ##  RNO - RIC   -436.1 402 27.4  -1.084  0.2877
    ##  RNO - TIM   -341.1 517 36.3  -0.659  0.5140
    ##  RNO - TIC   -905.7 517 36.3  -1.750  0.0885
    ##  RIM - RIC   -615.2 402 27.4  -1.530  0.1376
    ##  RIM - TIM   -520.2 517 36.3  -1.005  0.3214
    ##  RIM - TIC  -1084.8 517 36.3  -2.097  0.0431
    ##  RIC - TIM     95.0 517 36.3   0.184  0.8554
    ##  RIC - TIC   -469.6 517 36.3  -0.908  0.3701
    ##  TIM - TIC   -564.6 402 27.4  -1.404  0.1716
    ## 
    ## Degrees-of-freedom method: satterthwaite

``` r
bio_pairs_interaction_b3
```

    ## site_year = O2E_2024:
    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - R IM    509.2 402 27.4   1.266  0.2161
    ##  R NO - R IC    330.8 402 27.4   0.822  0.4180
    ##  R NO - T IM   -516.3 517 36.3  -0.998  0.3250
    ##  R NO - T IC   -308.2 517 36.3  -0.596  0.5551
    ##  R IM - R IC   -178.5 402 27.4  -0.444  0.6607
    ##  R IM - T IM  -1025.5 517 36.3  -1.982  0.0551
    ##  R IM - T IC   -817.5 517 36.3  -1.580  0.1228
    ##  R IC - T IM   -847.0 517 36.3  -1.637  0.1103
    ##  R IC - T IC   -639.0 517 36.3  -1.235  0.2248
    ##  T IM - T IC    208.1 402 27.4   0.517  0.6091
    ## 
    ## site_year = O2W_2024:
    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - R IM    198.2 402 27.4   0.493  0.6261
    ##  R NO - R IC    138.6 402 27.4   0.345  0.7331
    ##  R NO - T IM  -1469.7 517 36.3  -2.840  0.0073
    ##  R NO - T IC  -1753.0 517 36.3  -3.388  0.0017
    ##  R IM - R IC    -59.6 402 27.4  -0.148  0.8832
    ##  R IM - T IM  -1667.8 517 36.3  -3.223  0.0027
    ##  R IM - T IC  -1951.2 517 36.3  -3.771  0.0006
    ##  R IC - T IM  -1608.2 517 36.3  -3.108  0.0037
    ##  R IC - T IC  -1891.6 517 36.3  -3.656  0.0008
    ##  T IM - T IC   -283.4 402 27.4  -0.705  0.4871
    ## 
    ## site_year = V_2023:
    ##  contrast    estimate  SE   df t.ratio p.value
    ##  R NO - R IM    179.2 402 27.4   0.446  0.6595
    ##  R NO - R IC   -436.1 402 27.4  -1.084  0.2877
    ##  R NO - T IM   -341.1 517 36.3  -0.659  0.5140
    ##  R NO - T IC   -905.7 517 36.3  -1.750  0.0885
    ##  R IM - R IC   -615.2 402 27.4  -1.530  0.1376
    ##  R IM - T IM   -520.2 517 36.3  -1.005  0.3214
    ##  R IM - T IC  -1084.8 517 36.3  -2.097  0.0431
    ##  R IC - T IM     95.0 517 36.3   0.184  0.8554
    ##  R IC - T IC   -469.6 517 36.3  -0.908  0.3701
    ##  T IM - T IC   -564.6 402 27.4  -1.404  0.1716
    ## 
    ## Degrees-of-freedom method: satterthwaite

``` r
bio_pairs_site_b1
```

    ##  contrast            estimate  SE   df t.ratio p.value
    ##  O2E_2024 - O2W_2024      198 296 17.5   0.670  0.5118
    ##  O2E_2024 - V_2023       3535 296 17.5  11.952  <.0001
    ##  O2W_2024 - V_2023       3337 296 17.5  11.282  <.0001
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite

``` r
bio_pairs_site_b3
```

    ##  contrast                                                            estimate
    ##  Equal treatment weights O2E_2024 - Equal treatment weights O2W_2024      198
    ##  Equal treatment weights O2E_2024 - Equal treatment weights V_2023       3535
    ##  Equal treatment weights O2W_2024 - Equal treatment weights V_2023       3337
    ##   SE   df t.ratio p.value
    ##  296 17.5   0.670  0.5118
    ##  296 17.5  11.952  <.0001
    ##  296 17.5  11.282  <.0001
    ## 
    ## Degrees-of-freedom method: satterthwaite

## Specific contrasts

Termination methods are compared using both shared management tactics
and all observed treatments. Within-system contrasts address the
original hypotheses regarding supplemental weed management.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
bio_contrast_weights <- list(
  "Tilled - Rolled (shared tactics)" = c(0, -1/2, -1/2, 1/2, 1/2),
  "Tilled - Rolled (all treatments)" = c(-1/3, -1/3, -1/3, 1/2, 1/2),
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0)
)

# Model B1
bio_contrasts_b1 <- contrast(
  bio_means_b1,
  method = bio_contrast_weights,
  adjust = "none"
)

# Model B3
bio_contrasts_b3 <- contrast(
  bio_means_b3,
  method = bio_contrast_weights,
  adjust = "none"
)

# Combine results with confidence intervals and hypothesis tests
bio_contrasts <- bind_rows(
  B1 = as.data.frame(
    summary(bio_contrasts_b1, infer = c(TRUE, TRUE))
  ),
  B3 = as.data.frame(
    summary(bio_contrasts_b3, infer = c(TRUE, TRUE))
  ),
  .id = "approach"
)

bio_contrasts
```

    ##  approach contrast                          estimate       SE    df  lower.CL
    ##  B1       Tilled - Rolled (shared tactics) 1035.6292 249.5862 21.42  517.2123
    ##  B1       Tilled - Rolled (all treatments)  984.5264 240.4170 18.57  480.5390
    ##  B1       TIC - TIM                         213.2917 232.1954 27.35 -262.8517
    ##  B1       RIM - RNO                        -295.5333 232.1954 27.35 -771.6767
    ##  B1       RIC - RNO                         -11.0833 232.1954 27.35 -487.2267
    ##  B3       Tilled - Rolled (shared tactics) 1035.6292 249.5862 21.42  517.2123
    ##  B3       Tilled - Rolled (all treatments)  984.5264 240.4170 18.57  480.5390
    ##  B3       TIC - TIM                         213.2917 232.1954 27.35 -262.8517
    ##  B3       RIM - RNO                        -295.5333 232.1954 27.35 -771.6767
    ##  B3       RIC - RNO                         -11.0833 232.1954 27.35 -487.2267
    ##  upper.CL t.ratio p.value
    ##  1554.046   4.149  0.0004
    ##  1488.514   4.095  0.0006
    ##   689.435   0.919  0.3663
    ##   180.610  -1.273  0.2138
    ##   465.060  -0.048  0.9623
    ##  1554.046   4.149  0.0004
    ##  1488.514   4.095  0.0006
    ##   689.435   0.919  0.3663
    ##   180.610  -1.273  0.2138
    ##   465.060  -0.048  0.9623
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
# Overall site-year test with equal treatment weights

bio_site_contrasts_b3 <- contrast(
  bio_means_site_b3,
  method = "consec",
  by = NULL
)

bio_site_test_b3 <- test(
  bio_site_contrasts_b3,
  joint = TRUE
)

bio_site_test_b3
```

    ##  df1   df2 F.ratio p.value
    ##    2 17.48  90.192  <.0001

# Raw means

Arithmetic means, standard deviations and standard errors are calculated
from the observed subplot data. These descriptive summaries are shared
by Models B1 and B3.

``` r
# Overall site-year means
bio_raw_site <- bio_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(bean_biomass_kg_ha),
    sd = sd(bean_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Overall treatment means
bio_raw <- bio_dat |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_biomass_kg_ha),
    sd = sd(bean_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Treatment means within site-years
bio_raw_interaction <- bio_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_biomass_kg_ha),
    sd = sd(bean_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Termination method means (shared tactics only)
bio_raw_term <- bio_dat |>
  filter(supplemental_weed_management %in% c("IM", "IC")) |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    mean = mean(bean_biomass_kg_ha),
    sd = sd(bean_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Supplemental management means within rolled systems
bio_raw_supp <- bio_dat |>
  filter(termination_method == "R") |>
  group_by(supplemental_weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_biomass_kg_ha),
    sd = sd(bean_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

bio_raw_site
```

    ## # A tibble: 3 × 5
    ##   site_year     n  mean    sd    se
    ##   <fct>     <int> <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20 8567.  657.  147.
    ## 2 O2W_2024     20 8369. 1103.  247.
    ## 3 V_2023       20 5032.  831.  186.

``` r
bio_raw
```

    ## # A tibble: 5 × 5
    ##   weed_management     n  mean    sd    se
    ##   <fct>           <int> <dbl> <dbl> <dbl>
    ## 1 RNO                12 7031. 1870.  540.
    ## 2 RIM                12 6736. 1667.  481.
    ## 3 RIC                12 7020. 1623.  468.
    ## 4 TIM                12 7807. 2145.  619.
    ## 5 TIC                12 8020. 1877.  542.

``` r
bio_raw_interaction
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n  mean    sd    se
    ##    <fct>     <fct>           <int> <dbl> <dbl> <dbl>
    ##  1 O2E_2024  RNO                 4 8570.  693. 347. 
    ##  2 O2E_2024  RIM                 4 8061.  446. 223. 
    ##  3 O2E_2024  RIC                 4 8239.  940. 470. 
    ##  4 O2E_2024  TIM                 4 9086.  429. 214. 
    ##  5 O2E_2024  TIC                 4 8878.  120.  60.1
    ##  6 O2W_2024  RNO                 4 7792. 1047. 524. 
    ##  7 O2W_2024  RIM                 4 7594.  426. 213. 
    ##  8 O2W_2024  RIC                 4 7653.  751. 375. 
    ##  9 O2W_2024  TIM                 4 9262.  754. 377. 
    ## 10 O2W_2024  TIC                 4 9545.  682. 341. 
    ## 11 V_2023    RNO                 4 4732.  510. 255. 
    ## 12 V_2023    RIM                 4 4552.  354. 177. 
    ## 13 V_2023    RIC                 4 5168. 1056. 528. 
    ## 14 V_2023    TIM                 4 5073. 1072. 536. 
    ## 15 V_2023    TIC                 4 5637.  883. 441.

``` r
bio_raw_term
```

    ## # A tibble: 2 × 5
    ##   termination_method     n  mean    sd    se
    ##   <fct>              <int> <dbl> <dbl> <dbl>
    ## 1 R                     24 6878. 1615.  330.
    ## 2 T                     24 7914. 1974.  403.

``` r
bio_raw_supp
```

    ## # A tibble: 3 × 5
    ##   supplemental_weed_management     n  mean    sd    se
    ##   <fct>                        <int> <dbl> <dbl> <dbl>
    ## 1 IC                              12 7020. 1623.  468.
    ## 2 IM                              12 6736. 1667.  481.
    ## 3 NO                              12 7031. 1870.  540.

# Compact letter displays

Letters are based on unadjusted model-based pairwise comparisons at
alpha = 0.05 using Model B3. Shared letters indicate no significant
difference detected, not statistical equivalence. Letters within each
site-year are interpreted separately.

``` r
# Overall site-year
bio_cld_site <- multcomp::cld(
  bio_means_site_b3,
  by = NULL,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

# Overall weed management
bio_cld <- multcomp::cld(
  bio_means_b3,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

# Weed management within each site-year
bio_cld_interaction <- multcomp::cld(
  bio_means_interaction_b3,
  by = "site_year",
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

# Termination method (shared tactics)
bio_cld_term <- multcomp::cld(
  bio_means_term_b3,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

bio_cld_site
```

    ##  contrast                site_year estimate  SE   df t.ratio p.value .group
    ##  Equal treatment weights O2E_2024      8567 209 17.5  40.965  <.0001  a    
    ##  Equal treatment weights O2W_2024      8369 209 17.5  40.018  <.0001  a    
    ##  Equal treatment weights V_2023        5032 209 17.5  24.063  <.0001   b   
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
bio_cld
```

    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  T                  IC                             8020 211 36.3     7592
    ##  T                  IM                             7807 211 36.3     7379
    ##  R                  NO                             7031 211 36.3     6603
    ##  R                  IC                             7020 211 36.3     6592
    ##  R                  IM                             6736 211 36.3     6307
    ##  upper.CL .group
    ##      8448  a    
    ##      8235  a    
    ##      7460   b   
    ##      7448   b   
    ##      7164   b   
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
bio_cld_interaction
```

    ## site_year = O2E_2024:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  T                  IM                             9086 366 36.3     8345
    ##  T                  IC                             8878 366 36.3     8137
    ##  R                  NO                             8570 366 36.3     7828
    ##  R                  IC                             8239 366 36.3     7498
    ##  R                  IM                             8061 366 36.3     7319
    ##  upper.CL .group
    ##      9828  a    
    ##      9620  a    
    ##      9312  a    
    ##      8981  a    
    ##      8803  a    
    ## 
    ## site_year = O2W_2024:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  T                  IC                             9545 366 36.3     8803
    ##  T                  IM                             9262 366 36.3     8520
    ##  R                  NO                             7792 366 36.3     7050
    ##  R                  IC                             7653 366 36.3     6911
    ##  R                  IM                             7594 366 36.3     6852
    ##  upper.CL .group
    ##     10287  a    
    ##     10003  a    
    ##      8534   b   
    ##      8395   b   
    ##      8335   b   
    ## 
    ## site_year = V_2023:
    ##  termination_method supplemental_weed_management emmean  SE   df lower.CL
    ##  T                  IC                             5637 366 36.3     4895
    ##  R                  IC                             5168 366 36.3     4426
    ##  T                  IM                             5073 366 36.3     4331
    ##  R                  NO                             4732 366 36.3     3990
    ##  R                  IM                             4552 366 36.3     3811
    ##  upper.CL .group
    ##      6379  a    
    ##      5909  ab   
    ##      5814  ab   
    ##      5473  ab   
    ##      5294   b   
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
bio_cld_term
```

    ##  contrast estimate  SE   df t.ratio p.value .group
    ##  Tilled       7914 176 21.4  44.840  <.0001  a    
    ##  Rolled       6878 176 21.4  38.972  <.0001   b   
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
bio_cld <- bio_cld |>
  as.data.frame() |>
  mutate(
    weed_management = factor(
      paste0(termination_method, supplemental_weed_management),
      levels = treatment_levels
    )
  )

bio_cld_interaction <- bio_cld_interaction |>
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
alongside Model B3 estimated marginal means, model-based standard
errors, 95% confidence intervals and compact letter displays.

Termination method means are restricted to shared management tactics.
Supplemental weed management means are restricted to rolled systems.

``` r
# Overall site-year means
bio_site_year <- bio_raw_site |>
  left_join(
    as.data.frame(confint(bio_means_site_b3)),
    by = "site_year"
  ) |>
  left_join(
    as.data.frame(bio_cld_site) |>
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
bio_management <- bio_raw |>
  left_join(
    bio_cld,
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
bio_interaction <- bio_raw_interaction |>
  left_join(
    bio_cld_interaction,
    by = c("site_year", "weed_management")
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

# Termination method means (shared tactics)
bio_termination <- bio_raw_term |>
  mutate(
    termination_method = recode(
      as.character(termination_method),
      R = "Rolled",
      T = "Tilled"
    )
  ) |>
  left_join(
    as.data.frame(confint(bio_means_term_b3)),
    by = c("termination_method" = "contrast")
  ) |>
  left_join(
    as.data.frame(bio_cld_term) |>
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
bio_supplemental <- bio_raw_supp |>
  left_join(
    as.data.frame(confint(bio_means_supp_b3)),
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

bio_site_year
```

    ## # A tibble: 3 × 12
    ##   site_year     n raw_mean raw_sd raw_se contrast      model_mean model_se    df
    ##   <fct>     <int>    <dbl>  <dbl>  <dbl> <fct>              <dbl>    <dbl> <dbl>
    ## 1 O2E_2024     20    8567.   657.   147. Equal treatm…      8567.     209.  17.5
    ## 2 O2W_2024     20    8369.  1103.   247. Equal treatm…      8369.     209.  17.5
    ## 3 V_2023       20    5032.   831.   186. Equal treatm…      5032.     209.  17.5
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
bio_management
```

    ## # A tibble: 5 × 13
    ##   weed_management     n raw_mean raw_sd raw_se termination_method
    ##   <fct>           <int>    <dbl>  <dbl>  <dbl> <fct>             
    ## 1 RNO                12    7031.  1870.   540. R                 
    ## 2 RIM                12    6736.  1667.   481. R                 
    ## 3 RIC                12    7020.  1623.   468. R                 
    ## 4 TIM                12    7807.  2145.   619. T                 
    ## 5 TIC                12    8020.  1877.   542. T                 
    ## # ℹ 7 more variables: supplemental_weed_management <fct>, model_mean <dbl>,
    ## #   model_se <dbl>, df <dbl>, lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
bio_interaction
```

    ## # A tibble: 15 × 14
    ##    site_year weed_management     n raw_mean raw_sd raw_se termination_method
    ##    <fct>     <fct>           <int>    <dbl>  <dbl>  <dbl> <fct>             
    ##  1 O2E_2024  RNO                 4    8570.   693.  347.  R                 
    ##  2 O2E_2024  RIM                 4    8061.   446.  223.  R                 
    ##  3 O2E_2024  RIC                 4    8239.   940.  470.  R                 
    ##  4 O2E_2024  TIM                 4    9086.   429.  214.  T                 
    ##  5 O2E_2024  TIC                 4    8878.   120.   60.1 T                 
    ##  6 O2W_2024  RNO                 4    7792.  1047.  524.  R                 
    ##  7 O2W_2024  RIM                 4    7594.   426.  213.  R                 
    ##  8 O2W_2024  RIC                 4    7653.   751.  375.  R                 
    ##  9 O2W_2024  TIM                 4    9262.   754.  377.  T                 
    ## 10 O2W_2024  TIC                 4    9545.   682.  341.  T                 
    ## 11 V_2023    RNO                 4    4732.   510.  255.  R                 
    ## 12 V_2023    RIM                 4    4552.   354.  177.  R                 
    ## 13 V_2023    RIC                 4    5168.  1056.  528.  R                 
    ## 14 V_2023    TIM                 4    5073.  1072.  536.  T                 
    ## 15 V_2023    TIC                 4    5637.   883.  441.  T                 
    ## # ℹ 7 more variables: supplemental_weed_management <fct>, model_mean <dbl>,
    ## #   model_se <dbl>, df <dbl>, lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
bio_termination
```

    ## # A tibble: 2 × 11
    ##   termination_method     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <chr>              <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 Rolled                24    6878.  1615.   330.      6878.     176.  21.4
    ## 2 Tilled                24    7914.  1974.   403.      7914.     176.  21.4
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
bio_supplemental
```

    ## # A tibble: 3 × 10
    ##   supplemental_weed_man…¹     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <fct>                   <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 IC                         12    7020.  1623.   468.      7020.     211.  36.3
    ## 2 IM                         12    6736.  1667.   481.      6736.     211.  36.3
    ## 3 NO                         12    7031.  1870.   540.      7031.     211.  36.3
    ## # ℹ abbreviated name: ¹​supplemental_weed_management
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

# Figure

Bars show observed arithmetic means ± descriptive SE across the five
weed management treatments, pooled across site-years. Lowercase letters
summarize unadjusted model-based pairwise comparisons using Model B3 at
alpha = 0.05. Shared letters indicate no significant difference
detected, not statistical equivalence.

``` r
bio_fig <- ggplot(
  bio_management,
  aes(x = weed_management, y = raw_mean, fill = weed_management)
) +
  geom_col() +
  geom_errorbar(
    aes(ymin = raw_mean - raw_se, ymax = raw_mean + raw_se),
    width = 0.2
  ) +
  geom_text(
    aes(label = cld, y = raw_mean + raw_se + 300),
    size = 5
  ) +
  scale_fill_manual(values = treatment_colors, guide = "none") +
  labs(x = "Weed management system",  y = expression("Soybean biomass (kg " * ha^{-1} * ")")
  )

bio_fig
```

![](soybean_biomass_analysis_files/figure-gfm/biomass-figure-1.png)<!-- -->

``` r
ggsave(
  filename = here("working", "soybean_biomass.png"),
  plot = bio_fig,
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

Combined raw and model-based mean tables are presented using Model B3.
The corresponding means and pairwise comparisons from Model B1 have been
verified to agree for soybean biomass.

``` r
# Combine overall treatment comparisons
bio_pairs_all <- bind_rows(
  B1 = as.data.frame(bio_pairs_b1),
  B3 = as.data.frame(bio_pairs_b3),
  .id = "approach"
)

# Combine site-year comparisons
bio_pairs_site_all <- bind_rows(
  B1 = as.data.frame(bio_pairs_site_b1),
  B3 = as.data.frame(bio_pairs_site_b3),
  .id = "approach"
)

# Combine treatment comparisons within site-years
bio_pairs_interaction_all <- bind_rows(
  B1 = as.data.frame(bio_pairs_interaction_b1),
  B3 = as.data.frame(bio_pairs_interaction_b3),
  .id = "approach"
)

# Export results
writexl::write_xlsx(
  list(
    "Model information" = bio_model_info,
    "Diagnostics" = bio_diagnostics,
    "Variance components" = bio_var,
    "ANOVA" = bio_anova,
    "Model fit" = bio_fit,
    "Site-year means" = bio_site_year,
    "Management means" = bio_management,
    "Interaction means" = bio_interaction,
    "Termination means" = bio_termination,
    "Supplemental means" = bio_supplemental,
    "Site-year comparisons" = bio_pairs_site_all,
    "Management comparisons" = bio_pairs_all,
    "Interaction comparisons" = bio_pairs_interaction_all,
    "Specific contrasts" = bio_contrasts,
    "Joint site-year test" = as.data.frame(bio_site_test_b3)
  ),
  path = here("working", "soybean_biomass_results.xlsx")
)
```
