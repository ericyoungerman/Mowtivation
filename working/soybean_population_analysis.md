Final soybean population analysis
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
- [Raw means](#raw-means)
- [Compact letter displays](#compact-letter-displays)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Figure](#figure)
- [Export results](#export-results)

# Research question and experimental design

How do cereal rye termination method and supplemental weed management
affect final soybean population, and do these effects vary among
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

Final soybean population was standardized to plants per hectare, with
one observation per subplot.

The primary analysis uses management as implemented. The original
randomized layout was reused across three physically separate field
areas, so independent randomization across site-years cannot be assumed.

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

# Consistent degrees-of-freedom method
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
dat <- readRDS(
  here("data", "processed", "combined_processed.rds")
)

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
pop_dat <- dat |>
  select(
    bean_population_plants_ha,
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
    site_year = factor(site_year),
    block = factor(block)
  ) |>
  rename(weed_management = treatment)

glimpse(pop_dat)
```

    ## Rows: 60
    ## Columns: 8
    ## $ bean_population_plants_ha    <dbl> 452755.9, 518372.7, 492126.0, 459317.6, 5…
    ## $ weed_management              <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, T…
    ## $ site_year                    <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V…
    ## $ block                        <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,…
    ## $ plot                         <int> 101, 102, 103, 104, 105, 201, 202, 203, 2…
    ## $ id                           <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_20…
    ## $ termination_method           <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R,…
    ## $ supplemental_weed_management <fct> IM, IC, IM, NO, IC, IC, NO, IM, IC, IM, I…

``` r
levels(pop_dat$weed_management)
```

    ## [1] "RNO" "RIM" "RIC" "TIM" "TIC"

``` r
levels(pop_dat$termination_method)
```

    ## [1] "R" "T"

``` r
levels(pop_dat$supplemental_weed_management)
```

    ## [1] "IC" "IM" "NO"

# Verify experimental design

``` r
# Verify main-plot structure
pop_dat |>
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
pop_dat |>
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
# Verify treatment replication by site-year
pop_dat |>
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
table(
  pop_dat$termination_method,
  pop_dat$supplemental_weed_management
)
```

    ##    
    ##     IC IM NO
    ##   R 12 12 12
    ##   T 12 12  0

``` r
# Check missing values
colSums(is.na(pop_dat))
```

    ##    bean_population_plants_ha              weed_management 
    ##                            0                            0 
    ##                    site_year                        block 
    ##                            0                            0 
    ##                         plot                           id 
    ##                            0                            0 
    ##           termination_method supplemental_weed_management 
    ##                            0                            0

``` r
# Check duplicate subplot IDs
sum(duplicated(pop_dat$id))
```

    ## [1] 0

``` r
# Check range of population observations
summary(pop_dat$bean_population_plants_ha)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  360892  497047  574147  552384  603675  708661

# Fit models

Both models retain the full design-based random-effects structure and
interactions with site-year. Model B3 is expected to be rank deficient
because the tilled treatment without supplemental weed management was
not included.

``` r
# Model B1: Five-level weed management factor
pop_model_b1 <- lmer(
  bean_population_plants_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = pop_dat,
  REML = TRUE
)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
# Model B3: Separate termination and management tactic factors
pop_model_b3 <- lmer(
  bean_population_plants_ha ~
    termination_method * supplemental_weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = pop_dat,
  REML = TRUE
)
```

    ## fixed-effect model matrix is rank deficient so dropping 3 columns / coefficients
    ## boundary (singular) fit: see help('isSingular')

``` r
summary(pop_model_b1)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: bean_population_plants_ha ~ weed_management * site_year + (1 |  
    ##     site_year:block) + (1 | site_year:block:termination_method)
    ##    Data: pop_dat
    ## 
    ## REML criterion at convergence: 1125.6
    ## 
    ## Scaled residuals: 
    ##     Min      1Q  Median      3Q     Max 
    ## -2.2645 -0.3872  0.1789  0.4671  2.0380 
    ## 
    ## Random effects:
    ##  Groups                             Name        Variance   Std.Dev.
    ##  site_year:block:termination_method (Intercept)  711986452 26683   
    ##  site_year:block                    (Intercept)          0     0   
    ##  Residual                                       2112904510 45966   
    ## Number of obs: 60, groups:  
    ## site_year:block:termination_method, 24; site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                        Estimate Std. Error         df t value
    ## (Intercept)                           628280.84   26574.85      40.57  23.642
    ## weed_managementRIM                    -31167.98   32503.11      26.29  -0.959
    ## weed_managementRIC                    -37729.66   32503.11      26.29  -1.161
    ## weed_managementTIM                    -65616.80   37582.52      40.57  -1.746
    ## weed_managementTIC                    -49212.60   37582.52      40.57  -1.309
    ## site_yearO2W_2024                     -45931.76   37582.52      40.57  -1.222
    ## site_yearV_2023                      -182086.61   37582.52      40.57  -4.845
    ## weed_managementRIM:site_yearO2W_2024   13123.36   45966.34      26.29   0.285
    ## weed_managementRIC:site_yearO2W_2024   47572.18   45966.34      26.29   1.035
    ## weed_managementTIM:site_yearO2W_2024   54133.86   53149.70      40.57   1.019
    ## weed_managementTIC:site_yearO2W_2024   73818.90   53149.70      40.57   1.389
    ## weed_managementRIM:site_yearV_2023     55774.28   45966.34      26.29   1.213
    ## weed_managementRIC:site_yearV_2023     52493.44   45966.34      26.29   1.142
    ## weed_managementTIM:site_yearV_2023    127952.76   53149.70      40.57   2.407
    ## weed_managementTIC:site_yearV_2023    127952.76   53149.70      40.57   2.407
    ##                                                  Pr(>|t|)    
    ## (Intercept)                          < 0.0000000000000002 ***
    ## weed_managementRIM                                 0.3463    
    ## weed_managementRIC                                 0.2562    
    ## weed_managementTIM                                 0.0884 .  
    ## weed_managementTIC                                 0.1977    
    ## site_yearO2W_2024                                  0.2287    
    ## site_yearV_2023                                 0.0000188 ***
    ## weed_managementRIM:site_yearO2W_2024               0.7775    
    ## weed_managementRIC:site_yearO2W_2024               0.3101    
    ## weed_managementTIM:site_yearO2W_2024               0.3145    
    ## weed_managementTIC:site_yearO2W_2024               0.1724    
    ## weed_managementRIM:site_yearV_2023                 0.2358    
    ## weed_managementRIC:site_yearV_2023                 0.2637    
    ## weed_managementTIM:site_yearV_2023                 0.0207 *  
    ## weed_managementTIC:site_yearV_2023                 0.0207 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## 
    ## Correlation matrix not shown by default, as p = 15 > 12.
    ## Use print(x, correlation=TRUE)  or
    ##     vcov(x)        if you need it

    ## optimizer (nloptwrap) convergence code: 0 (OK)
    ## boundary (singular) fit: see help('isSingular')

``` r
summary(pop_model_b3)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: 
    ## bean_population_plants_ha ~ termination_method * supplemental_weed_management *  
    ##     site_year + (1 | site_year:block) + (1 | site_year:block:termination_method)
    ##    Data: pop_dat
    ## 
    ## REML criterion at convergence: 1125.6
    ## 
    ## Scaled residuals: 
    ##     Min      1Q  Median      3Q     Max 
    ## -2.2645 -0.3872  0.1789  0.4671  2.0380 
    ## 
    ## Random effects:
    ##  Groups                             Name        Variance   Std.Dev.
    ##  site_year:block:termination_method (Intercept)  711986452 26683   
    ##  site_year:block                    (Intercept)          0     0   
    ##  Residual                                       2112904510 45966   
    ## Number of obs: 60, groups:  
    ## site_year:block:termination_method, 24; site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                                                        Estimate
    ## (Intercept)                                                           590551.18
    ## termination_methodT                                                   -11482.94
    ## supplemental_weed_managementIM                                          6561.68
    ## supplemental_weed_managementNO                                         37729.66
    ## site_yearO2W_2024                                                       1640.42
    ## site_yearV_2023                                                      -129593.18
    ## termination_methodT:supplemental_weed_managementIM                    -22965.88
    ## termination_methodT:site_yearO2W_2024                                  26246.72
    ## termination_methodT:site_yearV_2023                                    75459.32
    ## supplemental_weed_managementIM:site_yearO2W_2024                      -34448.82
    ## supplemental_weed_managementNO:site_yearO2W_2024                      -47572.18
    ## supplemental_weed_managementIM:site_yearV_2023                          3280.84
    ## supplemental_weed_managementNO:site_yearV_2023                        -52493.44
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024   14763.78
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023     -3280.84
    ##                                                                      Std. Error
    ## (Intercept)                                                            26574.85
    ## termination_methodT                                                    37582.52
    ## supplemental_weed_managementIM                                         32503.11
    ## supplemental_weed_managementNO                                         32503.11
    ## site_yearO2W_2024                                                      37582.52
    ## site_yearV_2023                                                        37582.52
    ## termination_methodT:supplemental_weed_managementIM                     45966.34
    ## termination_methodT:site_yearO2W_2024                                  53149.70
    ## termination_methodT:site_yearV_2023                                    53149.70
    ## supplemental_weed_managementIM:site_yearO2W_2024                       45966.34
    ## supplemental_weed_managementNO:site_yearO2W_2024                       45966.34
    ## supplemental_weed_managementIM:site_yearV_2023                         45966.34
    ## supplemental_weed_managementNO:site_yearV_2023                         45966.34
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024   65006.22
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023     65006.22
    ##                                                                              df
    ## (Intercept)                                                               40.57
    ## termination_methodT                                                       40.57
    ## supplemental_weed_managementIM                                            26.29
    ## supplemental_weed_managementNO                                            26.29
    ## site_yearO2W_2024                                                         40.57
    ## site_yearV_2023                                                           40.57
    ## termination_methodT:supplemental_weed_managementIM                        26.29
    ## termination_methodT:site_yearO2W_2024                                     40.57
    ## termination_methodT:site_yearV_2023                                       40.57
    ## supplemental_weed_managementIM:site_yearO2W_2024                          26.29
    ## supplemental_weed_managementNO:site_yearO2W_2024                          26.29
    ## supplemental_weed_managementIM:site_yearV_2023                            26.29
    ## supplemental_weed_managementNO:site_yearV_2023                            26.29
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024      26.29
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023        26.29
    ##                                                                      t value
    ## (Intercept)                                                           22.222
    ## termination_methodT                                                   -0.306
    ## supplemental_weed_managementIM                                         0.202
    ## supplemental_weed_managementNO                                         1.161
    ## site_yearO2W_2024                                                      0.044
    ## site_yearV_2023                                                       -3.448
    ## termination_methodT:supplemental_weed_managementIM                    -0.500
    ## termination_methodT:site_yearO2W_2024                                  0.494
    ## termination_methodT:site_yearV_2023                                    1.420
    ## supplemental_weed_managementIM:site_yearO2W_2024                      -0.749
    ## supplemental_weed_managementNO:site_yearO2W_2024                      -1.035
    ## supplemental_weed_managementIM:site_yearV_2023                         0.071
    ## supplemental_weed_managementNO:site_yearV_2023                        -1.142
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024   0.227
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023    -0.050
    ##                                                                                  Pr(>|t|)
    ## (Intercept)                                                          < 0.0000000000000002
    ## termination_methodT                                                               0.76152
    ## supplemental_weed_managementIM                                                    0.84157
    ## supplemental_weed_managementNO                                                    0.25615
    ## site_yearO2W_2024                                                                 0.96540
    ## site_yearV_2023                                                                   0.00133
    ## termination_methodT:supplemental_weed_managementIM                                0.62150
    ## termination_methodT:site_yearO2W_2024                                             0.62409
    ## termination_methodT:site_yearV_2023                                               0.16332
    ## supplemental_weed_managementIM:site_yearO2W_2024                                  0.46025
    ## supplemental_weed_managementNO:site_yearO2W_2024                                  0.31012
    ## supplemental_weed_managementIM:site_yearV_2023                                    0.94364
    ## supplemental_weed_managementNO:site_yearV_2023                                    0.26375
    ## termination_methodT:supplemental_weed_managementIM:site_yearO2W_2024              0.82209
    ## termination_methodT:supplemental_weed_managementIM:site_yearV_2023                0.96013
    ##                                                                         
    ## (Intercept)                                                          ***
    ## termination_methodT                                                     
    ## supplemental_weed_managementIM                                          
    ## supplemental_weed_managementNO                                          
    ## site_yearO2W_2024                                                       
    ## site_yearV_2023                                                      ** 
    ## termination_methodT:supplemental_weed_managementIM                      
    ## termination_methodT:site_yearO2W_2024                                   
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
    ## optimizer (nloptwrap) convergence code: 0 (OK)
    ## boundary (singular) fit: see help('isSingular')

# Compare models

``` r
# Compare fitted values
all.equal(
  fitted(pop_model_b1),
  fitted(pop_model_b3)
)
```

    ## [1] TRUE

``` r
# Compare residuals
all.equal(
  residuals(pop_model_b1),
  residuals(pop_model_b3)
)
```

    ## [1] TRUE

``` r
# Compare variance components
all.equal(
  VarCorr(pop_model_b1),
  VarCorr(pop_model_b3),
  tolerance = 1e-5
)
```

    ## [1] TRUE

``` r
# Check for singularity
lme4::isSingular(pop_model_b1)
```

    ## [1] TRUE

``` r
lme4::isSingular(pop_model_b3)
```

    ## [1] TRUE

``` r
# Examine random effects
VarCorr(pop_model_b1)
```

    ##  Groups                             Name        Std.Dev.
    ##  site_year:block:termination_method (Intercept) 26683   
    ##  site_year:block                    (Intercept)     0   
    ##  Residual                                       45966

``` r
VarCorr(pop_model_b3)
```

    ##  Groups                             Name        Std.Dev.
    ##  site_year:block:termination_method (Intercept) 26683   
    ##  site_year:block                    (Intercept)     0   
    ##  Residual                                       45966

# Model information

``` r
pop_model_info <- tibble(
  response = "Final soybean population",
  units = "plants/ha",
  approach = c("B1", "B3"),
  model_type = "Linear mixed-effects model",
  distribution = "Gaussian",
  transformation = "None",
  estimation = "REML",
  formula = c(
    paste(deparse(formula(pop_model_b1)), collapse = " "),
    paste(deparse(formula(pop_model_b3)), collapse = " ")
  ),
  observations = c(
    nobs(pop_model_b1),
    nobs(pop_model_b3)
  ),
  site_years = n_distinct(pop_dat$site_year),
  blocks = n_distinct(pop_dat$site_year, pop_dat$block),
  main_plots = n_distinct(
    pop_dat$site_year,
    pop_dat$block,
    pop_dat$termination_method
  ),
  df_method = "Satterthwaite",
  status = c("Reference", "Provisional primary")
)

pop_model_info
```

    ## # A tibble: 2 × 14
    ##   response      units approach model_type distribution transformation estimation
    ##   <chr>         <chr> <chr>    <chr>      <chr>        <chr>          <chr>     
    ## 1 Final soybea… plan… B1       Linear mi… Gaussian     None           REML      
    ## 2 Final soybea… plan… B3       Linear mi… Gaussian     None           REML      
    ## # ℹ 7 more variables: formula <chr>, observations <int>, site_years <int>,
    ## #   blocks <int>, main_plots <int>, df_method <chr>, status <chr>

# Model diagnostics

Models B1 and B3 produce numerically equivalent fitted values and
residuals. Residual diagnostics are therefore presented for Model B3,
while convergence and singularity are assessed for both models.

Both models estimated the block-level random-effect variance at zero.

``` r
# Residuals versus fitted values
plot(pop_model_b3)
```

![](soybean_population_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
# Normal Q-Q plot
qqnorm(residuals(pop_model_b3))
qqline(residuals(pop_model_b3), col = "red")
```

![](soybean_population_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
# Numerical residual diagnostics
pop_normality <- check_normality(pop_model_b3)
pop_heteroscedasticity <- check_heteroscedasticity(pop_model_b3)
pop_outliers <- check_outliers(pop_model_b3)

pop_normality
```

    ## Warning: Non-normality of residuals detected (p = 0.035).

``` r
pop_heteroscedasticity
```

    ## Warning: Heteroscedasticity (non-constant error variance) detected (p < .001).

``` r
pop_outliers
```

    ## OK: No outliers detected.
    ## - Based on the following method and threshold: cook (0.5).
    ## - For variable: (Whole model)

``` r
# Diagnostic summary
pop_diagnostics <- tibble(
  approach = c("B1", "B3"),
  converged = c(
    as.logical(check_convergence(pop_model_b1)),
    as.logical(check_convergence(pop_model_b3))
  ),
  singular = c(
    lme4::isSingular(pop_model_b1),
    lme4::isSingular(pop_model_b3)
  ),
  normality_p = as.numeric(pop_normality),
  heteroscedasticity_p = as.numeric(pop_heteroscedasticity)
)

pop_diagnostics
```

    ## # A tibble: 2 × 5
    ##   approach converged singular normality_p heteroscedasticity_p
    ##   <chr>    <lgl>     <lgl>          <dbl>                <dbl>
    ## 1 B1       TRUE      TRUE          0.0345                    0
    ## 2 B3       TRUE      TRUE          0.0345                    0

## Investigate residual variance

``` r
pop_diag <- pop_dat |>
  mutate(
    fitted = fitted(pop_model_b3),
    residual = residuals(pop_model_b3)
  )

# Residual SD by site-year
pop_resid_site <- pop_diag |>
  group_by(site_year) |>
  summarise(
    n = n(),
    residual_sd = sd(residual),
    .groups = "drop"
  )

# Residual SD by weed management
pop_resid_treatment <- pop_diag |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    residual_sd = sd(residual),
    .groups = "drop"
  )

# Display results
pop_resid_site
```

    ## # A tibble: 3 × 3
    ##   site_year     n residual_sd
    ##   <fct>     <int>       <dbl>
    ## 1 O2E_2024     20      48350.
    ## 2 O2W_2024     20      28903.
    ## 3 V_2023       20      30415.

``` r
pop_resid_treatment
```

    ## # A tibble: 5 × 3
    ##   weed_management     n residual_sd
    ##   <fct>           <int>       <dbl>
    ## 1 RNO                12      35715.
    ## 2 RIM                12      47691.
    ## 3 RIC                12      37859.
    ## 4 TIM                12      30200.
    ## 5 TIC                12      34399.

# Variance components and model fit

Variance percentages describe the contribution of the random intercepts
and residual variance, excluding fixed-effect variance.

Marginal R² describes the proportion of variance explained by fixed
effects, whereas conditional R² describes the proportion explained by
fixed and random effects combined.

``` r
# Variance components
pop_var_b1 <- as.data.frame(VarCorr(pop_model_b1)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

pop_var_b3 <- as.data.frame(VarCorr(pop_model_b3)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

pop_var <- bind_rows(
  B1 = pop_var_b1,
  B3 = pop_var_b3,
  .id = "approach"
)

pop_var
```

    ##   approach                                grp        var1 var2       vcov
    ## 1       B1 site_year:block:termination_method (Intercept) <NA>  711986452
    ## 2       B1                    site_year:block (Intercept) <NA>          0
    ## 3       B1                           Residual        <NA> <NA> 2112904510
    ## 4       B3 site_year:block:termination_method (Intercept) <NA>  711986452
    ## 5       B3                    site_year:block (Intercept) <NA>          0
    ## 6       B3                           Residual        <NA> <NA> 2112904510
    ##      sdcor variance_pct
    ## 1 26683.07     25.20403
    ## 2     0.00      0.00000
    ## 3 45966.34     74.79597
    ## 4 26683.07     25.20403
    ## 5     0.00      0.00000
    ## 6 45966.34     74.79597

``` r
# Marginal and conditional R-squared
# Retain zero-valued random-effect variance estimates
pop_r2_b1 <- r2_nakagawa(pop_model_b1, tolerance = 0)
pop_r2_b3 <- r2_nakagawa(pop_model_b3, tolerance = 0)

pop_fit <- tibble(
  approach = c("B1", "B3"),
  marginal_r2 = c(
    pop_r2_b1$R2_marginal,
    pop_r2_b3$R2_marginal
  ),
  conditional_r2 = c(
    pop_r2_b1$R2_conditional,
    pop_r2_b3$R2_conditional
  )
)

pop_fit
```

    ## # A tibble: 2 × 3
    ##   approach marginal_r2 conditional_r2
    ##   <chr>          <dbl>          <dbl>
    ## 1 B1             0.519          0.640
    ## 2 B3             0.519          0.640

# Fixed-effect tests (ANOVA)

Type III fixed-effect tests are conducted using Satterthwaite’s
approximation for denominator degrees of freedom. Models B1 and B3
evaluate different hypotheses within the same estimable treatment-mean
space.

``` r
# Model B1
pop_anova_b1 <- anova(
  pop_model_b1,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  rownames_to_column("effect")

# Model B3
pop_anova_b3 <- anova(
  pop_model_b3,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  rownames_to_column("effect")
```

    ## Missing cells for: termination_methodT:supplemental_weed_managementNO, termination_methodT:supplemental_weed_managementNO:site_yearO2E_2024, termination_methodT:supplemental_weed_managementNO:site_yearO2W_2024, termination_methodT:supplemental_weed_managementNO:site_yearV_2023.  
    ## Interpret type III hypotheses with care.

``` r
# Combine ANOVA results
pop_anova <- bind_rows(
  B1 = pop_anova_b1,
  B3 = pop_anova_b3,
  .id = "approach"
)

pop_anova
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
    ##         Sum Sq     Mean Sq NumDF    DenDF     F value        Pr(>F)
    ## 1   4489533360  1122383340     4 31.41592  0.53120401 0.71367628360
    ## 2  78937042063 39468521031     2 16.22271 18.67974669 0.00006180740
    ## 3  17396479624  2174559953     8 31.41592  1.02918042 0.43540924267
    ## 4   1183706966  1183706966     1 21.79179  0.56022738 0.46217122521
    ## 5   2470018212  1235009106     2 26.29473  0.58450777 0.56445907373
    ## 6  76183895931 38091947966     2 17.89338 18.02823922 0.00005150741
    ## 7   1098815899  1098815899     1 26.29473  0.52004996 0.47718381759
    ## 8   6527806706  3263903353     2 21.79179  1.54474721 0.23583896136
    ## 9   6005664018  1501416004     4 26.29473  0.71059340 0.59202636660
    ## 10   184780462    92390231     2 26.29473  0.04372665 0.95728503127

# Estimated marginal means

Overall treatment means are averaged equally across site-years. Only the
five observed treatment combinations are retained from Model B3, and
their order is aligned with Model B1.

## Overall treatment means

``` r
# Model B1
pop_means_b1 <- emmeans(
  pop_model_b1,
  ~ weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
pop_means_b3_all <- emmeans(
  pop_model_b3,
  ~ termination_method * supplemental_weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Select and order observed treatments
b3_grid <- as.data.frame(pop_means_b3_all)

b3_treatments <- paste0(
  b3_grid$termination_method,
  b3_grid$supplemental_weed_management
)

pop_means_b3 <- pop_means_b3_all[
  match(treatment_levels, b3_treatments)
]

pop_means_b1
```

    ##  weed_management emmean    SE   df lower.CL upper.CL
    ##  RNO             552275 15300 40.6   521279   583271
    ##  RIM             544073 15300 40.6   513077   575068
    ##  RIC             547900 15300 40.6   516904   578896
    ##  TIM             547354 15300 40.6   516358   578349
    ##  TIC             570319 15300 40.6   539323   601315
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
pop_means_b3
```

    ##  termination_method supplemental_weed_management emmean    SE   df lower.CL
    ##  R                  NO                           552275 15300 40.6   521279
    ##  R                  IM                           544073 15300 40.6   513077
    ##  R                  IC                           547900 15300 40.6   516904
    ##  T                  IM                           547354 15300 40.6   516358
    ##  T                  IC                           570319 15300 40.6   539323
    ##  upper.CL
    ##    583271
    ##    575068
    ##    578896
    ##    578349
    ##    601315
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Treatment means within site-years

``` r
# Model B1
pop_means_interaction_b1 <- emmeans(
  pop_model_b1,
  ~ weed_management | site_year
)

# Model B3
pop_means_interaction_b3_all <- emmeans(
  pop_model_b3,
  ~ termination_method * supplemental_weed_management | site_year
)

# Identify treatment and site-year combinations
b1_grid <- as.data.frame(pop_means_interaction_b1)
b3_interaction_grid <- as.data.frame(pop_means_interaction_b3_all)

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
pop_means_interaction_b3 <- pop_means_interaction_b3_all[
  match(b1_keys, b3_keys)
]

pop_means_interaction_b1
```

    ## site_year = O2E_2024:
    ##  weed_management emmean    SE   df lower.CL upper.CL
    ##  RNO             628281 26600 40.6   574594   681967
    ##  RIM             597113 26600 40.6   543426   650799
    ##  RIC             590551 26600 40.6   536865   644238
    ##  TIM             562664 26600 40.6   508978   616350
    ##  TIC             579068 26600 40.6   525382   632755
    ## 
    ## site_year = O2W_2024:
    ##  weed_management emmean    SE   df lower.CL upper.CL
    ##  RNO             582349 26600 40.6   528663   636036
    ##  RIM             564304 26600 40.6   510618   617991
    ##  RIC             592192 26600 40.6   538505   645878
    ##  TIM             570866 26600 40.6   517180   624553
    ##  TIC             606955 26600 40.6   553269   660642
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean    SE   df lower.CL upper.CL
    ##  RNO             446194 26600 40.6   392508   499881
    ##  RIM             470800 26600 40.6   417114   524487
    ##  RIC             460958 26600 40.6   407272   514644
    ##  TIM             508530 26600 40.6   454844   562217
    ##  TIC             524934 26600 40.6   471248   578621
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
summary(pop_means_interaction_b3, by = "site_year")
```

    ## site_year = O2E_2024:
    ##  termination_method supplemental_weed_management emmean    SE   df lower.CL
    ##  R                  NO                           628281 26600 40.6   574594
    ##  R                  IM                           597113 26600 40.6   543426
    ##  R                  IC                           590551 26600 40.6   536865
    ##  T                  IM                           562664 26600 40.6   508978
    ##  T                  IC                           579068 26600 40.6   525382
    ##  upper.CL
    ##    681967
    ##    650799
    ##    644238
    ##    616350
    ##    632755
    ## 
    ## site_year = O2W_2024:
    ##  termination_method supplemental_weed_management emmean    SE   df lower.CL
    ##  R                  NO                           582349 26600 40.6   528663
    ##  R                  IM                           564304 26600 40.6   510618
    ##  R                  IC                           592192 26600 40.6   538505
    ##  T                  IM                           570866 26600 40.6   517180
    ##  T                  IC                           606955 26600 40.6   553269
    ##  upper.CL
    ##    636036
    ##    617991
    ##    645878
    ##    624553
    ##    660642
    ## 
    ## site_year = V_2023:
    ##  termination_method supplemental_weed_management emmean    SE   df lower.CL
    ##  R                  NO                           446194 26600 40.6   392508
    ##  R                  IM                           470800 26600 40.6   417114
    ##  R                  IC                           460958 26600 40.6   407272
    ##  T                  IM                           508530 26600 40.6   454844
    ##  T                  IC                           524934 26600 40.6   471248
    ##  upper.CL
    ##    499881
    ##    524487
    ##    514644
    ##    562217
    ##    578621
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Overall site-year means

Site-year means are calculated by weighting the five observed management
treatments equally.

``` r
# Model B1
pop_means_site_b1 <- emmeans(
  pop_model_b1,
  ~ site_year,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
pop_means_site_b3 <- contrast(
  pop_means_interaction_b3,
  method = list(
    "Equal treatment weights" = rep(1/5, 5)
  ),
  by = "site_year"
)

pop_means_site_b1
```

    ##  site_year emmean    SE   df lower.CL upper.CL
    ##  O2E_2024  591535 14100 16.2   561724   621347
    ##  O2W_2024  583333 14100 16.2   553522   613145
    ##  V_2023    482284 14100 16.2   452472   512095
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
summary(pop_means_site_b3, infer = c(TRUE, FALSE))
```

    ## site_year = O2E_2024:
    ##  contrast                estimate    SE   df lower.CL upper.CL
    ##  Equal treatment weights   591535 14100 16.2   561724   621347
    ## 
    ## site_year = O2W_2024:
    ##  contrast                estimate    SE   df lower.CL upper.CL
    ##  Equal treatment weights   583333 14100 16.2   553522   613145
    ## 
    ## site_year = V_2023:
    ##  contrast                estimate    SE   df lower.CL upper.CL
    ##  Equal treatment weights   482284 14100 16.2   452472   512095
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Termination method means

Termination method means are calculated by equally weighting the two
shared supplemental weed management categories (IM and IC), with
site-years weighted equally.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
pop_means_term_b3 <- contrast(
  pop_means_b3,
  method = list(
    "Rolled" = c(0, 1/2, 1/2, 0, 0),
    "Tilled" = c(0, 0, 0, 1/2, 1/2)
  ),
  adjust = "none"
)

confint(pop_means_term_b3)
```

    ##  contrast estimate    SE   df lower.CL upper.CL
    ##  Rolled     545986 12100 21.8   520796   571176
    ##  Tilled     558836 12100 21.8   533646   584026
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

## Supplemental weed management means

Supplemental weed management means are presented within rolled systems,
the only termination method containing all three management tactics.

``` r
pop_means_supp_b3 <- emmeans(
  pop_model_b3,
  ~ supplemental_weed_management,
  at = list(termination_method = "R"),
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
pop_means_supp_b3
```

    ##  supplemental_weed_management emmean    SE   df lower.CL upper.CL
    ##  IC                           547900 15300 40.6   516904   578896
    ##  IM                           544073 15300 40.6   513077   575068
    ##  NO                           552275 15300 40.6   521279   583271
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

# Pairwise comparisons

Overall treatment comparisons are retained for descriptive and
exploratory purposes. Site-year comparisons follow Fisher’s LSD approach
because the overall site-year effect was significant.

``` r
# Overall treatment comparisons
pop_pairs_b1 <- pairs(
  pop_means_b1,
  adjust = "none"
)

pop_pairs_b3 <- pairs(
  pop_means_b3,
  adjust = "none"
)

# Overall site-year comparisons
pop_pairs_site_b1 <- pairs(
  pop_means_site_b1,
  adjust = "none"
)

pop_pairs_site_b3 <- pairs(
  pop_means_site_b3,
  by = NULL,
  adjust = "none"
)

# Display results
pop_pairs_b1
```

    ##  contrast  estimate    SE   df t.ratio p.value
    ##  RNO - RIM     8202 18800 26.3   0.437  0.6656
    ##  RNO - RIC     4374 18800 26.3   0.233  0.8175
    ##  RNO - TIM     4921 21700 40.6   0.227  0.8217
    ##  RNO - TIC   -18045 21700 40.6  -0.832  0.4105
    ##  RIM - RIC    -3828 18800 26.3  -0.204  0.8399
    ##  RIM - TIM    -3281 21700 40.6  -0.151  0.8806
    ##  RIM - TIC   -26247 21700 40.6  -1.210  0.2334
    ##  RIC - TIM      547 21700 40.6   0.025  0.9800
    ##  RIC - TIC   -22419 21700 40.6  -1.033  0.3076
    ##  TIM - TIC   -22966 18800 26.3  -1.224  0.2319
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
pop_pairs_b3
```

    ##  contrast    estimate    SE   df t.ratio p.value
    ##  R NO - R IM     8202 18800 26.3   0.437  0.6656
    ##  R NO - R IC     4374 18800 26.3   0.233  0.8175
    ##  R NO - T IM     4921 21700 40.6   0.227  0.8217
    ##  R NO - T IC   -18045 21700 40.6  -0.832  0.4105
    ##  R IM - R IC    -3828 18800 26.3  -0.204  0.8399
    ##  R IM - T IM    -3281 21700 40.6  -0.151  0.8806
    ##  R IM - T IC   -26247 21700 40.6  -1.210  0.2334
    ##  R IC - T IM      547 21700 40.6   0.025  0.9800
    ##  R IC - T IC   -22419 21700 40.6  -1.033  0.3076
    ##  T IM - T IC   -22966 18800 26.3  -1.224  0.2319
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite

``` r
pop_pairs_site_b1
```

    ##  contrast            estimate    SE   df t.ratio p.value
    ##  O2E_2024 - O2W_2024     8202 19900 16.2   0.412  0.6858
    ##  O2E_2024 - V_2023     109252 19900 16.2   5.487  <.0001
    ##  O2W_2024 - V_2023     101050 19900 16.2   5.075  0.0001
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite

``` r
pop_pairs_site_b3
```

    ##  contrast                                                            estimate
    ##  Equal treatment weights O2E_2024 - Equal treatment weights O2W_2024     8202
    ##  Equal treatment weights O2E_2024 - Equal treatment weights V_2023     109252
    ##  Equal treatment weights O2W_2024 - Equal treatment weights V_2023     101050
    ##     SE   df t.ratio p.value
    ##  19900 16.2   0.412  0.6858
    ##  19900 16.2   5.487  <.0001
    ##  19900 16.2   5.075  0.0001
    ## 
    ## Degrees-of-freedom method: satterthwaite

## Specific contrasts

Termination methods are compared using both shared management tactics
and all observed treatments. Within-system contrasts address the
original hypotheses regarding supplemental weed management.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
pop_contrast_weights <- list(
  "Tilled - Rolled (shared tactics)" = c(0, -1/2, -1/2, 1/2, 1/2),
  "Tilled - Rolled (all treatments)" = c(-1/3, -1/3, -1/3, 1/2, 1/2),
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0)
)

# Model B1
pop_contrasts_b1 <- contrast(
  pop_means_b1,
  method = pop_contrast_weights,
  adjust = "none"
)

# Model B3
pop_contrasts_b3 <- contrast(
  pop_means_b3,
  method = pop_contrast_weights,
  adjust = "none"
)

# Combine results with confidence intervals and hypothesis tests
pop_contrasts <- bind_rows(
  B1 = as.data.frame(
    summary(pop_contrasts_b1, infer = c(TRUE, TRUE))
  ),
  B3 = as.data.frame(
    summary(pop_contrasts_b3, infer = c(TRUE, TRUE))
  ),
  .id = "approach"
)

pop_contrasts
```

    ##  approach contrast                          estimate       SE    df  lower.CL
    ##  B1       Tilled - Rolled (shared tactics) 12849.956 17167.99 21.79 -22774.00
    ##  B1       Tilled - Rolled (all treatments) 10753.864 16290.91 17.74 -23507.45
    ##  B1       TIC - TIM                        22965.879 18765.68 26.29 -15586.50
    ##  B1       RIM - RNO                        -8202.100 18765.68 26.29 -46754.48
    ##  B1       RIC - RNO                        -4374.453 18765.68 26.29 -42926.83
    ##  B3       Tilled - Rolled (shared tactics) 12849.956 17167.99 21.79 -22774.00
    ##  B3       Tilled - Rolled (all treatments) 10753.864 16290.91 17.74 -23507.45
    ##  B3       TIC - TIM                        22965.879 18765.68 26.29 -15586.50
    ##  B3       RIM - RNO                        -8202.100 18765.68 26.29 -46754.48
    ##  B3       RIC - RNO                        -4374.453 18765.68 26.29 -42926.83
    ##  upper.CL t.ratio p.value
    ##  48473.92   0.748  0.4622
    ##  45015.18   0.660  0.5177
    ##  61518.25   1.224  0.2319
    ##  30350.28  -0.437  0.6656
    ##  34177.92  -0.233  0.8175
    ##  48473.92   0.748  0.4622
    ##  45015.18   0.660  0.5177
    ##  61518.26   1.224  0.2319
    ##  30350.28  -0.437  0.6656
    ##  34177.92  -0.233  0.8175
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

# Additional joint tests (Model B3)

Joint tests evaluate explicitly defined hypotheses using the existing
Model B3 estimated marginal means. Overall management compares the five
observed treatment combinations with site-years weighted equally.

The management-by-site-year joint test evaluates whether those treatment
differences vary among site-years. The site-year joint test weights the
five observed treatments equally. No models are refitted.

``` r
# Overall weed management: four independent treatment contrasts
pop_management_contrasts_b3 <- contrast(
  pop_means_b3,
  method = "consec",
  adjust = "none"
)

pop_management_test_b3 <- test(
  pop_management_contrasts_b3,
  joint = TRUE
)

# Overall site-year: equal treatment weights
pop_site_contrasts_b3 <- contrast(
  pop_means_site_b3,
  method = "consec",
  by = NULL
)

pop_site_test_b3 <- test(
  pop_site_contrasts_b3,
  joint = TRUE
)

# Overall weed management by site-year
pop_management_by_site_b3 <- contrast(
  pop_means_interaction_b3,
  method = "consec",
  by = "site_year",
  adjust = "none"
)

pop_management_interaction_b3 <- contrast(
  pop_management_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

pop_management_interaction_test_b3 <- test(
  pop_management_interaction_b3,
  joint = TRUE,
  by = NULL
)

# Combine the three B3 joint tests
pop_joint_tests_b3 <- bind_rows(
  "Overall weed management" =
    as.data.frame(pop_management_test_b3),
  "Site-year (equal treatment weights)" =
    as.data.frame(pop_site_test_b3),
  "Overall management × site-year" =
    as.data.frame(pop_management_interaction_test_b3),
  .id = "effect"
)

# Verify expected numerator degrees of freedom
stopifnot(all(pop_joint_tests_b3$df1 == c(4, 2, 8)))

pop_joint_tests_b3
```

    ##  effect                              df1   df2 F.ratio p.value
    ##  Overall weed management               4 26.29   0.531  0.7139
    ##  Site-year (equal treatment weights)   2 16.22  18.680  0.0001
    ##  Overall management × site-year        8 26.29   1.029  0.4395

# Raw means

Arithmetic means, standard deviations and descriptive standard errors
are calculated from observed subplot data.

``` r
# Overall site-year means
pop_raw_site <- pop_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(bean_population_plants_ha),
    sd = sd(bean_population_plants_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Overall treatment means
pop_raw <- pop_dat |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_population_plants_ha),
    sd = sd(bean_population_plants_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Treatment means within site-years
pop_raw_interaction <- pop_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_population_plants_ha),
    sd = sd(bean_population_plants_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Termination method means (shared tactics only)
pop_raw_term <- pop_dat |>
  filter(supplemental_weed_management %in% c("IM", "IC")) |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    mean = mean(bean_population_plants_ha),
    sd = sd(bean_population_plants_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Supplemental management means within rolled systems
pop_raw_supp <- pop_dat |>
  filter(termination_method == "R") |>
  group_by(supplemental_weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_population_plants_ha),
    sd = sd(bean_population_plants_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Display results
pop_raw_site
```

    ## # A tibble: 3 × 5
    ##   site_year     n    mean     sd     se
    ##   <fct>     <int>   <dbl>  <dbl>  <dbl>
    ## 1 O2E_2024     20 591535. 57962. 12961.
    ## 2 O2W_2024     20 583333. 47551. 10633.
    ## 3 V_2023       20 482283. 51995. 11626.

``` r
pop_raw
```

    ## # A tibble: 5 × 5
    ##   weed_management     n    mean     sd     se
    ##   <fct>           <int>   <dbl>  <dbl>  <dbl>
    ## 1 RNO                12 552275. 89570. 25856.
    ## 2 RIM                12 544073. 81113. 23415.
    ## 3 RIC                12 547900. 78964. 22795.
    ## 4 TIM                12 547353. 53120. 15335.
    ## 5 TIC                12 570319. 60880. 17575.

``` r
pop_raw_interaction
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n    mean     sd     se
    ##    <fct>     <fct>           <int>   <dbl>  <dbl>  <dbl>
    ##  1 O2E_2024  RNO                 4 628281. 52596. 26298.
    ##  2 O2E_2024  RIM                 4 597113. 94785. 47393.
    ##  3 O2E_2024  RIC                 4 590551. 39733. 19866.
    ##  4 O2E_2024  TIM                 4 562664. 35285. 17642.
    ##  5 O2E_2024  TIC                 4 579068. 59509. 29755.
    ##  6 O2W_2024  RNO                 4 582349. 50366. 25183.
    ##  7 O2W_2024  RIM                 4 564304. 45461. 22730.
    ##  8 O2W_2024  RIC                 4 592192. 12421.  6211.
    ##  9 O2W_2024  TIM                 4 570866. 56952. 28476.
    ## 10 O2W_2024  TIC                 4 606955. 69132. 34566.
    ## 11 V_2023    RNO                 4 446194. 14175.  7087.
    ## 12 V_2023    RIM                 4 470801. 40227. 20113.
    ## 13 V_2023    RIC                 4 460958. 77523. 38762.
    ## 14 V_2023    TIM                 4 508530. 52902. 26451.
    ## 15 V_2023    TIC                 4 524934. 25129. 12565.

``` r
pop_raw_term
```

    ## # A tibble: 2 × 5
    ##   termination_method     n    mean     sd     se
    ##   <fct>              <int>   <dbl>  <dbl>  <dbl>
    ## 1 R                     24 545986. 78311. 15985.
    ## 2 T                     24 558836. 57094. 11654.

``` r
pop_raw_supp
```

    ## # A tibble: 3 × 5
    ##   supplemental_weed_management     n    mean     sd     se
    ##   <fct>                        <int>   <dbl>  <dbl>  <dbl>
    ## 1 IC                              12 547900. 78964. 22795.
    ## 2 IM                              12 544073. 81113. 23415.
    ## 3 NO                              12 552275. 89570. 25856.

# Compact letter displays

Letters are based on unadjusted model-based pairwise comparisons using
Model B3 at alpha = 0.05.

Shared letters indicate that no significant difference was detected,
rather than statistical equivalence.

Letters are assigned only to site-year means because the overall
management and termination effects and their interactions were not
significant.

``` r
# Overall site-year
pop_cld_site <- multcomp::cld(
  pop_means_site_b3,
  by = NULL,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
) |>
  as_tibble() |>
  mutate(.group = str_trim(.group))

pop_cld_site
```

    ## # A tibble: 3 × 8
    ##   contrast               site_year estimate     SE    df t.ratio  p.value .group
    ##   <fct>                  <fct>        <dbl>  <dbl> <dbl>   <dbl>    <dbl> <chr> 
    ## 1 Equal treatment weigh… O2E_2024   591535. 14078.  16.2    42.0 5.48e-18 a     
    ## 2 Equal treatment weigh… O2W_2024   583333. 14078.  16.2    41.4 6.86e-18 a     
    ## 3 Equal treatment weigh… V_2023     482283. 14078.  16.2    34.3 1.45e-16 b

# Compare raw and model-based means

Observed arithmetic means and descriptive standard errors are presented
alongside Model B3 estimated marginal means, model-based standard errors
and 95% confidence intervals.

Compact letter displays are presented for site-year only. Termination
method means are restricted to shared management tactics. Supplemental
weed management means are restricted to rolled systems.

``` r
# Overall site-year means
pop_site_year <- pop_raw_site |>
  left_join(
    as.data.frame(confint(pop_means_site_b3)),
    by = "site_year"
  ) |>
  left_join(
    pop_cld_site |>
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
pop_management <- pop_raw |>
  left_join(
    as.data.frame(confint(pop_means_b3)) |>
      mutate(
        weed_management = factor(
          paste0(
            termination_method,
            supplemental_weed_management
          ),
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
pop_interaction <- pop_raw_interaction |>
  left_join(
    as.data.frame(
      confint(pop_means_interaction_b3, by = "site_year")
    ) |>
      mutate(
        weed_management = factor(
          paste0(
            termination_method,
            supplemental_weed_management
          ),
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
pop_termination <- pop_raw_term |>
  mutate(
    termination_method = recode(
      as.character(termination_method),
      R = "Rolled",
      T = "Tilled"
    )
  ) |>
  left_join(
    as.data.frame(confint(pop_means_term_b3)),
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
pop_supplemental <- pop_raw_supp |>
  left_join(
    as.data.frame(confint(pop_means_supp_b3)),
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
pop_site_year
```

    ## # A tibble: 3 × 12
    ##   site_year     n raw_mean raw_sd raw_se contrast      model_mean model_se    df
    ##   <fct>     <int>    <dbl>  <dbl>  <dbl> <fct>              <dbl>    <dbl> <dbl>
    ## 1 O2E_2024     20  591535. 57962. 12961. Equal treatm…    591535.   14078.  16.2
    ## 2 O2W_2024     20  583333. 47551. 10633. Equal treatm…    583333.   14078.  16.2
    ## 3 V_2023       20  482283. 51995. 11626. Equal treatm…    482283.   14078.  16.2
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
pop_management
```

    ## # A tibble: 5 × 12
    ##   weed_management     n raw_mean raw_sd raw_se termination_method
    ##   <fct>           <int>    <dbl>  <dbl>  <dbl> <fct>             
    ## 1 RNO                12  552275. 89570. 25856. R                 
    ## 2 RIM                12  544073. 81113. 23415. R                 
    ## 3 RIC                12  547900. 78964. 22795. R                 
    ## 4 TIM                12  547353. 53120. 15335. T                 
    ## 5 TIC                12  570319. 60880. 17575. T                 
    ## # ℹ 6 more variables: supplemental_weed_management <fct>, model_mean <dbl>,
    ## #   model_se <dbl>, df <dbl>, lower_ci <dbl>, upper_ci <dbl>

``` r
pop_interaction
```

    ## # A tibble: 15 × 13
    ##    site_year weed_management     n raw_mean raw_sd raw_se termination_method
    ##    <fct>     <fct>           <int>    <dbl>  <dbl>  <dbl> <fct>             
    ##  1 O2E_2024  RNO                 4  628281. 52596. 26298. R                 
    ##  2 O2E_2024  RIM                 4  597113. 94785. 47393. R                 
    ##  3 O2E_2024  RIC                 4  590551. 39733. 19866. R                 
    ##  4 O2E_2024  TIM                 4  562664. 35285. 17642. T                 
    ##  5 O2E_2024  TIC                 4  579068. 59509. 29755. T                 
    ##  6 O2W_2024  RNO                 4  582349. 50366. 25183. R                 
    ##  7 O2W_2024  RIM                 4  564304. 45461. 22730. R                 
    ##  8 O2W_2024  RIC                 4  592192. 12421.  6211. R                 
    ##  9 O2W_2024  TIM                 4  570866. 56952. 28476. T                 
    ## 10 O2W_2024  TIC                 4  606955. 69132. 34566. T                 
    ## 11 V_2023    RNO                 4  446194. 14175.  7087. R                 
    ## 12 V_2023    RIM                 4  470801. 40227. 20113. R                 
    ## 13 V_2023    RIC                 4  460958. 77523. 38762. R                 
    ## 14 V_2023    TIM                 4  508530. 52902. 26451. T                 
    ## 15 V_2023    TIC                 4  524934. 25129. 12565. T                 
    ## # ℹ 6 more variables: supplemental_weed_management <fct>, model_mean <dbl>,
    ## #   model_se <dbl>, df <dbl>, lower_ci <dbl>, upper_ci <dbl>

``` r
pop_termination
```

    ## # A tibble: 2 × 10
    ##   termination_method     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <chr>              <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 Rolled                24  545986. 78311. 15985.    545986.   12140.  21.8
    ## 2 Tilled                24  558836. 57094. 11654.    558836.   12140.  21.8
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

``` r
pop_supplemental
```

    ## # A tibble: 3 × 10
    ##   supplemental_weed_man…¹     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <fct>                   <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 IC                         12  547900. 78964. 22795.    547900.   15343.  40.6
    ## 2 IM                         12  544073. 81113. 23415.    544073.   15343.  40.6
    ## 3 NO                         12  552275. 89570. 25856.    552275.   15343.  40.6
    ## # ℹ abbreviated name: ¹​supplemental_weed_management
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

# Figure

Bars show observed arithmetic means ± descriptive SE across the five
weed management treatments, pooled across site-years. Compact letter
displays are omitted because the overall weed management effect was not
significant.

``` r
pop_fig <- ggplot(
  pop_management,
  aes(
    x = weed_management,
    y = raw_mean,
    fill = weed_management
  )
) +
  geom_col() +
  geom_errorbar(
    aes(
      ymin = raw_mean - raw_se,
      ymax = raw_mean + raw_se
    ),
    width = 0.2
  ) +
  scale_fill_manual(
    values = treatment_colors,
    guide = "none"
  ) +
  scale_y_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Weed management",
    y = expression("Final soybean population (plants ha"^{-1}*")")
  )

pop_fig
```

![](soybean_population_analysis_files/figure-gfm/population-figure-1.png)<!-- -->

``` r
ggsave(
  filename = here("working", "soybean_population.png"),
  plot = pop_fig,
  width = 7,
  height = 5,
  dpi = 300,
  bg = "white"
)
```

# Export results

Model information, diagnostics, variance components, model fit,
fixed-effect tests, pairwise comparisons and specific contrasts are
exported for both model parameterizations.

Combined raw and model-based mean tables are presented using Model B3.

``` r
# Combine overall treatment comparisons
pop_pairs_all <- bind_rows(
  B1 = as.data.frame(pop_pairs_b1),
  B3 = as.data.frame(pop_pairs_b3),
  .id = "approach"
)

# Combine site-year comparisons
pop_pairs_site_all <- bind_rows(
  B1 = as.data.frame(pop_pairs_site_b1),
  B3 = as.data.frame(pop_pairs_site_b3),
  .id = "approach"
)

# Export results
writexl::write_xlsx(
  list(
    "Model information" = pop_model_info,
    "Diagnostics" = pop_diagnostics,
    "Residual SD by site-year" = pop_resid_site,
    "Residual SD by treatment" = pop_resid_treatment,
    "Variance components" = pop_var,
    "Model fit" = pop_fit,
    "ANOVA" = pop_anova,
    "Joint tests B3" = pop_joint_tests_b3,
    "Site-year means" = pop_site_year,
    "Management means" = pop_management,
    "Interaction means" = pop_interaction,
    "Termination means" = pop_termination,
    "Supplemental means" = pop_supplemental,
    "Treatment comparisons" = pop_pairs_all,
    "Site-year comparisons" = pop_pairs_site_all,
    "Specific contrasts" = pop_contrasts
  ),
  path = here("working", "soybean_population_results.xlsx")
)
```
