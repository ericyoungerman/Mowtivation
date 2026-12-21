In-row weed biomass analysis
================

- [Research question and experimental
  design](#research-question-and-experimental-design)
- [Setup](#setup)
- [Import data](#import-data)
- [Prepare data](#prepare-data)
- [Verify experimental design](#verify-experimental-design)
- [Explore response distribution](#explore-response-distribution)
- [Fit models using all
  observations](#fit-models-using-all-observations)
- [Assess full-data model stability](#assess-full-data-model-stability)
- [Two-site-year sensitivity
  analysis](#two-site-year-sensitivity-analysis)
  - [Fit reduced-data models](#fit-reduced-data-models)
  - [Reduced-data model diagnostics](#reduced-data-model-diagnostics)
  - [Assess reduced-data estimates](#assess-reduced-data-estimates)
  - [Reduced-data B1 and B3
    parameterizations](#reduced-data-b1-and-b3-parameterizations)
- [Small-positive-value sensitivity
  analysis](#small-positive-value-sensitivity-analysis)
  - [Fit sensitivity models](#fit-sensitivity-models)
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
  - [Supplemental management means within rolled
    systems](#supplemental-management-means-within-rolled-systems)
- [Pairwise comparisons and specific
  contrasts](#pairwise-comparisons-and-specific-contrasts)
  - [Pairwise comparisons](#pairwise-comparisons)
  - [Specific contrasts](#specific-contrasts)
- [Additional joint tests (Model B3)](#additional-joint-tests-model-b3)
- [Raw means](#raw-means)
  - [Full-data descriptive summaries](#full-data-descriptive-summaries)
  - [Reduced-data summaries](#reduced-data-summaries)
- [Compact letter displays](#compact-letter-displays)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Figure](#figure)
- [Export results](#export-results)

# Research question and experimental design

How do cereal rye termination method and supplemental weed management
affect In-row weed biomass, and do these effects vary among site-years?

The experiment was conducted as a split-plot randomized complete block
design with three site-years and four blocks per site-year. Cereal rye
termination method was assigned to main plots, and supplemental weed
management was assigned to subplots.

Each rolled main plot contained three subplots, and each tilled main
plot contained two subplots. The five management treatments were equally
replicated across blocks and site-years, but the treatment structure was
not fully factorial because a tilled treatment without supplemental weed
management was not included.

In-row weed biomass was standardized to kg/ha based on the entire
sampled quadrat area. Each subplot contributes one observation.

The dataset contains zero biomass observations, including one
treatment-by-site-year combination for which all four observations are
zero.

Alternative analytical approaches are evaluated to determine whether
reliable inference is possible. All original observations are retained
for descriptive summaries regardless of the analytical approach
selected.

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

# Setup

``` r
# Packages
library(tidyverse)
library(here)
library(conflicted)
library(WrensBookshelf)
library(glmmTMB)
library(DHARMa)
library(car)
library(performance)
library(multcomp)
library(multcompView)
library(emmeans)

# Function preferences
conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::select)
conflicts_prefer(dplyr::recode)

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
inrow_dat <- dat |>
  select(
    inrow_weed_biomass_kg_ha,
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

glimpse(inrow_dat)
```

    ## Rows: 60
    ## Columns: 8
    ## $ inrow_weed_biomass_kg_ha     <dbl> 380.0, 619.5, 19.0, 13.2, 9.9, 127.9, 28.…
    ## $ weed_management              <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, T…
    ## $ site_year                    <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V…
    ## $ block                        <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,…
    ## $ plot                         <int> 101, 102, 103, 104, 105, 201, 202, 203, 2…
    ## $ id                           <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_20…
    ## $ termination_method           <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R,…
    ## $ supplemental_weed_management <fct> IM, IC, IM, NO, IC, IC, NO, IM, IC, IM, I…

``` r
levels(inrow_dat$weed_management)
```

    ## [1] "RNO" "RIM" "RIC" "TIM" "TIC"

``` r
levels(inrow_dat$termination_method)
```

    ## [1] "R" "T"

``` r
levels(inrow_dat$supplemental_weed_management)
```

    ## [1] "IC" "IM" "NO"

# Verify experimental design

``` r
# Verify main-plot structure
inrow_dat |>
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
inrow_dat |>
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
inrow_dat |>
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
  inrow_dat$termination_method,
  inrow_dat$supplemental_weed_management
)
```

    ##    
    ##     IC IM NO
    ##   R 12 12 12
    ##   T 12 12  0

``` r
# Check missing values
colSums(is.na(inrow_dat))
```

    ##     inrow_weed_biomass_kg_ha              weed_management 
    ##                            0                            0 
    ##                    site_year                        block 
    ##                            0                            0 
    ##                         plot                           id 
    ##                            0                            0 
    ##           termination_method supplemental_weed_management 
    ##                            0                            0

``` r
# Check duplicate subplot IDs
sum(duplicated(inrow_dat$id))
```

    ## [1] 0

``` r
# Check range of In-row weed biomass observations
summary(inrow_dat$inrow_weed_biomass_kg_ha)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    0.00    0.00   13.65  141.53  134.28 1308.50

``` r
# Check for negative and non-finite values
sum(inrow_dat$inrow_weed_biomass_kg_ha < 0)
```

    ## [1] 0

``` r
sum(!is.finite(inrow_dat$inrow_weed_biomass_kg_ha))
```

    ## [1] 0

# Explore response distribution

``` r
# Zero observations and variability by site-year
inrow_distribution_site <- inrow_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    n_zeros = sum(inrow_weed_biomass_kg_ha == 0),
    percent_zeros = 100 * n_zeros / n,
    mean = mean(inrow_weed_biomass_kg_ha),
    sd = sd(inrow_weed_biomass_kg_ha),
    .groups = "drop"
  )

# Zero observations within treatment and site-year
inrow_distribution_treatment <- inrow_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    n_zeros = sum(inrow_weed_biomass_kg_ha == 0),
    all_zero = all(inrow_weed_biomass_kg_ha == 0),
    mean = mean(inrow_weed_biomass_kg_ha),
    sd = sd(inrow_weed_biomass_kg_ha),
    .groups = "drop"
  )

inrow_distribution_site
```

    ## # A tibble: 3 × 6
    ##   site_year     n n_zeros percent_zeros  mean    sd
    ##   <fct>     <int>   <int>         <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20      11            55  16.2  52.1
    ## 2 O2W_2024     20       7            35  42.0  72.5
    ## 3 V_2023       20       0             0 366.  388.

``` r
inrow_distribution_treatment
```

    ## # A tibble: 15 × 7
    ##    site_year weed_management     n n_zeros all_zero    mean     sd
    ##    <fct>     <fct>           <int>   <int> <lgl>      <dbl>  <dbl>
    ##  1 O2E_2024  RNO                 4       4 TRUE       0       0   
    ##  2 O2E_2024  RIM                 4       3 FALSE      0.125   0.25
    ##  3 O2E_2024  RIC                 4       3 FALSE      0.55    1.1 
    ##  4 O2E_2024  TIM                 4       0 FALSE     16.8     9.98
    ##  5 O2E_2024  TIC                 4       1 FALSE     63.4   115.  
    ##  6 O2W_2024  RNO                 4       2 FALSE     30.3    50.8 
    ##  7 O2W_2024  RIM                 4       1 FALSE     65.0   123.  
    ##  8 O2W_2024  RIC                 4       3 FALSE     53.8   108.  
    ##  9 O2W_2024  TIM                 4       0 FALSE     49.0    35.1 
    ## 10 O2W_2024  TIC                 4       1 FALSE     11.7    21.9 
    ## 11 V_2023    RNO                 4       0 FALSE     24.2     8.20
    ## 12 V_2023    RIM                 4       0 FALSE    126.    107.  
    ## 13 V_2023    RIC                 4       0 FALSE    170.    126.  
    ## 14 V_2023    TIM                 4       0 FALSE    662.    342.  
    ## 15 V_2023    TIC                 4       0 FALSE    850.    311.

``` r
# Identify entirely zero treatment-by-site-year combinations
inrow_distribution_treatment |>
  filter(all_zero)
```

    ## # A tibble: 1 × 7
    ##   site_year weed_management     n n_zeros all_zero  mean    sd
    ##   <fct>     <fct>           <int>   <int> <lgl>    <dbl> <dbl>
    ## 1 O2E_2024  RNO                 4       4 TRUE         0     0

# Fit models using all observations

Tweedie mixed-effects models with common and site-year-specific
dispersion are initially evaluated using all 60 observed values.

Particular attention is given to the reliability of estimates and
standard errors for treatment-by-site-year combinations containing few
or no positive observations.

``` r
# Sum contrasts
contrasts(inrow_dat$weed_management) <- contr.sum(5)
contrasts(inrow_dat$site_year) <- contr.sum(3)

# Model B1: Common dispersion
inrow_model_full_common <- glmmTMB(
  inrow_weed_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ 1,
  data = inrow_dat
)

# Model B1: Site-year-specific dispersion
inrow_model_full_disp <- glmmTMB(
  inrow_weed_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ site_year,
  data = inrow_dat
)

summary(inrow_model_full_common)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## inrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 |  
    ##     site_year:block) + (1 | site_year:block:termination_method)
    ## Data: inrow_dat
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     525.5     565.3    -243.8     487.5        41 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance Std.Dev.
    ##  site_year:block                    (Intercept) 0.3629   0.6024  
    ##  site_year:block:termination_method (Intercept) 0.3327   0.5768  
    ## Number of obs: 60, groups:  
    ## site_year:block, 12; site_year:block:termination_method, 24
    ## 
    ## Dispersion parameter for tweedie family (): 5.28 
    ## 
    ## Conditional model:
    ##                              Estimate Std. Error z value Pr(>|z|)
    ## (Intercept)                    0.4693   905.6326   0.001    1.000
    ## weed_management1             -10.9107  3622.5301  -0.003    0.998
    ## weed_management2               1.4016   905.6327   0.002    0.999
    ## weed_management3               1.7791   905.6326   0.002    0.998
    ## weed_management4               3.9408   905.6326   0.004    0.997
    ## site_year1                    -7.1128  1811.2651  -0.004    0.997
    ## site_year2                     2.3991   905.6326   0.003    0.998
    ## weed_management1:site_year1  -19.2808  7245.0602  -0.003    0.998
    ## weed_management2:site_year1    3.1911  1811.2653   0.002    0.999
    ## weed_management3:site_year1    3.9298  1811.2652   0.002    0.998
    ## weed_management4:site_year1    5.6227  1811.2651   0.003    0.998
    ## weed_management1:site_year2   10.4394  3622.5301   0.003    0.998
    ## weed_management2:site_year2   -1.2669   905.6327  -0.001    0.999
    ## weed_management3:site_year2   -1.9258   905.6327  -0.002    0.998
    ## weed_management4:site_year2   -2.9562   905.6326  -0.003    0.997

``` r
summary(inrow_model_full_disp)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## inrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 |  
    ##     site_year:block) + (1 | site_year:block:termination_method)
    ## Dispersion:                                ~site_year
    ## Data: inrow_dat
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     521.5     565.5    -239.7     479.5        39 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance  Std.Dev. 
    ##  site_year:block                    (Intercept) 2.043e-01 4.519e-01
    ##  site_year:block:termination_method (Intercept) 1.639e-14 1.280e-07
    ## Number of obs: 60, groups:  
    ## site_year:block, 12; site_year:block:termination_method, 24
    ## 
    ## Conditional model:
    ##                               Estimate Std. Error z value Pr(>|z|)
    ## (Intercept)                    -0.1759  1256.4069   0.000    1.000
    ## weed_management1              -14.3010  5025.6276  -0.003    0.998
    ## weed_management2                2.3575  1256.4070   0.002    0.999
    ## weed_management3                2.7876  1256.4070   0.002    0.998
    ## weed_management4                4.5776  1256.4069   0.004    0.997
    ## site_year1                     -8.9590  2512.8138  -0.004    0.997
    ## site_year2                      3.5646  1256.4070   0.003    0.998
    ## weed_management1:site_year1   -26.2609 10051.2552  -0.003    0.998
    ## weed_management2:site_year1     4.7628  2512.8139   0.002    0.998
    ## weed_management3:site_year1     5.5285  2512.8139   0.002    0.998
    ## weed_management4:site_year1     7.4579  2512.8138   0.003    0.998
    ## weed_management1:site_year2    14.0264  5025.6276   0.003    0.998
    ## weed_management2:site_year2    -1.9128  1256.4070  -0.002    0.999
    ## weed_management3:site_year2    -2.5547  1256.4070  -0.002    0.998
    ## weed_management4:site_year2    -4.1162  1256.4070  -0.003    0.997
    ## 
    ## Dispersion model:
    ##             Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)   1.4732     0.2174   6.778 1.22e-11 ***
    ## site_year1    0.1954     0.2860   0.683  0.49441    
    ## site_year2    0.7053     0.2622   2.690  0.00715 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Assess full-data model stability

``` r
# Optimizer convergence
inrow_model_full_common$fit$convergence
```

    ## [1] 0

``` r
inrow_model_full_disp$fit$convergence
```

    ## [1] 0

``` r
# Positive-definite Hessian
inrow_model_full_common$sdr$pdHess
```

    ## [1] TRUE

``` r
inrow_model_full_disp$sdr$pdHess
```

    ## [1] TRUE

``` r
# Optimizer messages
inrow_model_full_common$fit$message
```

    ## [1] "relative convergence (4)"

``` r
inrow_model_full_disp$fit$message
```

    ## [1] "relative convergence (4)"

``` r
# Estimated marginal means on the link scale
inrow_means_full_common <- emmeans(
  inrow_model_full_common,
  ~ weed_management | site_year,
  component = "cond"
)

inrow_means_full_disp <- emmeans(
  inrow_model_full_disp,
  ~ weed_management | site_year,
  component = "cond"
)

summary(inrow_means_full_common, type = "link")
```

    ## site_year = O2E_2024:
    ##  weed_management  emmean       SE  df asymp.LCL asymp.UCL
    ##  RNO             -36.835 1.36e+04 Inf -2.67e+04  26588.27
    ##  RIM              -2.051 1.91e+00 Inf -5.79e+00      1.68
    ##  RIC              -0.935 1.51e+00 Inf -3.89e+00      2.02
    ##  TIM               2.920 6.85e-01 Inf  1.58e+00      4.26
    ##  TIC               3.683 6.65e-01 Inf  2.38e+00      4.99
    ## 
    ## site_year = O2W_2024:
    ##  weed_management  emmean       SE  df asymp.LCL asymp.UCL
    ##  RNO               2.397 8.18e-01 Inf  7.94e-01      4.00
    ##  RIM               3.003 7.99e-01 Inf  1.44e+00      4.57
    ##  RIC               2.722 8.47e-01 Inf  1.06e+00      4.38
    ##  TIM               3.853 6.09e-01 Inf  2.66e+00      5.05
    ##  TIC               2.367 7.89e-01 Inf  8.21e-01      3.91
    ## 
    ## site_year = V_2023:
    ##  weed_management  emmean       SE  df asymp.LCL asymp.UCL
    ##  RNO               3.114 6.68e-01 Inf  1.80e+00      4.42
    ##  RIM               4.661 5.58e-01 Inf  3.57e+00      5.75
    ##  RIC               4.958 5.43e-01 Inf  3.89e+00      6.02
    ##  TIM               6.457 4.79e-01 Inf  5.52e+00      7.39
    ##  TIC               6.725 4.71e-01 Inf  5.80e+00      7.65
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95

``` r
summary(inrow_means_full_disp, type = "link")
```

    ## site_year = O2E_2024:
    ##  weed_management  emmean       SE  df asymp.LCL asymp.UCL
    ##  RNO             -49.697 1.88e+04 Inf -36987.38  36887.99
    ##  RIM              -2.015 1.69e+00 Inf     -5.33      1.30
    ##  RIC              -0.819 1.39e+00 Inf     -3.55      1.91
    ##  TIM               2.901 7.12e-01 Inf      1.50      4.30
    ##  TIC               3.955 6.61e-01 Inf      2.66      5.25
    ## 
    ## site_year = O2W_2024:
    ##  weed_management  emmean       SE  df asymp.LCL asymp.UCL
    ##  RNO               3.114 9.26e-01 Inf      1.30      4.93
    ##  RIM               3.833 8.61e-01 Inf      2.15      5.52
    ##  RIC               3.622 9.00e-01 Inf      1.86      5.39
    ##  TIM               3.850 7.60e-01 Inf      2.36      5.34
    ##  TIC               2.524 9.72e-01 Inf      0.62      4.43
    ## 
    ## site_year = V_2023:
    ##  weed_management  emmean       SE  df asymp.LCL asymp.UCL
    ##  RNO               3.152 4.33e-01 Inf      2.30      4.00
    ##  RIM               4.726 3.61e-01 Inf      4.02      5.43
    ##  RIC               5.032 3.49e-01 Inf      4.35      5.72
    ##  TIM               6.455 3.03e-01 Inf      5.86      7.05
    ##  TIC               6.728 2.96e-01 Inf      6.15      7.31
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95

Both full-data models satisfied optimizer convergence and Hessian
checks. However, the all-zero RNO treatment in O2 East produced extreme
log-scale estimates and standard errors, indicating unstable inference
for hypotheses involving this treatment-by-site-year combination.

Consequently, the full-data factorial models were not retained for
conventional Wald-based inference.

# Two-site-year sensitivity analysis

An alternative analysis excludes O2 East, which contains an entirely
zero treatment-by-site-year combination. This retains the complete
treatment structure within the remaining two site-years without
modifying observed biomass values.

Because site-year exclusion is motivated by the observed response
distribution, inference is exploratory and restricted to Field V in 2023
and Field O2 West in 2024.

``` r
# Restrict the dataset to two site-years
inrow_dat_reduced <- inrow_dat |>
  filter(site_year != "O2E_2024") |>
  droplevels()

# Verify remaining observations
inrow_dat_reduced |>
  count(site_year, weed_management)
```

    ## # A tibble: 10 × 3
    ##    site_year weed_management     n
    ##    <fct>     <fct>           <int>
    ##  1 O2W_2024  RNO                 4
    ##  2 O2W_2024  RIM                 4
    ##  3 O2W_2024  RIC                 4
    ##  4 O2W_2024  TIM                 4
    ##  5 O2W_2024  TIC                 4
    ##  6 V_2023    RNO                 4
    ##  7 V_2023    RIM                 4
    ##  8 V_2023    RIC                 4
    ##  9 V_2023    TIM                 4
    ## 10 V_2023    TIC                 4

``` r
# Verify design
inrow_dat_reduced |>
  count(site_year, block, termination_method)
```

    ## # A tibble: 16 × 4
    ##    site_year block termination_method     n
    ##    <fct>     <fct> <fct>              <int>
    ##  1 O2W_2024  1     R                      3
    ##  2 O2W_2024  1     T                      2
    ##  3 O2W_2024  2     R                      3
    ##  4 O2W_2024  2     T                      2
    ##  5 O2W_2024  3     R                      3
    ##  6 O2W_2024  3     T                      2
    ##  7 O2W_2024  4     R                      3
    ##  8 O2W_2024  4     T                      2
    ##  9 V_2023    1     R                      3
    ## 10 V_2023    1     T                      2
    ## 11 V_2023    2     R                      3
    ## 12 V_2023    2     T                      2
    ## 13 V_2023    3     R                      3
    ## 14 V_2023    3     T                      2
    ## 15 V_2023    4     R                      3
    ## 16 V_2023    4     T                      2

``` r
nrow(inrow_dat_reduced)
```

    ## [1] 40

``` r
# Reset sum contrasts
contrasts(inrow_dat_reduced$weed_management) <- contr.sum(5)
contrasts(inrow_dat_reduced$site_year) <- contr.sum(2)
```

## Fit reduced-data models

``` r
# Model B1: Common dispersion
inrow_model_reduced_common <- glmmTMB(
  inrow_weed_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ 1,
  data = inrow_dat_reduced
)

# Model B1: Site-year-specific dispersion
inrow_model_reduced_disp <- glmmTMB(
  inrow_weed_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ site_year,
  data = inrow_dat_reduced
)

summary(inrow_model_reduced_common)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## inrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 |  
    ##     site_year:block) + (1 | site_year:block:termination_method)
    ## Data: inrow_dat_reduced
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     427.6     451.2    -199.8     399.6        26 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance Std.Dev.
    ##  site_year:block                    (Intercept) 0.3434   0.5860  
    ##  site_year:block:termination_method (Intercept) 0.5174   0.7193  
    ## Number of obs: 40, groups:  
    ## site_year:block, 8; site_year:block:termination_method, 16
    ## 
    ## Dispersion parameter for tweedie family (): 5.22 
    ## 
    ## Conditional model:
    ##                              Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                  3.965749   0.351224  11.291  < 2e-16 ***
    ## weed_management1            -1.298661   0.354587  -3.662  0.00025 ***
    ## weed_management2            -0.231477   0.317802  -0.728  0.46639    
    ## weed_management3            -0.228914   0.332132  -0.689  0.49068    
    ## weed_management4             1.191214   0.362550   3.286  0.00102 ** 
    ## site_year1                  -1.202603   0.342760  -3.509  0.00045 ***
    ## weed_management1:site_year1  0.773676   0.355031   2.179  0.02932 *  
    ## weed_management2:site_year1  0.301364   0.311829   0.966  0.33382    
    ## weed_management3:site_year1  0.009131   0.323364   0.028  0.97747    
    ## weed_management4:site_year1 -0.096930   0.353438  -0.274  0.78389    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
summary(inrow_model_reduced_disp)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## inrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 |  
    ##     site_year:block) + (1 | site_year:block:termination_method)
    ## Dispersion:                                ~site_year
    ## Data: inrow_dat_reduced
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     422.7     448.0    -196.4     392.7        25 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance  Std.Dev. 
    ##  site_year:block                    (Intercept) 1.875e-01 4.331e-01
    ##  site_year:block:termination_method (Intercept) 4.294e-09 6.553e-05
    ## Number of obs: 40, groups:  
    ## site_year:block, 8; site_year:block:termination_method, 16
    ## 
    ## Conditional model:
    ##                             Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                  4.31473    0.27603  15.631  < 2e-16 ***
    ## weed_management1            -1.16614    0.41240  -2.828 0.004689 ** 
    ## weed_management2            -0.01871    0.37928  -0.049 0.960652    
    ## weed_management3             0.02968    0.39046   0.076 0.939409    
    ## weed_management4             0.84244    0.37845   2.226 0.026012 *  
    ## site_year1                  -0.90442    0.27019  -3.347 0.000816 ***
    ## weed_management1:site_year1  0.89952    0.41334   2.176 0.029537 *  
    ## weed_management2:site_year1  0.47561    0.37651   1.263 0.206515    
    ## weed_management3:site_year1  0.21766    0.38713   0.562 0.573945    
    ## weed_management4:site_year1 -0.39459    0.37671  -1.047 0.294896    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Dispersion model:
    ##             Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)   1.3025     0.3148   4.137 3.52e-05 ***
    ## site_year1    0.8647     0.2901   2.981  0.00287 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
# Check convergence
inrow_model_reduced_common$fit$convergence
```

    ## [1] 0

``` r
inrow_model_reduced_disp$fit$convergence
```

    ## [1] 0

``` r
# Check Hessian
inrow_model_reduced_common$sdr$pdHess
```

    ## [1] TRUE

``` r
inrow_model_reduced_disp$sdr$pdHess
```

    ## [1] TRUE

``` r
# Compare dispersion structures
AIC(
  inrow_model_reduced_common,
  inrow_model_reduced_disp
)
```

    ##                            df      AIC
    ## inrow_model_reduced_common 14 427.5703
    ## inrow_model_reduced_disp   15 422.7010

## Reduced-data model diagnostics

``` r
# Likelihood ratio test for dispersion structure
anova(
  inrow_model_reduced_common,
  inrow_model_reduced_disp
)
```

    ## Data: inrow_dat_reduced
    ## Models:
    ## inrow_model_reduced_common: inrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 | , zi=~0, disp=~1
    ## inrow_model_reduced_common:     site_year:block) + (1 | site_year:block:termination_method), zi=~0, disp=~site_year
    ## inrow_model_reduced_disp: inrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 | , zi=~0, disp=~1
    ## inrow_model_reduced_disp:     site_year:block) + (1 | site_year:block:termination_method), zi=~0, disp=~site_year
    ##                            Df    AIC    BIC  logLik deviance  Chisq Chi Df
    ## inrow_model_reduced_common 14 427.57 451.21 -199.78   399.57              
    ## inrow_model_reduced_disp   15 422.70 448.03 -196.35   392.70 6.8693      1
    ##                            Pr(>Chisq)   
    ## inrow_model_reduced_common              
    ## inrow_model_reduced_disp     0.008769 **
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
# Simulate residuals
inrow_resid_reduced_common <- DHARMa::simulateResiduals(
  inrow_model_reduced_common,
  n = 1000,
  seed = 123
)

inrow_resid_reduced_disp <- DHARMa::simulateResiduals(
  inrow_model_reduced_disp,
  n = 1000,
  seed = 123
)

# Standard diagnostic plots
plot(inrow_resid_reduced_common)
```

![](inrow_weed_biomass_analysis_files/figure-gfm/reduced-model-diagnostics-1.png)<!-- -->

``` r
plot(inrow_resid_reduced_disp)
```

![](inrow_weed_biomass_analysis_files/figure-gfm/reduced-model-diagnostics-2.png)<!-- -->

``` r
# Zero-inflation tests
DHARMa::testZeroInflation(inrow_resid_reduced_common)
```

![](inrow_weed_biomass_analysis_files/figure-gfm/reduced-model-diagnostics-3.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 1.2219, p-value = 0.696
    ## alternative hypothesis: two.sided

``` r
DHARMa::testZeroInflation(inrow_resid_reduced_disp)
```

![](inrow_weed_biomass_analysis_files/figure-gfm/reduced-model-diagnostics-4.png)<!-- -->

    ## 
    ##  DHARMa zero-inflation test via comparison to expected zeros with
    ##  simulation under H0 = fitted model
    ## 
    ## data:  simulationOutput
    ## ratioObsSim = 0.98912, p-value = 1
    ## alternative hypothesis: two.sided

``` r
# Residuals by site-year
DHARMa::plotResiduals(
  inrow_resid_reduced_common,
  form = inrow_dat_reduced$site_year
)
```

![](inrow_weed_biomass_analysis_files/figure-gfm/reduced-model-diagnostics-5.png)<!-- -->

``` r
DHARMa::plotResiduals(
  inrow_resid_reduced_disp,
  form = inrow_dat_reduced$site_year
)
```

![](inrow_weed_biomass_analysis_files/figure-gfm/reduced-model-diagnostics-6.png)<!-- -->

``` r
# Residuals by weed management
DHARMa::plotResiduals(
  inrow_resid_reduced_common,
  form = inrow_dat_reduced$weed_management
)
```

![](inrow_weed_biomass_analysis_files/figure-gfm/reduced-model-diagnostics-7.png)<!-- -->

``` r
DHARMa::plotResiduals(
  inrow_resid_reduced_disp,
  form = inrow_dat_reduced$weed_management
)
```

![](inrow_weed_biomass_analysis_files/figure-gfm/reduced-model-diagnostics-8.png)<!-- -->

## Assess reduced-data estimates

``` r
# Estimated marginal means on the link scale
inrow_means_reduced_common <- emmeans(
  inrow_model_reduced_common,
  ~ weed_management | site_year
)

inrow_means_reduced_disp <- emmeans(
  inrow_model_reduced_disp,
  ~ weed_management | site_year
)

summary(inrow_means_reduced_common, type = "link")
```

    ## site_year = O2W_2024:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO               2.24 0.852 Inf     0.568      3.91
    ##  RIM               2.83 0.835 Inf     1.196      4.47
    ##  RIC               2.54 0.883 Inf     0.813      4.27
    ##  TIM               3.86 0.624 Inf     2.634      5.08
    ##  TIC               2.34 0.797 Inf     0.781      3.91
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO               3.10 0.679 Inf     1.764      4.43
    ##  RIM               4.64 0.579 Inf     3.501      5.77
    ##  RIC               4.93 0.567 Inf     3.820      6.04
    ##  TIM               6.46 0.511 Inf     5.456      7.46
    ##  TIC               6.72 0.505 Inf     5.735      7.71
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95

``` r
summary(inrow_means_reduced_disp, type = "link")
```

    ## site_year = O2W_2024:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO               3.14 0.948 Inf     1.285      5.00
    ##  RIM               3.87 0.883 Inf     2.136      5.60
    ##  RIC               3.66 0.921 Inf     1.853      5.46
    ##  TIM               3.86 0.792 Inf     2.307      5.41
    ##  TIC               2.52 1.000 Inf     0.565      4.48
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO               3.15 0.421 Inf     2.328      3.98
    ##  RIM               4.72 0.356 Inf     4.028      5.42
    ##  RIC               5.03 0.345 Inf     4.356      5.71
    ##  TIM               6.46 0.299 Inf     5.870      7.04
    ##  TIC               6.73 0.292 Inf     6.157      7.30
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95

## Reduced-data B1 and B3 parameterizations

``` r
# Retain site-year-specific dispersion for Model B1
inrow_model_b1 <- inrow_model_reduced_disp

# Sum contrasts for Model B3
contrasts(inrow_dat_reduced$termination_method) <- contr.sum(2)

contrasts(
  inrow_dat_reduced$supplemental_weed_management
) <- contr.sum(3)

# Model B3
inrow_model_b3 <- glmmTMB(
  inrow_weed_biomass_kg_ha ~
    termination_method * supplemental_weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ site_year,
  data = inrow_dat_reduced,
  control = glmmTMBControl(rank_check = "adjust")
)
```

    ## dropping columns from rank-deficient conditional model: termination_method1:supplemental_weed_management2, termination_method1:supplemental_weed_management2:site_year1

``` r
# Model comparison
AIC(inrow_model_b1, inrow_model_b3)
```

    ##                df     AIC
    ## inrow_model_b1 15 422.701
    ## inrow_model_b3 15 422.701

``` r
all.equal(
  fitted(inrow_model_b1),
  fitted(inrow_model_b3),
  tolerance = 1e-4
)
```

    ## [1] TRUE

``` r
all.equal(
  residuals(inrow_model_b1, type = "pearson"),
  residuals(inrow_model_b3, type = "pearson"),
  tolerance = 1e-4
)
```

    ## [1] TRUE

``` r
# Convergence and Hessian
inrow_model_b3$fit$convergence
```

    ## [1] 0

``` r
inrow_model_b3$sdr$pdHess
```

    ## [1] TRUE

``` r
# Random effects
VarCorr(inrow_model_b1)
```

    ## 
    ## Conditional model:
    ##  Groups                             Name        Std.Dev.  
    ##  site_year:block                    (Intercept) 4.3306e-01
    ##  site_year:block:termination_method (Intercept) 6.5531e-05

``` r
VarCorr(inrow_model_b3)
```

    ## 
    ## Conditional model:
    ##  Groups                             Name        Std.Dev.  
    ##  site_year:block                    (Intercept) 4.3306e-01
    ##  site_year:block:termination_method (Intercept) 7.6924e-05

# Small-positive-value sensitivity analysis

A sensitivity analysis evaluates the influence of substituting small,
varying positive values for the four zero observations in the O2 East
RNO treatment.

Two magnitudes of substitution are evaluated relative to the smallest
observed positive biomass value. These artificial values are used only
to assess model sensitivity and are not included in observed biomass
summaries.

``` r
# Identify the four observations
zero_index <- which(
  inrow_dat$site_year == "O2E_2024" &
    inrow_dat$weed_management == "RNO" &
    inrow_dat$inrow_weed_biomass_kg_ha == 0
)

stopifnot(length(zero_index) == 4)

# Smallest observed positive biomass
min_positive <- min(
  inrow_dat$inrow_weed_biomass_kg_ha[
    inrow_dat$inrow_weed_biomass_kg_ha > 0
  ]
)

# Generate reproducible variation among substituted values
set.seed(123)

zero_multipliers <- runif(4, min = 0.5, max = 1.5)

# Create separate sensitivity datasets
inrow_dat_sens_small <- inrow_dat
inrow_dat_sens_large <- inrow_dat

# Substitute values around 1% of the smallest positive value
inrow_dat_sens_small$inrow_weed_biomass_kg_ha[zero_index] <-
  min_positive * 0.01 * zero_multipliers

# Substitute values around 10% of the smallest positive value
inrow_dat_sens_large$inrow_weed_biomass_kg_ha[zero_index] <-
  min_positive * 0.10 * zero_multipliers

# Document substituted values
inrow_substituted_values <- tibble(
  id = inrow_dat$id[zero_index],
  original = inrow_dat$inrow_weed_biomass_kg_ha[zero_index],
  small = inrow_dat_sens_small$inrow_weed_biomass_kg_ha[zero_index],
  large = inrow_dat_sens_large$inrow_weed_biomass_kg_ha[zero_index]
)

inrow_substituted_values
```

    ## # A tibble: 4 × 4
    ##   id               original   small  large
    ##   <chr>               <dbl>   <dbl>  <dbl>
    ## 1 O2E_2024_B1_P104        0 0.00394 0.0394
    ## 2 O2E_2024_B2_P202        0 0.00644 0.0644
    ## 3 O2E_2024_B3_P305        0 0.00454 0.0454
    ## 4 O2E_2024_B4_P401        0 0.00692 0.0692

## Fit sensitivity models

``` r
# Smaller substituted values
inrow_model_sens_small <- update(
  inrow_model_full_disp,
  data = inrow_dat_sens_small
)

# Larger substituted values
inrow_model_sens_large <- update(
  inrow_model_full_disp,
  data = inrow_dat_sens_large
)

# Convergence
inrow_model_sens_small$fit$convergence
```

    ## [1] 0

``` r
inrow_model_sens_large$fit$convergence
```

    ## [1] 0

``` r
# Hessian
inrow_model_sens_small$sdr$pdHess
```

    ## [1] TRUE

``` r
inrow_model_sens_large$sdr$pdHess
```

    ## [1] TRUE

``` r
# Estimated means on the log-link scale
emmeans(
  inrow_model_sens_small,
  ~ weed_management | site_year
)
```

    ## site_year = O2E_2024:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO             -5.169 1.890 Inf    -8.872    -1.466
    ##  RIM             -2.027 1.280 Inf    -4.530     0.475
    ##  RIC             -0.789 1.120 Inf    -2.974     1.396
    ##  TIM              2.904 0.683 Inf     1.565     4.244
    ##  TIC              3.983 0.651 Inf     2.706     5.259
    ## 
    ## site_year = O2W_2024:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO              3.222 1.010 Inf     1.240     5.205
    ##  RIM              3.957 0.943 Inf     2.109     5.805
    ##  RIC              3.753 0.973 Inf     1.846     5.660
    ##  TIM              3.877 0.899 Inf     2.116     5.638
    ##  TIC              2.521 1.090 Inf     0.389     4.652
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO              3.157 0.391 Inf     2.390     3.924
    ##  RIM              4.723 0.344 Inf     4.049     5.396
    ##  RIC              5.029 0.335 Inf     4.372     5.685
    ##  TIM              6.461 0.294 Inf     5.885     7.036
    ##  TIC              6.736 0.287 Inf     6.173     7.299
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95

``` r
emmeans(
  inrow_model_sens_large,
  ~ weed_management | site_year
)
```

    ## site_year = O2E_2024:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO             -2.866 1.460 Inf    -5.726  -0.00595
    ##  RIM             -2.019 1.310 Inf    -4.583   0.54444
    ##  RIC             -0.828 1.130 Inf    -3.048   1.39196
    ##  TIM              2.910 0.649 Inf     1.638   4.18241
    ##  TIC              3.948 0.628 Inf     2.718   5.17837
    ## 
    ## site_year = O2W_2024:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO              3.182 0.978 Inf     1.267   5.09839
    ##  RIM              3.911 0.910 Inf     2.129   5.69403
    ##  RIC              3.705 0.943 Inf     1.856   5.55337
    ##  TIM              3.869 0.845 Inf     2.212   5.52557
    ##  TIC              2.524 1.040 Inf     0.477   4.57145
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean    SE  df asymp.LCL asymp.UCL
    ##  RNO              3.156 0.406 Inf     2.360   3.95054
    ##  RIM              4.723 0.350 Inf     4.037   5.40825
    ##  RIC              5.029 0.340 Inf     4.362   5.69526
    ##  TIM              6.459 0.297 Inf     5.877   7.04041
    ##  TIC              6.734 0.290 Inf     6.165   7.30229
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95

Both perturbation models converged successfully and produced finite
standard errors. Estimates for treatment-by-site-year combinations
unaffected by substitution were generally similar between the two
models.

However, the estimated mean of the O2 East RNO treatment and ratios
involving this treatment were sensitive to the magnitude of the
substituted values. Consequently, neither perturbation model was
retained for primary inference.

# Model information

``` r
inrow_model_info <- tibble(
  response = "In-row weed biomass",
  units = "kg/ha",
  approach = c("B1", "B3"),
  model_type = "Generalized linear mixed-effects model",
  distribution = "Tweedie",
  link = "Log",
  transformation = "None",
  estimation = "Maximum likelihood",
  dispersion = "Site-year specific",
  tweedie_power = c(
    glmmTMB::family_params(inrow_model_b1),
    glmmTMB::family_params(inrow_model_b3)
  ),
  formula = c(
    paste(deparse(formula(inrow_model_b1)), collapse = " "),
    paste(deparse(formula(inrow_model_b3)), collapse = " ")
  ),
  observations = c(
    nobs(inrow_model_b1),
    nobs(inrow_model_b3)
  ),
  site_years = n_distinct(inrow_dat_reduced$site_year),
  blocks = n_distinct(
    inrow_dat_reduced$site_year,
    inrow_dat_reduced$block
  ),
  main_plots = n_distinct(
    inrow_dat_reduced$site_year,
    inrow_dat_reduced$block,
    inrow_dat_reduced$termination_method
  ),
  df_method = "Asymptotic",
  excluded_site_year = "O2E_2024",
  status = c("Exploratory reference", "Exploratory primary")
)

inrow_model_info
```

    ## # A tibble: 2 × 18
    ##   response           units approach model_type distribution link  transformation
    ##   <chr>              <chr> <chr>    <chr>      <chr>        <chr> <chr>         
    ## 1 In-row weed bioma… kg/ha B1       Generaliz… Tweedie      Log   None          
    ## 2 In-row weed bioma… kg/ha B3       Generaliz… Tweedie      Log   None          
    ## # ℹ 11 more variables: estimation <chr>, dispersion <chr>, tweedie_power <dbl>,
    ## #   formula <chr>, observations <int>, site_years <int>, blocks <int>,
    ## #   main_plots <int>, df_method <chr>, excluded_site_year <chr>, status <chr>

# Model diagnostics

Residual diagnostics are obtained from the previously fitted
reduced-data B1 model with site-year-specific dispersion. Models B1 and
B3 produce numerically equivalent fitted values and Pearson residuals.

``` r
# Reuse existing simulated residuals
inrow_resid <- inrow_resid_reduced_disp

# Numerical diagnostic tests
inrow_uniformity <- DHARMa::testUniformity(inrow_resid, plot = FALSE)
inrow_dispersion <- DHARMa::testDispersion(inrow_resid, plot = FALSE)
inrow_zero_inflation <- DHARMa::testZeroInflation(inrow_resid, plot = FALSE)
inrow_outliers <- DHARMa::testOutliers(inrow_resid, plot = FALSE)

# Diagnostic summary
inrow_diagnostics <- tibble(
  approach = c("B1", "B3"),
  converged = c(
    inrow_model_b1$fit$convergence == 0,
    inrow_model_b3$fit$convergence == 0
  ),
  positive_definite_hessian = c(
    inrow_model_b1$sdr$pdHess,
    inrow_model_b3$sdr$pdHess
  ),
  singular = c(
    as.logical(check_singularity(inrow_model_b1)),
    as.logical(check_singularity(inrow_model_b3))
  ),
  uniformity_p = inrow_uniformity$p.value,
  dispersion_p = inrow_dispersion$p.value,
  zero_inflation_p = inrow_zero_inflation$p.value,
  outlier_p = inrow_outliers$p.value,
  residual_diagnostics_from = "B1"
)

inrow_diagnostics
```

    ## # A tibble: 2 × 9
    ##   approach converged positive_definite_hess…¹ singular uniformity_p dispersion_p
    ##   <chr>    <lgl>     <lgl>                    <lgl>           <dbl>        <dbl>
    ## 1 B1       TRUE      TRUE                     TRUE            0.709        0.374
    ## 2 B3       TRUE      TRUE                     TRUE            0.709        0.374
    ## # ℹ abbreviated name: ¹​positive_definite_hessian
    ## # ℹ 3 more variables: zero_inflation_p <dbl>, outlier_p <dbl>,
    ## #   residual_diagnostics_from <chr>

# Variance components and model fit

Random-effect variances are reported on the log-link scale.

Marginal and conditional R² are not reported because the current
implementation of Nakagawa’s R² does not reliably account for
site-year-specific Tweedie dispersion.

``` r
# Extract random-effect variances
inrow_var_b1 <- tibble(
  grp = names(VarCorr(inrow_model_b1)$cond),
  vcov = sapply(
    VarCorr(inrow_model_b1)$cond,
    function(x) x[1, 1]
  ),
  sdcor = sqrt(vcov)
)

inrow_var_b3 <- tibble(
  grp = names(VarCorr(inrow_model_b3)$cond),
  vcov = sapply(
    VarCorr(inrow_model_b3)$cond,
    function(x) x[1, 1]
  ),
  sdcor = sqrt(vcov)
)

inrow_var <- bind_rows(
  B1 = inrow_var_b1,
  B3 = inrow_var_b3,
  .id = "approach"
)

inrow_var
```

    ## # A tibble: 4 × 4
    ##   approach grp                                         vcov     sdcor
    ##   <chr>    <chr>                                      <dbl>     <dbl>
    ## 1 B1       site_year:block                    0.188         0.433    
    ## 2 B1       site_year:block:termination_method 0.00000000429 0.0000655
    ## 3 B3       site_year:block                    0.188         0.433    
    ## 4 B3       site_year:block:termination_method 0.00000000592 0.0000769

``` r
# Likelihood-based model fit
inrow_fit <- tibble(
  approach = c("B1 common", "B1", "B3"),
  AIC = c(
    AIC(inrow_model_reduced_common),
    AIC(inrow_model_b1),
    AIC(inrow_model_b3)
  ),
  BIC = c(
    BIC(inrow_model_reduced_common),
    BIC(inrow_model_b1),
    BIC(inrow_model_b3)
  ),
  log_likelihood = c(
    as.numeric(logLik(inrow_model_reduced_common)),
    as.numeric(logLik(inrow_model_b1)),
    as.numeric(logLik(inrow_model_b3))
  )
)

inrow_fit
```

    ## # A tibble: 3 × 4
    ##   approach    AIC   BIC log_likelihood
    ##   <chr>     <dbl> <dbl>          <dbl>
    ## 1 B1 common  428.  451.          -200.
    ## 2 B1         423.  448.          -196.
    ## 3 B3         423.  448.          -196.

# Fixed-effect tests (ANOVA)

Type III Wald chi-square tests are used to evaluate fixed effects in
Model B1.

Type III ANOVA is not reported for Model B3 because the incomplete
factorial treatment structure results in aliased fixed-effect
coefficients. Instead, estimable hypotheses are evaluated using
explicitly defined joint tests and contrasts.

``` r
# Model B1
inrow_anova_b1 <- car::Anova(
  inrow_model_b1,
  type = 3,
  component = "cond"
) |>
  as.data.frame() |>
  rownames_to_column("effect")

inrow_anova <- inrow_anova_b1 |>
  mutate(approach = "B1", .before = 1)

inrow_anova |>
  knitr::kable(digits = 3)
```

| approach | effect                    |   Chisq |  Df | Pr(\>Chisq) |
|:---------|:--------------------------|--------:|----:|------------:|
| B1       | (Intercept)               | 244.335 |   1 |       0.000 |
| B1       | weed_management           |  10.356 |   4 |       0.035 |
| B1       | site_year                 |  11.205 |   1 |       0.001 |
| B1       | weed_management:site_year |  10.432 |   4 |       0.034 |

# Estimated marginal means

Overall treatment means are averaged equally across site-years on the
log-link scale. Back-transformed overall means represent geometric
averages of site-year-specific estimated means.

Only the five observed treatment combinations are retained from Model
B3, and their order is aligned with Model B1.

## Overall treatment means

``` r
# Model B1
inrow_means_b1 <- emmeans(
  inrow_model_b1,
  ~ weed_management,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
inrow_means_b3_all <- emmeans(
  inrow_model_b3,
  ~ termination_method * supplemental_weed_management,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Select and order observed treatment combinations
b3_grid <- as.data.frame(inrow_means_b3_all)

b3_treatments <- paste0(
  b3_grid$termination_method,
  b3_grid$supplemental_weed_management
)

inrow_means_b3 <- inrow_means_b3_all[
  match(treatment_levels, b3_treatments)
]

# Display back-transformed means
summary(inrow_means_b1, type = "response")
```

    ##  weed_management response   SE  df asymp.LCL asymp.UCL
    ##  RNO                 23.3 12.1 Inf      8.41      64.6
    ##  RIM                 73.4 35.3 Inf     28.57     188.6
    ##  RIC                 77.0 38.3 Inf     29.06     204.3
    ##  TIM                173.7 73.5 Inf     75.76     398.1
    ##  TIC                102.3 53.3 Inf     36.84     283.8
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(inrow_means_b3, type = "response")
```

    ##  termination_method supplemental_weed_management response   SE  df asymp.LCL
    ##  R                  NO                               23.3 12.1 Inf      8.41
    ##  R                  IM                               73.4 35.3 Inf     28.57
    ##  R                  IC                               77.0 38.3 Inf     29.06
    ##  T                  IM                              173.7 73.5 Inf     75.76
    ##  T                  IC                              102.3 53.3 Inf     36.84
    ##  asymp.UCL
    ##       64.6
    ##      188.6
    ##      204.3
    ##      398.1
    ##      283.8
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Treatment means within site-years

``` r
# Model B1
inrow_means_interaction_b1 <- emmeans(
  inrow_model_b1,
  ~ weed_management | site_year,
  component = "cond"
)

# Model B3
inrow_means_interaction_b3_all <- emmeans(
  inrow_model_b3,
  ~ termination_method * supplemental_weed_management | site_year,
  component = "cond"
)

# Identify treatment and site-year combinations
b1_grid <- as.data.frame(inrow_means_interaction_b1)
b3_interaction_grid <- as.data.frame(inrow_means_interaction_b3_all)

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
inrow_means_interaction_b3 <- inrow_means_interaction_b3_all[
  match(b1_keys, b3_keys)
]

# Display back-transformed means
summary(
  inrow_means_interaction_b1,
  type = "response"
)
```

    ## site_year = O2W_2024:
    ##  weed_management response     SE  df asymp.LCL asymp.UCL
    ##  RNO                 23.2  22.00 Inf      3.61     148.8
    ##  RIM                 47.8  42.20 Inf      8.47     269.9
    ##  RIC                 38.8  35.70 Inf      6.38     235.7
    ##  TIM                 47.4  37.50 Inf     10.04     223.6
    ##  TIC                 12.5  12.50 Inf      1.76      88.6
    ## 
    ## site_year = V_2023:
    ##  weed_management response     SE  df asymp.LCL asymp.UCL
    ##  RNO                 23.4   9.87 Inf     10.25      53.5
    ##  RIM                112.7  40.10 Inf     56.14     226.3
    ##  RIC                153.1  52.80 Inf     77.91     300.9
    ##  TIM                636.6 190.00 Inf    354.16    1144.4
    ##  TIC                837.2 245.00 Inf    472.11    1484.7
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(
  inrow_means_interaction_b3,
  by = "site_year",
  type = "response"
)
```

    ## site_year = O2W_2024:
    ##  termination_method supplemental_weed_management response     SE  df asymp.LCL
    ##  R                  NO                               23.2  22.00 Inf      3.61
    ##  R                  IM                               47.8  42.20 Inf      8.47
    ##  R                  IC                               38.8  35.70 Inf      6.38
    ##  T                  IM                               47.4  37.50 Inf     10.04
    ##  T                  IC                               12.5  12.50 Inf      1.76
    ##  asymp.UCL
    ##      148.8
    ##      269.9
    ##      235.7
    ##      223.6
    ##       88.6
    ## 
    ## site_year = V_2023:
    ##  termination_method supplemental_weed_management response     SE  df asymp.LCL
    ##  R                  NO                               23.4   9.87 Inf     10.25
    ##  R                  IM                              112.7  40.10 Inf     56.14
    ##  R                  IC                              153.1  52.80 Inf     77.91
    ##  T                  IM                              636.6 190.00 Inf    354.16
    ##  T                  IC                              837.2 245.00 Inf    472.11
    ##  asymp.UCL
    ##       53.5
    ##      226.3
    ##      300.9
    ##     1144.4
    ##     1484.7
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Overall site-year means

Site-year means are calculated by equally weighting the five observed
management treatments on the log-link scale.

``` r
# Model B1
inrow_means_site_b1 <- emmeans(
  inrow_model_b1,
  ~ site_year,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
inrow_means_site_b3 <- contrast(
  inrow_means_interaction_b3,
  method = list(
    "Equal treatment weights" = rep(1/5, 5)
  ),
  by = "site_year"
)

# Retain log transformation for back-transformation of means
inrow_means_site_b3 <- update(
  inrow_means_site_b3,
  tran = "log",
  inv.lbl = "response"
)

summary(inrow_means_site_b1, type = "response")
```

    ##  site_year response   SE  df asymp.LCL asymp.UCL
    ##  O2W_2024      30.3 14.7 Inf      11.7      78.5
    ##  V_2023       184.8 45.9 Inf     113.5     300.8
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(
  inrow_means_site_b3,
  type = "response",
  infer = c(TRUE, FALSE)
)
```

    ## site_year = O2W_2024:
    ##  contrast                response   SE  df asymp.LCL asymp.UCL
    ##  Equal treatment weights     30.3 14.7 Inf      11.7      78.5
    ## 
    ## site_year = V_2023:
    ##  contrast                response   SE  df asymp.LCL asymp.UCL
    ##  Equal treatment weights    184.8 45.9 Inf     113.5     300.8
    ## 
    ## Note: contrasts are still on the log scale. Consider using
    ##       regrid() if you want contrasts of back-transformed estimates. 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Termination method means

Termination method means are calculated by equally weighting the two
shared supplemental management tactics and the three site-years on the
log-link scale.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
inrow_term_weights <- list(
  "Rolled" = c(0, 1/2, 1/2, 0, 0),
  "Tilled" = c(0, 0, 0, 1/2, 1/2)
)

# Model B3
inrow_means_term_b3 <- contrast(
  inrow_means_b3,
  method = inrow_term_weights
)

inrow_means_term_b3 <- update(
  inrow_means_term_b3,
  tran = "log",
  inv.lbl = "response"
)

summary(
  inrow_means_term_b3,
  type = "response",
  infer = c(TRUE, FALSE)
)
```

    ##  contrast response   SE  df asymp.LCL asymp.UCL
    ##  Rolled       75.2 29.7 Inf      34.7       163
    ##  Tilled      133.3 46.6 Inf      67.1       265
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Note: contrasts are still on the log scale. Consider using
    ##       regrid() if you want contrasts of back-transformed estimates. 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Supplemental management means within rolled systems

``` r
# Model B3
inrow_means_supp_b3 <- inrow_means_b3[1:3]

summary(
  inrow_means_supp_b3,
  type = "response"
)
```

    ##  termination_method supplemental_weed_management response   SE  df asymp.LCL
    ##  R                  NO                               23.3 12.1 Inf      8.41
    ##  R                  IM                               73.4 35.3 Inf     28.57
    ##  R                  IC                               77.0 38.3 Inf     29.06
    ##  asymp.UCL
    ##       64.6
    ##      188.6
    ##      204.3
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

# Pairwise comparisons and specific contrasts

## Pairwise comparisons

Pairwise comparisons are conducted using unadjusted, two-sided Wald
tests. Differences on the log-link scale are back-transformed to ratios.

Given the significant management-by-site-year interaction,
within-site-year comparisons are emphasized.

``` r
# Overall treatment comparisons
inrow_pairs_b1 <- pairs(
  inrow_means_b1,
  adjust = "none"
)

inrow_pairs_b3 <- pairs(
  inrow_means_b3,
  adjust = "none"
)

# Treatment comparisons within site-years
inrow_pairs_interaction_b1 <- pairs(
  inrow_means_interaction_b1,
  by = "site_year",
  adjust = "none"
)

inrow_pairs_interaction_b3 <- pairs(
  inrow_means_interaction_b3,
  by = "site_year",
  adjust = "none"
)

# Overall site-year comparisons
inrow_pairs_site_b1 <- pairs(
  inrow_means_site_b1,
  adjust = "none"
)

inrow_pairs_site_b3 <- pairs(
  inrow_means_site_b3,
  by = NULL,
  adjust = "none"
)

# Display overall treatment comparisons
summary(inrow_pairs_b1, type = "response")
```

    ##  contrast  ratio     SE  df null z.ratio p.value
    ##  RNO / RIM 0.317 0.1960 Inf    1  -1.861  0.0627
    ##  RNO / RIC 0.302 0.1890 Inf    1  -1.914  0.0556
    ##  RNO / TIM 0.134 0.0846 Inf    1  -3.187  0.0014
    ##  RNO / TIC 0.228 0.1610 Inf    1  -2.087  0.0369
    ##  RIM / RIC 0.953 0.5510 Inf    1  -0.084  0.9333
    ##  RIM / TIM 0.423 0.2520 Inf    1  -1.442  0.1492
    ##  RIM / TIC 0.718 0.4910 Inf    1  -0.484  0.6281
    ##  RIC / TIM 0.444 0.2700 Inf    1  -1.335  0.1820
    ##  RIC / TIC 0.753 0.5260 Inf    1  -0.406  0.6849
    ##  TIM / TIC 1.698 1.0900 Inf    1   0.826  0.4086
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Tests are performed on the log scale

``` r
summary(inrow_pairs_b3, type = "response")
```

    ##  contrast    ratio     SE  df null z.ratio p.value
    ##  R NO / R IM 0.317 0.1960 Inf    1  -1.861  0.0627
    ##  R NO / R IC 0.302 0.1890 Inf    1  -1.914  0.0556
    ##  R NO / T IM 0.134 0.0846 Inf    1  -3.187  0.0014
    ##  R NO / T IC 0.228 0.1610 Inf    1  -2.087  0.0369
    ##  R IM / R IC 0.953 0.5510 Inf    1  -0.084  0.9333
    ##  R IM / T IM 0.423 0.2520 Inf    1  -1.442  0.1492
    ##  R IM / T IC 0.718 0.4910 Inf    1  -0.484  0.6281
    ##  R IC / T IM 0.444 0.2700 Inf    1  -1.335  0.1820
    ##  R IC / T IC 0.753 0.5260 Inf    1  -0.406  0.6849
    ##  T IM / T IC 1.698 1.0900 Inf    1   0.826  0.4086
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Tests are performed on the log scale

``` r
# Display within-site-year treatment comparisons
summary(inrow_pairs_interaction_b1, type = "response")
```

    ## site_year = O2W_2024:
    ##  contrast   ratio     SE  df null z.ratio p.value
    ##  RNO / RIM 0.4850 0.5550 Inf    1  -0.632  0.5272
    ##  RNO / RIC 0.5981 0.6970 Inf    1  -0.441  0.6591
    ##  RNO / TIM 0.4894 0.5820 Inf    1  -0.600  0.5483
    ##  RNO / TIC 1.8568 2.5100 Inf    1   0.457  0.6477
    ##  RIM / RIC 1.2331 1.3400 Inf    1   0.192  0.8475
    ##  RIM / TIM 1.0091 1.1500 Inf    1   0.008  0.9936
    ##  RIM / TIC 3.8281 5.0400 Inf    1   1.020  0.3079
    ##  RIC / TIM 0.8183 0.9530 Inf    1  -0.172  0.8632
    ##  RIC / TIC 3.1044 4.1800 Inf    1   0.842  0.3999
    ##  TIM / TIC 3.7937 4.7400 Inf    1   1.067  0.2859
    ## 
    ## site_year = V_2023:
    ##  contrast   ratio     SE  df null z.ratio p.value
    ##  RNO / RIM 0.2078 0.0950 Inf    1  -3.436  0.0006
    ##  RNO / RIC 0.1529 0.0686 Inf    1  -4.188  <.0001
    ##  RNO / TIM 0.0368 0.0153 Inf    1  -7.939  <.0001
    ##  RNO / TIC 0.0280 0.0115 Inf    1  -8.699  <.0001
    ##  RIM / RIC 0.7361 0.2830 Inf    1  -0.797  0.4254
    ##  RIM / TIM 0.1770 0.0618 Inf    1  -4.964  <.0001
    ##  RIM / TIC 0.1346 0.0461 Inf    1  -5.859  <.0001
    ##  RIC / TIM 0.2405 0.0807 Inf    1  -4.248  <.0001
    ##  RIC / TIC 0.1829 0.0609 Inf    1  -5.100  <.0001
    ##  TIM / TIC 0.7604 0.2170 Inf    1  -0.959  0.3375
    ## 
    ## Tests are performed on the log scale

``` r
summary(inrow_pairs_interaction_b3, type = "response")
```

    ## site_year = O2W_2024:
    ##  contrast     ratio     SE  df null z.ratio p.value
    ##  R NO / R IM 0.4850 0.5550 Inf    1  -0.632  0.5272
    ##  R NO / R IC 0.5981 0.6970 Inf    1  -0.441  0.6591
    ##  R NO / T IM 0.4894 0.5820 Inf    1  -0.600  0.5483
    ##  R NO / T IC 1.8568 2.5100 Inf    1   0.457  0.6477
    ##  R IM / R IC 1.2331 1.3400 Inf    1   0.192  0.8475
    ##  R IM / T IM 1.0091 1.1500 Inf    1   0.008  0.9936
    ##  R IM / T IC 3.8281 5.0400 Inf    1   1.020  0.3079
    ##  R IC / T IM 0.8183 0.9530 Inf    1  -0.172  0.8632
    ##  R IC / T IC 3.1044 4.1800 Inf    1   0.842  0.3999
    ##  T IM / T IC 3.7937 4.7400 Inf    1   1.067  0.2859
    ## 
    ## site_year = V_2023:
    ##  contrast     ratio     SE  df null z.ratio p.value
    ##  R NO / R IM 0.2078 0.0950 Inf    1  -3.436  0.0006
    ##  R NO / R IC 0.1529 0.0686 Inf    1  -4.188  <.0001
    ##  R NO / T IM 0.0368 0.0153 Inf    1  -7.939  <.0001
    ##  R NO / T IC 0.0280 0.0115 Inf    1  -8.699  <.0001
    ##  R IM / R IC 0.7361 0.2830 Inf    1  -0.797  0.4254
    ##  R IM / T IM 0.1770 0.0618 Inf    1  -4.964  <.0001
    ##  R IM / T IC 0.1346 0.0461 Inf    1  -5.859  <.0001
    ##  R IC / T IM 0.2405 0.0807 Inf    1  -4.248  <.0001
    ##  R IC / T IC 0.1829 0.0609 Inf    1  -5.100  <.0001
    ##  T IM / T IC 0.7604 0.2170 Inf    1  -0.959  0.3375
    ## 
    ## Tests are performed on the log scale

``` r
# Display overall site-year comparisons
summary(inrow_pairs_site_b1, type = "response")
```

    ##  contrast          ratio     SE  df null z.ratio p.value
    ##  O2W_2024 / V_2023 0.164 0.0885 Inf    1  -3.347  0.0008
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Tests are performed on the log scale

``` r
summary(inrow_pairs_site_b3, type = "response")
```

    ##  contrast                                                          ratio     SE
    ##  Equal treatment weights O2W_2024 / Equal treatment weights V_2023 0.164 0.0885
    ##   df null z.ratio p.value
    ##  Inf    1  -3.347  0.0008
    ## 
    ## Tests are performed on the log scale

## Specific contrasts

Termination methods are compared using both shared management tactics
and all observed treatments. Within-system contrasts address the
original hypotheses regarding supplemental weed management.

Contrasts are calculated on the log-link scale and back-transformed to
ratios. Tests are conducted overall and within site-years using
unadjusted two-sided Wald tests.

``` r
# Treatment order: RNO, RIM, RIC, TIM, TIC
inrow_contrast_weights <- list(
  "Tilled / Rolled (shared tactics)" =
    c(0, -1/2, -1/2, 1/2, 1/2),
  "Tilled / Rolled (all treatments)" =
    c(-1/3, -1/3, -1/3, 1/2, 1/2),
  "TIC / TIM" = c(0, 0, 0, -1, 1),
  "RIM / RNO" = c(-1, 1, 0, 0, 0),
  "RIC / RNO" = c(-1, 0, 1, 0, 0)
)

# Overall contrasts: Model B1
inrow_contrasts_b1 <- contrast(
  inrow_means_b1,
  method = inrow_contrast_weights,
  adjust = "none"
)

# Overall contrasts: Model B3
inrow_contrasts_b3 <- contrast(
  inrow_means_b3,
  method = inrow_contrast_weights,
  adjust = "none"
)

# Within-site-year contrasts: Model B1
inrow_contrasts_site_b1 <- contrast(
  inrow_means_interaction_b1,
  method = inrow_contrast_weights,
  by = "site_year",
  adjust = "none"
)

# Within-site-year contrasts: Model B3
inrow_contrasts_site_b3 <- contrast(
  inrow_means_interaction_b3,
  method = inrow_contrast_weights,
  by = "site_year",
  adjust = "none"
)

# Combine overall contrasts
inrow_contrasts <- bind_rows(
  B1 = as.data.frame(
    summary(
      inrow_contrasts_b1,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  B3 = as.data.frame(
    summary(
      inrow_contrasts_b3,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  .id = "approach"
)

# Combine within-site-year contrasts
inrow_contrasts_site <- bind_rows(
  B1 = as.data.frame(
    summary(
      inrow_contrasts_site_b1,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  B3 = as.data.frame(
    summary(
      inrow_contrasts_site_b3,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  .id = "approach"
)

inrow_contrasts
```

    ##  approach contrast                            ratio        SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 1.771991 0.8576791 Inf 0.6862195
    ##  B1       Tilled / Rolled (all treatments) 2.618618 1.1849335 Inf 1.0787000
    ##  B1       TIC / TIM                        0.588778 0.3773932 Inf 0.1676297
    ##  B1       RIM / RNO                        3.150095 1.9420344 Inf 0.9409310
    ##  B1       RIC / RNO                        3.306283 2.0656985 Inf 0.9716876
    ##  B3       Tilled / Rolled (shared tactics) 1.771991 0.8576790 Inf 0.6862195
    ##  B3       Tilled / Rolled (all treatments) 2.618619 1.1849337 Inf 1.0787001
    ##  B3       TIC / TIM                        0.588778 0.3773934 Inf 0.1676298
    ##  B3       RIM / RNO                        3.150097 1.9420355 Inf 0.9409314
    ##  B3       RIC / RNO                        3.306285 2.0656994 Inf 0.9716880
    ##  asymp.UCL null z.ratio p.value
    ##   4.575727    1   1.182  0.2372
    ##   6.356876    1   2.127  0.0334
    ##   2.068008    1  -0.826  0.4086
    ##  10.546045    1   1.861  0.0627
    ##  11.250024    1   1.914  0.0556
    ##   4.575727    1   1.182  0.2372
    ##   6.356877    1   2.127  0.0334
    ##   2.068009    1  -0.826  0.4086
    ##  10.546051    1   1.861  0.0627
    ##  11.250029    1   1.914  0.0556
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale 
    ## Tests are performed on the log scale

``` r
inrow_contrasts_site
```

    ## site_year = O2W_2024:
    ##  approach contrast                            ratio        SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 0.564998 0.5239854 Inf  0.091756
    ##  B1       Tilled / Rolled (all treatments) 0.694415 0.6033035 Inf  0.126503
    ##  B1       TIC / TIM                        0.263597 0.3293438 Inf  0.022774
    ##  B1       RIM / RNO                        2.061684 2.3589185 Inf  0.218928
    ##  B1       RIC / RNO                        1.671907 1.9476924 Inf  0.170452
    ##  B3       Tilled / Rolled (shared tactics) 0.564998 0.5239856 Inf  0.091756
    ##  B3       Tilled / Rolled (all treatments) 0.694416 0.6033038 Inf  0.126503
    ##  B3       TIC / TIM                        0.263597 0.3293441 Inf  0.022774
    ##  B3       RIM / RNO                        2.061686 2.3589210 Inf  0.218929
    ##  B3       RIC / RNO                        1.671907 1.9476929 Inf  0.170452
    ##  asymp.UCL null z.ratio p.value
    ##   3.479050    1  -0.616  0.5381
    ##   3.811866    1  -0.420  0.6747
    ##   3.051055    1  -1.067  0.2859
    ##  19.415210    1   0.632  0.5272
    ##  16.399162    1   0.441  0.6591
    ##   3.479051    1  -0.616  0.5381
    ##   3.811868    1  -0.420  0.6747
    ##   3.051059    1  -1.067  0.2859
    ##  19.415232    1   0.632  0.5272
    ##  16.399167    1   0.441  0.6591
    ## 
    ## site_year = V_2023:
    ##  approach contrast                            ratio        SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 5.557458 1.3414353 Inf  3.462716
    ##  B1       Tilled / Rolled (all treatments) 9.874728 2.2453825 Inf  6.323728
    ##  B1       TIC / TIM                        1.315112 0.3755996 Inf  0.751376
    ##  B1       RIM / RNO                        4.813105 2.2009110 Inf  1.964231
    ##  B1       RIC / RNO                        6.538349 2.9311829 Inf  2.715621
    ##  B3       Tilled / Rolled (shared tactics) 5.557456 1.3414349 Inf  3.462715
    ##  B3       Tilled / Rolled (all treatments) 9.874725 2.2453820 Inf  6.323726
    ##  B3       TIC / TIM                        1.315112 0.3755996 Inf  0.751376
    ##  B3       RIM / RNO                        4.813105 2.2009109 Inf  1.964231
    ##  B3       RIC / RNO                        6.538353 2.9311848 Inf  2.715622
    ##  asymp.UCL null z.ratio p.value
    ##   8.919398    1   7.106  <.0001
    ##  15.419742    1  10.071  <.0001
    ##   2.301803    1   0.959  0.3375
    ##  11.793922    1   3.436  0.0006
    ##  15.742260    1   4.188  <.0001
    ##   8.919395    1   7.106  <.0001
    ##  15.419738    1  10.071  <.0001
    ##   2.301804    1   0.959  0.3375
    ##  11.793921    1   3.436  0.0006
    ##  15.742270    1   4.188  <.0001
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale 
    ## Tests are performed on the log scale

# Additional joint tests (Model B3)

Joint tests evaluate explicitly defined, estimable hypotheses using the
Model B3 estimated marginal means on the log-link scale.

Overall comparisons weight site-years equally. Termination method
comparisons are restricted to shared management tactics, and
supplemental management comparisons are restricted to rolled systems.

``` r
# 1. Overall weed management
inrow_management_contrasts_b3 <- contrast(
  inrow_means_b3,
  method = "consec",
  adjust = "none"
)

inrow_management_test_b3 <- test(
  inrow_management_contrasts_b3,
  joint = TRUE
)

# 2. Overall site-year
inrow_site_contrasts_b3 <- contrast(
  inrow_means_site_b3,
  method = "consec",
  by = NULL,
  adjust = "none"
)

inrow_site_test_b3 <- test(
  inrow_site_contrasts_b3,
  joint = TRUE
)

# 3. Weed management × site-year
inrow_management_by_site_b3 <- contrast(
  inrow_means_interaction_b3,
  method = "consec",
  by = "site_year",
  adjust = "none"
)

inrow_management_interaction_b3 <- contrast(
  inrow_management_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

inrow_management_interaction_test_b3 <- test(
  inrow_management_interaction_b3,
  joint = TRUE,
  by = NULL
)

# 4. Overall termination method (shared tactics)
inrow_termination_contrast_b3 <- contrast(
  inrow_means_b3,
  method = inrow_contrast_weights[1],
  adjust = "none"
)

inrow_termination_test_b3 <- test(
  inrow_termination_contrast_b3,
  joint = TRUE
)

# 5. Termination method × site-year
inrow_termination_by_site_b3 <- contrast(
  inrow_means_interaction_b3,
  method = inrow_contrast_weights[1],
  by = "site_year",
  adjust = "none"
)

inrow_termination_interaction_b3 <- contrast(
  inrow_termination_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

inrow_termination_interaction_test_b3 <- test(
  inrow_termination_interaction_b3,
  joint = TRUE,
  by = NULL
)

# 6. Supplemental management within rolled systems
inrow_supplemental_contrasts_b3 <- contrast(
  inrow_means_b3,
  method = inrow_contrast_weights[3:5],
  adjust = "none"
)

inrow_supplemental_test_b3 <- test(
  inrow_supplemental_contrasts_b3,
  joint = TRUE
)

# 7. Supplemental management × site-year
inrow_supplemental_by_site_b3 <- contrast(
  inrow_means_interaction_b3,
  method = inrow_contrast_weights[3:5],
  by = "site_year",
  adjust = "none"
)

inrow_supplemental_interaction_b3 <- contrast(
  inrow_supplemental_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

inrow_supplemental_interaction_test_b3 <- test(
  inrow_supplemental_interaction_b3,
  joint = TRUE,
  by = NULL
)

# Combine joint tests
inrow_joint_tests_b3 <- bind_rows(
  "Overall weed management" =
    as.data.frame(inrow_management_test_b3),
  "Site-year (equal treatment weights)" =
    as.data.frame(inrow_site_test_b3),
  "Weed management × site-year" =
    as.data.frame(inrow_management_interaction_test_b3),
  "Termination method (shared tactics)" =
    as.data.frame(inrow_termination_test_b3),
  "Termination method × site-year" =
    as.data.frame(inrow_termination_interaction_test_b3),
  "Supplemental management (within termination systems)" =
    as.data.frame(inrow_supplemental_test_b3),
  "Supplemental management × site-year (within termination systems)" =
    as.data.frame(inrow_supplemental_interaction_test_b3),
  .id = "effect"
)


# Verify expected numerator degrees of freedom
stopifnot(
  all(inrow_joint_tests_b3$df1 == c(4, 1, 4, 1, 1, 3, 3))
)

inrow_joint_tests_b3
```

    ##  effect                                                           df1 df2
    ##  Overall weed management                                            4 Inf
    ##  Site-year (equal treatment weights)                                1 Inf
    ##  Weed management × site-year                                        4 Inf
    ##  Termination method (shared tactics)                                1 Inf
    ##  Termination method × site-year                                     1 Inf
    ##  Supplemental management (within termination systems)               3 Inf
    ##  Supplemental management × site-year (within termination systems)   3 Inf
    ##  F.ratio  Chisq p.value
    ##    2.589 10.356  0.0348
    ##   11.205 11.205  0.0008
    ##    2.608 10.432  0.0338
    ##    1.397  1.397  0.2372
    ##    5.809  5.809  0.0159
    ##    1.730  5.190  0.1584
    ##    0.936  2.809  0.4220

``` r
# Overall management effect within each site-year
inrow_simple_effects_b3 <- test(
  inrow_management_by_site_b3,
  joint = TRUE,
  by = "site_year"
)

inrow_simple_effects_b3
```

    ##  site_year df1 df2 F.ratio   Chisq p.value
    ##  O2W_2024    4 Inf   0.397   1.588  0.8110
    ##  V_2023      4 Inf  27.123 108.492  <.0001

# Raw means

## Full-data descriptive summaries

All original observations are retained for descriptive purposes,
including O2 East. These summaries are not restricted to the site-years
included in the exploratory inferential analysis.

``` r
inrow_raw_interaction_all <- inrow_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    raw_mean = mean(inrow_weed_biomass_kg_ha),
    raw_sd = sd(inrow_weed_biomass_kg_ha),
    raw_se = raw_sd / sqrt(n),
    .groups = "drop"
  )

inrow_raw_interaction_all
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n raw_mean raw_sd  raw_se
    ##    <fct>     <fct>           <int>    <dbl>  <dbl>   <dbl>
    ##  1 O2E_2024  RNO                 4    0       0      0    
    ##  2 O2E_2024  RIM                 4    0.125   0.25   0.125
    ##  3 O2E_2024  RIC                 4    0.55    1.1    0.55 
    ##  4 O2E_2024  TIM                 4   16.8     9.98   4.99 
    ##  5 O2E_2024  TIC                 4   63.4   115.    57.3  
    ##  6 O2W_2024  RNO                 4   30.3    50.8   25.4  
    ##  7 O2W_2024  RIM                 4   65.0   123.    61.4  
    ##  8 O2W_2024  RIC                 4   53.8   108.    53.8  
    ##  9 O2W_2024  TIM                 4   49.0    35.1   17.5  
    ## 10 O2W_2024  TIC                 4   11.7    21.9   11.0  
    ## 11 V_2023    RNO                 4   24.2     8.20   4.10 
    ## 12 V_2023    RIM                 4  126.    107.    53.7  
    ## 13 V_2023    RIC                 4  170.    126.    63.2  
    ## 14 V_2023    TIM                 4  662.    342.   171.   
    ## 15 V_2023    TIC                 4  850.    311.   155.

## Reduced-data summaries

Raw means for the reduced dataset are calculated separately to allow
direct comparison with the model-based summaries of the same two
site-years.

``` r
# Overall site-year means
inrow_raw_site <- inrow_dat_reduced |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(inrow_weed_biomass_kg_ha),
    sd = sd(inrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Overall treatment means
inrow_raw <- inrow_dat_reduced |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    mean = mean(inrow_weed_biomass_kg_ha),
    sd = sd(inrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Treatment means within site-years
inrow_raw_interaction <- inrow_dat_reduced |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    mean = mean(inrow_weed_biomass_kg_ha),
    sd = sd(inrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Termination method means (shared tactics only)
inrow_raw_term <- inrow_dat_reduced |>
  filter(supplemental_weed_management %in% c("IM", "IC")) |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    mean = mean(inrow_weed_biomass_kg_ha),
    sd = sd(inrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Supplemental management means within rolled systems
inrow_raw_supp <- inrow_dat_reduced |>
  filter(termination_method == "R") |>
  group_by(supplemental_weed_management) |>
  summarise(
    n = n(),
    mean = mean(inrow_weed_biomass_kg_ha),
    sd = sd(inrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Display results
inrow_raw_site
```

    ## # A tibble: 2 × 5
    ##   site_year     n  mean    sd    se
    ##   <fct>     <int> <dbl> <dbl> <dbl>
    ## 1 O2W_2024     20  42.0  72.5  16.2
    ## 2 V_2023       20 366.  388.   86.8

``` r
inrow_raw
```

    ## # A tibble: 5 × 5
    ##   weed_management     n  mean    sd    se
    ##   <fct>           <int> <dbl> <dbl> <dbl>
    ## 1 RNO                 8  27.3  33.9  12.0
    ## 2 RIM                 8  95.4 112.   39.5
    ## 3 RIC                 8 112.  125.   44.3
    ## 4 TIM                 8 356.  398.  141. 
    ## 5 TIC                 8 431.  492.  174.

``` r
inrow_raw_interaction
```

    ## # A tibble: 10 × 6
    ##    site_year weed_management     n  mean     sd     se
    ##    <fct>     <fct>           <int> <dbl>  <dbl>  <dbl>
    ##  1 O2W_2024  RNO                 4  30.3  50.8   25.4 
    ##  2 O2W_2024  RIM                 4  65.0 123.    61.4 
    ##  3 O2W_2024  RIC                 4  53.8 108.    53.8 
    ##  4 O2W_2024  TIM                 4  49.0  35.1   17.5 
    ##  5 O2W_2024  TIC                 4  11.7  21.9   11.0 
    ##  6 V_2023    RNO                 4  24.2   8.20   4.10
    ##  7 V_2023    RIM                 4 126.  107.    53.7 
    ##  8 V_2023    RIC                 4 170.  126.    63.2 
    ##  9 V_2023    TIM                 4 662.  342.   171.  
    ## 10 V_2023    TIC                 4 850.  311.   155.

``` r
inrow_raw_term
```

    ## # A tibble: 2 × 5
    ##   termination_method     n  mean    sd    se
    ##   <fct>              <int> <dbl> <dbl> <dbl>
    ## 1 R                     16  104.  115.  28.7
    ## 2 T                     16  393.  434. 109.

``` r
inrow_raw_supp
```

    ## # A tibble: 3 × 5
    ##   supplemental_weed_management     n  mean    sd    se
    ##   <fct>                        <int> <dbl> <dbl> <dbl>
    ## 1 IC                               8 112.  125.   44.3
    ## 2 IM                               8  95.4 112.   39.5
    ## 3 NO                               8  27.3  33.9  12.0

# Compact letter displays

Compact letter displays are based on unadjusted model-based pairwise
Wald tests using Model B3 at alpha = 0.05.

Given the significant management-by-site-year interaction, letters are
assigned within site-years. Letters are presented only for site-years
where the overall management effect is significant.

Shared letters indicate that no significant difference was detected,
rather than statistical equivalence.

Compact letter displays are exploratory and restricted to site-years
included in the reduced-data analysis. No inferential comparisons are
presented for O2 East.

``` r
# Identify site-years with significant management effects
significant_sites <- inrow_simple_effects_b3 |>
  as.data.frame() |>
  filter(p.value < 0.05) |>
  pull(site_year) |>
  as.character()

# Identify corresponding estimated marginal means
inrow_interaction_grid <- as.data.frame(
  inrow_means_interaction_b3
)

inrow_means_cld <- inrow_means_interaction_b3[
  which(inrow_interaction_grid$site_year %in% significant_sites)
]

# Within-site-year compact letter displays
inrow_cld_interaction <- multcomp::cld(
  inrow_means_cld,
  by = "site_year",
  adjust = "none",
  Letters = letters,
  reversed = TRUE,
  type = "response"
) |>
  as_tibble() |>
  mutate(
    weed_management = factor(
      paste0(
        termination_method,
        supplemental_weed_management
      ),
      levels = treatment_levels
    ),
    .group = str_trim(.group)
  )

inrow_cld_interaction
```

    ## # A tibble: 5 × 10
    ##   termination_method supplemental_weed_managem…¹ site_year response     SE    df
    ##   <fct>              <fct>                       <fct>        <dbl>  <dbl> <dbl>
    ## 1 T                  IC                          V_2023       837.  245.     Inf
    ## 2 T                  IM                          V_2023       637.  190.     Inf
    ## 3 R                  IC                          V_2023       153.   52.8    Inf
    ## 4 R                  IM                          V_2023       113.   40.1    Inf
    ## 5 R                  NO                          V_2023        23.4   9.87   Inf
    ## # ℹ abbreviated name: ¹​supplemental_weed_management
    ## # ℹ 4 more variables: asymp.LCL <dbl>, asymp.UCL <dbl>, .group <chr>,
    ## #   weed_management <fct>

# Compare raw and model-based means

Observed arithmetic means and descriptive standard errors are presented
alongside Model B3 back-transformed estimated marginal means,
model-based standard errors and 95% confidence intervals.

Overall model-based means represent averages on the log-link scale,
back-transformed to the response scale.

Compact letter displays are presented within site-years where the
overall management effect is significant.

``` r
# Helper function: Standardize raw mean columns
format_raw_means <- function(x) {
  x |>
    rename(
      raw_mean = mean,
      raw_sd = sd,
      raw_se = se
    )
}

# Helper function: Standardize model-based mean columns
format_model_means <- function(x) {
  summary(
    x,
    type = "response",
    infer = c(TRUE, FALSE)
  ) |>
    as_tibble() |>
    rename(
      model_mean = response,
      model_se = SE,
      lower_ci = asymp.LCL,
      upper_ci = asymp.UCL
    )
}

# Overall site-year means
inrow_site_year <- inrow_raw_site |>
  format_raw_means() |>
  left_join(
    format_model_means(inrow_means_site_b3) |>
      select(site_year, model_mean, model_se, lower_ci, upper_ci),
    by = "site_year"
  )

# Overall treatment means
inrow_management <- inrow_raw |>
  format_raw_means() |>
  left_join(
    format_model_means(inrow_means_b3) |>
      mutate(
        weed_management = factor(
          paste0(
            termination_method,
            supplemental_weed_management
          ),
          levels = treatment_levels
        )
      ) |>
      select(
        weed_management,
        model_mean,
        model_se,
        lower_ci,
        upper_ci
      ),
    by = "weed_management"
  )

# Treatment means within site-years
inrow_interaction <- inrow_raw_interaction |>
  format_raw_means() |>
  left_join(
    format_model_means(inrow_means_interaction_b3) |>
      mutate(
        weed_management = factor(
          paste0(
            termination_method,
            supplemental_weed_management
          ),
          levels = treatment_levels
        )
      ) |>
      select(
        site_year,
        weed_management,
        model_mean,
        model_se,
        lower_ci,
        upper_ci
      ),
    by = c("site_year", "weed_management")
  ) |>
  left_join(
    inrow_cld_interaction |>
      select(site_year, weed_management, .group),
    by = c("site_year", "weed_management")
  ) |>
  rename(cld = .group)

# Termination method means (shared tactics)
inrow_termination <- inrow_raw_term |>
  format_raw_means() |>
  mutate(
    termination_method = recode(
      as.character(termination_method),
      R = "Rolled",
      T = "Tilled"
    )
  ) |>
  left_join(
    format_model_means(inrow_means_term_b3) |>
      select(contrast, model_mean, model_se, lower_ci, upper_ci),
    by = c("termination_method" = "contrast")
  )

# Supplemental management means within rolled systems
inrow_supplemental <- inrow_raw_supp |>
  format_raw_means() |>
  left_join(
    format_model_means(inrow_means_supp_b3) |>
      select(
        supplemental_weed_management,
        model_mean,
        model_se,
        lower_ci,
        upper_ci
      ),
    by = "supplemental_weed_management"
  )

# Display results
inrow_site_year
```

    ## # A tibble: 2 × 9
    ##   site_year     n raw_mean raw_sd raw_se model_mean model_se lower_ci upper_ci
    ##   <fct>     <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>    <dbl>
    ## 1 O2W_2024     20     42.0   72.5   16.2       30.3     14.7     11.7     78.5
    ## 2 V_2023       20    366.   388.    86.8      185.      45.9    114.     301.

``` r
inrow_management
```

    ## # A tibble: 5 × 9
    ##   weed_management     n raw_mean raw_sd raw_se model_mean model_se lower_ci
    ##   <fct>           <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>
    ## 1 RNO                 8     27.3   33.9   12.0       23.3     12.1     8.41
    ## 2 RIM                 8     95.4  112.    39.5       73.4     35.3    28.6 
    ## 3 RIC                 8    112.   125.    44.3       77.0     38.3    29.1 
    ## 4 TIM                 8    356.   398.   141.       174.      73.5    75.8 
    ## 5 TIC                 8    431.   492.   174.       102.      53.3    36.8 
    ## # ℹ 1 more variable: upper_ci <dbl>

``` r
inrow_interaction
```

    ## # A tibble: 10 × 11
    ##    site_year weed_management     n raw_mean raw_sd raw_se model_mean model_se
    ##    <fct>     <fct>           <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>
    ##  1 O2W_2024  RNO                 4     30.3  50.8   25.4        23.2    22.0 
    ##  2 O2W_2024  RIM                 4     65.0 123.    61.4        47.8    42.2 
    ##  3 O2W_2024  RIC                 4     53.8 108.    53.8        38.8    35.7 
    ##  4 O2W_2024  TIM                 4     49.0  35.1   17.5        47.4    37.5 
    ##  5 O2W_2024  TIC                 4     11.7  21.9   11.0        12.5    12.5 
    ##  6 V_2023    RNO                 4     24.2   8.20   4.10       23.4     9.87
    ##  7 V_2023    RIM                 4    126.  107.    53.7       113.     40.1 
    ##  8 V_2023    RIC                 4    170.  126.    63.2       153.     52.8 
    ##  9 V_2023    TIM                 4    662.  342.   171.        637.    190.  
    ## 10 V_2023    TIC                 4    850.  311.   155.        837.    245.  
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
inrow_termination
```

    ## # A tibble: 2 × 9
    ##   termination_method     n raw_mean raw_sd raw_se model_mean model_se lower_ci
    ##   <chr>              <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>
    ## 1 Rolled                16     104.   115.   28.7       75.2     29.7     34.7
    ## 2 Tilled                16     393.   434.  109.       133.      46.6     67.1
    ## # ℹ 1 more variable: upper_ci <dbl>

``` r
inrow_supplemental
```

    ## # A tibble: 3 × 9
    ##   supplemental_weed_management     n raw_mean raw_sd raw_se model_mean model_se
    ##   <fct>                        <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>
    ## 1 IC                               8    112.   125.    44.3       77.0     38.3
    ## 2 IM                               8     95.4  112.    39.5       73.4     35.3
    ## 3 NO                               8     27.3   33.9   12.0       23.3     12.1
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

# Figure

Bars show observed arithmetic means ± descriptive SE for all three
site-years. No compact letter displays are presented because inferential
results are exploratory and restricted to two site-years.

``` r
# Prepare full-data figure
inrow_fig_dat <- inrow_raw_interaction_all |>
  mutate(
    site_year = factor(
      site_year,
      levels = names(experiment_labels)
    )
  )

# Figure
inrow_fig <- ggplot(
  inrow_fig_dat,
  aes(
    x = weed_management,
    y = raw_mean,
    fill = weed_management
  )
) +
  geom_col() +
  geom_errorbar(
    aes(
      ymin = pmax(0, raw_mean - raw_se),
      ymax = raw_mean + raw_se
    ),
    width = 0.2
  ) +
  facet_wrap(
    ~ site_year,
    nrow = 1,
    labeller = as_labeller(experiment_labels)
  ) +
  scale_fill_manual(
    values = treatment_colors,
    guide = "none"
  ) +
  scale_y_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    x = "Weed management",
    y = expression("In-row weed biomass (kg ha"^{-1}*")")
  )

inrow_fig
```

![](inrow_weed_biomass_analysis_files/figure-gfm/inrow-weed-biomass-figure-1.png)<!-- -->

``` r
ggsave(
  filename = here("working", "inrow_weed_biomass.png"),
  plot = inrow_fig,
  width = 11,
  height = 5,
  dpi = 300,
  bg = "white"
)
```

# Export results

Full-data descriptive means are reported for all three site-years. All
model-based results and corresponding raw mean summaries are restricted
to the two-site-year exploratory analysis.

Substituted values are exported separately to document the
small-positive-value sensitivity analysis.

``` r
# Helper function for combining back-transformed comparisons
combine_comparisons <- function(b1, b3) {
  bind_rows(
    B1 = as.data.frame(summary(
      b1, type = "response", infer = c(TRUE, TRUE)
    )),
    B3 = as.data.frame(summary(
      b3, type = "response", infer = c(TRUE, TRUE)
    )),
    .id = "approach"
  )
}

# Combine pairwise comparisons
inrow_pairs_all <- combine_comparisons(
  inrow_pairs_b1,
  inrow_pairs_b3
)

inrow_pairs_site_all <- combine_comparisons(
  inrow_pairs_site_b1,
  inrow_pairs_site_b3
)

inrow_pairs_interaction_all <- combine_comparisons(
  inrow_pairs_interaction_b1,
  inrow_pairs_interaction_b3
)

# Dispersion model comparison
inrow_dispersion_comparison <- anova(
  inrow_model_reduced_common,
  inrow_model_b1
) |>
  as.data.frame() |>
  rownames_to_column("model")

# Export results
writexl::write_xlsx(
  list(
    "Model information" = inrow_model_info,
    "Diagnostics" = inrow_diagnostics,
    "Variance components" = inrow_var,
    "ANOVA" = inrow_anova,
    "Model fit" = inrow_fit,
    "Dispersion comparison" = inrow_dispersion_comparison,
    "Full-data descriptive means" = inrow_raw_interaction_all,
    "Site-year means" = inrow_site_year,
    "Management means" = inrow_management,
    "Interaction means" = inrow_interaction,
    "Termination means" = inrow_termination,
    "Supplemental means" = inrow_supplemental,
    "Site-year comparisons" = inrow_pairs_site_all,
    "Management comparisons" = inrow_pairs_all,
    "Interaction comparisons" = inrow_pairs_interaction_all,
    "Specific contrasts" = inrow_contrasts,
    "Within-site contrasts" = inrow_contrasts_site,
    "Joint tests B3" = inrow_joint_tests_b3,
    "Simple effects B3" = as.data.frame(inrow_simple_effects_b3),
    "Substituted values" = inrow_substituted_values
  ),
  path = here("working", "inrow_weed_biomass_results.xlsx")
)
```
