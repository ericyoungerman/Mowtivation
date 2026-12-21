Inter-row weed biomass analysis
================

- [Research question and experimental
  design](#research-question-and-experimental-design)
- [Setup](#setup)
- [Import data](#import-data)
- [Prepare data](#prepare-data)
- [Verify experimental design](#verify-experimental-design)
- [Explore response distribution](#explore-response-distribution)
- [Fit models](#fit-models)
- [Compare models](#compare-models)
- [Model information](#model-information)
- [Model diagnostics](#model-diagnostics)
  - [Investigate residual patterns](#investigate-residual-patterns)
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
- [Compact letter displays](#compact-letter-displays)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Figure](#figure)
- [Dispersion sensitivity analysis](#dispersion-sensitivity-analysis)

# Research question and experimental design

How do cereal rye termination method and supplemental weed management
affect Inter-row weed biomass, and do these effects vary among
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

Inter-row weed biomass was standardized to kg/ha based on the entire
sampled quadrat area. Each subplot contributes one observation.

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
interrow_dat <- dat |>
  select(
    interrow_weed_biomass_kg_ha,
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

glimpse(interrow_dat)
```

    ## Rows: 60
    ## Columns: 8
    ## $ interrow_weed_biomass_kg_ha  <dbl> 889.8, 14.4, 137.8, 914.7, 440.5, 389.2, …
    ## $ weed_management              <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, T…
    ## $ site_year                    <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V…
    ## $ block                        <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,…
    ## $ plot                         <int> 101, 102, 103, 104, 105, 201, 202, 203, 2…
    ## $ id                           <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_20…
    ## $ termination_method           <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R,…
    ## $ supplemental_weed_management <fct> IM, IC, IM, NO, IC, IC, NO, IM, IC, IM, I…

``` r
levels(interrow_dat$weed_management)
```

    ## [1] "RNO" "RIM" "RIC" "TIM" "TIC"

``` r
levels(interrow_dat$termination_method)
```

    ## [1] "R" "T"

``` r
levels(interrow_dat$supplemental_weed_management)
```

    ## [1] "IC" "IM" "NO"

# Verify experimental design

``` r
# Verify main-plot structure
interrow_dat |>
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
interrow_dat |>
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
interrow_dat |>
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
  interrow_dat$termination_method,
  interrow_dat$supplemental_weed_management
)
```

    ##    
    ##     IC IM NO
    ##   R 12 12 12
    ##   T 12 12  0

``` r
# Check missing values
colSums(is.na(interrow_dat))
```

    ##  interrow_weed_biomass_kg_ha              weed_management 
    ##                            0                            0 
    ##                    site_year                        block 
    ##                            0                            0 
    ##                         plot                           id 
    ##                            0                            0 
    ##           termination_method supplemental_weed_management 
    ##                            0                            0

``` r
# Check duplicate subplot IDs
sum(duplicated(interrow_dat$id))
```

    ## [1] 0

``` r
# Check range of Inter-row weed biomass observations
summary(interrow_dat$interrow_weed_biomass_kg_ha)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##     0.0     0.5    41.1   149.9   187.7   914.7

``` r
# Check for negative and non-finite values
sum(interrow_dat$interrow_weed_biomass_kg_ha < 0)
```

    ## [1] 0

``` r
sum(!is.finite(interrow_dat$interrow_weed_biomass_kg_ha))
```

    ## [1] 0

# Explore response distribution

``` r
# Overall distribution
ggplot(interrow_dat, aes(x = interrow_weed_biomass_kg_ha)) +
  geom_histogram(bins = 20, color = "white") +
  labs(
    x = expression("Inter-row weed biomass (kg ha"^{-1}*")"),
    y = "Frequency"
  )
```

![](interrow_weed_biomass_analysis_files/figure-gfm/explore-distribution-1.png)<!-- -->

``` r
# Distribution by site-year
ggplot(
  interrow_dat,
  aes(x = site_year, y = interrow_weed_biomass_kg_ha)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0) +
  labs(
    x = "Site-year",
    y = expression("Inter-row weed biomass (kg ha"^{-1}*")")
  )
```

![](interrow_weed_biomass_analysis_files/figure-gfm/explore-distribution-2.png)<!-- -->

``` r
# Zero observations and variability by site-year
interrow_distribution_site <- interrow_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    n_zeros = sum(interrow_weed_biomass_kg_ha == 0),
    percent_zeros = 100 * n_zeros / n,
    mean = mean(interrow_weed_biomass_kg_ha),
    sd = sd(interrow_weed_biomass_kg_ha),
    .groups = "drop"
  )

# Zero observations within treatment and site-year
interrow_distribution_treatment <- interrow_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    n_zeros = sum(interrow_weed_biomass_kg_ha == 0),
    mean = mean(interrow_weed_biomass_kg_ha),
    sd = sd(interrow_weed_biomass_kg_ha),
    .groups = "drop"
  )

interrow_distribution_site
```

    ## # A tibble: 3 × 6
    ##   site_year     n n_zeros percent_zeros  mean    sd
    ##   <fct>     <int>   <int>         <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20       7            35  59.4  124.
    ## 2 O2W_2024     20       4            20 121.   230.
    ## 3 V_2023       20       2            10 269.   274.

``` r
interrow_distribution_treatment
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n n_zeros   mean      sd
    ##    <fct>     <fct>           <int>   <int>  <dbl>   <dbl>
    ##  1 O2E_2024  RNO                 4       2 116.   229.   
    ##  2 O2E_2024  RIM                 4       0  24.1   29.0  
    ##  3 O2E_2024  RIC                 4       2  10     19.3  
    ##  4 O2E_2024  TIM                 4       1 116    162.   
    ##  5 O2E_2024  TIC                 4       2  30.4   58.0  
    ##  6 O2W_2024  RNO                 4       0 384.   443.   
    ##  7 O2W_2024  RIM                 4       0  22.8   23.9  
    ##  8 O2W_2024  RIC                 4       2  51.1   63.2  
    ##  9 O2W_2024  TIM                 4       0 146.    57.1  
    ## 10 O2W_2024  TIC                 4       2   0.45   0.661
    ## 11 V_2023    RNO                 4       0 395.   388.   
    ## 12 V_2023    RIM                 4       0 132.    55.3  
    ## 13 V_2023    RIC                 4       0 293.   171.   
    ## 14 V_2023    TIM                 4       0 522.   259.   
    ## 15 V_2023    TIC                 4       2   3.85   7.05

# Fit models

Inter-row weed biomass was modeled using a Tweedie distribution with a
log link to accommodate continuous, nonnegative observations, including
zeros.

Both model parameterizations retain the full design-based random-effects
structure and interactions with site-year.

Common and site-year-specific dispersion structures are evaluated using
Model B1. Model B3 is expected to be rank deficient because the tilled
treatment without supplemental weed management was not included.

``` r
# Sum contrasts for Type III fixed-effect tests
contrasts(interrow_dat$weed_management) <- contr.sum(5)
contrasts(interrow_dat$termination_method) <- contr.sum(2)
contrasts(interrow_dat$supplemental_weed_management) <- contr.sum(3)
contrasts(interrow_dat$site_year) <- contr.sum(3)

# Model B1: Common dispersion
interrow_model_b1_common <- glmmTMB(
  interrow_weed_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ 1,
  data = interrow_dat
)

# Model B1: Site-year-specific dispersion
interrow_model_b1 <- glmmTMB(
  interrow_weed_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ site_year,
  data = interrow_dat
)

# Model B3: Site-year-specific dispersion
interrow_model_b3 <- glmmTMB(
  interrow_weed_biomass_kg_ha ~
    termination_method * supplemental_weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ site_year,
  data = interrow_dat,
  control = glmmTMBControl(rank_check = "adjust")
)
```

    ## dropping columns from rank-deficient conditional model: termination_method1:supplemental_weed_management2, termination_method1:supplemental_weed_management2:site_year1, termination_method1:supplemental_weed_management2:site_year2

``` r
summary(interrow_model_b1_common)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## interrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 |  
    ##     site_year:block) + (1 | site_year:block:termination_method)
    ## Data: interrow_dat
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     612.0     651.8    -287.0     574.0        41 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance  Std.Dev. 
    ##  site_year:block                    (Intercept) 1.496e-01 0.3867212
    ##  site_year:block:termination_method (Intercept) 1.255e-07 0.0003542
    ## Number of obs: 60, groups:  
    ## site_year:block, 12; site_year:block:termination_method, 24
    ## 
    ## Dispersion parameter for tweedie family (): 6.75 
    ## 
    ## Conditional model:
    ##                              Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                  3.908240   0.241689  16.171  < 2e-16 ***
    ## weed_management1             1.510586   0.303494   4.977 6.45e-07 ***
    ## weed_management2            -0.227555   0.356638  -0.638   0.5234    
    ## weed_management3            -0.003071   0.357747  -0.009   0.9932    
    ## weed_management4             1.443963   0.320628   4.504 6.68e-06 ***
    ## site_year1                  -0.298174   0.307634  -0.969   0.3324    
    ## site_year2                  -0.551327   0.335886  -1.641   0.1007    
    ## weed_management1:site_year1 -0.544218   0.432078  -1.260   0.2078    
    ## weed_management2:site_year1 -0.214758   0.516552  -0.416   0.6776    
    ## weed_management3:site_year1 -1.327085   0.560143  -2.369   0.0178 *  
    ## weed_management4:site_year1 -0.263930   0.428843  -0.615   0.5383    
    ## weed_management1:site_year2  0.938498   0.416265   2.255   0.0242 *  
    ## weed_management2:site_year2 -0.133335   0.542600  -0.246   0.8059    
    ## weed_management3:site_year2  0.428414   0.520201   0.824   0.4102    
    ## weed_management4:site_year2  0.247255   0.444666   0.556   0.5782    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
summary(interrow_model_b1)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## interrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 |  
    ##     site_year:block) + (1 | site_year:block:termination_method)
    ## Dispersion:                                   ~site_year
    ## Data: interrow_dat
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     607.8     651.8    -282.9     565.8        39 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance  Std.Dev. 
    ##  site_year:block                    (Intercept) 8.322e-08 0.0002885
    ##  site_year:block:termination_method (Intercept) 8.854e-01 0.9409306
    ## Number of obs: 60, groups:  
    ## site_year:block, 12; site_year:block:termination_method, 24
    ## 
    ## Conditional model:
    ##                             Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                   3.6511     0.2966  12.311  < 2e-16 ***
    ## weed_management1              1.3017     0.3371   3.861 0.000113 ***
    ## weed_management2             -0.2883     0.3511  -0.821 0.411609    
    ## weed_management3             -0.1706     0.3925  -0.435 0.663763    
    ## weed_management4              1.6100     0.3649   4.413 1.02e-05 ***
    ## site_year1                   -0.2110     0.3965  -0.532 0.594644    
    ## site_year2                   -0.8257     0.3905  -2.115 0.034453 *  
    ## weed_management1:site_year1  -0.4897     0.5311  -0.922 0.356507    
    ## weed_management2:site_year1  -0.1371     0.5774  -0.237 0.812286    
    ## weed_management3:site_year1  -1.2421     0.6690  -1.857 0.063368 .  
    ## weed_management4:site_year1  -0.4256     0.5575  -0.763 0.445194    
    ## weed_management1:site_year2   0.7100     0.4213   1.685 0.091915 .  
    ## weed_management2:site_year2  -0.3254     0.4743  -0.686 0.492616    
    ## weed_management3:site_year2   0.1432     0.5055   0.283 0.777051    
    ## weed_management4:site_year2   0.5339     0.4935   1.082 0.279375    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Dispersion model:
    ##             Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)   1.6430     0.2018   8.141 3.92e-16 ***
    ## site_year1    0.7189     0.2486   2.892  0.00383 ** 
    ## site_year2   -0.5041     0.3913  -1.288  0.19767    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
summary(interrow_model_b3)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## interrow_weed_biomass_kg_ha ~ termination_method * supplemental_weed_management *  
    ##     site_year + (1 | site_year:block) + (1 | site_year:block:termination_method)
    ## Dispersion:                                   ~site_year
    ## Data: interrow_dat
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     607.8     651.8    -282.9     565.8        39 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance  Std.Dev. 
    ##  site_year:block                    (Intercept) 8.177e-08 0.0002859
    ##  site_year:block:termination_method (Intercept) 8.853e-01 0.9409303
    ## Number of obs: 60, groups:  
    ## site_year:block, 12; site_year:block:termination_method, 24
    ## 
    ## Conditional model:
    ##                                                              Estimate
    ## (Intercept)                                                    4.8811
    ## termination_method1                                           -0.9492
    ## supplemental_weed_management1                                 -2.5418
    ## supplemental_weed_management2                                 -0.5692
    ## site_year1                                                    -0.9782
    ## site_year2                                                    -0.2202
    ## termination_method1:supplemental_weed_management1              2.0902
    ## termination_method1:supplemental_weed_management2                  NA
    ## termination_method1:site_year1                                 0.1442
    ## termination_method1:site_year2                                -0.4297
    ## supplemental_weed_management1:site_year1                       1.2934
    ## supplemental_weed_management2:site_year1                       0.4859
    ## supplemental_weed_management1:site_year2                      -1.0648
    ## supplemental_weed_management2:site_year2                      -0.5013
    ## termination_method1:supplemental_weed_management1:site_year1  -1.9126
    ## termination_method1:supplemental_weed_management2:site_year1       NA
    ## termination_method1:supplemental_weed_management1:site_year2   1.0320
    ## termination_method1:supplemental_weed_management2:site_year2       NA
    ##                                                              Std. Error z value
    ## (Intercept)                                                      0.3260  14.974
    ## termination_method1                                              0.2961  -3.206
    ## supplemental_weed_management1                                    0.3248  -7.826
    ## supplemental_weed_management2                                    0.2842  -2.003
    ## site_year1                                                       0.4724  -2.071
    ## site_year2                                                       0.4048  -0.544
    ## termination_method1:supplemental_weed_management1                0.3953   5.287
    ## termination_method1:supplemental_weed_management2                    NA      NA
    ## termination_method1:site_year1                                   0.4656   0.310
    ## termination_method1:site_year2                                   0.4051  -1.061
    ## supplemental_weed_management1:site_year1                         0.4945   2.616
    ## supplemental_weed_management2:site_year1                         0.4887   0.994
    ## supplemental_weed_management1:site_year2                         0.4579  -2.325
    ## supplemental_weed_management2:site_year2                         0.3553  -1.411
    ## termination_method1:supplemental_weed_management1:site_year1     0.6343  -3.015
    ## termination_method1:supplemental_weed_management2:site_year1         NA      NA
    ## termination_method1:supplemental_weed_management1:site_year2     0.5406   1.909
    ## termination_method1:supplemental_weed_management2:site_year2         NA      NA
    ##                                                              Pr(>|z|)    
    ## (Intercept)                                                   < 2e-16 ***
    ## termination_method1                                           0.00135 ** 
    ## supplemental_weed_management1                                5.02e-15 ***
    ## supplemental_weed_management2                                 0.04515 *  
    ## site_year1                                                    0.03839 *  
    ## site_year2                                                    0.58657    
    ## termination_method1:supplemental_weed_management1            1.24e-07 ***
    ## termination_method1:supplemental_weed_management2                  NA    
    ## termination_method1:site_year1                                0.75670    
    ## termination_method1:site_year2                                0.28887    
    ## supplemental_weed_management1:site_year1                      0.00891 ** 
    ## supplemental_weed_management2:site_year1                      0.32012    
    ## supplemental_weed_management1:site_year2                      0.02005 *  
    ## supplemental_weed_management2:site_year2                      0.15829    
    ## termination_method1:supplemental_weed_management1:site_year1  0.00257 ** 
    ## termination_method1:supplemental_weed_management2:site_year1       NA    
    ## termination_method1:supplemental_weed_management1:site_year2  0.05627 .  
    ## termination_method1:supplemental_weed_management2:site_year2       NA    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Dispersion model:
    ##             Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)   1.6430     0.2018   8.141 3.92e-16 ***
    ## site_year1    0.7189     0.2486   2.892  0.00383 ** 
    ## site_year2   -0.5041     0.3913  -1.288  0.19767    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Compare models

Common and site-year-specific dispersion structures are compared using
Model B1. Models B1 and B3 with site-year-specific dispersion are then
compared to assess numerical equivalence.

``` r
# Check optimizer convergence
interrow_model_b1_common$fit$convergence
```

    ## [1] 0

``` r
interrow_model_b1$fit$convergence
```

    ## [1] 0

``` r
interrow_model_b3$fit$convergence
```

    ## [1] 0

``` r
# Check positive-definite Hessian
interrow_model_b1_common$sdr$pdHess
```

    ## [1] TRUE

``` r
interrow_model_b1$sdr$pdHess
```

    ## [1] TRUE

``` r
interrow_model_b3$sdr$pdHess
```

    ## [1] TRUE

``` r
# Compare model fit
AIC(
  interrow_model_b1_common,
  interrow_model_b1,
  interrow_model_b3
)
```

    ##                          df      AIC
    ## interrow_model_b1_common 19 611.9671
    ## interrow_model_b1        21 607.8032
    ## interrow_model_b3        21 607.8032

``` r
# Likelihood ratio test for dispersion structure
anova(
  interrow_model_b1_common,
  interrow_model_b1
)
```

    ## Data: interrow_dat
    ## Models:
    ## interrow_model_b1_common: interrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 | , zi=~0, disp=~1
    ## interrow_model_b1_common:     site_year:block) + (1 | site_year:block:termination_method), zi=~0, disp=~site_year
    ## interrow_model_b1: interrow_weed_biomass_kg_ha ~ weed_management * site_year + (1 | , zi=~0, disp=~1
    ## interrow_model_b1:     site_year:block) + (1 | site_year:block:termination_method), zi=~0, disp=~site_year
    ##                          Df    AIC    BIC  logLik deviance  Chisq Chi Df
    ## interrow_model_b1_common 19 611.97 651.76 -286.98   573.97              
    ## interrow_model_b1        21 607.80 651.78 -282.90   565.80 8.1639      2
    ##                          Pr(>Chisq)  
    ## interrow_model_b1_common             
    ## interrow_model_b1           0.01687 *
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
# Compare fitted values
all.equal(
  fitted(interrow_model_b1),
  fitted(interrow_model_b3),
  tolerance = 1e-4
)
```

    ## [1] TRUE

``` r
# Compare fixed-effect predictions on the link scale
all.equal(
  predict(interrow_model_b1, type = "link", re.form = NA),
  predict(interrow_model_b3, type = "link", re.form = NA),
  tolerance = 1e-4
)
```

    ## dropping columns from rank-deficient conditional model: termination_method1:supplemental_weed_management2, termination_method1:supplemental_weed_management2:site_year1, termination_method1:supplemental_weed_management2:site_year2

    ## [1] TRUE

``` r
# Compare Pearson residuals
all.equal(
  residuals(interrow_model_b1, type = "pearson"),
  residuals(interrow_model_b3, type = "pearson"),
  tolerance = 1e-4
)
```

    ## [1] TRUE

``` r
# Compare log likelihoods
logLik(interrow_model_b1)
```

    ## 'log Lik.' -282.9016 (df=21)

``` r
logLik(interrow_model_b3)
```

    ## 'log Lik.' -282.9016 (df=21)

``` r
# Examine random effects
VarCorr(interrow_model_b1)
```

    ## 
    ## Conditional model:
    ##  Groups                             Name        Std.Dev.  
    ##  site_year:block                    (Intercept) 0.00028847
    ##  site_year:block:termination_method (Intercept) 0.94093057

``` r
VarCorr(interrow_model_b3)
```

    ## 
    ## Conditional model:
    ##  Groups                             Name        Std.Dev.  
    ##  site_year:block                    (Intercept) 0.00028595
    ##  site_year:block:termination_method (Intercept) 0.94093025

``` r
# Compare Tweedie power parameters
glmmTMB::family_params(interrow_model_b1_common)
```

    ## Tweedie power 
    ##       1.63017

``` r
glmmTMB::family_params(interrow_model_b1)
```

    ## Tweedie power 
    ##      1.576616

``` r
glmmTMB::family_params(interrow_model_b3)
```

    ## Tweedie power 
    ##      1.576616

# Model information

``` r
interrow_model_info <- tibble(
  response = "Inter-row weed biomass",
  units = "kg/ha",
  approach = c("B1", "B3"),
  model_type = "Generalized linear mixed-effects model",
  distribution = "Tweedie",
  link = "Log",
  transformation = "None",
  estimation = "Maximum likelihood",
  dispersion = "Site-year specific",
  tweedie_power = c(
    glmmTMB::family_params(interrow_model_b1),
    glmmTMB::family_params(interrow_model_b3)
  ),
  formula = c(
    paste(deparse(formula(interrow_model_b1)), collapse = " "),
    paste(deparse(formula(interrow_model_b3)), collapse = " ")
  ),
  observations = c(
    nobs(interrow_model_b1),
    nobs(interrow_model_b3)
  ),
  site_years = n_distinct(interrow_dat$site_year),
  blocks = n_distinct(interrow_dat$site_year, interrow_dat$block),
  main_plots = n_distinct(
    interrow_dat$site_year,
    interrow_dat$block,
    interrow_dat$termination_method
  ),
  df_method = "Asymptotic",
  status = c("Reference", "Provisional primary")
)

interrow_model_info
```

    ## # A tibble: 2 × 17
    ##   response           units approach model_type distribution link  transformation
    ##   <chr>              <chr> <chr>    <chr>      <chr>        <chr> <chr>         
    ## 1 Inter-row weed bi… kg/ha B1       Generaliz… Tweedie      Log   None          
    ## 2 Inter-row weed bi… kg/ha B3       Generaliz… Tweedie      Log   None          
    ## # ℹ 10 more variables: estimation <chr>, dispersion <chr>, tweedie_power <dbl>,
    ## #   formula <chr>, observations <int>, site_years <int>, blocks <int>,
    ## #   main_plots <int>, df_method <chr>, status <chr>

# Model diagnostics

Simulation-based residual diagnostics are used to evaluate
distributional fit, dispersion, zero frequency, and outliers.

Given the numerical agreement between Models B1 and B3, residual
diagnostics are presented for Model B3, while optimizer convergence and
Hessian checks are conducted for both models.

The block-level random-effect variance approached zero, while the
main-plot variance remained nonzero. Both random effects were retained
to reflect the experimental design.

``` r
# Simulate residuals
interrow_resid <- DHARMa::simulateResiduals(
  fittedModel = interrow_model_b3,
  n = 1000,
  seed = 123
)
```

    ## dropping columns from rank-deficient conditional model: termination_method1:supplemental_weed_management2, termination_method1:supplemental_weed_management2:site_year1, termination_method1:supplemental_weed_management2:site_year2

``` r
# Standard diagnostic plots
plot(interrow_resid)
```

![](interrow_weed_biomass_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
# Numerical diagnostic tests
interrow_uniformity <- DHARMa::testUniformity(interrow_resid)
```

![](interrow_weed_biomass_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
interrow_dispersion <- DHARMa::testDispersion(interrow_resid)
```

![](interrow_weed_biomass_analysis_files/figure-gfm/model-diagnostics-3.png)<!-- -->

``` r
interrow_zero_inflation <- DHARMa::testZeroInflation(interrow_resid)
```

![](interrow_weed_biomass_analysis_files/figure-gfm/model-diagnostics-4.png)<!-- -->

``` r
interrow_outliers <- DHARMa::testOutliers(interrow_resid)
```

![](interrow_weed_biomass_analysis_files/figure-gfm/model-diagnostics-5.png)<!-- -->

``` r
# Diagnostic summary
interrow_diagnostics <- tibble(
  approach = c("B1", "B3"),
  converged = c(
    interrow_model_b1$fit$convergence == 0,
    interrow_model_b3$fit$convergence == 0
  ),
  positive_definite_hessian = c(
    interrow_model_b1$sdr$pdHess,
    interrow_model_b3$sdr$pdHess
  ),
  singular = c(
    as.logical(check_singularity(interrow_model_b1)),
    as.logical(check_singularity(interrow_model_b3))
  ),
  uniformity_p = interrow_uniformity$p.value,
  dispersion_p = interrow_dispersion$p.value,
  zero_inflation_p = interrow_zero_inflation$p.value,
  outlier_p = interrow_outliers$p.value
)

interrow_diagnostics <- interrow_diagnostics |>
  mutate(residual_diagnostics_from = "B3")

interrow_diagnostics
```

    ## # A tibble: 2 × 9
    ##   approach converged positive_definite_hess…¹ singular uniformity_p dispersion_p
    ##   <chr>    <lgl>     <lgl>                    <lgl>           <dbl>        <dbl>
    ## 1 B1       TRUE      TRUE                     TRUE            0.413        0.352
    ## 2 B3       TRUE      TRUE                     TRUE            0.413        0.352
    ## # ℹ abbreviated name: ¹​positive_definite_hessian
    ## # ℹ 3 more variables: zero_inflation_p <dbl>, outlier_p <dbl>,
    ## #   residual_diagnostics_from <chr>

## Investigate residual patterns

``` r
# Residuals by site-year
DHARMa::plotResiduals(
  interrow_resid,
  form = interrow_dat$site_year
)
```

![](interrow_weed_biomass_analysis_files/figure-gfm/residual-patterns-1.png)<!-- -->

``` r
# Residuals by weed management
DHARMa::plotResiduals(
  interrow_resid,
  form = interrow_dat$weed_management
)
```

![](interrow_weed_biomass_analysis_files/figure-gfm/residual-patterns-2.png)<!-- -->

# Variance components and model fit

Random-effect variances are reported on the log-link scale.
Observation-level variance depends on the expected response, Tweedie
power parameter, and site-year-specific dispersion.

Marginal and conditional R² were not reported because r2_nakagawa() did
not reliably estimate the distribution-specific variance for the Tweedie
model with site-year-specific dispersion. Alternative variance
approximations may be considered following statistical consultation.

``` r
# Extract random-effect variances
interrow_var_b1 <- tibble(
  grp = names(VarCorr(interrow_model_b1)$cond),
  vcov = sapply(
    VarCorr(interrow_model_b1)$cond,
    function(x) x[1, 1]
  ),
  sdcor = sqrt(vcov)
)

interrow_var_b3 <- tibble(
  grp = names(VarCorr(interrow_model_b3)$cond),
  vcov = sapply(
    VarCorr(interrow_model_b3)$cond,
    function(x) x[1, 1]
  ),
  sdcor = sqrt(vcov)
)

interrow_var <- bind_rows(
  B1 = interrow_var_b1,
  B3 = interrow_var_b3,
  .id = "approach"
)

interrow_var
```

    ## # A tibble: 4 × 4
    ##   approach grp                                        vcov    sdcor
    ##   <chr>    <chr>                                     <dbl>    <dbl>
    ## 1 B1       site_year:block                    0.0000000832 0.000288
    ## 2 B1       site_year:block:termination_method 0.885        0.941   
    ## 3 B3       site_year:block                    0.0000000818 0.000286
    ## 4 B3       site_year:block:termination_method 0.885        0.941

``` r
# Likelihood-based model fit
interrow_fit <- tibble(
  approach = c("B1 common", "B1", "B3"),
  AIC = c(
    AIC(interrow_model_b1_common),
    AIC(interrow_model_b1),
    AIC(interrow_model_b3)
  ),
  BIC = c(
    BIC(interrow_model_b1_common),
    BIC(interrow_model_b1),
    BIC(interrow_model_b3)
  ),
  log_likelihood = c(
    as.numeric(logLik(interrow_model_b1_common)),
    as.numeric(logLik(interrow_model_b1)),
    as.numeric(logLik(interrow_model_b3))
  )
)

interrow_fit
```

    ## # A tibble: 3 × 4
    ##   approach    AIC   BIC log_likelihood
    ##   <chr>     <dbl> <dbl>          <dbl>
    ## 1 B1 common  612.  652.          -287.
    ## 2 B1         608.  652.          -283.
    ## 3 B3         608.  652.          -283.

# Fixed-effect tests (ANOVA)

Type III Wald chi-square tests are used to evaluate fixed effects in
Model B1.

Type III ANOVA is not reported for Model B3 because the incomplete
factorial treatment structure results in aliased fixed-effect
coefficients. Instead, estimable hypotheses are evaluated using
explicitly defined joint tests and contrasts.

``` r
# Model B1
interrow_anova_b1 <- car::Anova(
  interrow_model_b1,
  type = 3,
  component = "cond"
) |>
  as.data.frame() |>
  rownames_to_column("effect")

interrow_anova <- interrow_anova_b1 |>
  mutate(approach = "B1", .before = 1)

interrow_anova |>
  knitr::kable(digits = 3)
```

| approach | effect                    |   Chisq |  Df | Pr(\>Chisq) |
|:---------|:--------------------------|--------:|----:|------------:|
| B1       | (Intercept)               | 151.563 |   1 |       0.000 |
| B1       | weed_management           |  62.893 |   4 |       0.000 |
| B1       | site_year                 |   8.732 |   2 |       0.013 |
| B1       | weed_management:site_year |  23.027 |   8 |       0.003 |

# Estimated marginal means

Overall treatment means are averaged equally across site-years on the
log-link scale. Back-transformed overall means represent geometric
averages of site-year-specific estimated means.

Only the five observed treatment combinations are retained from Model
B3, and their order is aligned with Model B1.

## Overall treatment means

``` r
# Model B1
interrow_means_b1 <- emmeans(
  interrow_model_b1,
  ~ weed_management,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
interrow_means_b3_all <- emmeans(
  interrow_model_b3,
  ~ termination_method * supplemental_weed_management,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Select and order observed treatment combinations
b3_grid <- as.data.frame(interrow_means_b3_all)

b3_treatments <- paste0(
  b3_grid$termination_method,
  b3_grid$supplemental_weed_management
)

interrow_means_b3 <- interrow_means_b3_all[
  match(treatment_levels, b3_treatments)
]

# Display back-transformed means
summary(interrow_means_b1, type = "response")
```

    ##  weed_management response    SE  df asymp.LCL asymp.UCL
    ##  RNO               141.56 66.80 Inf     56.17     356.8
    ##  RIM                28.87 13.70 Inf     11.40      73.1
    ##  RIC                32.47 17.50 Inf     11.31      93.2
    ##  TIM               192.69 71.80 Inf     92.81     400.1
    ##  TIC                 3.31  1.97 Inf      1.03      10.6
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(interrow_means_b3, type = "response")
```

    ##  termination_method supplemental_weed_management response    SE  df asymp.LCL
    ##  R                  NO                             141.56 66.80 Inf     56.17
    ##  R                  IM                              28.87 13.70 Inf     11.40
    ##  R                  IC                              32.47 17.50 Inf     11.31
    ##  T                  IM                             192.69 71.80 Inf     92.81
    ##  T                  IC                               3.31  1.97 Inf      1.03
    ##  asymp.UCL
    ##      356.8
    ##       73.1
    ##       93.2
    ##      400.1
    ##       10.6
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Treatment means within site-years

``` r
# Model B1
interrow_means_interaction_b1 <- emmeans(
  interrow_model_b1,
  ~ weed_management | site_year,
  component = "cond"
)

# Model B3
interrow_means_interaction_b3_all <- emmeans(
  interrow_model_b3,
  ~ termination_method * supplemental_weed_management | site_year,
  component = "cond"
)

# Identify treatment and site-year combinations
b1_grid <- as.data.frame(interrow_means_interaction_b1)
b3_interaction_grid <- as.data.frame(interrow_means_interaction_b3_all)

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
interrow_means_interaction_b3 <- interrow_means_interaction_b3_all[
  match(b1_keys, b3_keys)
]

# Display back-transformed means
summary(
  interrow_means_interaction_b1,
  type = "response"
)
```

    ## site_year = O2E_2024:
    ##  weed_management response      SE  df asymp.LCL asymp.UCL
    ##  RNO               70.249  64.100 Inf   11.7614    419.58
    ##  RIM               20.381  19.900 Inf    3.0056    138.20
    ##  RIC                7.593   9.030 Inf    0.7379     78.14
    ##  TIM              101.949  80.700 Inf   21.6164    480.82
    ##  TIC               26.624  26.300 Inf    3.8303    185.06
    ## 
    ## site_year = O2W_2024:
    ##  weed_management response      SE  df asymp.LCL asymp.UCL
    ##  RNO              126.093  96.900 Inf   27.9716    568.41
    ##  RIM                9.130   7.270 Inf    1.9158     43.51
    ##  RIC               16.410  13.800 Inf    3.1475     85.55
    ##  TIM              143.919  81.100 Inf   47.6792    434.42
    ##  TIC                0.502   0.569 Inf    0.0545      4.62
    ## 
    ## site_year = V_2023:
    ##  weed_management response      SE  df asymp.LCL asymp.UCL
    ##  RNO              320.271 180.000 Inf  106.1983    965.87
    ##  RIM              129.283  76.800 Inf   40.3336    414.39
    ##  RIC              274.817 155.000 Inf   90.9126    830.74
    ##  TIM              487.607 266.000 Inf  167.6377   1418.30
    ##  TIC                2.724   2.620 Inf    0.4133     17.95
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(
  interrow_means_interaction_b3,
  by = "site_year",
  type = "response"
)
```

    ## site_year = O2E_2024:
    ##  termination_method supplemental_weed_management response      SE  df asymp.LCL
    ##  R                  NO                             70.249  64.100 Inf   11.7615
    ##  R                  IM                             20.381  19.900 Inf    3.0056
    ##  R                  IC                              7.593   9.030 Inf    0.7379
    ##  T                  IM                            101.949  80.700 Inf   21.6164
    ##  T                  IC                             26.624  26.300 Inf    3.8303
    ##  asymp.UCL
    ##     419.58
    ##     138.20
    ##      78.14
    ##     480.82
    ##     185.06
    ## 
    ## site_year = O2W_2024:
    ##  termination_method supplemental_weed_management response      SE  df asymp.LCL
    ##  R                  NO                            126.092  96.900 Inf   27.9715
    ##  R                  IM                              9.130   7.270 Inf    1.9158
    ##  R                  IC                             16.410  13.800 Inf    3.1475
    ##  T                  IM                            143.919  81.100 Inf   47.6792
    ##  T                  IC                              0.502   0.569 Inf    0.0545
    ##  asymp.UCL
    ##     568.41
    ##      43.51
    ##      85.55
    ##     434.42
    ##       4.62
    ## 
    ## site_year = V_2023:
    ##  termination_method supplemental_weed_management response      SE  df asymp.LCL
    ##  R                  NO                            320.271 180.000 Inf  106.1983
    ##  R                  IM                            129.283  76.800 Inf   40.3336
    ##  R                  IC                            274.818 155.000 Inf   90.9126
    ##  T                  IM                            487.607 266.000 Inf  167.6378
    ##  T                  IC                              2.724   2.620 Inf    0.4133
    ##  asymp.UCL
    ##     965.87
    ##     414.39
    ##     830.74
    ##    1418.30
    ##      17.95
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Overall site-year means

Site-year means are calculated by equally weighting the five observed
management treatments on the log-link scale.

``` r
# Model B1
interrow_means_site_b1 <- emmeans(
  interrow_model_b1,
  ~ site_year,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
interrow_means_site_b3 <- contrast(
  interrow_means_interaction_b3,
  method = list(
    "Equal treatment weights" = rep(1/5, 5)
  ),
  by = "site_year"
)

# Retain log transformation for back-transformation of means
interrow_means_site_b3 <- update(
  interrow_means_site_b3,
  tran = "log",
  inv.lbl = "response"
)

summary(interrow_means_site_b1, type = "response")
```

    ##  site_year response    SE  df asymp.LCL asymp.UCL
    ##  O2E_2024      31.2 16.50 Inf     11.05      88.0
    ##  O2W_2024      16.9  8.77 Inf      6.09      46.7
    ##  V_2023       108.6 43.50 Inf     49.58     237.9
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(
  interrow_means_site_b3,
  type = "response",
  infer = c(TRUE, FALSE)
)
```

    ## site_year = O2E_2024:
    ##  contrast                response    SE  df asymp.LCL asymp.UCL
    ##  Equal treatment weights     31.2 16.50 Inf     11.05      88.0
    ## 
    ## site_year = O2W_2024:
    ##  contrast                response    SE  df asymp.LCL asymp.UCL
    ##  Equal treatment weights     16.9  8.77 Inf      6.09      46.7
    ## 
    ## site_year = V_2023:
    ##  contrast                response    SE  df asymp.LCL asymp.UCL
    ##  Equal treatment weights    108.6 43.50 Inf     49.58     237.9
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
interrow_term_weights <- list(
  "Rolled" = c(0, 1/2, 1/2, 0, 0),
  "Tilled" = c(0, 0, 0, 1/2, 1/2)
)

# Model B3
interrow_means_term_b3 <- contrast(
  interrow_means_b3,
  method = interrow_term_weights
)

interrow_means_term_b3 <- update(
  interrow_means_term_b3,
  tran = "log",
  inv.lbl = "response"
)

summary(
  interrow_means_term_b3,
  type = "response",
  infer = c(TRUE, FALSE)
)
```

    ##  contrast response   SE  df asymp.LCL asymp.UCL
    ##  Rolled       30.6 13.3 Inf      13.1      71.7
    ##  Tilled       25.3 10.1 Inf      11.6      55.2
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Note: contrasts are still on the log scale. Consider using
    ##       regrid() if you want contrasts of back-transformed estimates. 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Supplemental management means within rolled systems

``` r
# Model B3
interrow_means_supp_b3 <- interrow_means_b3[1:3]

summary(
  interrow_means_supp_b3,
  type = "response"
)
```

    ##  termination_method supplemental_weed_management response   SE  df asymp.LCL
    ##  R                  NO                              141.6 66.8 Inf      56.2
    ##  R                  IM                               28.9 13.7 Inf      11.4
    ##  R                  IC                               32.5 17.5 Inf      11.3
    ##  asymp.UCL
    ##      356.8
    ##       73.1
    ##       93.2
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
interrow_pairs_b1 <- pairs(
  interrow_means_b1,
  adjust = "none"
)

interrow_pairs_b3 <- pairs(
  interrow_means_b3,
  adjust = "none"
)

# Treatment comparisons within site-years
interrow_pairs_interaction_b1 <- pairs(
  interrow_means_interaction_b1,
  by = "site_year",
  adjust = "none"
)

interrow_pairs_interaction_b3 <- pairs(
  interrow_means_interaction_b3,
  by = "site_year",
  adjust = "none"
)

# Overall site-year comparisons
interrow_pairs_site_b1 <- pairs(
  interrow_means_site_b1,
  adjust = "none"
)

interrow_pairs_site_b3 <- pairs(
  interrow_means_site_b3,
  by = NULL,
  adjust = "none"
)

# Display overall treatment comparisons
summary(interrow_pairs_b1, type = "response")
```

    ##  contrast   ratio      SE  df null z.ratio p.value
    ##  RNO / RIM  4.904  2.2500 Inf    1   3.465  0.0005
    ##  RNO / RIC  4.359  2.1500 Inf    1   2.992  0.0028
    ##  RNO / TIM  0.735  0.4300 Inf    1  -0.527  0.5980
    ##  RNO / TIC 42.711 32.1000 Inf    1   5.002  <.0001
    ##  RIM / RIC  0.889  0.4650 Inf    1  -0.225  0.8221
    ##  RIM / TIM  0.150  0.0887 Inf    1  -3.206  0.0013
    ##  RIM / TIC  8.710  6.5800 Inf    1   2.864  0.0042
    ##  RIC / TIM  0.169  0.1080 Inf    1  -2.775  0.0055
    ##  RIC / TIC  9.798  7.7900 Inf    1   2.870  0.0041
    ##  TIM / TIC 58.137 34.4000 Inf    1   6.857  <.0001
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Tests are performed on the log scale

``` r
summary(interrow_pairs_b3, type = "response")
```

    ##  contrast     ratio      SE  df null z.ratio p.value
    ##  R NO / R IM  4.904  2.2500 Inf    1   3.465  0.0005
    ##  R NO / R IC  4.359  2.1500 Inf    1   2.992  0.0028
    ##  R NO / T IM  0.735  0.4300 Inf    1  -0.527  0.5980
    ##  R NO / T IC 42.711 32.1000 Inf    1   5.002  <.0001
    ##  R IM / R IC  0.889  0.4650 Inf    1  -0.225  0.8221
    ##  R IM / T IM  0.150  0.0887 Inf    1  -3.206  0.0013
    ##  R IM / T IC  8.710  6.5800 Inf    1   2.864  0.0042
    ##  R IC / T IM  0.169  0.1080 Inf    1  -2.775  0.0055
    ##  R IC / T IC  9.798  7.7900 Inf    1   2.870  0.0041
    ##  T IM / T IC 58.137 34.4000 Inf    1   6.857  <.0001
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Tests are performed on the log scale

``` r
# Display within-site-year treatment comparisons
summary(interrow_pairs_interaction_b1, type = "response")
```

    ## site_year = O2E_2024:
    ##  contrast     ratio       SE  df null z.ratio p.value
    ##  RNO / RIM   3.4468   3.9100 Inf    1   1.091  0.2753
    ##  RNO / RIC   9.2511  12.1000 Inf    1   1.698  0.0896
    ##  RNO / TIM   0.6891   0.8200 Inf    1  -0.313  0.7544
    ##  RNO / TIC   2.6385   3.5100 Inf    1   0.730  0.4652
    ##  RIM / RIC   2.6840   3.5600 Inf    1   0.745  0.4566
    ##  RIM / TIM   0.1999   0.2500 Inf    1  -1.287  0.1980
    ##  RIM / TIC   0.7655   1.0600 Inf    1  -0.193  0.8469
    ##  RIC / TIM   0.0745   0.1060 Inf    1  -1.829  0.0674
    ##  RIC / TIC   0.2852   0.4390 Inf    1  -0.816  0.4146
    ##  TIM / TIC   3.8292   4.2200 Inf    1   1.218  0.2231
    ## 
    ## site_year = O2W_2024:
    ##  contrast     ratio       SE  df null z.ratio p.value
    ##  RNO / RIM  13.8103   8.1100 Inf    1   4.470  <.0001
    ##  RNO / RIC   7.6841   4.0100 Inf    1   3.910  0.0001
    ##  RNO / TIM   0.8761   0.8220 Inf    1  -0.141  0.8879
    ##  RNO / TIC 251.1464 346.0000 Inf    1   4.008  0.0001
    ##  RIM / RIC   0.5564   0.3770 Inf    1  -0.866  0.3866
    ##  RIM / TIM   0.0634   0.0612 Inf    1  -2.859  0.0042
    ##  RIM / TIC  18.1855  25.3000 Inf    1   2.083  0.0372
    ##  RIC / TIM   0.1140   0.1140 Inf    1  -2.171  0.0299
    ##  RIC / TIC  32.6840  46.5000 Inf    1   2.453  0.0142
    ##  TIM / TIC 286.6532 311.0000 Inf    1   5.220  <.0001
    ## 
    ## site_year = V_2023:
    ##  contrast     ratio       SE  df null z.ratio p.value
    ##  RNO / RIM   2.4773   1.1700 Inf    1   1.916  0.0554
    ##  RNO / RIC   1.1654   0.5100 Inf    1   0.350  0.7264
    ##  RNO / TIM   0.6568   0.5140 Inf    1  -0.537  0.5914
    ##  RNO / TIC 117.5814 131.0000 Inf    1   4.279  <.0001
    ##  RIM / RIC   0.4704   0.2270 Inf    1  -1.564  0.1178
    ##  RIM / TIM   0.2651   0.2140 Inf    1  -1.648  0.0994
    ##  RIM / TIC  47.4636  53.7000 Inf    1   3.413  0.0006
    ##  RIC / TIM   0.5636   0.4420 Inf    1  -0.731  0.4645
    ##  RIC / TIC 100.8940 113.0000 Inf    1   4.136  <.0001
    ##  TIM / TIC 179.0155 157.0000 Inf    1   5.931  <.0001
    ## 
    ## Tests are performed on the log scale

``` r
summary(interrow_pairs_interaction_b3, type = "response")
```

    ## site_year = O2E_2024:
    ##  contrast       ratio       SE  df null z.ratio p.value
    ##  R NO / R IM   3.4468   3.9100 Inf    1   1.091  0.2753
    ##  R NO / R IC   9.2511  12.1000 Inf    1   1.698  0.0896
    ##  R NO / T IM   0.6891   0.8200 Inf    1  -0.313  0.7544
    ##  R NO / T IC   2.6385   3.5100 Inf    1   0.730  0.4652
    ##  R IM / R IC   2.6840   3.5600 Inf    1   0.745  0.4566
    ##  R IM / T IM   0.1999   0.2500 Inf    1  -1.287  0.1980
    ##  R IM / T IC   0.7655   1.0600 Inf    1  -0.193  0.8469
    ##  R IC / T IM   0.0745   0.1060 Inf    1  -1.829  0.0674
    ##  R IC / T IC   0.2852   0.4390 Inf    1  -0.816  0.4146
    ##  T IM / T IC   3.8292   4.2200 Inf    1   1.218  0.2231
    ## 
    ## site_year = O2W_2024:
    ##  contrast       ratio       SE  df null z.ratio p.value
    ##  R NO / R IM  13.8103   8.1100 Inf    1   4.470  <.0001
    ##  R NO / R IC   7.6841   4.0100 Inf    1   3.910  0.0001
    ##  R NO / T IM   0.8761   0.8220 Inf    1  -0.141  0.8879
    ##  R NO / T IC 251.1464 346.0000 Inf    1   4.008  0.0001
    ##  R IM / R IC   0.5564   0.3770 Inf    1  -0.866  0.3866
    ##  R IM / T IM   0.0634   0.0612 Inf    1  -2.859  0.0042
    ##  R IM / T IC  18.1854  25.3000 Inf    1   2.083  0.0372
    ##  R IC / T IM   0.1140   0.1140 Inf    1  -2.171  0.0299
    ##  R IC / T IC  32.6840  46.5000 Inf    1   2.453  0.0142
    ##  T IM / T IC 286.6537 311.0000 Inf    1   5.220  <.0001
    ## 
    ## site_year = V_2023:
    ##  contrast       ratio       SE  df null z.ratio p.value
    ##  R NO / R IM   2.4773   1.1700 Inf    1   1.916  0.0554
    ##  R NO / R IC   1.1654   0.5100 Inf    1   0.350  0.7264
    ##  R NO / T IM   0.6568   0.5140 Inf    1  -0.537  0.5914
    ##  R NO / T IC 117.5815 131.0000 Inf    1   4.279  <.0001
    ##  R IM / R IC   0.4704   0.2270 Inf    1  -1.564  0.1178
    ##  R IM / T IM   0.2651   0.2140 Inf    1  -1.648  0.0994
    ##  R IM / T IC  47.4637  53.7000 Inf    1   3.413  0.0006
    ##  R IC / T IM   0.5636   0.4420 Inf    1  -0.731  0.4645
    ##  R IC / T IC 100.8941 113.0000 Inf    1   4.136  <.0001
    ##  T IM / T IC 179.0156 157.0000 Inf    1   5.931  <.0001
    ## 
    ## Tests are performed on the log scale

``` r
# Display overall site-year comparisons
summary(interrow_pairs_site_b1, type = "response")
```

    ##  contrast            ratio    SE  df null z.ratio p.value
    ##  O2E_2024 / O2W_2024 1.849 1.280 Inf    1   0.885  0.3762
    ##  O2E_2024 / V_2023   0.287 0.190 Inf    1  -1.890  0.0587
    ##  O2W_2024 / V_2023   0.155 0.101 Inf    1  -2.869  0.0041
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Tests are performed on the log scale

``` r
summary(interrow_pairs_site_b3, type = "response")
```

    ##  contrast                                                            ratio
    ##  Equal treatment weights O2E_2024 / Equal treatment weights O2W_2024 1.849
    ##  Equal treatment weights O2E_2024 / Equal treatment weights V_2023   0.287
    ##  Equal treatment weights O2W_2024 / Equal treatment weights V_2023   0.155
    ##     SE  df null z.ratio p.value
    ##  1.280 Inf    1   0.885  0.3762
    ##  0.190 Inf    1  -1.890  0.0587
    ##  0.101 Inf    1  -2.869  0.0041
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
interrow_contrast_weights <- list(
  "Tilled / Rolled (shared tactics)" =
    c(0, -1/2, -1/2, 1/2, 1/2),
  "Tilled / Rolled (all treatments)" =
    c(-1/3, -1/3, -1/3, 1/2, 1/2),
  "TIC / TIM" = c(0, 0, 0, -1, 1),
  "RIM / RNO" = c(-1, 1, 0, 0, 0),
  "RIC / RNO" = c(-1, 0, 1, 0, 0)
)

# Overall contrasts: Model B1
interrow_contrasts_b1 <- contrast(
  interrow_means_b1,
  method = interrow_contrast_weights,
  adjust = "none"
)

# Overall contrasts: Model B3
interrow_contrasts_b3 <- contrast(
  interrow_means_b3,
  method = interrow_contrast_weights,
  adjust = "none"
)

# Within-site-year contrasts: Model B1
interrow_contrasts_site_b1 <- contrast(
  interrow_means_interaction_b1,
  method = interrow_contrast_weights,
  by = "site_year",
  adjust = "none"
)

# Within-site-year contrasts: Model B3
interrow_contrasts_site_b3 <- contrast(
  interrow_means_interaction_b3,
  method = interrow_contrast_weights,
  by = "site_year",
  adjust = "none"
)

# Combine overall contrasts
interrow_contrasts <- bind_rows(
  B1 = as.data.frame(
    summary(
      interrow_contrasts_b1,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  B3 = as.data.frame(
    summary(
      interrow_contrasts_b3,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  .id = "approach"
)

# Combine within-site-year contrasts
interrow_contrasts_site <- bind_rows(
  B1 = as.data.frame(
    summary(
      interrow_contrasts_site_b1,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  B3 = as.data.frame(
    summary(
      interrow_contrasts_site_b3,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  .id = "approach"
)

interrow_contrasts
```

    ##  approach contrast                             ratio        SE  df  asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 0.8253884 0.4778699 Inf 0.26536501
    ##  B1       Tilled / Rolled (all treatments) 0.4954502 0.2758567 Inf 0.16636731
    ##  B1       TIC / TIM                        0.0172008 0.0101922 Inf 0.00538487
    ##  B1       RIM / RNO                        0.2039246 0.0935724 Inf 0.08296388
    ##  B1       RIC / RNO                        0.2293929 0.1128927 Inf 0.08743242
    ##  B3       Tilled / Rolled (shared tactics) 0.8253884 0.4778698 Inf 0.26536503
    ##  B3       Tilled / Rolled (all treatments) 0.4954502 0.2758567 Inf 0.16636733
    ##  B3       TIC / TIM                        0.0172008 0.0101922 Inf 0.00538487
    ##  B3       RIM / RNO                        0.2039246 0.0935724 Inf 0.08296391
    ##  B3       RIC / RNO                        0.2293929 0.1128927 Inf 0.08743243
    ##  asymp.UCL null z.ratio p.value
    ##  2.5672792    1  -0.331  0.7403
    ##  1.4754753    1  -1.261  0.2072
    ##  0.0549440    1  -6.857  <.0001
    ##  0.5012451    1  -3.465  0.0005
    ##  0.6018490    1  -2.992  0.0028
    ##  2.5672787    1  -0.331  0.7403
    ##  1.4754752    1  -1.261  0.2072
    ##  0.0549440    1  -6.857  <.0001
    ##  0.5012451    1  -3.465  0.0005
    ##  0.6018489    1  -2.992  0.0028
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale 
    ## Tests are performed on the log scale

``` r
interrow_contrasts_site
```

    ## site_year = O2E_2024:
    ##  approach contrast                            ratio       SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 4.187883 4.629448 Inf 0.4797813
    ##  B1       Tilled / Rolled (all treatments) 2.351763 2.360814 Inf 0.3287880
    ##  B1       TIC / TIM                        0.261151 0.287819 Inf 0.0301140
    ##  B1       RIM / RNO                        0.290128 0.329096 Inf 0.0314093
    ##  B1       RIC / RNO                        0.108095 0.141655 Inf 0.0082857
    ##  B3       Tilled / Rolled (shared tactics) 4.187881 4.629445 Inf 0.4797812
    ##  B3       Tilled / Rolled (all treatments) 2.351762 2.360812 Inf 0.3287880
    ##  B3       TIC / TIM                        0.261151 0.287819 Inf 0.0301140
    ##  B3       RIM / RNO                        0.290128 0.329096 Inf 0.0314094
    ##  B3       RIC / RNO                        0.108095 0.141655 Inf 0.0082857
    ##  asymp.UCL null z.ratio p.value
    ##   36.55491    1   1.296  0.1951
    ##   16.82174    1   0.852  0.3943
    ##    2.26472    1  -1.218  0.2231
    ##    2.67991    1  -1.091  0.2753
    ##    1.41020    1  -1.698  0.0896
    ##   36.55488    1   1.296  0.1951
    ##   16.82173    1   0.852  0.3943
    ##    2.26472    1  -1.218  0.2231
    ##    2.67991    1  -1.091  0.2753
    ##    1.41020    1  -1.698  0.0896
    ## 
    ## site_year = O2W_2024:
    ##  approach contrast                            ratio       SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 0.694462 0.716415 Inf 0.0919474
    ##  B1       Tilled / Rolled (all treatments) 0.319166 0.324251 Inf 0.0435764
    ##  B1       TIC / TIM                        0.003489 0.003782 Inf 0.0004168
    ##  B1       RIM / RNO                        0.072410 0.042533 Inf 0.0228985
    ##  B1       RIC / RNO                        0.130139 0.067873 Inf 0.0468247
    ##  B3       Tilled / Rolled (shared tactics) 0.694463 0.716415 Inf 0.0919475
    ##  B3       Tilled / Rolled (all treatments) 0.319166 0.324252 Inf 0.0435764
    ##  B3       TIC / TIM                        0.003489 0.003782 Inf 0.0004168
    ##  B3       RIM / RNO                        0.072410 0.042533 Inf 0.0228985
    ##  B3       RIC / RNO                        0.130139 0.067873 Inf 0.0468247
    ##  asymp.UCL null z.ratio p.value
    ##    5.24515    1  -0.353  0.7238
    ##    2.33766    1  -1.124  0.2610
    ##    0.02920    1  -5.220  <.0001
    ##    0.22897    1  -4.470  <.0001
    ##    0.36170    1  -3.910  0.0001
    ##    5.24515    1  -0.353  0.7238
    ##    2.33766    1  -1.124  0.2610
    ##    0.02920    1  -5.220  <.0001
    ##    0.22897    1  -4.470  <.0001
    ##    0.36169    1  -3.910  0.0001
    ## 
    ## site_year = V_2023:
    ##  approach contrast                            ratio       SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 0.193345 0.161460 Inf 0.0376274
    ##  B1       Tilled / Rolled (all treatments) 0.162028 0.133311 Inf 0.0323036
    ##  B1       TIC / TIM                        0.005586 0.004886 Inf 0.0010059
    ##  B1       RIM / RNO                        0.403666 0.191127 Inf 0.1595867
    ##  B1       RIC / RNO                        0.858078 0.375268 Inf 0.3641378
    ##  B3       Tilled / Rolled (shared tactics) 0.193345 0.161460 Inf 0.0376274
    ##  B3       Tilled / Rolled (all treatments) 0.162028 0.133311 Inf 0.0323035
    ##  B3       TIC / TIM                        0.005586 0.004886 Inf 0.0010059
    ##  B3       RIM / RNO                        0.403666 0.191127 Inf 0.1595868
    ##  B3       RIC / RNO                        0.858078 0.375268 Inf 0.3641380
    ##  asymp.UCL null z.ratio p.value
    ##    0.99348    1  -1.968  0.0491
    ##    0.81270    1  -2.212  0.0270
    ##    0.03102    1  -5.931  <.0001
    ##    1.02105    1  -1.916  0.0554
    ##    2.02203    1  -0.350  0.7264
    ##    0.99348    1  -1.968  0.0491
    ##    0.81270    1  -2.212  0.0270
    ##    0.03102    1  -5.931  <.0001
    ##    1.02105    1  -1.916  0.0554
    ##    2.02203    1  -0.350  0.7264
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
interrow_management_contrasts_b3 <- contrast(
  interrow_means_b3,
  method = "consec",
  adjust = "none"
)

interrow_management_test_b3 <- test(
  interrow_management_contrasts_b3,
  joint = TRUE
)

# 2. Overall site-year
interrow_site_contrasts_b3 <- contrast(
  interrow_means_site_b3,
  method = "consec",
  by = NULL,
  adjust = "none"
)

interrow_site_test_b3 <- test(
  interrow_site_contrasts_b3,
  joint = TRUE
)

# 3. Weed management × site-year
interrow_management_by_site_b3 <- contrast(
  interrow_means_interaction_b3,
  method = "consec",
  by = "site_year",
  adjust = "none"
)

interrow_management_interaction_b3 <- contrast(
  interrow_management_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

interrow_management_interaction_test_b3 <- test(
  interrow_management_interaction_b3,
  joint = TRUE,
  by = NULL
)

# 4. Overall termination method (shared tactics)
interrow_termination_contrast_b3 <- contrast(
  interrow_means_b3,
  method = interrow_contrast_weights[1],
  adjust = "none"
)

interrow_termination_test_b3 <- test(
  interrow_termination_contrast_b3,
  joint = TRUE
)

# 5. Termination method × site-year
interrow_termination_by_site_b3 <- contrast(
  interrow_means_interaction_b3,
  method = interrow_contrast_weights[1],
  by = "site_year",
  adjust = "none"
)

interrow_termination_interaction_b3 <- contrast(
  interrow_termination_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

interrow_termination_interaction_test_b3 <- test(
  interrow_termination_interaction_b3,
  joint = TRUE,
  by = NULL
)

# 6. Supplemental management within rolled systems
interrow_supplemental_contrasts_b3 <- contrast(
  interrow_means_b3,
  method = interrow_contrast_weights[3:5],
  adjust = "none"
)

interrow_supplemental_test_b3 <- test(
  interrow_supplemental_contrasts_b3,
  joint = TRUE
)

# 7. Supplemental management × site-year
interrow_supplemental_by_site_b3 <- contrast(
  interrow_means_interaction_b3,
  method = interrow_contrast_weights[3:5],
  by = "site_year",
  adjust = "none"
)

interrow_supplemental_interaction_b3 <- contrast(
  interrow_supplemental_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

interrow_supplemental_interaction_test_b3 <- test(
  interrow_supplemental_interaction_b3,
  joint = TRUE,
  by = NULL
)

# Combine joint tests
interrow_joint_tests_b3 <- bind_rows(
  "Overall weed management" =
    as.data.frame(interrow_management_test_b3),
  "Site-year (equal treatment weights)" =
    as.data.frame(interrow_site_test_b3),
  "Weed management × site-year" =
    as.data.frame(interrow_management_interaction_test_b3),
  "Termination method (shared tactics)" =
    as.data.frame(interrow_termination_test_b3),
  "Termination method × site-year" =
    as.data.frame(interrow_termination_interaction_test_b3),
  "Supplemental management (within termination systems)" =
    as.data.frame(interrow_supplemental_test_b3),
  "Supplemental management × site-year (within termination systems)" =
    as.data.frame(interrow_supplemental_interaction_test_b3),
  .id = "effect"
)

# Verify expected numerator degrees of freedom
stopifnot(
  all(interrow_joint_tests_b3$df1 == c(4, 2, 8, 1, 2, 3, 6))
)

interrow_joint_tests_b3
```

    ##  effect                                                           df1 df2
    ##  Overall weed management                                            4 Inf
    ##  Site-year (equal treatment weights)                                2 Inf
    ##  Weed management × site-year                                        8 Inf
    ##  Termination method (shared tactics)                                1 Inf
    ##  Termination method × site-year                                     2 Inf
    ##  Supplemental management (within termination systems)               3 Inf
    ##  Supplemental management × site-year (within termination systems)   6 Inf
    ##  F.ratio  Chisq p.value
    ##   15.723 62.893  <.0001
    ##    4.366  8.732  0.0127
    ##    2.878 23.027  0.0033
    ##    0.110  0.110  0.7403
    ##    2.467  4.933  0.0849
    ##   20.674 62.022  <.0001
    ##    3.513 21.079  0.0018

``` r
# Overall management effect within each site-year
interrow_simple_effects_b3 <- test(
  interrow_management_by_site_b3,
  joint = TRUE,
  by = "site_year"
)

interrow_simple_effects_b3
```

    ##  site_year df1 df2 F.ratio  Chisq p.value
    ##  O2E_2024    4 Inf   1.290  5.159  0.2713
    ##  O2W_2024    4 Inf  14.141 56.566  <.0001
    ##  V_2023      4 Inf   9.830 39.318  <.0001

# Raw means

Arithmetic means, standard deviations and descriptive standard errors
are calculated from observed subplot data.

Raw means and back-transformed overall estimated marginal means may
differ because modeled averages are calculated on the log-link scale.

``` r
# Overall site-year means
interrow_raw_site <- interrow_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(interrow_weed_biomass_kg_ha),
    sd = sd(interrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Overall treatment means
interrow_raw <- interrow_dat |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    mean = mean(interrow_weed_biomass_kg_ha),
    sd = sd(interrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Treatment means within site-years
interrow_raw_interaction <- interrow_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    mean = mean(interrow_weed_biomass_kg_ha),
    sd = sd(interrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Termination method means (shared tactics only)
interrow_raw_term <- interrow_dat |>
  filter(supplemental_weed_management %in% c("IM", "IC")) |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    mean = mean(interrow_weed_biomass_kg_ha),
    sd = sd(interrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Supplemental management means within rolled systems
interrow_raw_supp <- interrow_dat |>
  filter(termination_method == "R") |>
  group_by(supplemental_weed_management) |>
  summarise(
    n = n(),
    mean = mean(interrow_weed_biomass_kg_ha),
    sd = sd(interrow_weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Display results
interrow_raw_site
```

    ## # A tibble: 3 × 5
    ##   site_year     n  mean    sd    se
    ##   <fct>     <int> <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20  59.4  124.  27.8
    ## 2 O2W_2024     20 121.   230.  51.5
    ## 3 V_2023       20 269.   274.  61.3

``` r
interrow_raw
```

    ## # A tibble: 5 × 5
    ##   weed_management     n  mean    sd     se
    ##   <fct>           <int> <dbl> <dbl>  <dbl>
    ## 1 RNO                12 299.  357.  103.  
    ## 2 RIM                12  59.6  63.8  18.4 
    ## 3 RIC                12 118.  162.   46.8 
    ## 4 TIM                12 261.  252.   72.8 
    ## 5 TIC                12  11.6  33.6   9.69

``` r
interrow_raw_interaction
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n   mean      sd      se
    ##    <fct>     <fct>           <int>  <dbl>   <dbl>   <dbl>
    ##  1 O2E_2024  RNO                 4 116.   229.    115.   
    ##  2 O2E_2024  RIM                 4  24.1   29.0    14.5  
    ##  3 O2E_2024  RIC                 4  10     19.3     9.67 
    ##  4 O2E_2024  TIM                 4 116    162.     81.0  
    ##  5 O2E_2024  TIC                 4  30.4   58.0    29.0  
    ##  6 O2W_2024  RNO                 4 384.   443.    222.   
    ##  7 O2W_2024  RIM                 4  22.8   23.9    12.0  
    ##  8 O2W_2024  RIC                 4  51.1   63.2    31.6  
    ##  9 O2W_2024  TIM                 4 146.    57.1    28.5  
    ## 10 O2W_2024  TIC                 4   0.45   0.661   0.330
    ## 11 V_2023    RNO                 4 395.   388.    194.   
    ## 12 V_2023    RIM                 4 132.    55.3    27.6  
    ## 13 V_2023    RIC                 4 293.   171.     85.7  
    ## 14 V_2023    TIM                 4 522.   259.    129.   
    ## 15 V_2023    TIC                 4   3.85   7.05    3.52

``` r
interrow_raw_term
```

    ## # A tibble: 2 × 5
    ##   termination_method     n  mean    sd    se
    ##   <fct>              <int> <dbl> <dbl> <dbl>
    ## 1 R                     24  88.9  124.  25.3
    ## 2 T                     24 136.   217.  44.4

``` r
interrow_raw_supp
```

    ## # A tibble: 3 × 5
    ##   supplemental_weed_management     n  mean    sd    se
    ##   <fct>                        <int> <dbl> <dbl> <dbl>
    ## 1 IC                              12 118.  162.   46.8
    ## 2 IM                              12  59.6  63.8  18.4
    ## 3 NO                              12 299.  357.  103.

# Compact letter displays

Compact letter displays are based on unadjusted model-based pairwise
Wald tests using Model B3 at alpha = 0.05.

Given the significant management-by-site-year interaction, letters are
assigned within site-years. Letters are presented only for site-years
where the overall management effect is significant.

Shared letters indicate that no significant difference was detected,
rather than statistical equivalence.

``` r
# Identify site-years with significant management effects
significant_sites <- interrow_simple_effects_b3 |>
  as.data.frame() |>
  filter(p.value < 0.05) |>
  pull(site_year) |>
  as.character()

# Identify corresponding estimated marginal means
interrow_interaction_grid <- as.data.frame(
  interrow_means_interaction_b3
)

interrow_means_cld <- interrow_means_interaction_b3[
  which(interrow_interaction_grid$site_year %in% significant_sites)
]

# Within-site-year compact letter displays
interrow_cld_interaction <- multcomp::cld(
  interrow_means_cld,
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

interrow_cld_interaction
```

    ## # A tibble: 10 × 10
    ##    termination_method supplemental_weed_manag…¹ site_year response      SE    df
    ##    <fct>              <fct>                     <fct>        <dbl>   <dbl> <dbl>
    ##  1 T                  IM                        O2W_2024   144.     81.1     Inf
    ##  2 R                  NO                        O2W_2024   126.     96.9     Inf
    ##  3 R                  IC                        O2W_2024    16.4    13.8     Inf
    ##  4 R                  IM                        O2W_2024     9.13    7.27    Inf
    ##  5 T                  IC                        O2W_2024     0.502   0.569   Inf
    ##  6 T                  IM                        V_2023     488.    266.      Inf
    ##  7 R                  NO                        V_2023     320.    180.      Inf
    ##  8 R                  IC                        V_2023     275.    155.      Inf
    ##  9 R                  IM                        V_2023     129.     76.8     Inf
    ## 10 T                  IC                        V_2023       2.72    2.62    Inf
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
interrow_site_year <- interrow_raw_site |>
  format_raw_means() |>
  left_join(
    format_model_means(interrow_means_site_b3) |>
      select(site_year, model_mean, model_se, lower_ci, upper_ci),
    by = "site_year"
  )

# Overall treatment means
interrow_management <- interrow_raw |>
  format_raw_means() |>
  left_join(
    format_model_means(interrow_means_b3) |>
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
interrow_interaction <- interrow_raw_interaction |>
  format_raw_means() |>
  left_join(
    format_model_means(interrow_means_interaction_b3) |>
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
    interrow_cld_interaction |>
      select(site_year, weed_management, .group),
    by = c("site_year", "weed_management")
  ) |>
  rename(cld = .group)

# Termination method means (shared tactics)
interrow_termination <- interrow_raw_term |>
  format_raw_means() |>
  mutate(
    termination_method = recode(
      as.character(termination_method),
      R = "Rolled",
      T = "Tilled"
    )
  ) |>
  left_join(
    format_model_means(interrow_means_term_b3) |>
      select(contrast, model_mean, model_se, lower_ci, upper_ci),
    by = c("termination_method" = "contrast")
  )

# Supplemental management means within rolled systems
interrow_supplemental <- interrow_raw_supp |>
  format_raw_means() |>
  left_join(
    format_model_means(interrow_means_supp_b3) |>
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
interrow_site_year
```

    ## # A tibble: 3 × 9
    ##   site_year     n raw_mean raw_sd raw_se model_mean model_se lower_ci upper_ci
    ##   <fct>     <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>    <dbl>
    ## 1 O2E_2024     20     59.4   124.   27.8       31.2    16.5     11.1      88.0
    ## 2 O2W_2024     20    121.    230.   51.5       16.9     8.77     6.09     46.7
    ## 3 V_2023       20    269.    274.   61.3      109.     43.5     49.6     238.

``` r
interrow_management
```

    ## # A tibble: 5 × 9
    ##   weed_management     n raw_mean raw_sd raw_se model_mean model_se lower_ci
    ##   <fct>           <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>
    ## 1 RNO                12    299.   357.  103.       142.      66.8     56.2 
    ## 2 RIM                12     59.6   63.8  18.4       28.9     13.7     11.4 
    ## 3 RIC                12    118.   162.   46.8       32.5     17.5     11.3 
    ## 4 TIM                12    261.   252.   72.8      193.      71.8     92.8 
    ## 5 TIC                12     11.6   33.6   9.69       3.31     1.97     1.03
    ## # ℹ 1 more variable: upper_ci <dbl>

``` r
interrow_interaction
```

    ## # A tibble: 15 × 11
    ##    site_year weed_management     n raw_mean  raw_sd  raw_se model_mean model_se
    ##    <fct>     <fct>           <int>    <dbl>   <dbl>   <dbl>      <dbl>    <dbl>
    ##  1 O2E_2024  RNO                 4   116.   229.    115.        70.2     64.1  
    ##  2 O2E_2024  RIM                 4    24.1   29.0    14.5       20.4     19.9  
    ##  3 O2E_2024  RIC                 4    10     19.3     9.67       7.59     9.03 
    ##  4 O2E_2024  TIM                 4   116    162.     81.0      102.      80.7  
    ##  5 O2E_2024  TIC                 4    30.4   58.0    29.0       26.6     26.3  
    ##  6 O2W_2024  RNO                 4   384.   443.    222.       126.      96.9  
    ##  7 O2W_2024  RIM                 4    22.8   23.9    12.0        9.13     7.27 
    ##  8 O2W_2024  RIC                 4    51.1   63.2    31.6       16.4     13.8  
    ##  9 O2W_2024  TIM                 4   146.    57.1    28.5      144.      81.1  
    ## 10 O2W_2024  TIC                 4     0.45   0.661   0.330      0.502    0.569
    ## 11 V_2023    RNO                 4   395.   388.    194.       320.     180.   
    ## 12 V_2023    RIM                 4   132.    55.3    27.6      129.      76.8  
    ## 13 V_2023    RIC                 4   293.   171.     85.7      275.     155.   
    ## 14 V_2023    TIM                 4   522.   259.    129.       488.     266.   
    ## 15 V_2023    TIC                 4     3.85   7.05    3.52       2.72     2.62 
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
interrow_termination
```

    ## # A tibble: 2 × 9
    ##   termination_method     n raw_mean raw_sd raw_se model_mean model_se lower_ci
    ##   <chr>              <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>
    ## 1 Rolled                24     88.9   124.   25.3       30.6     13.3     13.1
    ## 2 Tilled                24    136.    217.   44.4       25.3     10.1     11.6
    ## # ℹ 1 more variable: upper_ci <dbl>

``` r
interrow_supplemental
```

    ## # A tibble: 3 × 9
    ##   supplemental_weed_management     n raw_mean raw_sd raw_se model_mean model_se
    ##   <fct>                        <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>
    ## 1 IC                              12    118.   162.    46.8       32.5     17.5
    ## 2 IM                              12     59.6   63.8   18.4       28.9     13.7
    ## 3 NO                              12    299.   357.   103.       142.      66.8
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

# Figure

Bars show observed arithmetic means ± descriptive SE. Compact letter
displays are based on unadjusted Model B3 pairwise Wald tests within
site-years where the overall management effect is significant.

``` r
# Prepare figure data
interrow_fig_dat <- interrow_interaction |>
  mutate(
    site_year = factor(
      site_year,
      levels = names(experiment_labels)
    )
  )

# Position compact letter displays
cld_offset <- max(
  interrow_fig_dat$raw_mean + interrow_fig_dat$raw_se
) * 0.04

# Figure
interrow_fig <- ggplot(
  interrow_fig_dat,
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
  geom_text(
    data = interrow_fig_dat |>
      filter(!is.na(cld)),
    aes(
      y = raw_mean + raw_se + cld_offset,
      label = cld
    ),
    size = 5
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
    y = expression("Inter-row weed biomass (kg ha"^{-1}*")")
  )

interrow_fig
```

![](interrow_weed_biomass_analysis_files/figure-gfm/interrow-weed-biomass-figure-1.png)<!-- -->

``` r
ggsave(
  filename = here("working", "interrow_weed_biomass.png"),
  plot = interrow_fig,
  width = 11,
  height = 5,
  dpi = 300,
  bg = "white"
)
```

# Dispersion sensitivity analysis

Residual diagnostics indicated remaining differences in variability
among site-years and management treatments. A model allowing dispersion
to vary additively with both factors was evaluated as a sensitivity
analysis.

``` r
# Alternative dispersion structure
interrow_model_disp_check <- update(
  interrow_model_b1,
  dispformula = ~ site_year + weed_management
)
```

    ## Warning in finalizeTMB(TMBStruc, obj, fit, h, data.tmb.old): Model convergence
    ## problem; false convergence (8). See vignette('troubleshooting'),
    ## help('diagnose')

``` r
# Alternative optimizer
interrow_model_disp_check_bfgs <- update(
  interrow_model_disp_check,
  control = glmmTMBControl(
    optimizer = optim,
    optArgs = list(method = "BFGS")
  )
)

# Compare models
AIC(
  interrow_model_b1,
  interrow_model_disp_check,
  interrow_model_disp_check_bfgs
)
```

    ##                                df      AIC
    ## interrow_model_b1              21 607.8032
    ## interrow_model_disp_check      25 597.1975
    ## interrow_model_disp_check_bfgs 25 599.6081

``` r
interrow_model_disp_check$fit$convergence
```

    ## [1] 1

``` r
interrow_model_disp_check_bfgs$fit$convergence
```

    ## [1] 0

``` r
interrow_model_disp_check_bfgs$sdr$pdHess
```

    ## [1] TRUE

``` r
# Compare fixed-effect tests
car::Anova(
  interrow_model_disp_check_bfgs,
  type = 3,
  component = "cond"
)
```

    ## Analysis of Deviance Table (Type III Wald chisquare tests)
    ## 
    ## Response: interrow_weed_biomass_kg_ha
    ##                             Chisq Df Pr(>Chisq)    
    ## (Intercept)               319.775  1  < 2.2e-16 ***
    ## weed_management            53.279  4  7.451e-11 ***
    ## site_year                  10.280  2   0.005858 ** 
    ## weed_management:site_year  15.710  8   0.046719 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

The expanded dispersion model improved AIC and grouped residual
diagnostics, although optimizer results differed. Overall management,
site-year, and interaction effects remained significant under both
dispersion structures, but the interaction P-value was sensitive to
dispersion specification.

The original model with site-year-specific dispersion was provisionally
retained pending statistical consultation.# Export results

Model information, diagnostics, variance components, model fit,
fixed-effect tests, pairwise comparisons and specific contrasts are
exported.

Combined raw and model-based mean tables and explicitly defined joint
tests are presented using Model B3.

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
interrow_pairs_all <- combine_comparisons(
  interrow_pairs_b1,
  interrow_pairs_b3
)

interrow_pairs_site_all <- combine_comparisons(
  interrow_pairs_site_b1,
  interrow_pairs_site_b3
)

interrow_pairs_interaction_all <- combine_comparisons(
  interrow_pairs_interaction_b1,
  interrow_pairs_interaction_b3
)

# Dispersion model comparison
interrow_dispersion_comparison <- anova(
  interrow_model_b1_common,
  interrow_model_b1
) |>
  as.data.frame() |>
  rownames_to_column("model")

# Export results
writexl::write_xlsx(
  list(
    "Model information" = interrow_model_info,
    "Diagnostics" = interrow_diagnostics,
    "Variance components" = interrow_var,
    "ANOVA" = interrow_anova,
    "Model fit" = interrow_fit,
    "Dispersion comparison" = interrow_dispersion_comparison,
    "Site-year means" = interrow_site_year,
    "Management means" = interrow_management,
    "Interaction means" = interrow_interaction,
    "Termination means" = interrow_termination,
    "Supplemental means" = interrow_supplemental,
    "Site-year comparisons" = interrow_pairs_site_all,
    "Management comparisons" = interrow_pairs_all,
    "Interaction comparisons" = interrow_pairs_interaction_all,
    "Specific contrasts" = interrow_contrasts,
    "Within-site contrasts" = interrow_contrasts_site,
    "Joint tests B3" = interrow_joint_tests_b3,
    "Simple effects B3" = as.data.frame(interrow_simple_effects_b3)
  ),
  path = here("working", "interrow_weed_biomass_results.xlsx")
)
```
