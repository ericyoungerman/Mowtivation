Total weed biomass analysis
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
- [Export results](#export-results)

# Research question and experimental design

How do cereal rye termination method and supplemental weed management
affect total weed biomass, and do these effects vary among site-years?

The experiment was conducted as a split-plot randomized complete block
design with three site-years and four blocks per site-year. Cereal rye
termination method was assigned to main plots, and supplemental weed
management was assigned to subplots.

Each rolled main plot contained three subplots, and each tilled main
plot contained two subplots. The five management treatments were equally
replicated across blocks and site-years, but the treatment structure was
not fully factorial because a tilled treatment without supplemental weed
management was not included.

Total weed biomass represents the sum of inter-row and in-row weed
biomass, standardized to kg/ha based on the entire sampled quadrat area.
Each subplot contributes one observation.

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
total_dat <- dat |>
  select(
    weed_biomass_kg_ha,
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

glimpse(total_dat)
```

    ## Rows: 60
    ## Columns: 8
    ## $ weed_biomass_kg_ha           <dbl> 1269.8, 633.9, 156.8, 927.9, 450.4, 517.1…
    ## $ weed_management              <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, T…
    ## $ site_year                    <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V…
    ## $ block                        <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,…
    ## $ plot                         <int> 101, 102, 103, 104, 105, 201, 202, 203, 2…
    ## $ id                           <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_20…
    ## $ termination_method           <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R,…
    ## $ supplemental_weed_management <fct> IM, IC, IM, NO, IC, IC, NO, IM, IC, IM, I…

``` r
levels(total_dat$weed_management)
```

    ## [1] "RNO" "RIM" "RIC" "TIM" "TIC"

``` r
levels(total_dat$termination_method)
```

    ## [1] "R" "T"

``` r
levels(total_dat$supplemental_weed_management)
```

    ## [1] "IC" "IM" "NO"

# Verify experimental design

``` r
# Verify main-plot structure
total_dat |>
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
total_dat |>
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
total_dat |>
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
  total_dat$termination_method,
  total_dat$supplemental_weed_management
)
```

    ##    
    ##     IC IM NO
    ##   R 12 12 12
    ##   T 12 12  0

``` r
# Check missing values
colSums(is.na(total_dat))
```

    ##           weed_biomass_kg_ha              weed_management 
    ##                            0                            0 
    ##                    site_year                        block 
    ##                            0                            0 
    ##                         plot                           id 
    ##                            0                            0 
    ##           termination_method supplemental_weed_management 
    ##                            0                            0

``` r
# Check duplicate subplot IDs
sum(duplicated(total_dat$id))
```

    ## [1] 0

``` r
# Check range of total weed biomass observations
summary(total_dat$weed_biomass_kg_ha)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    0.00    4.10   89.25  291.39  452.80 1583.20

``` r
# Check for negative and non-finite values
sum(total_dat$weed_biomass_kg_ha < 0)
```

    ## [1] 0

``` r
sum(!is.finite(total_dat$weed_biomass_kg_ha))
```

    ## [1] 0

``` r
# Verify that weed biomass components sum to total biomass
zone_discrepancy <- with(
  dat,
  weed_biomass_kg_ha -
    inrow_weed_biomass_kg_ha -
    interrow_weed_biomass_kg_ha
)

max(abs(zone_discrepancy))
```

    ## [1] 0.0000000000002273737

# Explore response distribution

``` r
# Overall distribution
ggplot(total_dat, aes(x = weed_biomass_kg_ha)) +
  geom_histogram(bins = 20, color = "white") +
  labs(
    x = expression("Total weed biomass (kg ha"^{-1}*")"),
    y = "Frequency"
  )
```

![](total_weed_biomass_analysis_files/figure-gfm/explore-distribution-1.png)<!-- -->

``` r
# Distribution by site-year
ggplot(
  total_dat,
  aes(x = site_year, y = weed_biomass_kg_ha)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0) +
  labs(
    x = "Site-year",
    y = expression("Total weed biomass (kg ha"^{-1}*")")
  )
```

![](total_weed_biomass_analysis_files/figure-gfm/explore-distribution-2.png)<!-- -->

``` r
# Zero observations and variability by site-year
total_distribution_site <- total_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    n_zeros = sum(weed_biomass_kg_ha == 0),
    percent_zeros = 100 * n_zeros / n,
    mean = mean(weed_biomass_kg_ha),
    sd = sd(weed_biomass_kg_ha),
    .groups = "drop"
  )

# Zero observations within treatment and site-year
total_distribution_treatment <- total_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    n_zeros = sum(weed_biomass_kg_ha == 0),
    mean = mean(weed_biomass_kg_ha),
    sd = sd(weed_biomass_kg_ha),
    .groups = "drop"
  )

total_distribution_site
```

    ## # A tibble: 3 × 6
    ##   site_year     n n_zeros percent_zeros  mean    sd
    ##   <fct>     <int>   <int>         <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20       4            20  75.6  142.
    ## 2 O2W_2024     20       3            15 163.   256.
    ## 3 V_2023       20       0             0 636.   421.

``` r
total_distribution_treatment
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n n_zeros   mean    sd
    ##    <fct>     <fct>           <int>   <int>  <dbl> <dbl>
    ##  1 O2E_2024  RNO                 4       2  116.  229. 
    ##  2 O2E_2024  RIM                 4       0   24.2  28.9
    ##  3 O2E_2024  RIC                 4       2   10.6  19.0
    ##  4 O2E_2024  TIM                 4       0  133.  168. 
    ##  5 O2E_2024  TIC                 4       0   93.7 172. 
    ##  6 O2W_2024  RNO                 4       0  415.  482. 
    ##  7 O2W_2024  RIM                 4       0   87.8 139. 
    ##  8 O2W_2024  RIC                 4       2  105.  164. 
    ##  9 O2W_2024  TIM                 4       0  195    78.9
    ## 10 O2W_2024  TIC                 4       1   12.2  22.6
    ## 11 V_2023    RNO                 4       0  420.  381. 
    ## 12 V_2023    RIM                 4       0  258.  142. 
    ## 13 V_2023    RIC                 4       0  463.  108. 
    ## 14 V_2023    TIM                 4       0 1184.  310. 
    ## 15 V_2023    TIC                 4       0  854.  307.

# Fit models

Total weed biomass was modeled using a Tweedie distribution with a log
link to accommodate continuous, nonnegative observations, including
zeros.

Both model parameterizations retain the full design-based random-effects
structure and interactions with site-year.

Common and site-year-specific dispersion structures are evaluated using
Model B1. Model B3 is expected to be rank deficient because the tilled
treatment without supplemental weed management was not included.

``` r
# Sum contrasts for Type III fixed-effect tests
contrasts(total_dat$weed_management) <- contr.sum(5)
contrasts(total_dat$termination_method) <- contr.sum(2)
contrasts(total_dat$supplemental_weed_management) <- contr.sum(3)
contrasts(total_dat$site_year) <- contr.sum(3)

# Model B1: Common dispersion
total_model_b1_common <- glmmTMB(
  weed_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ 1,
  data = total_dat
)

# Model B1: Site-year-specific dispersion
total_model_b1 <- glmmTMB(
  weed_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ site_year,
  data = total_dat
)

# Model B3: Site-year-specific dispersion
total_model_b3 <- glmmTMB(
  weed_biomass_kg_ha ~
    termination_method * supplemental_weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  family = tweedie(link = "log"),
  dispformula = ~ site_year,
  data = total_dat,
  control = glmmTMBControl(rank_check = "adjust")
)
```

    ## dropping columns from rank-deficient conditional model: termination_method1:supplemental_weed_management2, termination_method1:supplemental_weed_management2:site_year1, termination_method1:supplemental_weed_management2:site_year2

``` r
summary(total_model_b1_common)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## weed_biomass_kg_ha ~ weed_management * site_year + (1 | site_year:block) +  
    ##     (1 | site_year:block:termination_method)
    ## Data: total_dat
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     721.1     760.9    -341.6     683.1        41 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance     Std.Dev. 
    ##  site_year:block                    (Intercept) 0.1874803774 0.4329900
    ##  site_year:block:termination_method (Intercept) 0.0000001655 0.0004068
    ## Number of obs: 60, groups:  
    ## site_year:block, 12; site_year:block:termination_method, 24
    ## 
    ## Dispersion parameter for tweedie family (): 6.38 
    ## 
    ## Conditional model:
    ##                                   Estimate     Std. Error z value
    ## (Intercept)                  4.85401647720  0.21600430810  22.472
    ## weed_management1             0.57049424841  0.27392526073   2.083
    ## weed_management2            -0.55843516174  0.30096535944  -1.855
    ## weed_management3            -0.57870813796  0.31610397469  -1.831
    ## weed_management4             0.94190940985  0.29273655580   3.218
    ## site_year1                  -1.00569498095  0.28600644033  -3.516
    ## site_year2                  -0.44822263194  0.29042390875  -1.543
    ## weed_management1:site_year1  0.06656093538  0.41142282174   0.162
    ## weed_management2:site_year1 -0.11275283678  0.47760140725  -0.236
    ## weed_management3:site_year1 -0.93965291699  0.52301603344  -1.797
    ## weed_management4:site_year1  0.16184459307  0.38734813669   0.418
    ## weed_management1:site_year2  0.80599422523  0.35716726659   2.257
    ## weed_management2:site_year2  0.32044644413  0.43936667867   0.729
    ## weed_management3:site_year2  0.51494789936  0.44517832965   1.157
    ## weed_management4:site_year2  0.00000003193  0.38914723882   0.000
    ##                                         Pr(>|z|)    
    ## (Intercept)                 < 0.0000000000000002 ***
    ## weed_management1                        0.037282 *  
    ## weed_management2                        0.063528 .  
    ## weed_management3                        0.067137 .  
    ## weed_management4                        0.001293 ** 
    ## site_year1                              0.000438 ***
    ## site_year2                              0.122748    
    ## weed_management1:site_year1             0.871477    
    ## weed_management2:site_year1             0.813369    
    ## weed_management3:site_year1             0.072398 .  
    ## weed_management4:site_year1             0.676073    
    ## weed_management1:site_year2             0.024031 *  
    ## weed_management2:site_year2             0.465795    
    ## weed_management3:site_year2             0.247386    
    ## weed_management4:site_year2             1.000000    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
summary(total_model_b1)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## weed_biomass_kg_ha ~ weed_management * site_year + (1 | site_year:block) +  
    ##     (1 | site_year:block:termination_method)
    ## Dispersion:                          ~site_year
    ## Data: total_dat
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     709.4     753.4    -333.7     667.4        39 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance        Std.Dev.  
    ##  site_year:block                    (Intercept) 0.0000000007411 0.00002722
    ##  site_year:block:termination_method (Intercept) 0.0000000012176 0.00003489
    ## Number of obs: 60, groups:  
    ## site_year:block, 12; site_year:block:termination_method, 24
    ## 
    ## Conditional model:
    ##                             Estimate Std. Error z value             Pr(>|z|)
    ## (Intercept)                   4.9475     0.1647  30.046 < 0.0000000000000002
    ## weed_management1              0.6605     0.2944   2.244             0.024860
    ## weed_management2             -0.5428     0.3405  -1.594             0.110894
    ## weed_management3             -0.5649     0.3547  -1.592             0.111295
    ## weed_management4              0.7989     0.2996   2.667             0.007659
    ## site_year1                   -1.0013     0.2623  -3.817             0.000135
    ## site_year2                   -0.3624     0.2510  -1.444             0.148730
    ## weed_management1:site_year1   0.1510     0.4749   0.318             0.750472
    ## weed_management2:site_year1  -0.2160     0.5525  -0.391             0.695845
    ## weed_management3:site_year1  -1.0251     0.5931  -1.728             0.083904
    ## weed_management4:site_year1   0.1442     0.4746   0.304             0.761298
    ## weed_management1:site_year2   0.7815     0.4383   1.783             0.074537
    ## weed_management2:site_year2   0.4325     0.5069   0.853             0.393572
    ## weed_management3:site_year2   0.6330     0.5118   1.237             0.216166
    ## weed_management4:site_year2  -0.1110     0.4589  -0.242             0.808902
    ##                                
    ## (Intercept)                 ***
    ## weed_management1            *  
    ## weed_management2               
    ## weed_management3               
    ## weed_management4            ** 
    ## site_year1                  ***
    ## site_year2                     
    ## weed_management1:site_year1    
    ## weed_management2:site_year1    
    ## weed_management3:site_year1 .  
    ## weed_management4:site_year1    
    ## weed_management1:site_year2 .  
    ## weed_management2:site_year2    
    ## weed_management3:site_year2    
    ## weed_management4:site_year2    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Dispersion model:
    ##             Estimate Std. Error z value      Pr(>|z|)    
    ## (Intercept)   1.3501     0.2275   5.935 0.00000000293 ***
    ## site_year1    0.5819     0.2226   2.615       0.00894 ** 
    ## site_year2    0.5857     0.2155   2.719       0.00656 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
summary(total_model_b3)
```

    ##  Family: tweedie  ( log )
    ## Formula:          
    ## weed_biomass_kg_ha ~ termination_method * supplemental_weed_management *  
    ##     site_year + (1 | site_year:block) + (1 | site_year:block:termination_method)
    ## Dispersion:                          ~site_year
    ## Data: total_dat
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     709.4     753.4    -333.7     667.4        39 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups                             Name        Variance        Std.Dev.  
    ##  site_year:block                    (Intercept) 0.0000000016674 0.00004083
    ##  site_year:block:termination_method (Intercept) 0.0000000009682 0.00003112
    ## Number of obs: 60, groups:  
    ## site_year:block, 12; site_year:block:termination_method, 24
    ## 
    ## Conditional model:
    ##                                                              Estimate
    ## (Intercept)                                                   5.46928
    ## termination_method1                                          -0.67084
    ## supplemental_weed_management1                                -0.98009
    ## supplemental_weed_management2                                -0.39373
    ## site_year1                                                   -1.18463
    ## site_year2                                                   -0.01845
    ## termination_method1:supplemental_weed_management1             0.56426
    ## termination_method1:supplemental_weed_management2                  NA
    ## termination_method1:site_year1                               -0.18008
    ## termination_method1:site_year2                                0.27172
    ## supplemental_weed_management1:site_year1                      0.14369
    ## supplemental_weed_management2:site_year1                      0.14738
    ## supplemental_weed_management1:site_year2                     -0.89546
    ## supplemental_weed_management2:site_year2                     -0.18321
    ## termination_method1:supplemental_weed_management1:site_year1 -0.80546
    ## termination_method1:supplemental_weed_management2:site_year1       NA
    ## termination_method1:supplemental_weed_management1:site_year2  0.91281
    ## termination_method1:supplemental_weed_management2:site_year2       NA
    ##                                                              Std. Error z value
    ## (Intercept)                                                     0.24397  22.418
    ## termination_method1                                             0.25120  -2.671
    ## supplemental_weed_management1                                   0.29363  -3.338
    ## supplemental_weed_management2                                   0.30838  -1.277
    ## site_year1                                                      0.39691  -2.985
    ## site_year2                                                      0.36228  -0.051
    ## termination_method1:supplemental_weed_management1               0.38032   1.484
    ## termination_method1:supplemental_weed_management2                    NA      NA
    ## termination_method1:site_year1                                  0.40458  -0.445
    ## termination_method1:site_year2                                  0.37727   0.720
    ## supplemental_weed_management1:site_year1                        0.44893   0.320
    ## supplemental_weed_management2:site_year1                        0.50650   0.291
    ## supplemental_weed_management1:site_year2                        0.46715  -1.917
    ## supplemental_weed_management2:site_year2                        0.45214  -0.405
    ## termination_method1:supplemental_weed_management1:site_year1    0.60405  -1.333
    ## termination_method1:supplemental_weed_management2:site_year1         NA      NA
    ## termination_method1:supplemental_weed_management1:site_year2    0.58298   1.566
    ## termination_method1:supplemental_weed_management2:site_year2         NA      NA
    ##                                                                          Pr(>|z|)
    ## (Intercept)                                                  < 0.0000000000000002
    ## termination_method1                                                      0.007573
    ## supplemental_weed_management1                                            0.000844
    ## supplemental_weed_management2                                            0.201681
    ## site_year1                                                               0.002839
    ## site_year2                                                               0.959382
    ## termination_method1:supplemental_weed_management1                        0.137906
    ## termination_method1:supplemental_weed_management2                              NA
    ## termination_method1:site_year1                                           0.656241
    ## termination_method1:site_year2                                           0.471374
    ## supplemental_weed_management1:site_year1                                 0.748920
    ## supplemental_weed_management2:site_year1                                 0.771065
    ## supplemental_weed_management1:site_year2                                 0.055257
    ## supplemental_weed_management2:site_year2                                 0.685315
    ## termination_method1:supplemental_weed_management1:site_year1             0.182387
    ## termination_method1:supplemental_weed_management2:site_year1                   NA
    ## termination_method1:supplemental_weed_management1:site_year2             0.117401
    ## termination_method1:supplemental_weed_management2:site_year2                   NA
    ##                                                                 
    ## (Intercept)                                                  ***
    ## termination_method1                                          ** 
    ## supplemental_weed_management1                                ***
    ## supplemental_weed_management2                                   
    ## site_year1                                                   ** 
    ## site_year2                                                      
    ## termination_method1:supplemental_weed_management1               
    ## termination_method1:supplemental_weed_management2               
    ## termination_method1:site_year1                                  
    ## termination_method1:site_year2                                  
    ## supplemental_weed_management1:site_year1                        
    ## supplemental_weed_management2:site_year1                        
    ## supplemental_weed_management1:site_year2                     .  
    ## supplemental_weed_management2:site_year2                        
    ## termination_method1:supplemental_weed_management1:site_year1    
    ## termination_method1:supplemental_weed_management2:site_year1    
    ## termination_method1:supplemental_weed_management1:site_year2    
    ## termination_method1:supplemental_weed_management2:site_year2    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Dispersion model:
    ##             Estimate Std. Error z value      Pr(>|z|)    
    ## (Intercept)   1.3501     0.2275   5.935 0.00000000293 ***
    ## site_year1    0.5819     0.2226   2.615       0.00894 ** 
    ## site_year2    0.5857     0.2155   2.719       0.00656 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Compare models

Common and site-year-specific dispersion structures are compared using
Model B1. Models B1 and B3 with site-year-specific dispersion are then
compared to assess numerical equivalence.

``` r
# Check optimizer convergence
total_model_b1_common$fit$convergence
```

    ## [1] 0

``` r
total_model_b1$fit$convergence
```

    ## [1] 0

``` r
total_model_b3$fit$convergence
```

    ## [1] 0

``` r
# Check positive-definite Hessian
total_model_b1_common$sdr$pdHess
```

    ## [1] TRUE

``` r
total_model_b1$sdr$pdHess
```

    ## [1] TRUE

``` r
total_model_b3$sdr$pdHess
```

    ## [1] TRUE

``` r
# Compare model fit
AIC(
  total_model_b1_common,
  total_model_b1,
  total_model_b3
)
```

    ##                       df      AIC
    ## total_model_b1_common 19 721.1387
    ## total_model_b1        21 709.3702
    ## total_model_b3        21 709.3702

``` r
# Likelihood ratio test for dispersion structure
anova(
  total_model_b1_common,
  total_model_b1
)
```

    ## Data: total_dat
    ## Models:
    ## total_model_b1_common: weed_biomass_kg_ha ~ weed_management * site_year + (1 | site_year:block) + , zi=~0, disp=~1
    ## total_model_b1_common:     (1 | site_year:block:termination_method), zi=~0, disp=~site_year
    ## total_model_b1: weed_biomass_kg_ha ~ weed_management * site_year + (1 | site_year:block) + , zi=~0, disp=~1
    ## total_model_b1:     (1 | site_year:block:termination_method), zi=~0, disp=~site_year
    ##                       Df    AIC    BIC  logLik deviance  Chisq Chi Df
    ## total_model_b1_common 19 721.14 760.93 -341.57   683.14              
    ## total_model_b1        21 709.37 753.35 -333.69   667.37 15.769      2
    ##                       Pr(>Chisq)    
    ## total_model_b1_common               
    ## total_model_b1         0.0003766 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
# Compare fitted values
all.equal(
  fitted(total_model_b1),
  fitted(total_model_b3),
  tolerance = 1e-4
)
```

    ## [1] TRUE

``` r
# Compare fixed-effect predictions on the link scale
all.equal(
  predict(total_model_b1, type = "link", re.form = NA),
  predict(total_model_b3, type = "link", re.form = NA),
  tolerance = 1e-4
)
```

    ## dropping columns from rank-deficient conditional model: termination_method1:supplemental_weed_management2, termination_method1:supplemental_weed_management2:site_year1, termination_method1:supplemental_weed_management2:site_year2

    ## [1] TRUE

``` r
# Compare Pearson residuals
all.equal(
  residuals(total_model_b1, type = "pearson"),
  residuals(total_model_b3, type = "pearson"),
  tolerance = 1e-4
)
```

    ## [1] TRUE

``` r
# Compare log likelihoods
logLik(total_model_b1)
```

    ## 'log Lik.' -333.6851 (df=21)

``` r
logLik(total_model_b3)
```

    ## 'log Lik.' -333.6851 (df=21)

``` r
# Examine random effects
VarCorr(total_model_b1)
```

    ## 
    ## Conditional model:
    ##  Groups                             Name        Std.Dev.   
    ##  site_year:block                    (Intercept) 0.000027223
    ##  site_year:block:termination_method (Intercept) 0.000034894

``` r
VarCorr(total_model_b3)
```

    ## 
    ## Conditional model:
    ##  Groups                             Name        Std.Dev.   
    ##  site_year:block                    (Intercept) 0.000040833
    ##  site_year:block:termination_method (Intercept) 0.000031115

``` r
# Compare Tweedie power parameters
glmmTMB::family_params(total_model_b1_common)
```

    ## Tweedie power 
    ##      1.630826

``` r
glmmTMB::family_params(total_model_b1)
```

    ## Tweedie power 
    ##      1.733518

``` r
glmmTMB::family_params(total_model_b3)
```

    ## Tweedie power 
    ##      1.733518

# Model information

``` r
total_model_info <- tibble(
  response = "Total weed biomass",
  units = "kg/ha",
  approach = c("B1", "B3"),
  model_type = "Generalized linear mixed-effects model",
  distribution = "Tweedie",
  link = "Log",
  transformation = "None",
  estimation = "Maximum likelihood",
  dispersion = "Site-year specific",
  tweedie_power = c(
    glmmTMB::family_params(total_model_b1),
    glmmTMB::family_params(total_model_b3)
  ),
  formula = c(
    paste(deparse(formula(total_model_b1)), collapse = " "),
    paste(deparse(formula(total_model_b3)), collapse = " ")
  ),
  observations = c(
    nobs(total_model_b1),
    nobs(total_model_b3)
  ),
  site_years = n_distinct(total_dat$site_year),
  blocks = n_distinct(total_dat$site_year, total_dat$block),
  main_plots = n_distinct(
    total_dat$site_year,
    total_dat$block,
    total_dat$termination_method
  ),
  df_method = "Asymptotic",
  status = c("Reference", "Provisional primary")
)

total_model_info
```

    ## # A tibble: 2 × 17
    ##   response           units approach model_type distribution link  transformation
    ##   <chr>              <chr> <chr>    <chr>      <chr>        <chr> <chr>         
    ## 1 Total weed biomass kg/ha B1       Generaliz… Tweedie      Log   None          
    ## 2 Total weed biomass kg/ha B3       Generaliz… Tweedie      Log   None          
    ## # ℹ 10 more variables: estimation <chr>, dispersion <chr>, tweedie_power <dbl>,
    ## #   formula <chr>, observations <int>, site_years <int>, blocks <int>,
    ## #   main_plots <int>, df_method <chr>, status <chr>

# Model diagnostics

Simulation-based residual diagnostics are used to evaluate
distributional fit, dispersion, zero frequency, and outliers.

Given the numerical agreement between Models B1 and B3, residual
diagnostics are presented for Model B3, while optimizer convergence and
Hessian checks are conducted for both models.

``` r
# Simulate residuals
total_resid <- DHARMa::simulateResiduals(
  fittedModel = total_model_b3,
  n = 1000,
  seed = 123
)
```

    ## dropping columns from rank-deficient conditional model: termination_method1:supplemental_weed_management2, termination_method1:supplemental_weed_management2:site_year1, termination_method1:supplemental_weed_management2:site_year2

``` r
# Standard diagnostic plots
plot(total_resid)
```

![](total_weed_biomass_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
# Numerical diagnostic tests
total_uniformity <- DHARMa::testUniformity(total_resid)
```

![](total_weed_biomass_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
total_dispersion <- DHARMa::testDispersion(total_resid)
```

![](total_weed_biomass_analysis_files/figure-gfm/model-diagnostics-3.png)<!-- -->

``` r
total_zero_inflation <- DHARMa::testZeroInflation(total_resid)
```

![](total_weed_biomass_analysis_files/figure-gfm/model-diagnostics-4.png)<!-- -->

``` r
total_outliers <- DHARMa::testOutliers(total_resid)
```

![](total_weed_biomass_analysis_files/figure-gfm/model-diagnostics-5.png)<!-- -->

``` r
# Diagnostic summary
total_diagnostics <- tibble(
  approach = c("B1", "B3"),
  converged = c(
    total_model_b1$fit$convergence == 0,
    total_model_b3$fit$convergence == 0
  ),
  positive_definite_hessian = c(
    total_model_b1$sdr$pdHess,
    total_model_b3$sdr$pdHess
  ),
  singular = c(
    as.logical(check_singularity(total_model_b1)),
    as.logical(check_singularity(total_model_b3))
  ),
  uniformity_p = total_uniformity$p.value,
  dispersion_p = total_dispersion$p.value,
  zero_inflation_p = total_zero_inflation$p.value,
  outlier_p = total_outliers$p.value
)

total_diagnostics <- total_diagnostics |>
  mutate(residual_diagnostics_from = "B3")
```

## Investigate residual patterns

``` r
# Residuals by site-year
DHARMa::plotResiduals(
  total_resid,
  form = total_dat$site_year
)
```

![](total_weed_biomass_analysis_files/figure-gfm/residual-patterns-1.png)<!-- -->

``` r
# Residuals by weed management
DHARMa::plotResiduals(
  total_resid,
  form = total_dat$weed_management
)
```

![](total_weed_biomass_analysis_files/figure-gfm/residual-patterns-2.png)<!-- -->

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
total_var_b1 <- tibble(
  grp = names(VarCorr(total_model_b1)$cond),
  vcov = sapply(
    VarCorr(total_model_b1)$cond,
    function(x) x[1, 1]
  ),
  sdcor = sqrt(vcov)
)

total_var_b3 <- tibble(
  grp = names(VarCorr(total_model_b3)$cond),
  vcov = sapply(
    VarCorr(total_model_b3)$cond,
    function(x) x[1, 1]
  ),
  sdcor = sqrt(vcov)
)

total_var <- bind_rows(
  B1 = total_var_b1,
  B3 = total_var_b3,
  .id = "approach"
)

total_var
```

    ## # A tibble: 4 × 4
    ##   approach grp                                    vcov     sdcor
    ##   <chr>    <chr>                                 <dbl>     <dbl>
    ## 1 B1       site_year:block                    7.41e-10 0.0000272
    ## 2 B1       site_year:block:termination_method 1.22e- 9 0.0000349
    ## 3 B3       site_year:block                    1.67e- 9 0.0000408
    ## 4 B3       site_year:block:termination_method 9.68e-10 0.0000311

``` r
# Likelihood-based model fit
total_fit <- tibble(
  approach = c("B1 common", "B1", "B3"),
  AIC = c(
    AIC(total_model_b1_common),
    AIC(total_model_b1),
    AIC(total_model_b3)
  ),
  BIC = c(
    BIC(total_model_b1_common),
    BIC(total_model_b1),
    BIC(total_model_b3)
  ),
  log_likelihood = c(
    as.numeric(logLik(total_model_b1_common)),
    as.numeric(logLik(total_model_b1)),
    as.numeric(logLik(total_model_b3))
  )
)

total_fit
```

    ## # A tibble: 3 × 4
    ##   approach    AIC   BIC log_likelihood
    ##   <chr>     <dbl> <dbl>          <dbl>
    ## 1 B1 common  721.  761.          -342.
    ## 2 B1         709.  753.          -334.
    ## 3 B3         709.  753.          -334.

# Fixed-effect tests (ANOVA)

Type III Wald chi-square tests are used to evaluate fixed effects in
Model B1.

Type III ANOVA is not reported for Model B3 because the incomplete
factorial treatment structure results in aliased fixed-effect
coefficients. Instead, estimable hypotheses are evaluated using
explicitly defined joint tests and contrasts.

``` r
# Model B1
total_anova_b1 <- car::Anova(
  total_model_b1,
  type = 3,
  component = "cond"
) |>
  as.data.frame() |>
  rownames_to_column("effect")

total_anova <- total_anova_b1 |>
  mutate(approach = "B1", .before = 1)

total_anova |>
  knitr::kable(digits = 3)
```

| approach | effect                    |   Chisq |  Df | Pr(\>Chisq) |
|:---------|:--------------------------|--------:|----:|------------:|
| B1       | (Intercept)               | 902.778 |   1 |       0.000 |
| B1       | weed_management           |  14.550 |   4 |       0.006 |
| B1       | site_year                 |  60.866 |   2 |       0.000 |
| B1       | weed_management:site_year |  17.493 |   8 |       0.025 |

# Estimated marginal means

Overall treatment means are averaged equally across site-years on the
log-link scale. Back-transformed overall means represent geometric
averages of site-year-specific estimated means.

Only the five observed treatment combinations are retained from Model
B3, and their order is aligned with Model B1.

## Overall treatment means

``` r
# Model B1
total_means_b1 <- emmeans(
  total_model_b1,
  ~ weed_management,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
total_means_b3_all <- emmeans(
  total_model_b3,
  ~ termination_method * supplemental_weed_management,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Select and order observed treatment combinations
b3_grid <- as.data.frame(total_means_b3_all)

b3_treatments <- paste0(
  b3_grid$termination_method,
  b3_grid$supplemental_weed_management
)

total_means_b3 <- total_means_b3_all[
  match(treatment_levels, b3_treatments)
]

# Display back-transformed means
summary(total_means_b1, type = "response")
```

    ##  weed_management response    SE  df asymp.LCL asymp.UCL
    ##  RNO                272.6  85.9 Inf     147.0       505
    ##  RIM                 81.8  31.5 Inf      38.5       174
    ##  RIC                 80.0  32.5 Inf      36.1       177
    ##  TIM                313.1 101.0 Inf     166.2       590
    ##  TIC                 99.1  39.8 Inf      45.0       218
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(total_means_b3, type = "response")
```

    ##  termination_method supplemental_weed_management response    SE  df asymp.LCL
    ##  R                  NO                              272.6  85.9 Inf     147.0
    ##  R                  IM                               81.8  31.5 Inf      38.5
    ##  R                  IC                               80.0  32.5 Inf      36.1
    ##  T                  IM                              313.1 101.0 Inf     166.2
    ##  T                  IC                               99.1  39.8 Inf      45.0
    ##  asymp.UCL
    ##        505
    ##        174
    ##        177
    ##        590
    ##        218
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Treatment means within site-years

``` r
# Model B1
total_means_interaction_b1 <- emmeans(
  total_model_b1,
  ~ weed_management | site_year,
  component = "cond"
)

# Model B3
total_means_interaction_b3_all <- emmeans(
  total_model_b3,
  ~ termination_method * supplemental_weed_management | site_year,
  component = "cond"
)

# Identify treatment and site-year combinations
b1_grid <- as.data.frame(total_means_interaction_b1)
b3_interaction_grid <- as.data.frame(total_means_interaction_b3_all)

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
total_means_interaction_b3 <- total_means_interaction_b3_all[
  match(b1_keys, b3_keys)
]

# Display back-transformed means
summary(
  total_means_interaction_b1,
  type = "response"
)
```

    ## site_year = O2E_2024:
    ##  weed_management response    SE  df asymp.LCL asymp.UCL
    ##  RNO                116.5  81.2 Inf     29.72     456.5
    ##  RIM                 24.2  20.8 Inf      4.50     130.5
    ##  RIC                 10.6  10.1 Inf      1.61      69.2
    ##  TIM                132.8  91.0 Inf     34.71     508.5
    ##  TIC                 93.7  67.2 Inf     22.97     382.4
    ## 
    ## site_year = O2W_2024:
    ##  weed_management response    SE  df asymp.LCL asymp.UCL
    ##  RNO                414.5 244.0 Inf    130.52    1316.5
    ##  RIM                 87.8  63.6 Inf     21.19     363.6
    ##  RIC                104.9  74.3 Inf     26.19     420.3
    ##  TIM                195.0 127.0 Inf     54.34     699.8
    ##  TIC                 12.2  11.5 Inf      1.91      77.2
    ## 
    ## site_year = V_2023:
    ##  weed_management response    SE  df asymp.LCL asymp.UCL
    ##  RNO                419.6 103.0 Inf    259.57     678.1
    ##  RIM                257.8  67.4 Inf    154.41     430.2
    ##  RIC                463.4 112.0 Inf    288.49     744.2
    ##  TIM               1184.3 253.0 Inf    779.62    1799.2
    ##  TIC                853.7 190.0 Inf    551.60    1321.3
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(
  total_means_interaction_b3,
  by = "site_year",
  type = "response"
)
```

    ## site_year = O2E_2024:
    ##  termination_method supplemental_weed_management response    SE  df asymp.LCL
    ##  R                  NO                              116.5  81.2 Inf     29.72
    ##  R                  IM                               24.2  20.8 Inf      4.50
    ##  R                  IC                               10.6  10.1 Inf      1.61
    ##  T                  IM                              132.9  91.0 Inf     34.71
    ##  T                  IC                               93.7  67.2 Inf     22.97
    ##  asymp.UCL
    ##      456.5
    ##      130.5
    ##       69.2
    ##      508.5
    ##      382.4
    ## 
    ## site_year = O2W_2024:
    ##  termination_method supplemental_weed_management response    SE  df asymp.LCL
    ##  R                  NO                              414.5 244.0 Inf    130.52
    ##  R                  IM                               87.8  63.6 Inf     21.19
    ##  R                  IC                              104.9  74.3 Inf     26.19
    ##  T                  IM                              195.0 127.0 Inf     54.34
    ##  T                  IC                               12.2  11.5 Inf      1.91
    ##  asymp.UCL
    ##     1316.5
    ##      363.5
    ##      420.3
    ##      699.8
    ##       77.2
    ## 
    ## site_year = V_2023:
    ##  termination_method supplemental_weed_management response    SE  df asymp.LCL
    ##  R                  NO                              419.5 103.0 Inf    259.57
    ##  R                  IM                              257.8  67.4 Inf    154.41
    ##  R                  IC                              463.3 112.0 Inf    288.49
    ##  T                  IM                             1184.3 253.0 Inf    779.62
    ##  T                  IC                              853.7 190.0 Inf    551.60
    ##  asymp.UCL
    ##      678.1
    ##      430.2
    ##      744.2
    ##     1799.2
    ##     1321.3
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Overall site-year means

Site-year means are calculated by equally weighting the five observed
management treatments on the log-link scale.

``` r
# Model B1
total_means_site_b1 <- emmeans(
  total_model_b1,
  ~ site_year,
  component = "cond",
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
# Model B3
total_means_site_b3 <- contrast(
  total_means_interaction_b3,
  method = list(
    "Equal treatment weights" = rep(1/5, 5)
  ),
  by = "site_year"
)

# Retain log transformation for back-transformation of means
total_means_site_b3 <- update(
  total_means_site_b3,
  tran = "log",
  inv.lbl = "response"
)

summary(total_means_site_b1, type = "response")
```

    ##  site_year response   SE  df asymp.LCL asymp.UCL
    ##  O2E_2024      51.7 18.3 Inf      25.9       103
    ##  O2W_2024      98.0 32.2 Inf      51.5       186
    ##  V_2023       550.7 58.5 Inf     447.2       678
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

``` r
summary(
  total_means_site_b3,
  type = "response",
  infer = c(TRUE, FALSE)
)
```

    ## site_year = O2E_2024:
    ##  contrast                response   SE  df asymp.LCL asymp.UCL
    ##  Equal treatment weights     51.7 18.3 Inf      25.9       103
    ## 
    ## site_year = O2W_2024:
    ##  contrast                response   SE  df asymp.LCL asymp.UCL
    ##  Equal treatment weights     98.0 32.2 Inf      51.5       186
    ## 
    ## site_year = V_2023:
    ##  contrast                response   SE  df asymp.LCL asymp.UCL
    ##  Equal treatment weights    550.7 58.5 Inf     447.2       678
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
total_term_weights <- list(
  "Rolled" = c(0, 1/2, 1/2, 0, 0),
  "Tilled" = c(0, 0, 0, 1/2, 1/2)
)

# Model B3
total_means_term_b3 <- contrast(
  total_means_b3,
  method = total_term_weights
)

total_means_term_b3 <- update(
  total_means_term_b3,
  tran = "log",
  inv.lbl = "response"
)

summary(
  total_means_term_b3,
  type = "response",
  infer = c(TRUE, FALSE)
)
```

    ##  contrast response   SE  df asymp.LCL asymp.UCL
    ##  Rolled       80.9 22.6 Inf      46.8       140
    ##  Tilled      176.1 45.4 Inf     106.2       292
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Note: contrasts are still on the log scale. Consider using
    ##       regrid() if you want contrasts of back-transformed estimates. 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale

## Supplemental management means within rolled systems

``` r
# Model B3
total_means_supp_b3 <- total_means_b3[1:3]

summary(
  total_means_supp_b3,
  type = "response"
)
```

    ##  termination_method supplemental_weed_management response   SE  df asymp.LCL
    ##  R                  NO                              272.6 85.9 Inf     147.0
    ##  R                  IM                               81.8 31.5 Inf      38.5
    ##  R                  IC                               80.0 32.5 Inf      36.1
    ##  asymp.UCL
    ##        505
    ##        174
    ##        177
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
total_pairs_b1 <- pairs(
  total_means_b1,
  adjust = "none"
)

total_pairs_b3 <- pairs(
  total_means_b3,
  adjust = "none"
)

# Treatment comparisons within site-years
total_pairs_interaction_b1 <- pairs(
  total_means_interaction_b1,
  by = "site_year",
  adjust = "none"
)

total_pairs_interaction_b3 <- pairs(
  total_means_interaction_b3,
  by = "site_year",
  adjust = "none"
)

# Overall site-year comparisons
total_pairs_site_b1 <- pairs(
  total_means_site_b1,
  adjust = "none"
)

total_pairs_site_b3 <- pairs(
  total_means_site_b3,
  by = NULL,
  adjust = "none"
)

# Display overall treatment comparisons
summary(total_pairs_b1, type = "response")
```

    ##  contrast  ratio    SE  df null z.ratio p.value
    ##  RNO / RIM 3.331 1.660 Inf    1   2.420  0.0155
    ##  RNO / RIC 3.405 1.750 Inf    1   2.386  0.0170
    ##  RNO / TIM 0.871 0.393 Inf    1  -0.307  0.7591
    ##  RNO / TIC 2.752 1.410 Inf    1   1.982  0.0475
    ##  RIM / RIC 1.022 0.572 Inf    1   0.040  0.9685
    ##  RIM / TIM 0.261 0.131 Inf    1  -2.671  0.0076
    ##  RIM / TIC 0.826 0.460 Inf    1  -0.343  0.7314
    ##  RIC / TIM 0.256 0.133 Inf    1  -2.630  0.0085
    ##  RIC / TIC 0.808 0.461 Inf    1  -0.373  0.7090
    ##  TIM / TIC 3.160 1.630 Inf    1   2.231  0.0257
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Tests are performed on the log scale

``` r
summary(total_pairs_b3, type = "response")
```

    ##  contrast    ratio    SE  df null z.ratio p.value
    ##  R NO / R IM 3.331 1.660 Inf    1   2.420  0.0155
    ##  R NO / R IC 3.405 1.750 Inf    1   2.386  0.0170
    ##  R NO / T IM 0.871 0.393 Inf    1  -0.307  0.7591
    ##  R NO / T IC 2.752 1.410 Inf    1   1.982  0.0475
    ##  R IM / R IC 1.022 0.572 Inf    1   0.040  0.9685
    ##  R IM / T IM 0.261 0.131 Inf    1  -2.671  0.0076
    ##  R IM / T IC 0.826 0.460 Inf    1  -0.343  0.7314
    ##  R IC / T IM 0.256 0.133 Inf    1  -2.630  0.0085
    ##  R IC / T IC 0.808 0.461 Inf    1  -0.373  0.7090
    ##  T IM / T IC 3.160 1.630 Inf    1   2.231  0.0257
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Tests are performed on the log scale

``` r
# Display within-site-year treatment comparisons
summary(total_pairs_interaction_b1, type = "response")
```

    ## site_year = O2E_2024:
    ##  contrast    ratio      SE  df null z.ratio p.value
    ##  RNO / RIM  4.8080  5.3200 Inf    1   1.419  0.1558
    ##  RNO / RIC 11.0403 13.1000 Inf    1   2.025  0.0429
    ##  RNO / TIM  0.8767  0.8570 Inf    1  -0.135  0.8929
    ##  RNO / TIC  1.2427  1.2400 Inf    1   0.217  0.8280
    ##  RIM / RIC  2.2962  2.9600 Inf    1   0.645  0.5187
    ##  RIM / TIM  0.1824  0.2000 Inf    1  -1.549  0.1214
    ##  RIM / TIC  0.2585  0.2890 Inf    1  -1.209  0.2267
    ##  RIC / TIM  0.0794  0.0936 Inf    1  -2.149  0.0317
    ##  RIC / TIC  0.1126  0.1350 Inf    1  -1.823  0.0683
    ##  TIM / TIC  1.4174  1.4100 Inf    1   0.352  0.7250
    ## 
    ## site_year = O2W_2024:
    ##  contrast    ratio      SE  df null z.ratio p.value
    ##  RNO / RIM  4.7226  4.4100 Inf    1   1.661  0.0967
    ##  RNO / RIC  3.9507  3.6400 Inf    1   1.491  0.1359
    ##  RNO / TIM  2.1258  1.8700 Inf    1   0.858  0.3909
    ##  RNO / TIC 34.1173 38.0000 Inf    1   3.172  0.0015
    ##  RIM / RIC  0.8366  0.8480 Inf    1  -0.176  0.8602
    ##  RIM / TIM  0.4501  0.4390 Inf    1  -0.819  0.4130
    ##  RIM / TIC  7.2243  8.6000 Inf    1   1.662  0.0966
    ##  RIC / TIM  0.5381  0.5180 Inf    1  -0.644  0.5196
    ##  RIC / TIC  8.6358 10.2000 Inf    1   1.827  0.0676
    ##  TIM / TIC 16.0494 18.4000 Inf    1   2.420  0.0155
    ## 
    ## site_year = V_2023:
    ##  contrast    ratio      SE  df null z.ratio p.value
    ##  RNO / RIM  1.6277  0.5830 Inf    1   1.360  0.1739
    ##  RNO / RIC  0.9055  0.3120 Inf    1  -0.289  0.7730
    ##  RNO / TIM  0.3542  0.1150 Inf    1  -3.195  0.0014
    ##  RNO / TIC  0.4914  0.1630 Inf    1  -2.145  0.0319
    ##  RIM / RIC  0.5563  0.1980 Inf    1  -1.647  0.0995
    ##  RIM / TIM  0.2176  0.0734 Inf    1  -4.520  <.0001
    ##  RIM / TIC  0.3019  0.1040 Inf    1  -3.486  0.0005
    ##  RIC / TIM  0.3912  0.1260 Inf    1  -2.911  0.0036
    ##  RIC / TIC  0.5427  0.1780 Inf    1  -1.859  0.0631
    ##  TIM / TIC  1.3873  0.4280 Inf    1   1.061  0.2887
    ## 
    ## Tests are performed on the log scale

``` r
summary(total_pairs_interaction_b3, type = "response")
```

    ## site_year = O2E_2024:
    ##  contrast      ratio      SE  df null z.ratio p.value
    ##  R NO / R IM  4.8081  5.3200 Inf    1   1.419  0.1558
    ##  R NO / R IC 11.0403 13.1000 Inf    1   2.025  0.0429
    ##  R NO / T IM  0.8767  0.8570 Inf    1  -0.135  0.8929
    ##  R NO / T IC  1.2427  1.2400 Inf    1   0.217  0.8280
    ##  R IM / R IC  2.2962  2.9600 Inf    1   0.645  0.5187
    ##  R IM / T IM  0.1824  0.2000 Inf    1  -1.549  0.1214
    ##  R IM / T IC  0.2585  0.2890 Inf    1  -1.209  0.2267
    ##  R IC / T IM  0.0794  0.0936 Inf    1  -2.149  0.0317
    ##  R IC / T IC  0.1126  0.1350 Inf    1  -1.823  0.0683
    ##  T IM / T IC  1.4175  1.4100 Inf    1   0.352  0.7250
    ## 
    ## site_year = O2W_2024:
    ##  contrast      ratio      SE  df null z.ratio p.value
    ##  R NO / R IM  4.7226  4.4100 Inf    1   1.661  0.0967
    ##  R NO / R IC  3.9507  3.6400 Inf    1   1.491  0.1359
    ##  R NO / T IM  2.1258  1.8700 Inf    1   0.858  0.3909
    ##  R NO / T IC 34.1174 38.0000 Inf    1   3.172  0.0015
    ##  R IM / R IC  0.8366  0.8480 Inf    1  -0.176  0.8602
    ##  R IM / T IM  0.4501  0.4390 Inf    1  -0.819  0.4130
    ##  R IM / T IC  7.2243  8.6000 Inf    1   1.662  0.0966
    ##  R IC / T IM  0.5381  0.5180 Inf    1  -0.644  0.5196
    ##  R IC / T IC  8.6358 10.2000 Inf    1   1.827  0.0676
    ##  T IM / T IC 16.0494 18.4000 Inf    1   2.420  0.0155
    ## 
    ## site_year = V_2023:
    ##  contrast      ratio      SE  df null z.ratio p.value
    ##  R NO / R IM  1.6277  0.5830 Inf    1   1.360  0.1739
    ##  R NO / R IC  0.9055  0.3120 Inf    1  -0.289  0.7730
    ##  R NO / T IM  0.3542  0.1150 Inf    1  -3.195  0.0014
    ##  R NO / T IC  0.4914  0.1630 Inf    1  -2.145  0.0319
    ##  R IM / R IC  0.5563  0.1980 Inf    1  -1.647  0.0995
    ##  R IM / T IM  0.2176  0.0734 Inf    1  -4.520  <.0001
    ##  R IM / T IC  0.3019  0.1040 Inf    1  -3.486  0.0005
    ##  R IC / T IM  0.3912  0.1260 Inf    1  -2.911  0.0036
    ##  R IC / T IC  0.5427  0.1780 Inf    1  -1.859  0.0631
    ##  T IM / T IC  1.3873  0.4280 Inf    1   1.061  0.2887
    ## 
    ## Tests are performed on the log scale

``` r
# Display overall site-year comparisons
summary(total_pairs_site_b1, type = "response")
```

    ##  contrast             ratio     SE  df null z.ratio p.value
    ##  O2E_2024 / O2W_2024 0.5279 0.2550 Inf    1  -1.324  0.1854
    ##  O2E_2024 / V_2023   0.0939 0.0347 Inf    1  -6.403  <.0001
    ##  O2W_2024 / V_2023   0.1780 0.0614 Inf    1  -5.006  <.0001
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Tests are performed on the log scale

``` r
summary(total_pairs_site_b3, type = "response")
```

    ##  contrast                                                             ratio
    ##  Equal treatment weights O2E_2024 / Equal treatment weights O2W_2024 0.5279
    ##  Equal treatment weights O2E_2024 / Equal treatment weights V_2023   0.0939
    ##  Equal treatment weights O2W_2024 / Equal treatment weights V_2023   0.1780
    ##      SE  df null z.ratio p.value
    ##  0.2550 Inf    1  -1.324  0.1854
    ##  0.0347 Inf    1  -6.403  <.0001
    ##  0.0614 Inf    1  -5.006  <.0001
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
total_contrast_weights <- list(
  "Tilled / Rolled (shared tactics)" =
    c(0, -1/2, -1/2, 1/2, 1/2),
  "Tilled / Rolled (all treatments)" =
    c(-1/3, -1/3, -1/3, 1/2, 1/2),
  "TIC / TIM" = c(0, 0, 0, -1, 1),
  "RIM / RNO" = c(-1, 1, 0, 0, 0),
  "RIC / RNO" = c(-1, 0, 1, 0, 0)
)

# Overall contrasts: Model B1
total_contrasts_b1 <- contrast(
  total_means_b1,
  method = total_contrast_weights,
  adjust = "none"
)

# Overall contrasts: Model B3
total_contrasts_b3 <- contrast(
  total_means_b3,
  method = total_contrast_weights,
  adjust = "none"
)

# Within-site-year contrasts: Model B1
total_contrasts_site_b1 <- contrast(
  total_means_interaction_b1,
  method = total_contrast_weights,
  by = "site_year",
  adjust = "none"
)

# Within-site-year contrasts: Model B3
total_contrasts_site_b3 <- contrast(
  total_means_interaction_b3,
  method = total_contrast_weights,
  by = "site_year",
  adjust = "none"
)

# Combine overall contrasts
total_contrasts <- bind_rows(
  B1 = as.data.frame(
    summary(
      total_contrasts_b1,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  B3 = as.data.frame(
    summary(
      total_contrasts_b3,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  .id = "approach"
)

# Combine within-site-year contrasts
total_contrasts_site <- bind_rows(
  B1 = as.data.frame(
    summary(
      total_contrasts_site_b1,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  B3 = as.data.frame(
    summary(
      total_contrasts_site_b3,
      type = "response",
      infer = c(TRUE, TRUE)
    )
  ),
  .id = "approach"
)

total_contrasts
```

    ##  approach contrast                             ratio        SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 2.1758315 0.8275211 Inf 1.0325066
    ##  B1       Tilled / Rolled (all treatments) 1.4515534 0.4863569 Inf 0.7527136
    ##  B1       TIC / TIM                        0.3164398 0.1632141 Inf 0.1151480
    ##  B1       RIM / RNO                        0.3002078 0.1492836 Inf 0.1132784
    ##  B1       RIC / RNO                        0.2936463 0.1508205 Inf 0.1073091
    ##  B3       Tilled / Rolled (shared tactics) 2.1758307 0.8275206 Inf 1.0325064
    ##  B3       Tilled / Rolled (all treatments) 1.4515528 0.4863565 Inf 0.7527134
    ##  B3       TIC / TIM                        0.3164394 0.1632138 Inf 0.1151479
    ##  B3       RIM / RNO                        0.3002078 0.1492836 Inf 0.1132784
    ##  B3       RIC / RNO                        0.2936462 0.1508204 Inf 0.1073091
    ##  asymp.UCL null z.ratio p.value
    ##   4.585194    1   2.044  0.0409
    ##   2.799215    1   1.112  0.2661
    ##   0.869613    1  -2.231  0.0257
    ##   0.795604    1  -2.420  0.0155
    ##   0.803549    1  -2.386  0.0170
    ##   4.585191    1   2.044  0.0409
    ##   2.799213    1   1.112  0.2661
    ##   0.869611    1  -2.231  0.0257
    ##   0.795604    1  -2.420  0.0155
    ##   0.803549    1  -2.386  0.0170
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale 
    ## Tests are performed on the log scale

``` r
total_contrasts_site
```

    ## site_year = O2E_2024:
    ##  approach contrast                            ratio       SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 6.979916 5.673445 Inf 1.4189690
    ##  B1       Tilled / Rolled (all treatments) 3.600466 2.505401 Inf 0.9205469
    ##  B1       TIC / TIM                        0.705495 0.699687 Inf 0.1009949
    ##  B1       RIM / RNO                        0.207984 0.230079 Inf 0.0237906
    ##  B1       RIC / RNO                        0.090577 0.107431 Inf 0.0088600
    ##  B3       Tilled / Rolled (shared tactics) 6.979918 5.673446 Inf 1.4189695
    ##  B3       Tilled / Rolled (all treatments) 3.600465 2.505401 Inf 0.9205469
    ##  B3       TIC / TIM                        0.705493 0.699686 Inf 0.1009948
    ##  B3       RIM / RNO                        0.207984 0.230079 Inf 0.0237906
    ##  B3       RIC / RNO                        0.090577 0.107431 Inf 0.0088600
    ##  asymp.UCL null z.ratio p.value
    ##   34.33424    1   2.390  0.0168
    ##   14.08223    1   1.841  0.0656
    ##    4.92820    1  -0.352  0.7250
    ##    1.81826    1  -1.419  0.1558
    ##    0.92599    1  -2.025  0.0429
    ##   34.33425    1   2.390  0.0168
    ##   14.08223    1   1.841  0.0656
    ##    4.92819    1  -0.352  0.7250
    ##    1.81826    1  -1.419  0.1558
    ##    0.92598    1  -2.025  0.0429
    ## 
    ## site_year = O2W_2024:
    ##  approach contrast                            ratio       SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 0.507201 0.388148 Inf 0.1131821
    ##  B1       Tilled / Rolled (all treatments) 0.311438 0.216135 Inf 0.0799184
    ##  B1       TIC / TIM                        0.062308 0.071464 Inf 0.0065804
    ##  B1       RIM / RNO                        0.211748 0.197889 Inf 0.0339102
    ##  B1       RIC / RNO                        0.253121 0.233223 Inf 0.0415947
    ##  B3       Tilled / Rolled (shared tactics) 0.507201 0.388147 Inf 0.1131819
    ##  B3       Tilled / Rolled (all treatments) 0.311438 0.216134 Inf 0.0799184
    ##  B3       TIC / TIM                        0.062307 0.071464 Inf 0.0065804
    ##  B3       RIM / RNO                        0.211748 0.197889 Inf 0.0339103
    ##  B3       RIC / RNO                        0.253121 0.233224 Inf 0.0415948
    ##  asymp.UCL null z.ratio p.value
    ##    2.27292    1  -0.887  0.3750
    ##    1.21366    1  -1.681  0.0928
    ##    0.58997    1  -2.420  0.0155
    ##    1.32224    1  -1.661  0.0967
    ##    1.54034    1  -1.491  0.1359
    ##    2.27291    1  -0.887  0.3750
    ##    1.21366    1  -1.681  0.0928
    ##    0.58997    1  -2.420  0.0155
    ##    1.32224    1  -1.661  0.0967
    ##    1.54035    1  -1.491  0.1359
    ## 
    ## site_year = V_2023:
    ##  approach contrast                            ratio       SE  df asymp.LCL
    ##  B1       Tilled / Rolled (shared tactics) 2.909679 0.685408 Inf 1.8337277
    ##  B1       Tilled / Rolled (all treatments) 2.727524 0.575689 Inf 1.8034678
    ##  B1       TIC / TIM                        0.720838 0.222384 Inf 0.3937638
    ##  B1       RIM / RNO                        0.614349 0.220094 Inf 0.3044159
    ##  B1       RIC / RNO                        1.104398 0.380112 Inf 0.5625471
    ##  B3       Tilled / Rolled (shared tactics) 2.909681 0.685408 Inf 1.8337288
    ##  B3       Tilled / Rolled (all treatments) 2.727525 0.575689 Inf 1.8034690
    ##  B3       TIC / TIM                        0.720839 0.222384 Inf 0.3937643
    ##  B3       RIM / RNO                        0.614349 0.220094 Inf 0.3044163
    ##  B3       RIC / RNO                        1.104397 0.380111 Inf 0.5625468
    ##  asymp.UCL null z.ratio p.value
    ##    4.61695    1   4.534  <.0001
    ##    4.12504    1   4.754  <.0001
    ##    1.31959    1  -1.061  0.2887
    ##    1.23983    1  -1.360  0.1739
    ##    2.16816    1   0.289  0.7730
    ##    4.61695    1   4.534  <.0001
    ##    4.12505    1   4.754  <.0001
    ##    1.31959    1  -1.061  0.2887
    ##    1.23983    1  -1.360  0.1739
    ##    2.16816    1   0.289  0.7730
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
total_management_contrasts_b3 <- contrast(
  total_means_b3,
  method = "consec",
  adjust = "none"
)

total_management_test_b3 <- test(
  total_management_contrasts_b3,
  joint = TRUE
)

# 2. Overall site-year
total_site_contrasts_b3 <- contrast(
  total_means_site_b3,
  method = "consec",
  by = NULL,
  adjust = "none"
)

total_site_test_b3 <- test(
  total_site_contrasts_b3,
  joint = TRUE
)

# 3. Weed management × site-year
total_management_by_site_b3 <- contrast(
  total_means_interaction_b3,
  method = "consec",
  by = "site_year",
  adjust = "none"
)

total_management_interaction_b3 <- contrast(
  total_management_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

total_management_interaction_test_b3 <- test(
  total_management_interaction_b3,
  joint = TRUE,
  by = NULL
)

# 4. Overall termination method (shared tactics)
total_termination_contrast_b3 <- contrast(
  total_means_b3,
  method = total_contrast_weights[1],
  adjust = "none"
)

total_termination_test_b3 <- test(
  total_termination_contrast_b3,
  joint = TRUE
)

# 5. Termination method × site-year
total_termination_by_site_b3 <- contrast(
  total_means_interaction_b3,
  method = total_contrast_weights[1],
  by = "site_year",
  adjust = "none"
)

total_termination_interaction_b3 <- contrast(
  total_termination_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

total_termination_interaction_test_b3 <- test(
  total_termination_interaction_b3,
  joint = TRUE,
  by = NULL
)

# 6. Supplemental management within rolled systems
total_supplemental_contrasts_b3 <- contrast(
  total_means_b3,
  method = total_contrast_weights[4:5],
  adjust = "none"
)

total_supplemental_test_b3 <- test(
  total_supplemental_contrasts_b3,
  joint = TRUE
)

# 7. Supplemental management × site-year
total_supplemental_by_site_b3 <- contrast(
  total_means_interaction_b3,
  method = total_contrast_weights[4:5],
  by = "site_year",
  adjust = "none"
)

total_supplemental_interaction_b3 <- contrast(
  total_supplemental_by_site_b3,
  method = "consec",
  by = "contrast",
  adjust = "none"
)

total_supplemental_interaction_test_b3 <- test(
  total_supplemental_interaction_b3,
  joint = TRUE,
  by = NULL
)

# Combine joint tests
total_joint_tests_b3 <- bind_rows(
  "Overall weed management" =
    as.data.frame(total_management_test_b3),
  "Site-year (equal treatment weights)" =
    as.data.frame(total_site_test_b3),
  "Weed management × site-year" =
    as.data.frame(total_management_interaction_test_b3),
  "Termination method (shared tactics)" =
    as.data.frame(total_termination_test_b3),
  "Termination method × site-year" =
    as.data.frame(total_termination_interaction_test_b3),
  "Supplemental management (rolled systems)" =
    as.data.frame(total_supplemental_test_b3),
  "Supplemental management × site-year (rolled systems)" =
    as.data.frame(total_supplemental_interaction_test_b3),
  .id = "effect"
)

# Verify expected numerator degrees of freedom
stopifnot(
  all(total_joint_tests_b3$df1 == c(4, 2, 8, 1, 2, 2, 4))
)

total_joint_tests_b3
```

    ##  effect                                               df1 df2 F.ratio  Chisq
    ##  Overall weed management                                4 Inf   3.637 14.550
    ##  Site-year (equal treatment weights)                    2 Inf  30.433 60.866
    ##  Weed management × site-year                            8 Inf   2.187 17.493
    ##  Termination method (shared tactics)                    1 Inf   4.178  4.178
    ##  Termination method × site-year                         2 Inf   3.120  6.240
    ##  Supplemental management (rolled systems)               2 Inf   4.158  8.316
    ##  Supplemental management × site-year (rolled systems)   4 Inf   1.510  6.040
    ##  p.value
    ##   0.0057
    ##   <.0001
    ##   0.0254
    ##   0.0409
    ##   0.0442
    ##   0.0156
    ##   0.1961

``` r
# Overall management effect within each site-year
total_simple_effects_b3 <- test(
  total_management_by_site_b3,
  joint = TRUE,
  by = "site_year"
)

total_simple_effects_b3
```

    ##  site_year df1 df2 F.ratio  Chisq p.value
    ##  O2E_2024    4 Inf   1.739  6.958  0.1381
    ##  O2W_2024    4 Inf   2.732 10.929  0.0274
    ##  V_2023      4 Inf   6.596 26.382  <.0001

# Raw means

Arithmetic means, standard deviations and descriptive standard errors
are calculated from observed subplot data.

Raw means and back-transformed overall estimated marginal means may
differ because modeled averages are calculated on the log-link scale.

``` r
# Overall site-year means
total_raw_site <- total_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(weed_biomass_kg_ha),
    sd = sd(weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Overall treatment means
total_raw <- total_dat |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    mean = mean(weed_biomass_kg_ha),
    sd = sd(weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Treatment means within site-years
total_raw_interaction <- total_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    mean = mean(weed_biomass_kg_ha),
    sd = sd(weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Termination method means (shared tactics only)
total_raw_term <- total_dat |>
  filter(supplemental_weed_management %in% c("IM", "IC")) |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    mean = mean(weed_biomass_kg_ha),
    sd = sd(weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Supplemental management means within rolled systems
total_raw_supp <- total_dat |>
  filter(termination_method == "R") |>
  group_by(supplemental_weed_management) |>
  summarise(
    n = n(),
    mean = mean(weed_biomass_kg_ha),
    sd = sd(weed_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

# Display results
total_raw_site
```

    ## # A tibble: 3 × 5
    ##   site_year     n  mean    sd    se
    ##   <fct>     <int> <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20  75.6  142.  31.8
    ## 2 O2W_2024     20 163.   256.  57.1
    ## 3 V_2023       20 636.   421.  94.2

``` r
total_raw
```

    ## # A tibble: 5 × 5
    ##   weed_management     n  mean    sd    se
    ##   <fct>           <int> <dbl> <dbl> <dbl>
    ## 1 RNO                12  317.  373. 108. 
    ## 2 RIM                12  123.  147.  42.4
    ## 3 RIC                12  193.  228.  65.9
    ## 4 TIM                12  504.  537. 155. 
    ## 5 TIC                12  320.  437. 126.

``` r
total_raw_interaction
```

    ## # A tibble: 15 × 6
    ##    site_year weed_management     n   mean    sd     se
    ##    <fct>     <fct>           <int>  <dbl> <dbl>  <dbl>
    ##  1 O2E_2024  RNO                 4  116.  229.  115.  
    ##  2 O2E_2024  RIM                 4   24.2  28.9  14.4 
    ##  3 O2E_2024  RIC                 4   10.6  19.0   9.51
    ##  4 O2E_2024  TIM                 4  133.  168.   83.8 
    ##  5 O2E_2024  TIC                 4   93.7 172.   86.2 
    ##  6 O2W_2024  RNO                 4  415.  482.  241.  
    ##  7 O2W_2024  RIM                 4   87.8 139.   69.4 
    ##  8 O2W_2024  RIC                 4  105.  164.   82.0 
    ##  9 O2W_2024  TIM                 4  195    78.9  39.4 
    ## 10 O2W_2024  TIC                 4   12.2  22.6  11.3 
    ## 11 V_2023    RNO                 4  420.  381.  191.  
    ## 12 V_2023    RIM                 4  258.  142.   70.8 
    ## 13 V_2023    RIC                 4  463.  108.   54.2 
    ## 14 V_2023    TIM                 4 1184.  310.  155.  
    ## 15 V_2023    TIC                 4  854.  307.  154.

``` r
total_raw_term
```

    ## # A tibble: 2 × 5
    ##   termination_method     n  mean    sd    se
    ##   <fct>              <int> <dbl> <dbl> <dbl>
    ## 1 R                     24  158.  191.  39.0
    ## 2 T                     24  412.  488.  99.6

``` r
total_raw_supp
```

    ## # A tibble: 3 × 5
    ##   supplemental_weed_management     n  mean    sd    se
    ##   <fct>                        <int> <dbl> <dbl> <dbl>
    ## 1 IC                              12  193.  228.  65.9
    ## 2 IM                              12  123.  147.  42.4
    ## 3 NO                              12  317.  373. 108.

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
significant_sites <- total_simple_effects_b3 |>
  as.data.frame() |>
  filter(p.value < 0.05) |>
  pull(site_year) |>
  as.character()

# Identify corresponding estimated marginal means
total_interaction_grid <- as.data.frame(
  total_means_interaction_b3
)

total_means_cld <- total_means_interaction_b3[
  which(total_interaction_grid$site_year %in% significant_sites)
]

# Within-site-year compact letter displays
total_cld_interaction <- multcomp::cld(
  total_means_cld,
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

total_cld_interaction
```

    ## # A tibble: 10 × 10
    ##    termination_method supplemental_weed_managem…¹ site_year response    SE    df
    ##    <fct>              <fct>                       <fct>        <dbl> <dbl> <dbl>
    ##  1 R                  NO                          O2W_2024     415.  244.    Inf
    ##  2 T                  IM                          O2W_2024     195.  127.    Inf
    ##  3 R                  IC                          O2W_2024     105.   74.3   Inf
    ##  4 R                  IM                          O2W_2024      87.8  63.6   Inf
    ##  5 T                  IC                          O2W_2024      12.1  11.5   Inf
    ##  6 T                  IM                          V_2023      1184.  253.    Inf
    ##  7 T                  IC                          V_2023       854.  190.    Inf
    ##  8 R                  IC                          V_2023       463.  112.    Inf
    ##  9 R                  NO                          V_2023       420.  103.    Inf
    ## 10 R                  IM                          V_2023       258.   67.4   Inf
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
total_site_year <- total_raw_site |>
  format_raw_means() |>
  left_join(
    format_model_means(total_means_site_b3) |>
      select(site_year, model_mean, model_se, lower_ci, upper_ci),
    by = "site_year"
  )

# Overall treatment means
total_management <- total_raw |>
  format_raw_means() |>
  left_join(
    format_model_means(total_means_b3) |>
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
total_interaction <- total_raw_interaction |>
  format_raw_means() |>
  left_join(
    format_model_means(total_means_interaction_b3) |>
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
    total_cld_interaction |>
      select(site_year, weed_management, .group),
    by = c("site_year", "weed_management")
  ) |>
  rename(cld = .group)

# Termination method means (shared tactics)
total_termination <- total_raw_term |>
  format_raw_means() |>
  mutate(
    termination_method = recode(
      as.character(termination_method),
      R = "Rolled",
      T = "Tilled"
    )
  ) |>
  left_join(
    format_model_means(total_means_term_b3) |>
      select(contrast, model_mean, model_se, lower_ci, upper_ci),
    by = c("termination_method" = "contrast")
  )

# Supplemental management means within rolled systems
total_supplemental <- total_raw_supp |>
  format_raw_means() |>
  left_join(
    format_model_means(total_means_supp_b3) |>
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
total_site_year
```

    ## # A tibble: 3 × 9
    ##   site_year     n raw_mean raw_sd raw_se model_mean model_se lower_ci upper_ci
    ##   <fct>     <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>    <dbl>
    ## 1 O2E_2024     20     75.6   142.   31.8       51.7     18.3     25.9     103.
    ## 2 O2W_2024     20    163.    256.   57.1       98.0     32.2     51.5     186.
    ## 3 V_2023       20    636.    421.   94.2      551.      58.5    447.      678.

``` r
total_management
```

    ## # A tibble: 5 × 9
    ##   weed_management     n raw_mean raw_sd raw_se model_mean model_se lower_ci
    ##   <fct>           <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>
    ## 1 RNO                12     317.   373.  108.       273.      85.9    147. 
    ## 2 RIM                12     123.   147.   42.4       81.8     31.5     38.5
    ## 3 RIC                12     193.   228.   65.9       80.0     32.5     36.1
    ## 4 TIM                12     504.   537.  155.       313.     101.     166. 
    ## 5 TIC                12     320.   437.  126.        99.1     39.8     45.0
    ## # ℹ 1 more variable: upper_ci <dbl>

``` r
total_interaction
```

    ## # A tibble: 15 × 11
    ##    site_year weed_management     n raw_mean raw_sd raw_se model_mean model_se
    ##    <fct>     <fct>           <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>
    ##  1 O2E_2024  RNO                 4    116.   229.  115.        116.      81.2
    ##  2 O2E_2024  RIM                 4     24.2   28.9  14.4        24.2     20.8
    ##  3 O2E_2024  RIC                 4     10.6   19.0   9.51       10.6     10.1
    ##  4 O2E_2024  TIM                 4    133.   168.   83.8       133.      91.0
    ##  5 O2E_2024  TIC                 4     93.7  172.   86.2        93.7     67.2
    ##  6 O2W_2024  RNO                 4    415.   482.  241.        415.     244. 
    ##  7 O2W_2024  RIM                 4     87.8  139.   69.4        87.8     63.6
    ##  8 O2W_2024  RIC                 4    105.   164.   82.0       105.      74.3
    ##  9 O2W_2024  TIM                 4    195     78.9  39.4       195.     127. 
    ## 10 O2W_2024  TIC                 4     12.2   22.6  11.3        12.1     11.5
    ## 11 V_2023    RNO                 4    420.   381.  191.        420.     103. 
    ## 12 V_2023    RIM                 4    258.   142.   70.8       258.      67.4
    ## 13 V_2023    RIC                 4    463.   108.   54.2       463.     112. 
    ## 14 V_2023    TIM                 4   1184.   310.  155.       1184.     253. 
    ## 15 V_2023    TIC                 4    854.   307.  154.        854.     190. 
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
total_termination
```

    ## # A tibble: 2 × 9
    ##   termination_method     n raw_mean raw_sd raw_se model_mean model_se lower_ci
    ##   <chr>              <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>    <dbl>
    ## 1 Rolled                24     158.   191.   39.0       80.9     22.6     46.8
    ## 2 Tilled                24     412.   488.   99.6      176.      45.4    106. 
    ## # ℹ 1 more variable: upper_ci <dbl>

``` r
total_supplemental
```

    ## # A tibble: 3 × 9
    ##   supplemental_weed_management     n raw_mean raw_sd raw_se model_mean model_se
    ##   <fct>                        <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>
    ## 1 IC                              12     193.   228.   65.9       80.0     32.5
    ## 2 IM                              12     123.   147.   42.4       81.8     31.5
    ## 3 NO                              12     317.   373.  108.       273.      85.9
    ## # ℹ 2 more variables: lower_ci <dbl>, upper_ci <dbl>

# Figure

Bars show observed arithmetic means ± descriptive SE. Compact letter
displays are based on unadjusted Model B3 pairwise Wald tests within
site-years where the overall management effect is significant.

``` r
# Prepare figure data
total_fig_dat <- total_interaction |>
  mutate(
    site_year = factor(
      site_year,
      levels = names(experiment_labels)
    )
  )

# Position compact letter displays
cld_offset <- max(
  total_fig_dat$raw_mean + total_fig_dat$raw_se
) * 0.04

# Figure
total_fig <- ggplot(
  total_fig_dat,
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
    data = total_fig_dat |>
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
    y = expression("Total weed biomass (kg ha"^{-1}*")")
  )

total_fig
```

![](total_weed_biomass_analysis_files/figure-gfm/total-weed-biomass-figure-1.png)<!-- -->

``` r
ggsave(
  filename = here("working", "total_weed_biomass.png"),
  plot = total_fig,
  width = 11,
  height = 5,
  dpi = 300,
  bg = "white"
)
```

# Export results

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
total_pairs_all <- combine_comparisons(
  total_pairs_b1,
  total_pairs_b3
)

total_pairs_site_all <- combine_comparisons(
  total_pairs_site_b1,
  total_pairs_site_b3
)

total_pairs_interaction_all <- combine_comparisons(
  total_pairs_interaction_b1,
  total_pairs_interaction_b3
)

# Dispersion model comparison
total_dispersion_comparison <- anova(
  total_model_b1_common,
  total_model_b1
) |>
  as.data.frame() |>
  rownames_to_column("model")

# Export results
writexl::write_xlsx(
  list(
    "Model information" = total_model_info,
    "Diagnostics" = total_diagnostics,
    "Variance components" = total_var,
    "ANOVA" = total_anova,
    "Model fit" = total_fit,
    "Dispersion comparison" = total_dispersion_comparison,
    "Site-year means" = total_site_year,
    "Management means" = total_management,
    "Interaction means" = total_interaction,
    "Termination means" = total_termination,
    "Supplemental means" = total_supplemental,
    "Site-year comparisons" = total_pairs_site_all,
    "Management comparisons" = total_pairs_all,
    "Interaction comparisons" = total_pairs_interaction_all,
    "Specific contrasts" = total_contrasts,
    "Within-site contrasts" = total_contrasts_site,
    "Joint tests B3" = total_joint_tests_b3,
    "Simple effects B3" = as.data.frame(total_simple_effects_b3)
  ),
  path = here("working", "total_weed_biomass_results.xlsx")
)
```
