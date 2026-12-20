Soybean stand establishment analysis
================

- [Research question and experimental design How does cereal rye
  termination](#research-question-and-experimental-design-how-does-cereal-rye-termination)
- [Setup](#setup)
- [Import data](#import-data)
- [Prepare data](#prepare-data)
- [Verify experimental design](#verify-experimental-design)
- [Prepare main-plot means](#prepare-main-plot-means)
- [Fit model](#fit-model)
- [Model diagnostics](#model-diagnostics)
  - [Investigate residual variance](#investigate-residual-variance)
- [Variance components and model
  fit](#variance-components-and-model-fit)
- [Fixed-effect tests](#fixed-effect-tests)
- [Estimated marginal means](#estimated-marginal-means)
- [Pairwise comparisons](#pairwise-comparisons)
  - [Paired termination method
    comparison](#paired-termination-method-comparison)
- [Raw means](#raw-means)
- [Compact letter displays](#compact-letter-displays)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Figure](#figure)
- [Export results](#export-results)

# Research question and experimental design How does cereal rye termination

method affect soybean stand establishment, and does this effect vary
among site-years? The experiment was conducted as a split-plot
randomized complete block design with three site-years and four blocks
per site-year. Cereal rye termination method was assigned to main plots,
and supplemental weed management was assigned to subplots. Soybean stand
establishment was measured 15 days after planting, before supplemental
weed management practices were implemented. Therefore, termination
method was the only experimental treatment evaluated for this response.
Each rolled main plot contained three subplots, and each tilled main
plot contained two subplots. Subplot observations were averaged within
main plots, resulting in 24 observations, with each main plot
representing an experimental unit. Termination method, site-year, and
their interaction are evaluated as fixed effects, with blocks nested
within site-years as a random effect. Main-plot variation is represented
by the residual variance. The original randomized layout was reused
across three physically separate field areas. Independent randomization
across site-years therefore cannot be assumed.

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

# Treatment and termination method levels
treatment_levels <- c("RNO", "RIM", "RIC", "TIM", "TIC")
termination_levels <- c("R", "T")

termination_labels <- c(
  R = "Roller-crimper",
  T = "Moldboard plow"
)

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

termination_colors <- setNames(
  palette_colors[c(1, 5)],
  termination_levels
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
stand_dat <- dat |>
  select(
    bean_emergence_plants_ha,
    treatment,
    site_year,
    block,
    plot,
    id
  ) |>
  mutate(
    treatment = factor(treatment, levels = treatment_levels),
    termination_method = factor(
      str_sub(treatment, 1, 1),
      levels = termination_levels
    ),
    site_year = factor(site_year),
    block = factor(block)
  )

glimpse(stand_dat)
```

    ## Rows: 60
    ## Columns: 7
    ## $ bean_emergence_plants_ha <dbl> 610236.2, 557742.8, 479002.6, 538057.7, 53805…
    ## $ treatment                <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, TIC, …
    ## $ site_year                <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V_202…
    ## $ block                    <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, …
    ## $ plot                     <int> 101, 102, 103, 104, 105, 201, 202, 203, 204, …
    ## $ id                       <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_2023_B…
    ## $ termination_method       <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R, R, …

``` r
levels(stand_dat$termination_method)
```

    ## [1] "R" "T"

``` r
levels(stand_dat$site_year)
```

    ## [1] "O2E_2024" "O2W_2024" "V_2023"

# Verify experimental design

``` r
# Verify main-plot structure
stand_dat |>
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
stand_dat |>
  count(site_year, block, treatment)
```

    ## # A tibble: 60 × 4
    ##    site_year block treatment     n
    ##    <fct>     <fct> <fct>     <int>
    ##  1 O2E_2024  1     RNO           1
    ##  2 O2E_2024  1     RIM           1
    ##  3 O2E_2024  1     RIC           1
    ##  4 O2E_2024  1     TIM           1
    ##  5 O2E_2024  1     TIC           1
    ##  6 O2E_2024  2     RNO           1
    ##  7 O2E_2024  2     RIM           1
    ##  8 O2E_2024  2     RIC           1
    ##  9 O2E_2024  2     TIM           1
    ## 10 O2E_2024  2     TIC           1
    ## # ℹ 50 more rows

``` r
# Verify replication by site-year and treatment
stand_dat |>
  count(site_year, treatment)
```

    ## # A tibble: 15 × 3
    ##    site_year treatment     n
    ##    <fct>     <fct>     <int>
    ##  1 O2E_2024  RNO           4
    ##  2 O2E_2024  RIM           4
    ##  3 O2E_2024  RIC           4
    ##  4 O2E_2024  TIM           4
    ##  5 O2E_2024  TIC           4
    ##  6 O2W_2024  RNO           4
    ##  7 O2W_2024  RIM           4
    ##  8 O2W_2024  RIC           4
    ##  9 O2W_2024  TIM           4
    ## 10 O2W_2024  TIC           4
    ## 11 V_2023    RNO           4
    ## 12 V_2023    RIM           4
    ## 13 V_2023    RIC           4
    ## 14 V_2023    TIM           4
    ## 15 V_2023    TIC           4

``` r
# Check missing values
colSums(is.na(stand_dat))
```

    ## bean_emergence_plants_ha                treatment                site_year 
    ##                        0                        0                        0 
    ##                    block                     plot                       id 
    ##                        0                        0                        0 
    ##       termination_method 
    ##                        0

``` r
# Check duplicate subplot IDs
sum(duplicated(stand_dat$id))
```

    ## [1] 0

``` r
# Check range of stand observations
summary(stand_dat$bean_emergence_plants_ha)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  472441  538058  570866  573053  610236  708661

# Prepare main-plot means

Subplot observations were averaged within each main plot, the
experimental unit for termination method. Each main plot receives equal
weight, regardless of the number of subplots it contains.

``` r
stand_main_dat <- stand_dat |>
  group_by(site_year, block, termination_method) |>
  summarise(
    stand_mean = mean(bean_emergence_plants_ha),
    n_subplots = n(),
    .groups = "drop"
  )

glimpse(stand_main_dat)
```

    ## Rows: 24
    ## Columns: 5
    ## $ site_year          <fct> O2E_2024, O2E_2024, O2E_2024, O2E_2024, O2E_2024, O…
    ## $ block              <fct> 1, 1, 2, 2, 3, 3, 4, 4, 1, 1, 2, 2, 3, 3, 4, 4, 1, …
    ## $ termination_method <fct> R, T, R, T, R, T, R, T, R, T, R, T, R, T, R, T, R, …
    ## $ stand_mean         <dbl> 555555.6, 662729.7, 581802.3, 633202.1, 601487.3, 6…
    ## $ n_subplots         <int> 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, …

``` r
# Verify main-plot replication
stand_main_dat |>
  count(site_year, termination_method)
```

    ## # A tibble: 6 × 3
    ##   site_year termination_method     n
    ##   <fct>     <fct>              <int>
    ## 1 O2E_2024  R                      4
    ## 2 O2E_2024  T                      4
    ## 3 O2W_2024  R                      4
    ## 4 O2W_2024  T                      4
    ## 5 V_2023    R                      4
    ## 6 V_2023    T                      4

``` r
# Verify subplot contributions
stand_main_dat |>
  count(termination_method, n_subplots)
```

    ## # A tibble: 2 × 3
    ##   termination_method n_subplots     n
    ##   <fct>                   <int> <int>
    ## 1 R                           3    12
    ## 2 T                           2    12

``` r
# Summarize main-plot establishment
summary(stand_main_dat$stand_mean)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  500875  549541  581255  577883  610236  662730

# Fit model

Termination method, site-year, and their interaction are included as
fixed effects, with blocks nested within site-years as a random effect.

Because subplot observations were averaged within main plots, main-plot
variation is represented by the residual variance. The interaction is
retained to evaluate whether the effect of termination method varies
among site-years.

``` r
stand_model <- lmer(
  stand_mean ~ termination_method * site_year +
    (1 | site_year:block),
  data = stand_main_dat,
  REML = TRUE
)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
summary(stand_model)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: stand_mean ~ termination_method * site_year + (1 | site_year:block)
    ##    Data: stand_main_dat
    ## 
    ## REML criterion at convergence: 432.5
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -1.99286 -0.34293 -0.04745  0.41410  2.19128 
    ## 
    ## Random effects:
    ##  Groups          Name        Variance   Std.Dev.
    ##  site_year:block (Intercept)          0     0   
    ##  Residual                    1004332641 31691   
    ## Number of obs: 24, groups:  site_year:block, 12
    ## 
    ## Fixed effects:
    ##                                       Estimate Std. Error     df t value
    ## (Intercept)                             567038      15846     18  35.785
    ## termination_methodT                      47299      22409     18   2.111
    ## site_yearO2W_2024                        19685      22409     18   0.878
    ## site_yearV_2023                         -59602      22409     18  -2.660
    ## termination_methodT:site_yearO2W_2024   -23786      31691     18  -0.751
    ## termination_methodT:site_yearV_2023      26794      31691     18   0.845
    ##                                                  Pr(>|t|)    
    ## (Intercept)                           <0.0000000000000002 ***
    ## termination_methodT                                0.0491 *  
    ## site_yearO2W_2024                                  0.3913    
    ## site_yearV_2023                                    0.0160 *  
    ## termination_methodT:site_yearO2W_2024              0.4626    
    ## termination_methodT:site_yearV_2023                0.4090    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Correlation of Fixed Effects:
    ##             (Intr) trmn_T s_O2W_ s_V_20 t_T:_O
    ## trmntn_mthT -0.707                            
    ## st_O2W_2024 -0.707  0.500                     
    ## st_yrV_2023 -0.707  0.500  0.500              
    ## t_T:_O2W_20  0.500 -0.707 -0.707 -0.354       
    ## t_T:_V_2023  0.500 -0.707 -0.354 -0.707  0.500
    ## optimizer (nloptwrap) convergence code: 0 (OK)
    ## boundary (singular) fit: see help('isSingular')

``` r
# Check for singularity
lme4::isSingular(stand_model)
```

    ## [1] TRUE

``` r
# Examine random effects
VarCorr(stand_model)
```

    ##  Groups          Name        Std.Dev.
    ##  site_year:block (Intercept)     0   
    ##  Residual                    31691

# Model diagnostics

``` r
# Residuals versus fitted values
plot(stand_model)
```

![](stand_establishment_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
# Normal Q-Q plot
qqnorm(residuals(stand_model))
qqline(residuals(stand_model))
```

![](stand_establishment_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
# Numerical residual diagnostics
check_normality(stand_model)
```

    ## OK: residuals appear as normally distributed (p = 0.518).

``` r
check_heteroscedasticity(stand_model)
```

    ## Warning: Heteroscedasticity (non-constant error variance) detected (p < .001).

``` r
check_outliers(stand_model)
```

    ## OK: No outliers detected.
    ## - Based on the following method and threshold: cook (0.5).
    ## - For variable: (Whole model)

## Investigate residual variance

``` r
stand_diag <- stand_main_dat |>
  mutate(
    fitted = fitted(stand_model),
    residual = residuals(stand_model)
  )

# Residual SD by site-year
stand_diag |>
  group_by(site_year) |>
  summarise(
    n = n(),
    residual_sd = sd(residual),
    .groups = "drop"
  )
```

    ## # A tibble: 3 × 3
    ##   site_year     n residual_sd
    ##   <fct>     <int>       <dbl>
    ## 1 O2E_2024      8      37155.
    ## 2 O2W_2024      8      33892.
    ## 3 V_2023        8       7310.

``` r
# Residual SD by termination method
stand_diag |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    residual_sd = sd(residual),
    .groups = "drop"
  )
```

    ## # A tibble: 2 × 3
    ##   termination_method     n residual_sd
    ##   <fct>              <int>       <dbl>
    ## 1 R                     12      30361.
    ## 2 T                     12      26864.

``` r
# Residual SD by termination method within site-year
stand_diag |>
  group_by(site_year, termination_method) |>
  summarise(
    n = n(),
    residual_sd = sd(residual),
    .groups = "drop"
  )
```

    ## # A tibble: 6 × 4
    ##   site_year termination_method     n residual_sd
    ##   <fct>     <fct>              <int>       <dbl>
    ## 1 O2E_2024  R                      4      31412.
    ## 2 O2E_2024  T                      4      47270.
    ## 3 O2W_2024  R                      4      48330.
    ## 4 O2W_2024  T                      4      18559.
    ## 5 V_2023    R                      4       7577.
    ## 6 V_2023    T                      4       8202.

# Variance components and model fit

``` r
# Variance components
stand_variance <- as.data.frame(VarCorr(stand_model)) |>
  select(grp, vcov, sdcor) |>
  rename(
    component = grp,
    variance = vcov,
    SD = sdcor
  ) |>
  mutate(
    percent_variance = 100 * variance / sum(variance)
  )

stand_variance
```

    ##         component   variance       SD percent_variance
    ## 1 site_year:block          0     0.00                0
    ## 2        Residual 1004332641 31691.21              100

``` r
# Marginal and conditional R-squared
stand_r2 <- r2_nakagawa(
  stand_model,
  tolerance = 0
)

stand_r2
```

    ## # R2 for Mixed Models
    ## 
    ##   Conditional R2: 0.567
    ##      Marginal R2: 0.567

# Fixed-effect tests

``` r
# Type III ANOVA
stand_anova <- anova(
  stand_model,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  rownames_to_column("effect")

stand_anova
```

    ##                         effect      Sum Sq     Mean Sq NumDF DenDF   F value
    ## 1           termination_method 13998066775 13998066775     1    18 13.937680
    ## 2                    site_year 13630200229  6815100114     2    18  6.785700
    ## 3 termination_method:site_year  2561312350  1280656175     2    18  1.275131
    ##        Pr(>F)
    ## 1 0.001521443
    ## 2 0.006365140
    ## 3 0.303456254

``` r
# Joint tests
stand_joint <- joint_tests(
  stand_model,
  weights = "equal"
) |>
  as_tibble()

stand_joint
```

    ## # A tibble: 3 × 5
    ##   `model term`                   df1   df2 F.ratio p.value
    ##   <chr>                        <dbl> <dbl>   <dbl>   <dbl>
    ## 1 termination_method               1    18   13.9  0.00152
    ## 2 site_year                        2    18    6.79 0.00637
    ## 3 termination_method:site_year     2    18    1.27 0.303

# Estimated marginal means

``` r
# Overall termination method means
emm_stand_termination <- emmeans(
  stand_model,
  ~ termination_method,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
emm_stand_termination
```

    ##  termination_method emmean   SE df lower.CL upper.CL
    ##  R                  553733 9150 18   534513   572953
    ##  T                  602034 9150 18   582814   621254
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
# Overall site-year means
emm_stand_site_year <- emmeans(
  stand_model,
  ~ site_year,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
emm_stand_site_year
```

    ##  site_year emmean    SE df lower.CL upper.CL
    ##  O2E_2024  590688 11200 18   567148   614228
    ##  O2W_2024  598480 11200 18   574940   622020
    ##  V_2023    544483 11200 18   520943   568023
    ## 
    ## Results are averaged over the levels of: termination_method 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
# Termination method means within site-years
emm_stand_interaction <- emmeans(
  stand_model,
  ~ termination_method | site_year
)

emm_stand_interaction
```

    ## site_year = O2E_2024:
    ##  termination_method emmean    SE df lower.CL upper.CL
    ##  R                  567038 15800 18   533748   600329
    ##  T                  614337 15800 18   581047   647628
    ## 
    ## site_year = O2W_2024:
    ##  termination_method emmean    SE df lower.CL upper.CL
    ##  R                  586724 15800 18   553433   620014
    ##  T                  610236 15800 18   576946   643527
    ## 
    ## site_year = V_2023:
    ##  termination_method emmean    SE df lower.CL upper.CL
    ##  R                  507437 15800 18   474146   540727
    ##  T                  581529 15800 18   548238   614819
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

# Pairwise comparisons

``` r
# Overall termination method comparison
stand_termination_pairs <- pairs(
  emm_stand_termination,
  reverse = TRUE,
  adjust = "none"
) |>
  summary(infer = c(TRUE, TRUE)) |>
  as_tibble()

stand_termination_pairs
```

    ## # A tibble: 1 × 8
    ##   contrast estimate     SE    df lower.CL upper.CL t.ratio p.value
    ##   <chr>       <dbl>  <dbl> <dbl>    <dbl>    <dbl>   <dbl>   <dbl>
    ## 1 T - R      48301. 12938.  18.0   21120.   75483.    3.73 0.00152

``` r
# Overall site-year comparisons
stand_site_year_pairs <- pairs(
  emm_stand_site_year,
  adjust = "none"
) |>
  summary(infer = c(TRUE, TRUE)) |>
  as_tibble()

stand_site_year_pairs
```

    ## # A tibble: 3 × 8
    ##   contrast            estimate     SE    df lower.CL upper.CL t.ratio p.value
    ##   <chr>                  <dbl>  <dbl> <dbl>    <dbl>    <dbl>   <dbl>   <dbl>
    ## 1 O2E_2024 - O2W_2024   -7792. 15846.  18.0  -41082.   25498.  -0.492 0.629  
    ## 2 O2E_2024 - V_2023     46205. 15846.  18.0   12915.   79496.   2.92  0.00922
    ## 3 O2W_2024 - V_2023     53997. 15846.  18.0   20707.   87288.   3.41  0.00314

## Paired termination method comparison

Residual variability differed among site-years. A complementary analysis
was conducted using paired termination method differences within blocks,
allowing the variance of these differences to vary among site-years.

The overall difference was estimated by weighting the three site-years
equally, with Welch-Satterthwaite degrees of freedom used to calculate
the confidence interval and p-value.

``` r
# Calculate termination method differences within blocks
stand_paired <- stand_main_dat |>
  select(
    site_year,
    block,
    termination_method,
    stand_mean
  ) |>
  pivot_wider(
    names_from = termination_method,
    values_from = stand_mean
  ) |>
  mutate(difference = T - R)

stand_paired
```

    ## # A tibble: 12 × 5
    ##    site_year block       R       T difference
    ##    <fct>     <fct>   <dbl>   <dbl>      <dbl>
    ##  1 O2E_2024  1     555556. 662730.    107174.
    ##  2 O2E_2024  2     581802. 633202.     51400.
    ##  3 O2E_2024  3     601487. 610236.      8749.
    ##  4 O2E_2024  4     529309. 551181.     21872.
    ##  5 O2W_2024  1     544619. 623360.     78740.
    ##  6 O2W_2024  2     577428. 610236.     32808.
    ##  7 O2W_2024  3     656168. 583990.    -72178.
    ##  8 O2W_2024  4     568679. 623360.     54681.
    ##  9 V_2023    1     518373. 583990.     65617.
    ## 10 V_2023    2     505249. 590551.     85302.
    ## 11 V_2023    3     500875. 570866.     69991.
    ## 12 V_2023    4     505249. 580709.     75459.

``` r
# Summarize paired differences within site-years
stand_paired_summary <- stand_paired |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean_difference = mean(difference),
    variance_difference = var(difference),
    .groups = "drop"
  )

stand_paired_summary
```

    ## # A tibble: 3 × 4
    ##   site_year     n mean_difference variance_difference
    ##   <fct>     <int>           <dbl>               <dbl>
    ## 1 O2E_2024      4          47299.         1911491092.
    ## 2 O2W_2024      4          23513.         4421575201.
    ## 3 V_2023        4          74092.           72058400.

``` r
# Equal site-year weights
w <- 1 / nrow(stand_paired_summary)

# Variance contribution from each site-year
v <- w^2 * stand_paired_summary$variance_difference /
  stand_paired_summary$n

# Overall difference and standard error
estimate <- mean(stand_paired_summary$mean_difference)
SE <- sqrt(sum(v))

# Welch-Satterthwaite degrees of freedom
df <- sum(v)^2 /
  sum(v^2 / (stand_paired_summary$n - 1))

# Summarize the overall comparison
stand_paired_contrast <- tibble(
  contrast = "T - R",
  estimate = estimate,
  SE = SE,
  df = df,
  lower.CL = estimate - qt(0.975, df) * SE,
  upper.CL = estimate + qt(0.975, df) * SE,
  t.ratio = estimate / SE,
  p.value = 2 * pt(-abs(estimate / SE), df)
)

stand_paired_contrast
```

    ## # A tibble: 1 × 8
    ##   contrast estimate     SE    df lower.CL upper.CL t.ratio p.value
    ##   <chr>       <dbl>  <dbl> <dbl>    <dbl>    <dbl>   <dbl>   <dbl>
    ## 1 T - R      48301. 13339.  5.30   14594.   82009.    3.62  0.0137

# Raw means

``` r
# Overall termination method means
stand_raw_termination <- stand_main_dat |>
  group_by(termination_method) |>
  summarise(
    n = n(),
    mean = mean(stand_mean),
    SE = sd(stand_mean) / sqrt(n()),
    .groups = "drop"
  )

stand_raw_termination
```

    ## # A tibble: 2 × 4
    ##   termination_method     n    mean     SE
    ##   <fct>              <int>   <dbl>  <dbl>
    ## 1 R                     12 553733. 13421.
    ## 2 T                     12 602034.  8917.

``` r
# Overall site-year means
stand_raw_site_year <- stand_main_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(stand_mean),
    SE = sd(stand_mean) / sqrt(n()),
    .groups = "drop"
  )

stand_raw_site_year
```

    ## # A tibble: 3 × 4
    ##   site_year     n    mean     SE
    ##   <fct>     <int>   <dbl>  <dbl>
    ## 1 O2E_2024      8 590688. 15889.
    ## 2 O2W_2024      8 598480. 12780.
    ## 3 V_2023        8 544483. 14239.

``` r
# Termination method means within site-years
stand_raw_interaction <- stand_main_dat |>
  group_by(site_year, termination_method) |>
  summarise(
    n = n(),
    mean = mean(stand_mean),
    SE = sd(stand_mean) / sqrt(n()),
    .groups = "drop"
  )

stand_raw_interaction
```

    ## # A tibble: 6 × 5
    ##   site_year termination_method     n    mean     SE
    ##   <fct>     <fct>              <int>   <dbl>  <dbl>
    ## 1 O2E_2024  R                      4 567038. 15706.
    ## 2 O2E_2024  T                      4 614337. 23635.
    ## 3 O2W_2024  R                      4 586724. 24165.
    ## 4 O2W_2024  T                      4 610236.  9280.
    ## 5 V_2023    R                      4 507437.  3788.
    ## 6 V_2023    T                      4 581529.  4101.

# Compact letter displays

``` r
# Overall termination method
stand_cld_termination <- multcomp::cld(
  emm_stand_termination,
  adjust = "none",
  Letters = letters,
  decreasing = TRUE
) |>
  as_tibble() |>
  mutate(.group = str_trim(.group))

stand_cld_termination
```

    ## # A tibble: 2 × 7
    ##   termination_method  emmean    SE    df lower.CL upper.CL .group
    ##   <fct>                <dbl> <dbl> <dbl>    <dbl>    <dbl> <chr> 
    ## 1 T                  602034. 9148.  18.0  582814.  621254. a     
    ## 2 R                  553733. 9148.  18.0  534513.  572953. b

``` r
# Overall site-year
stand_cld_site_year <- multcomp::cld(
  emm_stand_site_year,
  adjust = "none",
  Letters = letters,
  decreasing = TRUE
) |>
  as_tibble() |>
  mutate(.group = str_trim(.group))

stand_cld_site_year
```

    ## # A tibble: 3 × 7
    ##   site_year  emmean     SE    df lower.CL upper.CL .group
    ##   <fct>       <dbl>  <dbl> <dbl>    <dbl>    <dbl> <chr> 
    ## 1 O2W_2024  598480. 11205.  18.0  574940.  622020. a     
    ## 2 O2E_2024  590688. 11205.  18.0  567148.  614228. a     
    ## 3 V_2023    544483. 11205.  18.0  520943.  568023. b

# Compare raw and model-based means

``` r
# Overall termination method
stand_compare_termination <- stand_raw_termination |>
  rename(
    raw_mean = mean,
    raw_SE = SE
  ) |>
  left_join(
    stand_cld_termination |>
      select(
        termination_method,
        emmean,
        SE,
        .group
      ) |>
      rename(
        model_mean = emmean,
        model_SE = SE,
        CLD = .group
      ),
    by = "termination_method"
  )

stand_compare_termination
```

    ## # A tibble: 2 × 7
    ##   termination_method     n raw_mean raw_SE model_mean model_SE CLD  
    ##   <fct>              <int>    <dbl>  <dbl>      <dbl>    <dbl> <chr>
    ## 1 R                     12  553733. 13421.    553733.    9148. b    
    ## 2 T                     12  602034.  8917.    602034.    9148. a

``` r
# Overall site-year
stand_compare_site_year <- stand_raw_site_year |>
  rename(
    raw_mean = mean,
    raw_SE = SE
  ) |>
  left_join(
    stand_cld_site_year |>
      select(
        site_year,
        emmean,
        SE,
        .group
      ) |>
      rename(
        model_mean = emmean,
        model_SE = SE,
        CLD = .group
      ),
    by = "site_year"
  )

stand_compare_site_year
```

    ## # A tibble: 3 × 7
    ##   site_year     n raw_mean raw_SE model_mean model_SE CLD  
    ##   <fct>     <int>    <dbl>  <dbl>      <dbl>    <dbl> <chr>
    ## 1 O2E_2024      8  590688. 15889.    590688.   11205. a    
    ## 2 O2W_2024      8  598480. 12780.    598480.   11205. a    
    ## 3 V_2023        8  544483. 14239.    544483.   11205. b

``` r
# Termination method within site-years
stand_compare_interaction <- stand_raw_interaction |>
  rename(
    raw_mean = mean,
    raw_SE = SE
  ) |>
  left_join(
    as_tibble(emm_stand_interaction) |>
      select(
        site_year,
        termination_method,
        emmean,
        SE
      ) |>
      rename(
        model_mean = emmean,
        model_SE = SE
      ),
    by = c("site_year", "termination_method")
  )

stand_compare_interaction
```

    ## # A tibble: 6 × 7
    ##   site_year termination_method     n raw_mean raw_SE model_mean model_SE
    ##   <fct>     <fct>              <int>    <dbl>  <dbl>      <dbl>    <dbl>
    ## 1 O2E_2024  R                      4  567038. 15706.    567038.   15846.
    ## 2 O2E_2024  T                      4  614337. 23635.    614337.   15846.
    ## 3 O2W_2024  R                      4  586724. 24165.    586724.   15846.
    ## 4 O2W_2024  T                      4  610236.  9280.    610236.   15846.
    ## 5 V_2023    R                      4  507437.  3788.    507437.   15846.
    ## 6 V_2023    T                      4  581529.  4101.    581529.   15846.

# Figure

Bars show observed arithmetic means ± descriptive SE calculated across
the 12 main plots per termination method, pooled across site-years.
Lowercase letters summarize unadjusted model-based pairwise comparisons
at alpha = 0.05. Mean separation is provisional pending statistical
consultation.

``` r
stand_fig <- ggplot(
  stand_compare_termination,
  aes(
    x = termination_method,
    y = raw_mean,
    fill = termination_method
  )
) +
  geom_col() +
  geom_errorbar(
    aes(
      ymin = raw_mean - raw_SE,
      ymax = raw_mean + raw_SE
    ),
    width = 0.2
  ) +
  geom_text(
    aes(
      label = CLD,
      y = raw_mean + raw_SE + 20000
    ),
    size = 5
  ) +
  scale_fill_manual(
    values = termination_colors,
    guide = "none"
  ) +
  scale_x_discrete(labels = termination_labels) +
  scale_y_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Cereal rye termination method",
    y = expression("Soybean establishment (plants ha"^{-1}*")")
  )

stand_fig
```

![](stand_establishment_analysis_files/figure-gfm/establishment-figure-1.png)<!-- -->

``` r
ggsave(
  filename = here("working", "soybean_establishment.png"),
  plot = stand_fig,
  width = 7,
  height = 5,
  dpi = 300,
  bg = "white"
)
```

# Export results

``` r
# Model information
stand_model_info <- tibble(
  model = paste(deparse(formula(stand_model)), collapse = " "),
  observations = nobs(stand_model),
  singular = lme4::isSingular(stand_model)
)

# Model fit
stand_fit <- tibble(
  marginal_R2 = stand_r2$R2_marginal,
  conditional_R2 = stand_r2$R2_conditional
)

# Diagnostic summary
stand_diagnostics <- tibble(
  diagnostic = c("Normality", "Heteroscedasticity", "Outliers"),
  result = c(
    paste(capture.output(print(check_normality(stand_model))),
          collapse = " "),
    paste(capture.output(print(check_heteroscedasticity(stand_model))),
          collapse = " "),
    paste(capture.output(print(check_outliers(stand_model))),
          collapse = " ")
  )
)

# Export workbook
writexl::write_xlsx(
  list(
    "Model information" = stand_model_info,
    "Diagnostics" = stand_diagnostics,
    "Variance components" = stand_variance,
    "Model fit" = stand_fit,
    "ANOVA" = stand_anova,
    "Joint tests" = stand_joint,
    "Termination means" = stand_compare_termination,
    "Site-year means" = stand_compare_site_year,
    "Interaction means" = stand_compare_interaction,
    "Termination comparisons" = stand_termination_pairs,
    "Site-year comparisons" = stand_site_year_pairs,
    "Paired differences" = stand_paired_summary,
    "Paired contrast" = stand_paired_contrast
  ),
  path = here("working", "soybean_establishment_results.xlsx")
)
```
