Soybean biomass analysis
================

- [Setup](#setup)
- [Research question and experimental
  design](#research-question-and-experimental-design)
- [Import data](#import-data)
- [Prepare data](#prepare-data)
- [Verify experimental design](#verify-experimental-design)
- [Fit model](#fit-model)
- [Model information](#model-information)
- [Model diagnostics](#model-diagnostics)
  - [Investigate residual variance](#investigate-residual-variance)
- [Variance components and model
  fit](#variance-components-and-model-fit)
- [Fixed-effect tests](#fixed-effect-tests)
- [Estimated marginal means and treatment
  comparisons](#estimated-marginal-means-and-treatment-comparisons)
- [Raw means](#raw-means)
- [Compact letter displays](#compact-letter-displays)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Figure](#figure)
- [Export results](#export-results)

# Setup

``` r
# Packages
library(tidyverse)
library(here)
library(conflicted)
library(WrensBookshelf)
library(lmerTest)
library(performance)
library(emmeans)
library(multcomp)
library(multcompView)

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

# Research question and experimental design

Does soybean biomass differ among the five weed-management treatments,
among site-years, or in the treatment response across site-years?

The split-plot randomized complete block design includes three
site-years, four blocks per site-year, and two termination methods per
block. Each main plot contains two tilled or three rolled treatment
subplots. Biomass subsamples were averaged to one observation per
subplot (60 observations).

The provisional model retains the treatment-by-site-year interaction and
both design-based random intercepts, regardless of the estimated
variance components.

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
    site_year = factor(site_year)
  ) |>
  rename(weed_management = treatment)

glimpse(bio_dat)
```

    ## Rows: 60
    ## Columns: 7
    ## $ bean_biomass_kg_ha <dbl> 4474.8, 5349.2, 4357.8, 4153.5, 4605.7, 4162.1, 465…
    ## $ weed_management    <fct> TIM, TIC, RIM, RNO, RIC, RIC, RNO, RIM, TIC, TIM, T…
    ## $ site_year          <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V_2023, V_2…
    ## $ block              <fct> 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 4, …
    ## $ plot               <int> 101, 102, 103, 104, 105, 201, 202, 203, 204, 205, 3…
    ## $ id                 <chr> "V_2023_B1_P101", "V_2023_B1_P102", "V_2023_B1_P103…
    ## $ termination_method <fct> T, T, R, R, R, R, R, R, T, T, T, T, R, R, R, R, R, …

``` r
levels(bio_dat$weed_management)
```

    ## [1] "RNO" "RIM" "RIC" "TIM" "TIC"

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

# Fit model

``` r
bio_model <- lmerTest::lmer(
  bean_biomass_kg_ha ~ weed_management * site_year +
    (1 | site_year:block) +
    (1 | site_year:block:termination_method),
  data = bio_dat,
  REML = TRUE
)

summary(bio_model)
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

# Model information

Update the model metadata below if the statistical approach changes
after consultation.

``` r
bio_model_info <- tibble(
  response = "Soybean biomass",
  units = "kg/ha",
  approach = "B",
  model_type = "Linear mixed-effects model",
  distribution = "Gaussian",
  transformation = "None",
  estimation = "REML",
  formula = paste(deparse(formula(bio_model)), collapse = " "),
  observations = nobs(bio_model),
  site_years = n_distinct(bio_dat$site_year),
  blocks = n_distinct(bio_dat$site_year, bio_dat$block),
  main_plots = n_distinct(
    bio_dat$site_year,
    bio_dat$block,
    bio_dat$termination_method
  ),
  df_method = "Satterthwaite",
  status = "Provisional - pending statistical consultation"
)

bio_model_info
```

    ## # A tibble: 1 × 14
    ##   response      units approach model_type distribution transformation estimation
    ##   <chr>         <chr> <chr>    <chr>      <chr>        <chr>          <chr>     
    ## 1 Soybean biom… kg/ha B        Linear mi… Gaussian     None           REML      
    ## # ℹ 7 more variables: formula <chr>, observations <int>, site_years <int>,
    ## #   blocks <int>, main_plots <int>, df_method <chr>, status <chr>

# Model diagnostics

The residual normality test and Q-Q plot assess the residual
distribution. The heteroscedasticity test and residual plots assess
whether a common residual variance is reasonable.

``` r
# Residuals versus fitted values
plot(bio_model)
```

![](soybean_biomass_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
bio_singularity <- isSingular(bio_model)

# Using the performance package
check_model(bio_model, check = "homogeneity")
```

![](soybean_biomass_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
check_model(bio_model, check = "qq")
```

![](soybean_biomass_analysis_files/figure-gfm/model-diagnostics-3.png)<!-- -->

``` r
bio_convergence <- check_convergence(bio_model)

bio_normality <- check_normality(bio_model)

bio_heteroscedasticity <- check_heteroscedasticity(bio_model)

bio_outliers <- check_outliers(bio_model)

bio_diagnostics <- tibble(
  converged = as.logical(bio_convergence),
  gradient = attr(bio_convergence, "gradient"),
  singular = bio_singularity,
  normality_p = as.numeric(bio_normality),
  heteroscedasticity_p = as.numeric(bio_heteroscedasticity),
  outliers = sum(bio_outliers)
)

bio_diagnostics
```

    ## # A tibble: 1 × 6
    ##   converged gradient singular normality_p heteroscedasticity_p outliers
    ##   <lgl>        <dbl> <lgl>          <dbl>                <dbl>    <int>
    ## 1 TRUE      0.000214 FALSE          0.246                    0        0

## Investigate residual variance

The heteroscedasticity test flagged nonconstant residual variance.
Examine residual spread by site-year and weed management before deciding
whether a different variance structure is warranted.

``` r
bio_resid <- bio_dat |>
  mutate(residuals = residuals(bio_model))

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

The variance percentages describe the random-intercept and residual
variance only; they exclude fixed-effect variance. Marginal and
conditional R-squared describe the contribution of fixed effects and of
fixed plus random effects, respectively.

``` r
# Variance components
bio_var <- as.data.frame(VarCorr(bio_model)) |>
  mutate(variance_pct = vcov / sum(vcov) * 100)

bio_var
```

    ##                                  grp        var1 var2            vcov
    ## 1 site_year:block:termination_method (Intercept) <NA> 212015.29140310
    ## 2                    site_year:block (Intercept) <NA>      0.01478834
    ## 3                           Residual        <NA> <NA> 323488.36194902
    ##         sdcor    variance_pct
    ## 1 460.4511824 39.591753337437
    ## 2   0.1216073  0.000002761575
    ## 3 568.7603730 60.408243900987

``` r
# Marginal and conditional R-squared
bio_r2 <- r2_nakagawa(bio_model)

bio_fit <- tibble(
  marginal_r2 = bio_r2$R2_marginal,
  conditional_r2 = bio_r2$R2_conditional
)

bio_fit
```

    ## # A tibble: 1 × 2
    ##   marginal_r2 conditional_r2
    ##         <dbl>          <dbl>
    ## 1       0.849          0.909

# Fixed-effect tests

``` r
bio_anova <- anova(
  bio_model,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  rownames_to_column(var = "effect")

bio_anova
```

    ##                      effect   Sum Sq    Mean Sq NumDF    DenDF   F value
    ## 1           weed_management  6371248  1592811.9     4 33.42882  4.923862
    ## 2                 site_year 58352328 29176163.9     2 17.48405 90.192314
    ## 3 weed_management:site_year  2906846   363355.7     8 33.42882  1.123242
    ##               Pr(>F)
    ## 1 0.0031236814165009
    ## 2 0.0000000006140763
    ## 3 0.3733573323213545

# Estimated marginal means and treatment comparisons

Overall marginal means weight site-years or treatments equally.
Within-site-year comparisons are retained for discussion regardless of
interaction significance; they are exploratory when the interaction is
not significant.

``` r
# Estimated marginal means
bio_means <- emmeans(
  bio_model,
  ~ weed_management,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
bio_means_site <- emmeans(
  bio_model,
  ~ site_year,
  weights = "equal"
)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
bio_means_interaction <- emmeans(
  bio_model,
  ~ weed_management | site_year
)

bio_means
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
bio_means_site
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
bio_means_interaction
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
# Pairwise comparisons (Fisher's LSD approach)
bio_pairs <- pairs(bio_means, adjust = "none")
bio_pairs_site <- pairs(bio_means_site, adjust = "none")
bio_pairs_interaction <- pairs(bio_means_interaction, adjust = "none")

bio_pairs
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
bio_pairs_site
```

    ##  contrast            estimate  SE   df t.ratio p.value
    ##  O2E_2024 - O2W_2024      198 296 17.5   0.670  0.5118
    ##  O2E_2024 - V_2023       3535 296 17.5  11.952  <.0001
    ##  O2W_2024 - V_2023       3337 296 17.5  11.282  <.0001
    ## 
    ## Results are averaged over the levels of: weed_management 
    ## Degrees-of-freedom method: satterthwaite

``` r
bio_pairs_interaction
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
# Tilled versus rolled contrast
# Treatment order: RNO, RIM, RIC, TIM, TIC
system_weights <- c(-1/3, -1/3, -1/3, 1/2, 1/2)

bio_system_contrast <- contrast(
  bio_means,
  method = list("Tilled - Rolled" = system_weights),
  adjust = "none"
)

summary(bio_system_contrast, infer = c(TRUE, TRUE))
```

    ##  contrast        estimate  SE   df lower.CL upper.CL t.ratio p.value
    ##  Tilled - Rolled      985 240 18.6      481     1489   4.095  0.0006
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

``` r
# Within-system contrasts
bio_within_contrasts <- contrast(
  bio_means,
  method = list(
    "TIC - TIM" = c(0, 0, 0, -1, 1),
    "RIM - RNO" = c(-1, 1, 0, 0, 0),
    "RIC - RNO" = c(-1, 0, 1, 0, 0)
  ),
  adjust = "none"
)

summary(bio_within_contrasts, infer = c(TRUE, TRUE))
```

    ##  contrast  estimate  SE   df lower.CL upper.CL t.ratio p.value
    ##  TIC - TIM    213.3 232 27.4     -263      689   0.919  0.3663
    ##  RIM - RNO   -295.5 232 27.4     -772      181  -1.273  0.2138
    ##  RIC - RNO    -11.1 232 27.4     -487      465  -0.048  0.9623
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95

# Raw means

``` r
# Raw means by weed management
bio_raw <- bio_dat |>
  group_by(weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_biomass_kg_ha),
    sd = sd(bean_biomass_kg_ha),
    se = sd / sqrt(n)
  )

# Raw means by site-year
bio_raw_site <- bio_dat |>
  group_by(site_year) |>
  summarise(
    n = n(),
    mean = mean(bean_biomass_kg_ha),
    sd = sd(bean_biomass_kg_ha),
    se = sd / sqrt(n)
  )

# Raw means by weed management and site-year
bio_raw_interaction <- bio_dat |>
  group_by(site_year, weed_management) |>
  summarise(
    n = n(),
    mean = mean(bean_biomass_kg_ha),
    sd = sd(bean_biomass_kg_ha),
    se = sd / sqrt(n),
    .groups = "drop"
  )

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
bio_raw_site
```

    ## # A tibble: 3 × 5
    ##   site_year     n  mean    sd    se
    ##   <fct>     <int> <dbl> <dbl> <dbl>
    ## 1 O2E_2024     20 8567.  657.  147.
    ## 2 O2W_2024     20 8369. 1103.  247.
    ## 3 V_2023       20 5032.  831.  186.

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

# Compact letter displays

Letters are based on unadjusted pairwise comparisons at alpha = 0.05.
Shared letters do not establish equivalence. Letters within each
site-year are interpreted separately.

``` r
# Overall weed management
bio_cld <- multcomp::cld(
  bio_means,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

# Overall site-year
bio_cld_site <- multcomp::cld(
  bio_means_site,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

# Weed management within each site-year
bio_cld_interaction <- multcomp::cld(
  bio_means_interaction,
  adjust = "none",
  Letters = letters,
  reversed = TRUE
)

bio_cld
```

    ##  weed_management emmean  SE   df lower.CL upper.CL .group
    ##  TIC               8020 211 36.3     7592     8448  a    
    ##  TIM               7807 211 36.3     7379     8235  a    
    ##  RNO               7031 211 36.3     6603     7460   b   
    ##  RIC               7020 211 36.3     6592     7448   b   
    ##  RIM               6736 211 36.3     6307     7164   b   
    ## 
    ## Results are averaged over the levels of: site_year 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
bio_cld_site
```

    ##  site_year emmean  SE   df lower.CL upper.CL .group
    ##  O2E_2024    8567 209 17.5     8127     9007  a    
    ##  O2W_2024    8369 209 17.5     7929     8809  a    
    ##  V_2023      5032 209 17.5     4592     5473   b   
    ## 
    ## Results are averaged over the levels of: weed_management 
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
    ##  weed_management emmean  SE   df lower.CL upper.CL .group
    ##  TIM               9086 366 36.3     8345     9828  a    
    ##  TIC               8878 366 36.3     8137     9620  a    
    ##  RNO               8570 366 36.3     7828     9312  a    
    ##  RIC               8239 366 36.3     7498     8981  a    
    ##  RIM               8061 366 36.3     7319     8803  a    
    ## 
    ## site_year = O2W_2024:
    ##  weed_management emmean  SE   df lower.CL upper.CL .group
    ##  TIC               9545 366 36.3     8803    10287  a    
    ##  TIM               9262 366 36.3     8520    10003  a    
    ##  RNO               7792 366 36.3     7050     8534   b   
    ##  RIC               7653 366 36.3     6911     8395   b   
    ##  RIM               7594 366 36.3     6852     8335   b   
    ## 
    ## site_year = V_2023:
    ##  weed_management emmean  SE   df lower.CL upper.CL .group
    ##  TIC               5637 366 36.3     4895     6379  a    
    ##  RIC               5168 366 36.3     4426     5909  ab   
    ##  TIM               5073 366 36.3     4331     5814  ab   
    ##  RNO               4732 366 36.3     3990     5473  ab   
    ##  RIM               4552 366 36.3     3811     5294   b   
    ## 
    ## Degrees-of-freedom method: satterthwaite 
    ## Confidence level used: 0.95 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

# Compare raw and model-based means

``` r
# Overall weed management
bio_management <- bio_raw |>
  left_join(
    as.data.frame(bio_cld),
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

# Overall site-year
bio_site_year <- bio_raw_site |>
  left_join(
    as.data.frame(bio_cld_site),
    by = "site_year"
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

# Weed management within site-year
bio_interaction <- bio_raw_interaction |>
  left_join(
    as.data.frame(bio_cld_interaction),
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

bio_management
```

    ## # A tibble: 5 × 11
    ##   weed_management     n raw_mean raw_sd raw_se model_mean model_se    df
    ##   <fct>           <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>
    ## 1 RNO                12    7031.  1870.   540.      7031.     211.  36.3
    ## 2 RIM                12    6736.  1667.   481.      6736.     211.  36.3
    ## 3 RIC                12    7020.  1623.   468.      7020.     211.  36.3
    ## 4 TIM                12    7807.  2145.   619.      7807.     211.  36.3
    ## 5 TIC                12    8020.  1877.   542.      8020.     211.  36.3
    ## # ℹ 3 more variables: lower_ci <dbl>, upper_ci <dbl>, cld <chr>

``` r
bio_site_year
```

    ## # A tibble: 3 × 11
    ##   site_year     n raw_mean raw_sd raw_se model_mean model_se    df lower_ci
    ##   <fct>     <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl> <dbl>    <dbl>
    ## 1 O2E_2024     20    8567.   657.   147.      8567.     209.  17.5    8127.
    ## 2 O2W_2024     20    8369.  1103.   247.      8369.     209.  17.5    7929.
    ## 3 V_2023       20    5032.   831.   186.      5032.     209.  17.5    4592.
    ## # ℹ 2 more variables: upper_ci <dbl>, cld <chr>

``` r
bio_interaction
```

    ## # A tibble: 15 × 12
    ##    site_year weed_management     n raw_mean raw_sd raw_se model_mean model_se
    ##    <fct>     <fct>           <int>    <dbl>  <dbl>  <dbl>      <dbl>    <dbl>
    ##  1 O2E_2024  RNO                 4    8570.   693.  347.       8570.     366.
    ##  2 O2E_2024  RIM                 4    8061.   446.  223.       8061.     366.
    ##  3 O2E_2024  RIC                 4    8239.   940.  470.       8239.     366.
    ##  4 O2E_2024  TIM                 4    9086.   429.  214.       9087.     366.
    ##  5 O2E_2024  TIC                 4    8878.   120.   60.1      8878.     366.
    ##  6 O2W_2024  RNO                 4    7792.  1047.  524.       7792.     366.
    ##  7 O2W_2024  RIM                 4    7594.   426.  213.       7594.     366.
    ##  8 O2W_2024  RIC                 4    7653.   751.  375.       7653.     366.
    ##  9 O2W_2024  TIM                 4    9262.   754.  377.       9262.     366.
    ## 10 O2W_2024  TIC                 4    9545.   682.  341.       9545.     366.
    ## 11 V_2023    RNO                 4    4732.   510.  255.       4732.     366.
    ## 12 V_2023    RIM                 4    4552.   354.  177.       4552.     366.
    ## 13 V_2023    RIC                 4    5168.  1056.  528.       5168.     366.
    ## 14 V_2023    TIM                 4    5073.  1072.  536.       5073.     366.
    ## 15 V_2023    TIC                 4    5637.   883.  441.       5637.     366.
    ## # ℹ 4 more variables: df <dbl>, lower_ci <dbl>, upper_ci <dbl>, cld <chr>

# Figure

Bars show raw means ± SE; letters come from the mixed-model comparisons.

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
  labs(x = "Weed management", y = "Soybean biomass (kg/ha)")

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

``` r
writexl::write_xlsx(
  list(
    "Model information" = bio_model_info,
    "Diagnostics" = bio_diagnostics,
    "Variance components" = bio_var,
    "ANOVA" = bio_anova,
    "Model fit" = bio_fit,
    "Management means" = bio_management,
    "Site-year means" = bio_site_year,
    "Interaction means" = bio_interaction,
    "Management comparisons" = as.data.frame(bio_pairs),
    "Site-year comparisons" = as.data.frame(bio_pairs_site),
    "Interaction comparisons" = as.data.frame(bio_pairs_interaction),
    "System contrast" = as.data.frame(
      summary(bio_system_contrast, infer = c(TRUE, TRUE))
    ),
    "Within-system contrasts" = as.data.frame(
      summary(bio_within_contrasts, infer = c(TRUE, TRUE))
    )
  ),
  path = here("working", "soybean_biomass_results.xlsx")
)
```
