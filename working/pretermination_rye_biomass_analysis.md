Pre-termination cereal rye biomass analysis
================

- [Research question and sampling
  design](#research-question-and-sampling-design)
- [Setup](#setup)
- [Import data](#import-data)
- [Prepare data](#prepare-data)
- [Verify sampling design](#verify-sampling-design)
- [Fit models](#fit-models)
- [Model diagnostics](#model-diagnostics)
  - [Investigate residual variance](#investigate-residual-variance)
- [Model fit](#model-fit)
- [Fixed-effect tests](#fixed-effect-tests)
- [Estimated marginal means](#estimated-marginal-means)
- [Pairwise comparisons](#pairwise-comparisons)
- [Compact letter displays](#compact-letter-displays)
- [Raw means](#raw-means)
- [Compare raw and model-based
  means](#compare-raw-and-model-based-means)
- [Export results](#export-results)
- [Interpretation notes](#interpretation-notes)

# Research question and sampling design

Did cereal rye biomass prior to tillage and prior to roller-crimping
differ among site-years?

Cereal rye biomass was sampled from one 0.5 m² quadrat per block at each
of two sampling events, immediately before tillage and before
roller-crimping.

Each sampling event consisted of 12 observations, with four blocks per
site-year across three site-years.

Separate linear models are used to evaluate site-year differences within
each sampling event. Because sampling occurred on different dates,
differences between sampling events are not interpreted as effects of
termination method.

# Setup

``` r
# Packages
library(tidyverse)
library(here)
library(conflicted)
library(WrensBookshelf)
library(performance)
library(multcomp)
library(multcompView)
library(emmeans)

# Function preferences
conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::select)

# Sampling event levels
event_levels <- c("pre-tillage", "pre-rolling")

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
rye_raw <- read_csv(
  here("data", "raw", "pretermination_rye_biomass.csv"),
  show_col_types = FALSE
)

glimpse(rye_raw)
```

    ## Rows: 24
    ## Columns: 10
    ## $ site_year                <chr> "V_2023", "V_2023", "V_2023", "V_2023", "V_20…
    ## $ block                    <dbl> 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, …
    ## $ location                 <chr> "V", "V", "V", "V", "V", "V", "V", "V", "O2W"…
    ## $ year                     <dbl> 2023, 2023, 2023, 2023, 2023, 2023, 2023, 202…
    ## $ sampling_date            <chr> "5/15/23", "5/15/23", "5/15/23", "5/15/23", "…
    ## $ event                    <chr> "pre-tillage", "pre-tillage", "pre-tillage", …
    ## $ cereal_rye_variety       <chr> "Aroostook", "Aroostook", "Aroostook", "Aroos…
    ## $ sampling_area_m2         <dbl> 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, …
    ## $ cereal_rye_biomass_g     <dbl> 318.25, 291.20, 319.68, 323.05, 506.20, 442.3…
    ## $ cereal_rye_biomass_kg_ha <dbl> 6365.0, 5824.0, 6393.6, 6461.0, 10124.0, 8846…

# Prepare data

``` r
rye_dat <- rye_raw |>
  select(
    site_year,
    block,
    sampling_date,
    event,
    cereal_rye_variety,
    sampling_area_m2,
    cereal_rye_biomass_g
  ) |>
  mutate(
    site_year = factor(site_year),
    block = factor(block),
    event = factor(event, levels = event_levels),
    sampling_date = lubridate::mdy(sampling_date),
    biomass_kg_ha = cereal_rye_biomass_g /
      sampling_area_m2 * 10
  )

glimpse(rye_dat)
```

    ## Rows: 24
    ## Columns: 8
    ## $ site_year            <fct> V_2023, V_2023, V_2023, V_2023, V_2023, V_2023, V…
    ## $ block                <fct> 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1…
    ## $ sampling_date        <date> 2023-05-15, 2023-05-15, 2023-05-15, 2023-05-15, …
    ## $ event                <fct> pre-tillage, pre-tillage, pre-tillage, pre-tillag…
    ## $ cereal_rye_variety   <chr> "Aroostook", "Aroostook", "Aroostook", "Aroostook…
    ## $ sampling_area_m2     <dbl> 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5,…
    ## $ cereal_rye_biomass_g <dbl> 318.25, 291.20, 319.68, 323.05, 506.20, 442.34, 5…
    ## $ biomass_kg_ha        <dbl> 6365.0, 5824.0, 6393.6, 6461.0, 10124.0, 8846.8, …

# Verify sampling design

``` r
# Verify replication within sampling events
rye_dat |>
  count(site_year, event)
```

    ## # A tibble: 6 × 3
    ##   site_year event           n
    ##   <fct>     <fct>       <int>
    ## 1 O2E_2024  pre-tillage     4
    ## 2 O2E_2024  pre-rolling     4
    ## 3 O2W_2024  pre-tillage     4
    ## 4 O2W_2024  pre-rolling     4
    ## 5 V_2023    pre-tillage     4
    ## 6 V_2023    pre-rolling     4

``` r
# Verify block-level observations
rye_dat |>
  count(site_year, block, event)
```

    ## # A tibble: 24 × 4
    ##    site_year block event           n
    ##    <fct>     <fct> <fct>       <int>
    ##  1 O2E_2024  1     pre-tillage     1
    ##  2 O2E_2024  1     pre-rolling     1
    ##  3 O2E_2024  2     pre-tillage     1
    ##  4 O2E_2024  2     pre-rolling     1
    ##  5 O2E_2024  3     pre-tillage     1
    ##  6 O2E_2024  3     pre-rolling     1
    ##  7 O2E_2024  4     pre-tillage     1
    ##  8 O2E_2024  4     pre-rolling     1
    ##  9 O2W_2024  1     pre-tillage     1
    ## 10 O2W_2024  1     pre-rolling     1
    ## # ℹ 14 more rows

``` r
# Verify sampling dates and rye varieties
rye_dat |>
  distinct(site_year, event, sampling_date, cereal_rye_variety)
```

    ## # A tibble: 6 × 4
    ##   site_year event       sampling_date cereal_rye_variety
    ##   <fct>     <fct>       <date>        <chr>             
    ## 1 V_2023    pre-tillage 2023-05-15    Aroostook         
    ## 2 V_2023    pre-rolling 2023-05-31    Aroostook         
    ## 3 O2W_2024  pre-tillage 2024-04-29    Aroostook         
    ## 4 O2W_2024  pre-rolling 2024-05-21    Aroostook         
    ## 5 O2E_2024  pre-tillage 2024-04-29    ND Gardner        
    ## 6 O2E_2024  pre-rolling 2024-05-21    ND Gardner

``` r
# Check missing values
colSums(is.na(rye_dat))
```

    ##            site_year                block        sampling_date 
    ##                    0                    0                    0 
    ##                event   cereal_rye_variety     sampling_area_m2 
    ##                    0                    0                    0 
    ## cereal_rye_biomass_g        biomass_kg_ha 
    ##                    0                    0

``` r
# Verify quadrat sampling area
unique(rye_dat$sampling_area_m2)
```

    ## [1] 0.5

``` r
# Check biomass range
summary(rye_dat$biomass_kg_ha)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    3550    5032    6379    6737    8062   11397

# Fit models

Separate linear models were fitted for pre-tillage and pre-rolling
cereal rye biomass, with site-year as a fixed effect. Because each model
contains one observation per block within each site-year, block-level
variation is represented by the residual variance.

``` r
# Separate sampling events
rye_tillage_dat <- rye_dat |>
  filter(event == "pre-tillage")

rye_rolling_dat <- rye_dat |>
  filter(event == "pre-rolling")

# Pre-tillage model
rye_tillage_model <- lm(
  biomass_kg_ha ~ site_year,
  data = rye_tillage_dat
)

# Pre-rolling model
rye_rolling_model <- lm(
  biomass_kg_ha ~ site_year,
  data = rye_rolling_dat
)

summary(rye_tillage_model)
```

    ## 
    ## Call:
    ## lm(formula = biomass_kg_ha ~ site_year, data = rye_tillage_dat)
    ## 
    ## Residuals:
    ##    Min     1Q Median     3Q    Max 
    ## -552.1 -415.8 -106.7  149.6  970.7 
    ## 
    ## Coefficients:
    ##                   Estimate Std. Error t value     Pr(>|t|)    
    ## (Intercept)         5214.4      287.8  18.119 0.0000000217 ***
    ## site_yearO2W_2024  -1112.7      407.0  -2.734       0.0231 *  
    ## site_yearV_2023     1046.5      407.0   2.571       0.0301 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 575.6 on 9 degrees of freedom
    ## Multiple R-squared:  0.7578, Adjusted R-squared:  0.7039 
    ## F-statistic: 14.08 on 2 and 9 DF,  p-value: 0.001695

``` r
summary(rye_rolling_model)
```

    ## 
    ## Call:
    ## lm(formula = biomass_kg_ha ~ site_year, data = rye_rolling_dat)
    ## 
    ## Residuals:
    ##     Min      1Q  Median      3Q     Max 
    ## -1520.5  -806.0  -202.9   957.8  1592.7 
    ## 
    ## Coefficients:
    ##                   Estimate Std. Error t value    Pr(>|t|)    
    ## (Intercept)         8529.1      622.7  13.698 0.000000248 ***
    ## site_yearO2W_2024  -2097.3      880.6  -2.382      0.0411 *  
    ## site_yearV_2023     1356.7      880.6   1.541      0.1578    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 1245 on 9 degrees of freedom
    ## Multiple R-squared:  0.6345, Adjusted R-squared:  0.5532 
    ## F-statistic:  7.81 on 2 and 9 DF,  p-value: 0.0108

# Model diagnostics

``` r
# Pre-tillage diagnostics
plot(rye_tillage_model, which = 1)
```

![](pretermination_rye_biomass_analysis_files/figure-gfm/model-diagnostics-1.png)<!-- -->

``` r
plot(rye_tillage_model, which = 2)
```

![](pretermination_rye_biomass_analysis_files/figure-gfm/model-diagnostics-2.png)<!-- -->

``` r
check_normality(rye_tillage_model)
```

    ## OK: residuals appear as normally distributed (p = 0.051).

``` r
check_heteroscedasticity(rye_tillage_model)
```

    ## OK: Error variance appears to be homoscedastic (p = 0.284).

``` r
check_outliers(rye_tillage_model)
```

    ## OK: No outliers detected.
    ## - Based on the following method and threshold: cook (0.5).
    ## - For variable: (Whole model)

``` r
# Pre-rolling diagnostics
plot(rye_rolling_model, which = 1)
```

![](pretermination_rye_biomass_analysis_files/figure-gfm/model-diagnostics-3.png)<!-- -->

``` r
plot(rye_rolling_model, which = 2)
```

![](pretermination_rye_biomass_analysis_files/figure-gfm/model-diagnostics-4.png)<!-- -->

``` r
check_normality(rye_rolling_model)
```

    ## OK: residuals appear as normally distributed (p = 0.209).

``` r
check_heteroscedasticity(rye_rolling_model)
```

    ## OK: Error variance appears to be homoscedastic (p = 0.793).

``` r
check_outliers(rye_rolling_model)
```

    ## OK: No outliers detected.
    ## - Based on the following method and threshold: cook (0.5).
    ## - For variable: (Whole model)

## Investigate residual variance

``` r
# Pre-tillage residual SD by site-year
rye_tillage_dat |>
  mutate(residual = residuals(rye_tillage_model)) |>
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
    ## 1 O2E_2024      4        680.
    ## 2 O2W_2024      4        667.
    ## 3 V_2023        4        294.

``` r
# Pre-rolling residual SD by site-year
rye_rolling_dat |>
  mutate(residual = residuals(rye_rolling_model)) |>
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
    ## 1 O2E_2024      4       1270.
    ## 2 O2W_2024      4       1316.
    ## 3 V_2023        4       1144.

# Model fit

``` r
rye_fit <- tibble(
  event = event_levels,
  n = c(
    nobs(rye_tillage_model),
    nobs(rye_rolling_model)
  ),
  R2 = c(
    summary(rye_tillage_model)$r.squared,
    summary(rye_rolling_model)$r.squared
  ),
  adjusted_R2 = c(
    summary(rye_tillage_model)$adj.r.squared,
    summary(rye_rolling_model)$adj.r.squared
  ),
  residual_SD = c(
    sigma(rye_tillage_model),
    sigma(rye_rolling_model)
  )
) |>
  mutate(residual_variance = residual_SD^2)

rye_fit
```

    ## # A tibble: 2 × 6
    ##   event           n    R2 adjusted_R2 residual_SD residual_variance
    ##   <chr>       <int> <dbl>       <dbl>       <dbl>             <dbl>
    ## 1 pre-tillage    12 0.758       0.704        576.           331291.
    ## 2 pre-rolling    12 0.634       0.553       1245.          1550845.

# Fixed-effect tests

``` r
# ANOVA
rye_anova <- bind_rows(
  anova(rye_tillage_model) |>
    as.data.frame() |>
    rownames_to_column("effect"),
  anova(rye_rolling_model) |>
    as.data.frame() |>
    rownames_to_column("effect"),
  .id = "event"
) |>
  mutate(
    event = recode(
      event,
      `1` = "pre-tillage",
      `2` = "pre-rolling"
    )
  ) |>
  filter(effect == "site_year")

rye_anova
```

    ##         event    effect Df   Sum Sq  Mean Sq   F value      Pr(>F)
    ## 1 pre-tillage site_year  2  9327211  4663605 14.077080 0.001694563
    ## 2 pre-rolling site_year  2 24225151 12112575  7.810305 0.010795596

``` r
# Joint tests
rye_joint <- bind_rows(
  joint_tests(rye_tillage_model) |>
    as_tibble() |>
    mutate(event = "pre-tillage"),
  joint_tests(rye_rolling_model) |>
    as_tibble() |>
    mutate(event = "pre-rolling")
)

rye_joint
```

    ## # A tibble: 2 × 6
    ##   `model term`   df1   df2 F.ratio p.value event      
    ##   <chr>        <dbl> <dbl>   <dbl>   <dbl> <chr>      
    ## 1 site_year        2     9   14.1  0.00169 pre-tillage
    ## 2 site_year        2     9    7.81 0.0108  pre-rolling

``` r
# Unequal-variance sensitivity analysis for pre-tillage
rye_tillage_welch <- oneway.test(
  biomass_kg_ha ~ site_year,
  data = rye_tillage_dat,
  var.equal = FALSE
)

rye_tillage_welch
```

    ## 
    ##  One-way analysis of means (not assuming equal variances)
    ## 
    ## data:  biomass_kg_ha and site_year
    ## F = 17.113, num df = 2.0000, denom df = 5.1208, p-value = 0.005403

# Estimated marginal means

``` r
# Pre-tillage means
emm_rye_tillage <- emmeans(
  rye_tillage_model,
  ~ site_year
)

emm_rye_tillage
```

    ##  site_year emmean  SE df lower.CL upper.CL
    ##  O2E_2024    5214 288  9     4563     5865
    ##  O2W_2024    4102 288  9     3451     4753
    ##  V_2023      6261 288  9     5610     6912
    ## 
    ## Confidence level used: 0.95

``` r
# Pre-rolling means
emm_rye_rolling <- emmeans(
  rye_rolling_model,
  ~ site_year
)

emm_rye_rolling
```

    ##  site_year emmean  SE df lower.CL upper.CL
    ##  O2E_2024    8529 623  9     7121     9938
    ##  O2W_2024    6432 623  9     5023     7840
    ##  V_2023      9886 623  9     8477    11294
    ## 
    ## Confidence level used: 0.95

# Pairwise comparisons

``` r
rye_pairs <- bind_rows(
  pairs(emm_rye_tillage, adjust = "none") |>
    summary(infer = c(TRUE, TRUE)) |>
    as_tibble() |>
    mutate(event = "pre-tillage", .before = 1),
  pairs(emm_rye_rolling, adjust = "none") |>
    summary(infer = c(TRUE, TRUE)) |>
    as_tibble() |>
    mutate(event = "pre-rolling", .before = 1)
)

rye_pairs
```

    ## # A tibble: 6 × 9
    ##   event       contrast    estimate    SE    df lower.CL upper.CL t.ratio p.value
    ##   <chr>       <chr>          <dbl> <dbl> <dbl>    <dbl>    <dbl>   <dbl>   <dbl>
    ## 1 pre-tillage O2E_2024 -…    1113.  407.     9     192.    2033.    2.73 2.31e-2
    ## 2 pre-tillage O2E_2024 -…   -1047.  407.     9   -1967.    -126.   -2.57 3.01e-2
    ## 3 pre-tillage O2W_2024 -…   -2159.  407.     9   -3080.   -1239.   -5.31 4.90e-4
    ## 4 pre-rolling O2E_2024 -…    2097.  881.     9     105.    4089.    2.38 4.11e-2
    ## 5 pre-rolling O2E_2024 -…   -1357.  881.     9   -3349.     635.   -1.54 1.58e-1
    ## 6 pre-rolling O2W_2024 -…   -3454.  881.     9   -5446.   -1462.   -3.92 3.50e-3

``` r
# Unequal-variance pairwise comparisons
rye_tillage_welch_pairs <- pairwise.t.test(
  x = rye_tillage_dat$biomass_kg_ha,
  g = rye_tillage_dat$site_year,
  pool.sd = FALSE,
  p.adjust.method = "none"
)

rye_tillage_welch_pairs
```

    ## 
    ##  Pairwise comparisons using t tests with non-pooled SD 
    ## 
    ## data:  rye_tillage_dat$biomass_kg_ha and rye_tillage_dat$site_year 
    ## 
    ##          O2E_2024 O2W_2024
    ## O2W_2024 0.0582   -       
    ## V_2023   0.0464   0.0037  
    ## 
    ## P value adjustment method: none

# Compact letter displays

``` r
rye_cld <- bind_rows(
  multcomp::cld(
    emm_rye_tillage,
    adjust = "none",
    Letters = letters,
    decreasing = TRUE
  ) |>
    as_tibble() |>
    mutate(event = "pre-tillage", .before = 1),
  multcomp::cld(
    emm_rye_rolling,
    adjust = "none",
    Letters = letters,
    decreasing = TRUE
  ) |>
    as_tibble() |>
    mutate(event = "pre-rolling", .before = 1)
) |>
  mutate(.group = str_trim(.group))

rye_cld
```

    ## # A tibble: 6 × 8
    ##   event       site_year emmean    SE    df lower.CL upper.CL .group
    ##   <chr>       <fct>      <dbl> <dbl> <dbl>    <dbl>    <dbl> <chr> 
    ## 1 pre-tillage V_2023     6261.  288.     9    5610.    6912. a     
    ## 2 pre-tillage O2E_2024   5214.  288.     9    4563.    5865. b     
    ## 3 pre-tillage O2W_2024   4102.  288.     9    3451.    4753. c     
    ## 4 pre-rolling V_2023     9886.  623.     9    8477.   11294. a     
    ## 5 pre-rolling O2E_2024   8529.  623.     9    7121.    9938. a     
    ## 6 pre-rolling O2W_2024   6432.  623.     9    5023.    7840. b

# Raw means

``` r
rye_raw_means <- rye_dat |>
  group_by(event, site_year) |>
  summarise(
    sampling_date = first(sampling_date),
    cereal_rye_variety = first(cereal_rye_variety),
    n = n(),
    mean = mean(biomass_kg_ha),
    SD = sd(biomass_kg_ha),
    SE = SD / sqrt(n),
    .groups = "drop"
  )

rye_raw_means
```

    ## # A tibble: 6 × 8
    ##   event       site_year sampling_date cereal_rye_variety     n  mean    SD    SE
    ##   <fct>       <fct>     <date>        <chr>              <int> <dbl> <dbl> <dbl>
    ## 1 pre-tillage O2E_2024  2024-04-29    ND Gardner             4 5214.  680.  340.
    ## 2 pre-tillage O2W_2024  2024-04-29    Aroostook              4 4102.  667.  334.
    ## 3 pre-tillage V_2023    2023-05-15    Aroostook              4 6261.  294.  147.
    ## 4 pre-rolling O2E_2024  2024-05-21    ND Gardner             4 8529. 1270.  635.
    ## 5 pre-rolling O2W_2024  2024-05-21    Aroostook              4 6432. 1316.  658.
    ## 6 pre-rolling V_2023    2023-05-31    Aroostook              4 9886. 1144.  572.

# Compare raw and model-based means

``` r
rye_compare <- rye_raw_means |>
  rename(
    raw_mean = mean,
    raw_SD = SD,
    raw_SE = SE
  ) |>
  left_join(
    rye_cld |>
      select(event, site_year, emmean, SE, .group) |>
      rename(
        model_mean = emmean,
        model_SE = SE,
        CLD = .group
      ),
    by = c("event", "site_year")
  )

rye_compare
```

    ## # A tibble: 6 × 11
    ##   event  site_year sampling_date cereal_rye_variety     n raw_mean raw_SD raw_SE
    ##   <chr>  <fct>     <date>        <chr>              <int>    <dbl>  <dbl>  <dbl>
    ## 1 pre-t… O2E_2024  2024-04-29    ND Gardner             4    5214.   680.   340.
    ## 2 pre-t… O2W_2024  2024-04-29    Aroostook              4    4102.   667.   334.
    ## 3 pre-t… V_2023    2023-05-15    Aroostook              4    6261.   294.   147.
    ## 4 pre-r… O2E_2024  2024-05-21    ND Gardner             4    8529.  1270.   635.
    ## 5 pre-r… O2W_2024  2024-05-21    Aroostook              4    6432.  1316.   658.
    ## 6 pre-r… V_2023    2023-05-31    Aroostook              4    9886.  1144.   572.
    ## # ℹ 3 more variables: model_mean <dbl>, model_SE <dbl>, CLD <chr>

# Export results

``` r
# Model information
rye_model_info <- tibble(
  event = event_levels,
  model = "biomass_kg_ha ~ site_year",
  model_family = "Gaussian linear model",
  observations = 12,
  residual_df = 9
)

# Diagnostic summary
rye_diagnostics <- tibble(
  event = event_levels,
  normality_p = c(
    as.numeric(check_normality(rye_tillage_model)),
    as.numeric(check_normality(rye_rolling_model))
  ),
  heteroscedasticity_p = c(
    as.numeric(check_heteroscedasticity(rye_tillage_model)),
    as.numeric(check_heteroscedasticity(rye_rolling_model))
  )
)

# Welch ANOVA results
rye_welch_anova <- broom::tidy(rye_tillage_welch) |>
  mutate(event = "pre-tillage", .before = 1)
```

    ## Multiple parameters; naming those columns num.df and den.df.

``` r
# Welch pairwise results
rye_welch_pairs <- as.data.frame(
  as.table(rye_tillage_welch_pairs$p.value)
) |>
  as_tibble() |>
  rename(
    site_year_1 = Var1,
    site_year_2 = Var2,
    p.value = Freq
  ) |>
  filter(!is.na(p.value))

# Export workbook
writexl::write_xlsx(
  list(
    "Model information" = rye_model_info,
    "Diagnostics" = rye_diagnostics,
    "Model fit" = rye_fit,
    "ANOVA" = rye_anova,
    "Joint tests" = rye_joint,
    "Site-year means" = rye_compare,
    "Site-year comparisons" = rye_pairs,
    "Welch ANOVA" = rye_welch_anova,
    "Welch comparisons" = rye_welch_pairs
  ),
  path = here(
    "working",
    "pretermination_rye_biomass_results.xlsx"
  )
)
```

# Interpretation notes

Pre-tillage and pre-rolling cereal rye biomass differed among
site-years. These differences reflect variation in field conditions, rye
variety, weather, and sampling dates rather than isolated effects of
individual factors.

Welch’s ANOVA supported the overall pre-tillage site-year effect.
However, mean separation between the two 2024 site-years was sensitive
to the equal-variance assumption.

Common-variance linear models remain the provisional primary analytical
framework pending statistical consultation.
