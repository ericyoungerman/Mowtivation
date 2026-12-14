Mowtivation: experimental design and soybean yield audit
================

- [Question and experimental design](#question-and-experimental-design)
- [Setup](#setup)
- [Import and verify the analysis
  dataset](#import-and-verify-the-analysis-dataset)
- [Experimental degrees of freedom](#experimental-degrees-of-freedom)
- [Models A and B: mixed-model
  comparison](#models-a-and-b-mixed-model-comparison)
- [Model C: explicit design-based
  partition](#model-c-explicit-design-based-partition)
- [Compare the same treatment
  contrasts](#compare-the-same-treatment-contrasts)
- [Original-assignment sensitivity](#original-assignment-sensitivity)
- [Interpretation and next
  decisions](#interpretation-and-next-decisions)
- [Save audit tables](#save-audit-tables)
- [R session](#r-session)

# Question and experimental design

Does accounting for the split-plot randomization change inference for
soybean yield relative to a conventional randomized complete block
model? Compare the existing mixed model with an explicit partition of
main-plot and subplot error. This is an audit, not a replacement for
`soybean_yield.Rmd`. Use the validated candidate dataset and retain
implemented management as the primary analysis.

Three site-years each contain four blocks, with one tilled main plot
(TIC, TIM) and one rolled main plot (RIC, RIM, RNO) per block. The five
management systems are not fully factorial. The main-plot contrast
compares averages of the represented systems, not an isolated
termination effect. Site-year is fixed; inference is conditional on
these three observed environments. The two 2024 fields share a growing
season. The design checks establish realized replication, not the
historical randomization mechanism. Original assignments are retained
for a separate sensitivity analysis because four within-main-plot swaps
occurred.

# Setup

``` r
knitr::opts_chunk$set(echo = TRUE, message = TRUE, warning = TRUE)
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.1.4     ✔ readr     2.1.5
    ## ✔ forcats   1.0.1     ✔ stringr   1.5.2
    ## ✔ ggplot2   4.0.0     ✔ tibble    3.3.0
    ## ✔ lubridate 1.9.4     ✔ tidyr     1.3.1
    ## ✔ purrr     1.1.0     
    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(lmerTest)
```

    ## Loading required package: lme4
    ## Loading required package: Matrix
    ## 
    ## Attaching package: 'Matrix'
    ## 
    ## The following objects are masked from 'package:tidyr':
    ## 
    ##     expand, pack, unpack
    ## 
    ## 
    ## Attaching package: 'lmerTest'
    ## 
    ## The following object is masked from 'package:lme4':
    ## 
    ##     lmer
    ## 
    ## The following object is masked from 'package:stats':
    ## 
    ##     step

``` r
library(emmeans)
```

    ## Welcome to emmeans.
    ## Caution: You lose important information if you filter this package's results.
    ## See '? untidy'

``` r
library(here)
```

    ## here() starts at /Users/ey239/Github/Mowtivation

``` r
options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite")
show_table <- function(x, caption, digits = 3) {
  knitr::kable(x, caption = caption, digits = digits)
}
trt_levels <- c("RNO", "RIM", "RIC", "TIM", "TIC")
site_levels <- c("V_2023", "O2E_2024", "O2W_2024")
weights_list <- list(
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0),
  "Rolled minus tilled systems" = c(1/3, 1/3, 1/3, -1/2, -1/2),
  "Rolled mowing minus tilled mowing" = c(0, 1, 0, -1, 0)
)
```

# Import and verify the analysis dataset

``` r
input <- here("data", "processed", "combined_processed_audit.rds")
baseline <- here("data", "processed", "combined_processed.rds")
stopifnot(file.exists(input), file.exists(baseline))
raw <- readRDS(input)
old <- readRDS(baseline)
stopifnot(all(names(old) %in% names(raw)),
          nrow(old) == nrow(raw),
          all(vapply(names(old), function(x) identical(old[[x]], raw[[x]]), logical(1))))
show_table(tibble(file = c(basename(input), basename(baseline)),
                  md5 = unname(tools::md5sum(c(input, baseline)))), "Input provenance")
```

| file                         | md5                              |
|:-----------------------------|:---------------------------------|
| combined_processed_audit.rds | 17489e145efcc44544431e51bd62ff6d |
| combined_processed.rds       | 47c3f8580412ddc012033b8fe3b4dc58 |

Input provenance

``` r
dat <- raw |>
  transmute(site_year = factor(site_year, levels = site_levels),
            block_id = factor(block_id), main_plot_id = factor(main_plot_id),
            plot_id, termination = factor(termination_method, levels = c("rolled", "tilled")),
            treatment = factor(treatment, levels = trt_levels),
            treatment_assigned = factor(treatment_assigned, levels = trt_levels),
            treatment_deviation, yield = bean_yield_adj_kg_ha)
stopifnot(!anyNA(dat), all(is.finite(dat$yield)), all(dat$yield >= 0),
          nrow(dat) == 60L, n_distinct(dat$plot_id) == 60L,
          n_distinct(dat$block_id) == 12L, n_distinct(dat$main_plot_id) == 24L,
          all(table(dat$site_year, dat$treatment) == 4L),
          all(table(dat$block_id, dat$treatment) == 1L),
          all(table(dat$block_id, dat$treatment_assigned) == 1L),
          all((dat$treatment %in% trt_levels[1:3]) == (dat$termination == "rolled")),
          all((dat$treatment_assigned %in% trt_levels[1:3]) == (dat$termination == "rolled")),
          sum(dat$treatment_deviation) == 8L)
wp_check <- dat |> count(site_year, block_id, main_plot_id, termination)
stopifnot(nrow(wp_check) == 24L,
          all(wp_check$n == if_else(wp_check$termination == "rolled", 3L, 2L)),
          all((wp_check |> count(site_year, block_id))$n == 2L))
show_table(dat |> group_by(site_year) |>
             summarise(blocks = n_distinct(block_id), main_plots = n_distinct(main_plot_id),
                       subplots = n(), deviations = sum(treatment_deviation), .groups = "drop"),
           "Experimental replication")
```

| site_year | blocks | main_plots | subplots | deviations |
|:----------|-------:|-----------:|---------:|-----------:|
| V_2023    |      4 |          8 |       20 |          4 |
| O2E_2024  |      4 |          8 |       20 |          2 |
| O2W_2024  |      4 |          8 |       20 |          2 |

Experimental replication

# Experimental degrees of freedom

The following partition is for the complete realized design. It is a
dimension count, not a claim that the mixed model must return these
denominator df. The main-plot analysis below works on equally weighted
main-plot means; subplot analysis works on deviations from each
main-plot mean.

``` r
strata <- tibble(
  stratum = c("Block", "Block", "Main plot", "Main plot", "Main plot",
              "Subplot", "Subplot", "Subplot"),
  source = c("Site-year", "Block within site-year", "Rolled vs tilled systems",
             "System x site-year", "Main-plot error", "Management within system",
             "Within-system management x site-year", "Subplot error"),
  df = c(2, 9, 1, 2, 9, 3, 6, 27))
stopifnot(sum(strata$df) == nrow(dat) - 1L)
show_table(strata, "Design-based degrees of freedom")
```

| stratum   | source                               |  df |
|:----------|:-------------------------------------|----:|
| Block     | Site-year                            |   2 |
| Block     | Block within site-year               |   9 |
| Main plot | Rolled vs tilled systems             |   1 |
| Main plot | System x site-year                   |   2 |
| Main plot | Main-plot error                      |   9 |
| Subplot   | Management within system             |   3 |
| Subplot   | Within-system management x site-year |   6 |
| Subplot   | Subplot error                        |  27 |

Design-based degrees of freedom

# Models A and B: mixed-model comparison

Model A deliberately omits main-plot correlation and serves only as a
benchmark. Model B reproduces the fixed and random effects of the
committed soybean yield analysis, with equivalent grouping IDs. B
reduced repeats the existing sensitivity analysis that drops only the
block intercept. A singular fit is not synonymous with nonconvergence;
inspect warnings, optimizer messages and variance estimates. All fits
use REML and identical response and fixed-effect specifications.

``` r
mod_a <- lmer(yield ~ treatment * site_year + (1 | block_id), data = dat, REML = TRUE)
mod_b <- lmer(yield ~ treatment * site_year + (1 | block_id) + (1 | main_plot_id),
              data = dat, REML = TRUE)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
mod_b_reduced <- lmer(yield ~ treatment * site_year + (1 | main_plot_id),
                      data = dat, REML = TRUE)
models <- list(A = mod_a, B = mod_b, B_reduced = mod_b_reduced)
model_checks <- imap_dfr(models, function(m, label) {
  messages <- m@optinfo$conv$lme4$messages
  tibble(model = label, singular = lme4::isSingular(m),
         optimizer_code = paste(m@optinfo$conv$opt, collapse = "; "),
         messages = if (is.null(messages)) "None" else paste(messages, collapse = "; "),
         AIC = AIC(m))
})
variance_components <- imap_dfr(models, function(m, label) {
  as.data.frame(VarCorr(m)) |> transmute(model = label, component = grp, variance = vcov, SD = sdcor)
})
model_tests <- imap_dfr(models, function(m, label) {
  as.data.frame(anova(m, type = 3, ddf = "Satterthwaite")) |>
    rownames_to_column("effect") |> mutate(model = label, .before = 1)
})
show_table(model_checks, "Fit diagnostics")
```

| model | singular | optimizer_code | messages | AIC |
|:---|:---|:---|:---|---:|
| A | FALSE | 0 | None | 751.968 |
| B | TRUE | 0 | boundary (singular) fit: see help(‘isSingular’) | 752.895 |
| B_reduced | FALSE | 0 | None | 750.895 |

Fit diagnostics

``` r
show_table(variance_components, "Variance components")
```

| model     | component    |   variance |      SD |
|:----------|:-------------|-----------:|--------:|
| A         | block_id     |   6567.929 |  81.043 |
| A         | Residual     | 191864.885 | 438.024 |
| B         | main_plot_id |  36227.732 | 190.336 |
| B         | block_id     |      0.000 |   0.000 |
| B         | Residual     | 162065.559 | 402.574 |
| B_reduced | main_plot_id |  36227.707 | 190.336 |
| B_reduced | Residual     | 162065.577 | 402.574 |

Variance components

``` r
show_table(model_tests, "Mixed-model Type III tests")
```

| model     | effect              |     Sum Sq |   Mean Sq | NumDF |  DenDF | F value | Pr(\>F) |
|:----------|:--------------------|-----------:|----------:|------:|-------:|--------:|--------:|
| A         | treatment           |   895126.1 |  223781.5 |     4 | 36.000 |   1.166 |   0.342 |
| A         | site_year           | 13120238.4 | 6560119.2 |     2 |  9.000 |  34.191 |   0.000 |
| A         | treatment:site_year |  2028925.1 |  253615.6 |     8 | 36.000 |   1.322 |   0.264 |
| B         | treatment           |   884420.1 |  221105.0 |     4 | 31.564 |   1.364 |   0.268 |
| B         | site_year           |  9717888.9 | 4858944.4 |     2 | 17.329 |  29.981 |   0.000 |
| B         | treatment:site_year |  1624793.4 |  203099.2 |     8 | 31.564 |   1.253 |   0.302 |
| B_reduced | treatment           |   884420.1 |  221105.0 |     4 | 31.564 |   1.364 |   0.268 |
| B_reduced | site_year           |  9717891.7 | 4858945.9 |     2 | 17.329 |  29.981 |   0.000 |
| B_reduced | treatment:site_year |  1624793.6 |  203099.2 |     8 | 31.564 |   1.253 |   0.302 |

Mixed-model Type III tests

``` r
# Compare against the already committed yield result, without overwriting it.
reference_file <- here("output", "tables", "soybean_yield", "primary_model_anova.csv")
if (file.exists(reference_file)) {
  reference <- read_csv(reference_file, show_col_types = FALSE) |>
    transmute(effect = recode(Effect, weed_trt = "treatment",
                              `weed_trt:site_year` = "treatment:site_year"),
              reference_F = `F value`, reference_p = `Pr(>F)`)
  reference_check <- model_tests |> filter(model == "B") |>
    transmute(effect, audit_F = `F value`, audit_p = `Pr(>F)`) |>
    left_join(reference, by = "effect") |>
    mutate(F_difference = audit_F - reference_F, p_difference = audit_p - reference_p)
  show_table(reference_check, "Model B versus committed soybean yield analysis", 6)
}
```

| effect | audit_F | audit_p | reference_F | reference_p | F_difference | p_difference |
|:---|---:|---:|---:|---:|---:|---:|
| treatment | 1.364294 | 0.268497 | 1.364294 | 0.268497 | 0 | 0 |
| site_year | 29.981351 | 0.000002 | 29.981351 | 0.000002 | 0 | 0 |
| treatment:site_year | 1.253191 | 0.302285 | 1.253191 | 0.302285 | 0 | 0 |

Model B versus committed soybean yield analysis

``` r
old_par <- par(mfrow = c(3, 2), mar = c(4, 4, 2, 1))
for (label in names(models)) {
  m <- models[[label]]
  plot(fitted(m), resid(m), xlab = "Fitted yield", ylab = "Residual", main = label)
  abline(h = 0, lty = 2)
  qqnorm(resid(m), main = paste(label, "Q-Q")); qqline(resid(m))
}
```

![](experimental_design_audit_files/figure-gfm/mixed-diagnostics-1.png)<!-- -->

``` r
par(old_par)
```

# Model C: explicit design-based partition

For each block, form the difference between the mean of the three rolled
subplots and the mean of the two tilled subplots. Fit these 12 paired
differences with fixed site-year. The intercept tests the equally
weighted average system difference (1 df); the site-year term tests
heterogeneity (2 df). The residual has 9 df and directly estimates the
variance of block-level differences.

For subplot inference, center each observation on its own main-plot
mean. Fit treatment-by-site-year cell means to these centered
observations. Each main plot loses one degree of freedom through
centering. There are 36 independent within-main-plot dimensions and nine
fitted dimensions (three per site-year), leaving 27 residual df. Do not
use the naive residual df from an lm on the 60 centered observations.
Pool subplot variance across termination methods and site-years as an
explicit assumption.

``` r
fit_design <- function(d) {
  wp <- d |> group_by(site_year, block_id, termination) |>
    summarise(wp_mean = mean(yield), .groups = "drop") |>
    pivot_wider(names_from = termination, values_from = wp_mean) |>
    mutate(difference = rolled - tilled)
  wp_fit <- lm(difference ~ site_year, data = wp)
  stopifnot(df.residual(wp_fit) == 9L)
  wp_ms <- sum(resid(wp_fit)^2) / df.residual(wp_fit)
  wp_avg <- mean(wp$difference)
  wp_f <- wp_avg^2 / (wp_ms / nrow(wp))
  wp_int_f <- unname(anova(wp_fit)["site_year", "F value"])

  centered <- d |> group_by(main_plot_id) |>
    mutate(z = yield - mean(yield)) |> ungroup() |>
    group_by(site_year, treatment) |> mutate(cell = mean(z)) |> ungroup() |>
    group_by(treatment) |> mutate(overall = mean(z)) |> ungroup()
  ss_management <- sum(centered$overall^2)
  ss_interaction <- sum((centered$cell - centered$overall)^2)
  ss_error <- sum((centered$z - centered$cell)^2)
  df_sp <- nrow(d) - n_distinct(d$main_plot_id) - 3L * n_distinct(d$site_year)
  stopifnot(df_sp == 27L, wp_ms > 0, ss_error > 0,
            isTRUE(all.equal(sum(centered$z^2), ss_management + ss_interaction + ss_error)))
  sp_ms <- ss_error / df_sp
  tests <- tibble(effect = c("System", "System x site-year", "Management within system",
                             "Within-system management x site-year"),
                  num_df = c(1, 2, 3, 6), den_df = c(9, 9, df_sp, df_sp),
                  F = c(wp_f, wp_int_f, (ss_management / 3) / sp_ms,
                        (ss_interaction / 6) / sp_ms)) |>
    mutate(p.value = pf(F, num_df, den_df, lower.tail = FALSE))
  means <- d |> group_by(treatment) |> summarise(mean = mean(yield), .groups = "drop")
  stopifnot(identical(as.character(means$treatment), trt_levels))
  # Cross-system contrasts: coefficient on the rolled-minus-tilled difference
  # plus within-system centered coefficients. These two components are
  # orthogonal under independent, common-variance subplot errors and
  # independent main-plot/block errors. Satterthwaite combines their uncertainty.
  comparisons <- imap_dfr(weights_list, function(w, label) {
    stopifnot(abs(sum(w)) < 1e-10)
    system <- rep(c("rolled", "tilled"), c(3, 2))
    a <- sum(w[system == "rolled"])
    w_centered <- w - ave(w, system, FUN = mean)
    v_wp <- a^2 * wp_ms / nrow(wp)
    v_sp <- sum(w_centered^2) * sp_ms / nrow(wp)
    se <- sqrt(v_wp + v_sp)
    df <- (v_wp + v_sp)^2 / (v_wp^2 / 9 + v_sp^2 / df_sp)
    estimate <- sum(w * means$mean)
    tibble(model = "C", contrast = label, estimate, SE = se, df,
           lower.CL = estimate - qt(0.975, df) * se,
           upper.CL = estimate + qt(0.975, df) * se,
           p.value = 2 * pt(-abs(estimate / se), df),
           v_main_plot = v_wp, v_subplot = v_sp)
  })
  stopifnot(isTRUE(all.equal(comparisons$estimate[4], wp_avg)))
  list(tests = tests, comparisons = comparisons, wp = wp, wp_fit = wp_fit,
       centered = centered, wp_ms = wp_ms, sp_ms = sp_ms)
}
c_fit <- fit_design(dat)
show_table(c_fit$tests, "Separate design-based omnibus tests")
```

| effect                               | num_df | den_df |     F | p.value |
|:-------------------------------------|-------:|-------:|------:|--------:|
| System                               |      1 |      9 | 0.110 |   0.748 |
| System x site-year                   |      2 |      9 | 2.075 |   0.182 |
| Management within system             |      3 |     27 | 1.770 |   0.177 |
| Within-system management x site-year |      6 |     27 | 0.892 |   0.515 |

Separate design-based omnibus tests

``` r
show_table(tibble(error = c("Paired main-plot differences", "Centered subplot error"),
                  df = c(9, 27), MS = c(c_fit$wp_ms, c_fit$sp_ms)),
           "Error variance estimates (different scales; not directly comparable)")
```

| error                        |  df |       MS |
|:-----------------------------|----:|---------:|
| Paired main-plot differences |   9 | 232446.6 |
| Centered subplot error       |  27 | 162841.2 |

Error variance estimates (different scales; not directly comparable)

``` r
show_table(c_fit$wp, "Paired block means and differences (kg/ha)", 1)
```

| site_year | block_id   | rolled | tilled | difference |
|:----------|:-----------|-------:|-------:|-----------:|
| V_2023    | V_2023_1   | 3357.4 | 3703.6 |     -346.3 |
| V_2023    | V_2023_2   | 3865.7 | 4028.2 |     -162.6 |
| V_2023    | V_2023_3   | 4367.0 | 3618.4 |      748.7 |
| V_2023    | V_2023_4   | 3977.0 | 3472.1 |      504.8 |
| O2E_2024  | O2E_2024_1 | 5024.9 | 5328.9 |     -304.0 |
| O2E_2024  | O2E_2024_2 | 5029.9 | 4492.2 |      537.7 |
| O2E_2024  | O2E_2024_3 | 5190.7 | 4296.3 |      894.4 |
| O2E_2024  | O2E_2024_4 | 5105.3 | 5027.4 |       77.9 |
| O2W_2024  | O2W_2024_1 | 4836.4 | 5283.7 |     -447.2 |
| O2W_2024  | O2W_2024_2 | 4909.3 | 4921.9 |      -12.6 |
| O2W_2024  | O2W_2024_3 | 4678.2 | 4763.6 |      -85.4 |
| O2W_2024  | O2W_2024_4 | 4190.7 | 5042.5 |     -851.7 |

Paired block means and differences (kg/ha)

Model C assumes independent block differences with common variance
across site-years, and independent, common-variance subplot errors
before centering. The cross-system contrast SE uses both strata when
needed; its df is approximate. There is no single five-treatment F test
comparable to A/B, nor a separate site-year main-effect test here. The
paired main-plot difference and centered subplot decomposition are valid
for this unequal but fixed 3:2 allocation under the stated assumptions.
They do not require estimating a nonnegative main-plot variance
component.

``` r
old_par <- par(mfrow = c(2, 2))
plot(fitted(c_fit$wp_fit), resid(c_fit$wp_fit), xlab = "Fitted difference", ylab = "Residual")
abline(h = 0, lty = 2)
qqnorm(resid(c_fit$wp_fit)); qqline(resid(c_fit$wp_fit))
with(c_fit$centered, plot(cell, z - cell, xlab = "Fitted centered yield", ylab = "Centered residual"))
abline(h = 0, lty = 2)
# Centered residuals are correlated within main plots; this plot is descriptive.
with(c_fit$centered, {qqnorm(z - cell); qqline(z - cell)})
```

![](experimental_design_audit_files/figure-gfm/design-diagnostics-1.png)<!-- -->

``` r
par(old_par)
show_table(c_fit$wp |> group_by(site_year) |> summarise(n = n(), SD_difference = sd(difference), .groups = "drop"),
           "Variation of paired differences by site-year")
```

| site_year |   n | SD_difference |
|:----------|----:|--------------:|
| V_2023    |   4 |       523.772 |
| O2E_2024  |   4 |       524.078 |
| O2W_2024  |   4 |       385.155 |

Variation of paired differences by site-year

``` r
show_table(c_fit$centered |> group_by(site_year, termination) |>
             summarise(n = n(), residual_SD = sd(z - cell), .groups = "drop"),
           "Descriptive centered residual spread (not independent observations)")
```

| site_year | termination |   n | residual_SD |
|:----------|:------------|----:|------------:|
| V_2023    | rolled      |  12 |     366.647 |
| V_2023    | tilled      |   8 |     217.615 |
| O2E_2024  | rolled      |  12 |     243.375 |
| O2E_2024  | tilled      |   8 |     401.150 |
| O2W_2024  | rolled      |  12 |     169.971 |
| O2W_2024  | tilled      |   8 |     264.765 |

Descriptive centered residual spread (not independent observations)

# Compare the same treatment contrasts

Use the same five contrasts as the existing yield analysis and equal
weighting of site-years. Pointwise 95% intervals and unadjusted tests
are exploratory; this audit does not convert them to protected Fisher
LSD or confirmatory tests. Compare estimates, SEs and df, not just
whether p crosses 0.05.

``` r
get_mixed <- function(m, label) {
  emm <- emmeans(m, ~ treatment, weights = "equal")
  stopifnot(identical(as.character(as.data.frame(emm)$treatment), trt_levels))
  as_tibble(summary(contrast(emm, method = weights_list), infer = c(TRUE, TRUE),
                    level = 0.95, adjust = "none")) |>
    mutate(model = label, .before = 1) |>
    select(model, contrast, estimate, SE, df, lower.CL, upper.CL, p.value)
}
compare <- bind_rows(imap_dfr(models, get_mixed), c_fit$comparisons |> select(-starts_with("v_")))
```

    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions

``` r
show_table(compare |> arrange(contrast, model), "Identical contrasts under each model", 3)
```

| model | contrast | estimate | SE | df | lower.CL | upper.CL | p.value |
|:---|:---|---:|---:|---:|---:|---:|---:|
| A | RIC - RNO | 62.717 | 178.822 | 36.000 | -299.952 | 425.386 | 0.728 |
| B | RIC - RNO | 62.717 | 164.350 | 27.542 | -274.191 | 399.625 | 0.706 |
| B_reduced | RIC - RNO | 62.717 | 164.350 | 27.542 | -274.191 | 399.625 | 0.706 |
| C | RIC - RNO | 62.717 | 164.743 | 27.000 | -275.308 | 400.741 | 0.706 |
| A | RIM - RNO | 106.383 | 178.822 | 36.000 | -256.286 | 469.052 | 0.556 |
| B | RIM - RNO | 106.383 | 164.350 | 27.542 | -230.525 | 443.291 | 0.523 |
| B_reduced | RIM - RNO | 106.383 | 164.350 | 27.542 | -230.525 | 443.291 | 0.523 |
| C | RIM - RNO | 106.383 | 164.743 | 27.000 | -231.642 | 444.407 | 0.524 |
| A | Rolled minus tilled systems | 46.144 | 115.429 | 36.000 | -187.958 | 280.246 | 0.692 |
| B | Rolled minus tilled systems | 46.144 | 131.501 | 19.175 | -228.920 | 321.209 | 0.729 |
| B_reduced | Rolled minus tilled systems | 46.144 | 131.501 | 19.175 | -228.920 | 321.209 | 0.729 |
| C | Rolled minus tilled systems | 46.144 | 139.178 | 9.000 | -268.699 | 360.987 | 0.748 |
| A | Rolled mowing minus tilled mowing | 278.259 | 178.822 | 36.000 | -84.410 | 640.927 | 0.128 |
| B | Rolled mowing minus tilled mowing | 278.259 | 181.794 | 42.783 | -88.417 | 644.934 | 0.133 |
| B_reduced | Rolled mowing minus tilled mowing | 278.259 | 181.794 | 42.783 | -88.417 | 644.934 | 0.133 |
| C | Rolled mowing minus tilled mowing | 278.259 | 187.623 | 24.310 | -108.714 | 665.232 | 0.151 |
| A | TIC - TIM | 364.197 | 178.822 | 36.000 | 1.528 | 726.865 | 0.049 |
| B | TIC - TIM | 364.197 | 164.350 | 27.542 | 27.289 | 701.105 | 0.035 |
| B_reduced | TIC - TIM | 364.197 | 164.350 | 27.542 | 27.288 | 701.105 | 0.035 |
| C | TIC - TIM | 364.197 | 164.743 | 27.000 | 26.172 | 702.221 | 0.036 |

Identical contrasts under each model

``` r
bc <- compare |> filter(model %in% c("B", "C")) |>
  select(model, contrast, estimate, SE, df, p.value) |>
  pivot_wider(names_from = model, values_from = c(estimate, SE, df, p.value)) |>
  mutate(SE_ratio_C_B = SE_C / SE_B, estimate_difference = estimate_C - estimate_B)
show_table(bc, "Direct B versus C comparison", 3)
```

| contrast | estimate_B | estimate_C | SE_B | SE_C | df_B | df_C | p.value_B | p.value_C | SE_ratio_C_B | estimate_difference |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| TIC - TIM | 364.197 | 364.197 | 164.350 | 164.743 | 27.542 | 27.00 | 0.035 | 0.036 | 1.002 | 0 |
| RIM - RNO | 106.383 | 106.383 | 164.350 | 164.743 | 27.542 | 27.00 | 0.523 | 0.524 | 1.002 | 0 |
| RIC - RNO | 62.717 | 62.717 | 164.350 | 164.743 | 27.542 | 27.00 | 0.706 | 0.706 | 1.002 | 0 |
| Rolled minus tilled systems | 46.144 | 46.144 | 131.501 | 139.178 | 19.175 | 9.00 | 0.729 | 0.748 | 1.058 | 0 |
| Rolled mowing minus tilled mowing | 278.259 | 278.259 | 181.794 | 187.623 | 42.783 | 24.31 | 0.133 | 0.151 | 1.032 | 0 |

Direct B versus C comparison

``` r
compare |> mutate(model = factor(model, levels = c("A", "B", "B_reduced", "C"))) |>
  ggplot(aes(estimate, model)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_segment(aes(x = lower.CL, xend = upper.CL, yend = model)) +
  geom_point(size = 2) + facet_wrap(~ contrast, ncol = 2, scales = "free_x") +
  labs(x = "Yield difference (kg/ha), pointwise 95% CI", y = NULL) +
  theme_classic(base_size = 16)
```

![](experimental_design_audit_files/figure-gfm/contrast-figure-1.png)<!-- -->

# Original-assignment sensitivity

Reassign treatment labels using the validated metadata while retaining
each physical plot, measurement and main-plot identity. Repeat B and C.
This does not make the implemented analysis randomized; it checks
sensitivity to the operational deviations. Do not select the preferred
assignment by p-value.

``` r
assigned <- dat |> mutate(treatment = treatment_assigned)
b_assigned <- update(mod_b, data = assigned)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
c_assigned <- fit_design(assigned)
assignment_tests <- bind_rows(
  c_fit$tests |> mutate(assignment = "Implemented"),
  c_assigned$tests |> mutate(assignment = "Assigned"))
assignment_contrasts <- bind_rows(
  compare |> filter(model %in% c("B", "C")) |> mutate(assignment = "Implemented"),
  get_mixed(b_assigned, "B") |> mutate(assignment = "Assigned"),
  c_assigned$comparisons |> select(-starts_with("v_")) |> mutate(assignment = "Assigned"))
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
show_table(assignment_tests, "Design-based tests by assignment")
```

| effect                               | num_df | den_df |     F | p.value | assignment  |
|:-------------------------------------|-------:|-------:|------:|--------:|:------------|
| System                               |      1 |      9 | 0.110 |   0.748 | Implemented |
| System x site-year                   |      2 |      9 | 2.075 |   0.182 | Implemented |
| Management within system             |      3 |     27 | 1.770 |   0.177 | Implemented |
| Within-system management x site-year |      6 |     27 | 0.892 |   0.515 | Implemented |
| System                               |      1 |      9 | 0.110 |   0.748 | Assigned    |
| System x site-year                   |      2 |      9 | 2.075 |   0.182 | Assigned    |
| Management within system             |      3 |     27 | 2.253 |   0.105 | Assigned    |
| Within-system management x site-year |      6 |     27 | 1.736 |   0.151 | Assigned    |

Design-based tests by assignment

``` r
show_table(assignment_contrasts |> arrange(contrast, model, assignment), "B and C assignment sensitivity")
```

| model | contrast | estimate | SE | df | lower.CL | upper.CL | p.value | assignment |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| B | RIC - RNO | -127.525 | 151.904 | 27.365 | -439.012 | 183.962 | 0.408 | Assigned |
| B | RIC - RNO | 62.717 | 164.350 | 27.542 | -274.191 | 399.625 | 0.706 | Implemented |
| C | RIC - RNO | -127.525 | 152.113 | 27.000 | -439.635 | 184.585 | 0.409 | Assigned |
| C | RIC - RNO | 62.717 | 164.743 | 27.000 | -275.308 | 400.741 | 0.706 | Implemented |
| B | RIM - RNO | 11.262 | 151.904 | 27.365 | -300.225 | 322.749 | 0.941 | Assigned |
| B | RIM - RNO | 106.383 | 164.350 | 27.542 | -230.525 | 443.291 | 0.523 | Implemented |
| C | RIM - RNO | 11.262 | 152.113 | 27.000 | -300.848 | 323.372 | 0.942 | Assigned |
| C | RIM - RNO | 106.383 | 164.743 | 27.000 | -231.642 | 444.407 | 0.524 | Implemented |
| B | Rolled minus tilled systems | 46.144 | 131.096 | 18.827 | -228.413 | 320.701 | 0.729 | Assigned |
| B | Rolled minus tilled systems | 46.144 | 131.501 | 19.175 | -228.920 | 321.209 | 0.729 | Implemented |
| C | Rolled minus tilled systems | 46.144 | 139.178 | 9.000 | -268.699 | 360.987 | 0.748 | Assigned |
| C | Rolled minus tilled systems | 46.144 | 139.178 | 9.000 | -268.699 | 360.987 | 0.748 | Implemented |
| B | Rolled mowing minus tilled mowing | 278.259 | 175.061 | 41.087 | -75.262 | 631.779 | 0.120 | Assigned |
| B | Rolled mowing minus tilled mowing | 278.259 | 181.794 | 42.783 | -88.417 | 644.934 | 0.133 | Implemented |
| C | Rolled mowing minus tilled mowing | 278.259 | 181.295 | 22.303 | -97.429 | 653.946 | 0.139 | Assigned |
| C | Rolled mowing minus tilled mowing | 278.259 | 187.623 | 24.310 | -108.714 | 665.232 | 0.151 | Implemented |
| B | TIC - TIM | 364.197 | 151.904 | 27.365 | 52.710 | 675.684 | 0.024 | Assigned |
| B | TIC - TIM | 364.197 | 164.350 | 27.542 | 27.289 | 701.105 | 0.035 | Implemented |
| C | TIC - TIM | 364.197 | 152.113 | 27.000 | 52.087 | 676.306 | 0.024 | Assigned |
| C | TIC - TIM | 364.197 | 164.743 | 27.000 | 26.172 | 702.221 | 0.036 | Implemented |

B and C assignment sensitivity

# Interpretation and next decisions

Review Model B against its committed reference first. Inspect boundary
estimates, optimizer warnings, and residual diagnostics. Then compare B
with C for each scientific contrast, noting which error stratum supplies
uncertainty. Agreement supports robustness under these assumptions;
disagreement requires investigation, not selection of the smallest
p-value. A is a benchmark only. Neither the realized design checks nor
agreement between models establish the original randomization procedure.
Do not extrapolate the Gaussian yield results directly to sparse in-row
weed biomass. No production models or datasets are changed.

# Save audit tables

``` r
out <- here("output", "tables", "experimental_design_audit")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_csv(strata, file.path(out, "design_degrees_of_freedom.csv"))
write_csv(model_checks, file.path(out, "mixed_model_checks.csv"))
write_csv(variance_components, file.path(out, "variance_components.csv"))
write_csv(model_tests, file.path(out, "mixed_model_tests.csv"))
write_csv(c_fit$tests, file.path(out, "design_based_tests.csv"))
write_csv(compare, file.path(out, "contrast_comparison.csv"))
write_csv(bc, file.path(out, "B_vs_C.csv"))
write_csv(assignment_tests, file.path(out, "assignment_design_tests.csv"))
write_csv(assignment_contrasts, file.path(out, "assignment_contrasts.csv"))
```

# R session

``` r
sessionInfo()
```

    ## R version 4.5.2 (2025-10-31)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS 27.2.1
    ## 
    ## Matrix products: default
    ## BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/New_York
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] here_1.0.2       emmeans_1.11.2-8 lmerTest_3.1-3   lme4_1.1-37     
    ##  [5] Matrix_1.7-4     lubridate_1.9.4  forcats_1.0.1    stringr_1.5.2   
    ##  [9] dplyr_1.1.4      purrr_1.1.0      readr_2.1.5      tidyr_1.3.1     
    ## [13] tibble_3.3.0     ggplot2_4.0.0    tidyverse_2.0.0 
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gtable_0.3.6        xfun_0.61           lattice_0.22-7     
    ##  [4] tzdb_0.5.0          numDeriv_2016.8-1.1 vctrs_0.6.5        
    ##  [7] tools_4.5.2         Rdpack_2.6.4        generics_0.1.4     
    ## [10] parallel_4.5.2      sandwich_3.1-1      pkgconfig_2.0.3    
    ## [13] RColorBrewer_1.1-3  S7_0.2.0            lifecycle_1.0.4    
    ## [16] compiler_4.5.2      farver_2.1.2        codetools_0.2-20   
    ## [19] htmltools_0.5.8.1   yaml_2.3.10         crayon_1.5.3       
    ## [22] pillar_1.11.1       nloptr_2.2.1        MASS_7.3-65        
    ## [25] reformulas_0.4.4    boot_1.3-32         multcomp_1.4-29    
    ## [28] nlme_3.1-168        tidyselect_1.2.1    digest_0.6.37      
    ## [31] mvtnorm_1.3-3       stringi_1.8.7       labeling_0.4.3     
    ## [34] splines_4.5.2       rprojroot_2.1.1     fastmap_1.2.0      
    ## [37] grid_4.5.2          cli_3.6.5           magrittr_2.0.4     
    ## [40] survival_3.8-3      TH.data_1.1-4       withr_3.0.2        
    ## [43] scales_1.4.0        bit64_4.6.0-1       timechange_0.3.0   
    ## [46] estimability_1.5.1  rmarkdown_2.30      bit_4.6.0          
    ## [49] zoo_1.8-14          hms_1.1.4           coda_0.19-4.1      
    ## [52] evaluate_1.0.5      knitr_1.50          rbibutils_2.3      
    ## [55] rlang_1.1.6         Rcpp_1.1.0          xtable_1.8-4       
    ## [58] glue_1.8.0          vroom_1.6.6         rstudioapi_0.17.1  
    ## [61] minqa_1.2.8         R6_2.6.1
