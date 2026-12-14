Mowtivation: 100-seed weight statistical audit
================

- [Question and experimental design](#question-and-experimental-design)
- [Import and verify the analysis
  dataset](#import-and-verify-the-analysis-dataset)
- [Model B and pooled-error
  benchmark](#model-b-and-pooled-error-benchmark)
- [Residual diagnostics](#residual-diagnostics)
- [Model C: explicit design-based
  partition](#model-c-explicit-design-based-partition)
- [Verify the previous split-plot
  analysis](#verify-the-previous-split-plot-analysis)
- [Treatment contrasts and
  multiplicity](#treatment-contrasts-and-multiplicity)
- [Original-assignment sensitivity](#original-assignment-sensitivity)
- [Decisions for review](#decisions-for-review)
- [Export audit tables](#export-audit-tables)
- [R session](#r-session)

# Question and experimental design

Does the existing seed weight inference agree with the explicit
design-based partition used in `experimental_design_audit.Rmd`? Do zero
estimated block and main-plot variance components justify pooled-error
inference, and does the absence of a five-treatment letter display
obscure evidence of treatment differences? This audit does not replace
`soybean_seed.Rmd` or its outputs.

Three site-years, four blocks per site-year, two main plots per block,
and three rolled versus two tilled subplots per main plot. The main-plot
contrast compares the tested management systems, not termination alone.
Site-year is fixed. The original treatment assignments are retained for
sensitivity. \# Setup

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
            treatment_deviation, seed = seed_weight_13pct_g_100)
stopifnot(!anyNA(dat), all(is.finite(dat$seed)), all(dat$seed >= 0),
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
stopifnot(isTRUE(all.equal(raw$seed_weight_13pct_g_100,
                          raw$seed_weight * (100 - 0.00001)/87)))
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

The response is grams per 100 seeds at an assumed 13% moisture. The
original near-zero initial moisture assumption is retained; moisture was
not measured. No new conversion is applied to the analysis response.

# Model B and pooled-error benchmark

Start with the design-informed mixed model and evaluate both reduced
random structures. The ordinary linear model is a benchmark for the
zero-variance boundary, not a claim that the experimental design
changed. All mixed fits use REML; singularity is distinct from
nonconvergence.

``` r
mod_a <- lmer(seed ~ treatment * site_year + (1 | block_id), data = dat, REML = TRUE)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
mod_b <- lmer(seed ~ treatment * site_year + (1 | block_id) + (1 | main_plot_id),
              data = dat, REML = TRUE)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
mod_b_reduced <- lmer(seed ~ treatment * site_year + (1 | main_plot_id),
                      data = dat, REML = TRUE)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
models <- list(B_block = mod_a, B = mod_b, B_main_plot = mod_b_reduced)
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
| B_block | TRUE | 0 | boundary (singular) fit: see help(‘isSingular’) | 144.603 |
| B | TRUE | 0 | boundary (singular) fit: see help(‘isSingular’) | 146.603 |
| B_main_plot | TRUE | 0 | boundary (singular) fit: see help(‘isSingular’) | 144.603 |

Fit diagnostics

``` r
show_table(variance_components, "Variance components")
```

| model       | component    | variance |    SD |
|:------------|:-------------|---------:|------:|
| B_block     | block_id     |    0.000 | 0.000 |
| B_block     | Residual     |    0.272 | 0.522 |
| B           | main_plot_id |    0.000 | 0.000 |
| B           | block_id     |    0.000 | 0.000 |
| B           | Residual     |    0.272 | 0.522 |
| B_main_plot | main_plot_id |    0.000 | 0.000 |
| B_main_plot | Residual     |    0.272 | 0.522 |

Variance components

``` r
show_table(model_tests, "Mixed-model Type III tests")
```

| model       | effect              | Sum Sq | Mean Sq | NumDF | DenDF | F value | Pr(\>F) |
|:------------|:--------------------|-------:|--------:|------:|------:|--------:|--------:|
| B_block     | treatment           |  7.319 |   1.830 |     4 |    45 |   6.720 |   0.000 |
| B_block     | site_year           | 30.136 |  15.068 |     2 |    45 |  55.336 |   0.000 |
| B_block     | treatment:site_year |  3.773 |   0.472 |     8 |    45 |   1.732 |   0.117 |
| B           | treatment           |  7.319 |   1.830 |     4 |    45 |   6.720 |   0.000 |
| B           | site_year           | 30.136 |  15.068 |     2 |    45 |  55.336 |   0.000 |
| B           | treatment:site_year |  3.773 |   0.472 |     8 |    45 |   1.732 |   0.117 |
| B_main_plot | treatment           |  7.319 |   1.830 |     4 |    45 |   6.720 |   0.000 |
| B_main_plot | site_year           | 30.136 |  15.068 |     2 |    45 |  55.336 |   0.000 |
| B_main_plot | treatment:site_year |  3.773 |   0.472 |     8 |    45 |   1.732 |   0.117 |

Mixed-model Type III tests

``` r
mod_lm <- lm(seed ~ treatment * site_year, data = dat)
pooled_tests <- as.data.frame(car::Anova(mod_lm, type = 3)) |>
  rownames_to_column("effect")
show_table(pooled_tests, "Pooled-error Type III tests")
```

| effect              |    Sum Sq |  Df |   F value | Pr(\>F) |
|:--------------------|----------:|----:|----------:|--------:|
| (Intercept)         | 25363.425 |   1 | 93146.043 |   0.000 |
| treatment           |     7.319 |   4 |     6.720 |   0.000 |
| site_year           |    30.136 |   2 |    55.336 |   0.000 |
| treatment:site_year |     3.773 |   8 |     1.732 |   0.117 |
| Residuals           |    12.253 |  45 |        NA |      NA |

Pooled-error Type III tests

``` r
show_table(tibble(model = c(names(models), "Pooled LM"),
                  residual_variance = c(vapply(models, function(m) sigma(m)^2, numeric(1)),
                                        sigma(mod_lm)^2)), "Residual variance comparison", 6)
```

| model       | residual_variance |
|:------------|------------------:|
| B_block     |          0.272297 |
| B           |          0.272297 |
| B_main_plot |          0.272297 |
| Pooled LM   |          0.272297 |

Residual variance comparison

``` r
# Same observed means across all models in this balanced complete design.
mean_check <- imap_dfr(c(models, list(Pooled = mod_lm)), function(m, label) {
  as_tibble(emmeans(m, ~ treatment, weights = "equal")) |>
    mutate(model = label, .before = 1)
})
```

    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions

``` r
show_table(mean_check, "Equal-site-year marginal means (g/100 seeds)")
```

| model       | treatment | emmean |    SE |  df | lower.CL | upper.CL |
|:------------|:----------|-------:|------:|----:|---------:|---------:|
| B_block     | RNO       | 20.093 | 0.151 |  45 |   19.789 |   20.396 |
| B_block     | RIM       | 20.290 | 0.151 |  45 |   19.987 |   20.594 |
| B_block     | RIC       | 20.588 | 0.151 |  45 |   20.284 |   20.891 |
| B_block     | TIM       | 20.734 | 0.151 |  45 |   20.431 |   21.038 |
| B_block     | TIC       | 21.096 | 0.151 |  45 |   20.793 |   21.400 |
| B           | RNO       | 20.093 | 0.151 |  45 |   19.789 |   20.396 |
| B           | RIM       | 20.290 | 0.151 |  45 |   19.987 |   20.594 |
| B           | RIC       | 20.588 | 0.151 |  45 |   20.284 |   20.891 |
| B           | TIM       | 20.734 | 0.151 |  45 |   20.431 |   21.038 |
| B           | TIC       | 21.096 | 0.151 |  45 |   20.793 |   21.400 |
| B_main_plot | RNO       | 20.093 | 0.151 |  45 |   19.789 |   20.396 |
| B_main_plot | RIM       | 20.290 | 0.151 |  45 |   19.987 |   20.594 |
| B_main_plot | RIC       | 20.588 | 0.151 |  45 |   20.284 |   20.891 |
| B_main_plot | TIM       | 20.734 | 0.151 |  45 |   20.431 |   21.038 |
| B_main_plot | TIC       | 21.096 | 0.151 |  45 |   20.793 |   21.400 |
| Pooled      | RNO       | 20.093 | 0.151 |  45 |   19.789 |   20.396 |
| Pooled      | RIM       | 20.290 | 0.151 |  45 |   19.987 |   20.594 |
| Pooled      | RIC       | 20.588 | 0.151 |  45 |   20.284 |   20.891 |
| Pooled      | TIM       | 20.734 | 0.151 |  45 |   20.431 |   21.038 |
| Pooled      | TIC       | 21.096 | 0.151 |  45 |   20.793 |   21.400 |

Equal-site-year marginal means (g/100 seeds)

# Residual diagnostics

``` r
old_par <- par(mfrow = c(1, 2))
plot(fitted(mod_lm), resid(mod_lm), xlab = "Fitted seed weight", ylab = "Residual")
abline(h = 0, lty = 2)
qqnorm(resid(mod_lm)); qqline(resid(mod_lm))
```

![](soybean_seed_audit_files/figure-gfm/diagnostics-1.png)<!-- -->

``` r
par(old_par)
residuals_by_site <- dat |> mutate(residual = resid(mod_lm)) |>
  group_by(site_year) |> summarise(n = n(), SD = sd(residual),
     min = min(residual), max = max(residual), .groups = "drop")
show_table(residuals_by_site, "Residual variability by site-year")
```

| site_year |   n |    SD |    min |   max |
|:----------|----:|------:|-------:|------:|
| V_2023    |  20 | 0.368 | -0.519 | 0.738 |
| O2E_2024  |  20 | 0.462 | -1.158 | 0.990 |
| O2W_2024  |  20 | 0.544 | -1.362 | 0.968 |

Residual variability by site-year

``` r
dat |> mutate(residual = resid(mod_lm)) |>
  ggplot(aes(site_year, residual)) + geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 123)) +
  geom_hline(yintercept = 0, linetype = 2) + theme_classic(base_size = 16)
```

![](soybean_seed_audit_files/figure-gfm/diagnostics-2.png)<!-- -->

# Model C: explicit design-based partition

As in the yield audit, paired rolled-minus-tilled differences supply
main-plot uncertainty (9 residual df), and deviations from each
main-plot mean supply subplot uncertainty (27 residual df). This assumes
common variance of paired differences across site-years and common
subplot variance before centering. Cross-system contrast variance is the
sum of orthogonal main-plot and subplot components; use approximate
Satterthwaite df. No pooled five-treatment test is implied by this
partition.

``` r
idx <- combn(seq_along(trt_levels), 2)
pair_weights <- setNames(lapply(seq_len(ncol(idx)), function(i) {
  w <- numeric(5); w[idx[, i]] <- c(1, -1); w
}), apply(idx, 2, function(i) paste(trt_levels[i], collapse = " - ")))
all_weights <- c(weights_list, pair_weights)
```

``` r
fit_design <- function(d, weights = weights_list) {
  wp <- d |> group_by(site_year, block_id, termination) |>
    summarise(wp_mean = mean(seed), .groups = "drop") |>
    pivot_wider(names_from = termination, values_from = wp_mean) |>
    mutate(difference = rolled - tilled)
  wp_fit <- lm(difference ~ site_year, data = wp)
  stopifnot(df.residual(wp_fit) == 9L)
  wp_ms <- sum(resid(wp_fit)^2) / df.residual(wp_fit)
  wp_avg <- mean(wp$difference)
  wp_f <- wp_avg^2 / (wp_ms / nrow(wp))
  wp_int_f <- unname(anova(wp_fit)["site_year", "F value"])

  centered <- d |> group_by(main_plot_id) |>
    mutate(z = seed - mean(seed)) |> ungroup() |>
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
  means <- d |> group_by(treatment) |> summarise(mean = mean(seed), .groups = "drop")
  stopifnot(identical(as.character(means$treatment), trt_levels))
  # Cross-system contrasts: coefficient on the rolled-minus-tilled difference
  # plus within-system centered coefficients. These two components are
  # orthogonal under independent, common-variance subplot errors and
  # independent main-plot/block errors. Satterthwaite combines their uncertainty.
  comparisons <- imap_dfr(weights, function(w, label) {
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
  stopifnot(isTRUE(all.equal(comparisons$estimate[match("Rolled minus tilled systems", comparisons$contrast)], wp_avg)))
  list(tests = tests, comparisons = comparisons, wp = wp, wp_fit = wp_fit,
       centered = centered, wp_ms = wp_ms, sp_ms = sp_ms)
}
c_fit <- fit_design(dat, all_weights)
show_table(c_fit$tests, "Separate design-based omnibus tests")
```

| effect                               | num_df | den_df |      F | p.value |
|:-------------------------------------|-------:|-------:|-------:|--------:|
| System                               |      1 |      9 | 13.771 |   0.005 |
| System x site-year                   |      2 |      9 |  0.888 |   0.445 |
| Management within system             |      3 |     27 |  2.762 |   0.061 |
| Within-system management x site-year |      6 |     27 |  1.895 |   0.118 |

Separate design-based omnibus tests

``` r
show_table(tibble(error = c("Paired main-plot differences", "Centered subplot error"),
                  df = c(9, 27), MS = c(c_fit$wp_ms, c_fit$sp_ms)),
           "Error variance estimates (different scales; not directly comparable)")
```

| error                        |  df |    MS |
|:-----------------------------|----:|------:|
| Paired main-plot differences |   9 | 0.305 |
| Centered subplot error       |  27 | 0.275 |

Error variance estimates (different scales; not directly comparable)

``` r
show_table(c_fit$wp, "Paired block means and differences (g/100 seeds)", 1)
```

| site_year | block_id   | rolled | tilled | difference |
|:----------|:-----------|-------:|-------:|-----------:|
| V_2023    | V_2023_1   |   19.1 |   19.9 |       -0.7 |
| V_2023    | V_2023_2   |   19.2 |   19.6 |       -0.4 |
| V_2023    | V_2023_3   |   19.6 |   20.0 |       -0.3 |
| V_2023    | V_2023_4   |   19.7 |   19.8 |        0.0 |
| O2E_2024  | O2E_2024_1 |   20.4 |   21.5 |       -1.1 |
| O2E_2024  | O2E_2024_2 |   20.8 |   21.4 |       -0.6 |
| O2E_2024  | O2E_2024_3 |   20.5 |   20.8 |       -0.4 |
| O2E_2024  | O2E_2024_4 |   20.6 |   22.0 |       -1.5 |
| O2W_2024  | O2W_2024_1 |   20.7 |   22.1 |       -1.4 |
| O2W_2024  | O2W_2024_2 |   21.1 |   21.4 |       -0.4 |
| O2W_2024  | O2W_2024_3 |   21.5 |   21.0 |        0.5 |
| O2W_2024  | O2W_2024_4 |   20.8 |   21.5 |       -0.8 |

Paired block means and differences (g/100 seeds)

# Verify the previous split-plot analysis

Reproduce the earlier `aov` formula on the same data and compare its
four management tests directly with Model C. The old main-plot error MS
is on an orthogonal subplot-weighted scale: multiply by 5/6 to express
it as a paired main-plot difference variance (1/3 + 1/2). The subplot MS
has the same scale. Verify rather than assume equivalence. Site-year is
evaluated using block means (equal weight across all five subplots, as
in the original block stratum); it is not an independent replication of
calendar years.

``` r
old_aov <- aov(seed ~ treatment * site_year + Error(block_id / termination), data = dat)
print(summary(old_aov))
```

    ## 
    ## Error: block_id
    ##           Df Sum Sq Mean Sq F value   Pr(>F)    
    ## site_year  2 30.136  15.068   87.99 1.24e-06 ***
    ## Residuals  9  1.541   0.171                     
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Error: block_id:termination
    ##                     Df Sum Sq Mean Sq F value  Pr(>F)   
    ## treatment            1  5.044   5.044  13.771 0.00484 **
    ## treatment:site_year  2  0.650   0.325   0.888 0.44467   
    ## Residuals            9  3.296   0.366                   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Error: Within
    ##                     Df Sum Sq Mean Sq F value Pr(>F)  
    ## treatment            3  2.275  0.7585   2.762 0.0614 .
    ## treatment:site_year  6  3.123  0.5205   1.895 0.1183  
    ## Residuals           27  7.416  0.2747                 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
a <- summary(old_aov)
wp <- a[["Error: block_id:termination"]][[1]]
sp <- a[["Error: Within"]][[1]]
# Rows are extracted by trimmed names (aov pads labels).
extract <- function(x, term, column) {
  unname(x[match(term, trimws(rownames(x))), column])
}
reference_tests <- c(extract(wp, "treatment", "F value"),
  extract(wp, "treatment:site_year", "F value"),
  extract(sp, "treatment", "F value"),
  extract(sp, "treatment:site_year", "F value"))
verification <- c_fit$tests |> mutate(previous_F = reference_tests,
  difference_F = F - previous_F, agrees = abs(difference_F) < 1e-7)
show_table(verification, "Explicit Model C versus previous split-plot ANOVA", 8)
```

| effect | num_df | den_df | F | p.value | previous_F | difference_F | agrees |
|:---|---:|---:|---:|---:|---:|---:|:---|
| System | 1 | 9 | 13.7712959 | 0.00483772 | 13.7712959 | 0 | TRUE |
| System x site-year | 2 | 9 | 0.8879824 | 0.44467073 | 0.8879824 | 0 | TRUE |
| Management within system | 3 | 27 | 2.7615240 | 0.06142432 | 2.7615240 | 0 | TRUE |
| Within-system management x site-year | 6 | 27 | 1.8949416 | 0.11828477 | 1.8949416 | 0 | TRUE |

Explicit Model C versus previous split-plot ANOVA

``` r
error_check <- tibble(stratum = c("Main-plot differences", "Subplot"),
  explicit_MS = c(c_fit$wp_ms, c_fit$sp_ms),
  previous_MS_rescaled = c(extract(wp, "Residuals", "Mean Sq") * 5/6,
                           extract(sp, "Residuals", "Mean Sq"))) |>
  mutate(difference = explicit_MS - previous_MS_rescaled)
show_table(error_check, "Compare error variances on the same scale", 8)
```

| stratum               | explicit_MS | previous_MS_rescaled | difference |
|:----------------------|------------:|---------------------:|-----------:|
| Main-plot differences |   0.3052155 |            0.3052155 |          0 |
| Subplot               |   0.2746605 |            0.2746605 |          0 |

Compare error variances on the same scale

``` r
block_means <- dat |> group_by(site_year, block_id) |>
  summarise(seed = mean(seed), .groups = "drop")
site_fit <- lm(seed ~ site_year, data = block_means)
site_test <- as.data.frame(anova(site_fit)) |> rownames_to_column("effect")
show_table(site_test, "Site-year test using block-level means", 6)
```

| effect    |  Df |   Sum Sq |  Mean Sq |  F value | Pr(\>F) |
|:----------|----:|---------:|---------:|---------:|--------:|
| site_year |   2 | 6.027117 | 3.013559 | 87.98875 |   1e-06 |
| Residuals |   9 | 0.308244 | 0.034249 |       NA |      NA |

Site-year test using block-level means

# Treatment contrasts and multiplicity

Use equal site-year weights. These exploratory contrasts retain the
original scientific questions. Compare Model B, pooled LM and Model C
using pointwise 95% intervals. All ten pairs form a separate family with
Holm adjustment; this does not require both split-plot omnibus
components to be significant. Holm-adjusted p-values accompany pointwise
(not simultaneous) intervals. No automatic CLD is generated. A
nonsignificant contrast is not evidence of equivalence. Do not treat
unadjusted comparisons as protected LSD.

``` r
get_mixed <- function(m, label, weights) {
  emm <- emmeans(m, ~ treatment, weights = "equal")
  stopifnot(identical(as.character(as.data.frame(emm)$treatment), trt_levels))
  as_tibble(summary(contrast(emm, method = weights), infer = c(TRUE, TRUE),
                    adjust = "none")) |>
    mutate(model = label, .before = 1) |>
    select(model, contrast, estimate, SE, df, lower.CL, upper.CL, p.value)
}
planned_comparison <- bind_rows(get_mixed(mod_b, "B", weights_list),
  get_mixed(mod_lm, "Pooled", weights_list),
  c_fit$comparisons |> filter(contrast %in% names(weights_list)) |>
    select(-starts_with("v_")))
```

    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions

``` r
pairs_comparison <- bind_rows(get_mixed(mod_b, "B", pair_weights),
  get_mixed(mod_lm, "Pooled", pair_weights),
  c_fit$comparisons |> filter(contrast %in% names(pair_weights)) |>
    select(-starts_with("v_"))) |>
  group_by(model) |> mutate(p_holm = p.adjust(p.value, "holm")) |> ungroup()
```

    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions

``` r
show_table(planned_comparison |> arrange(contrast, model), "Exploratory scientific contrasts", 5)
```

| model | contrast | estimate | SE | df | lower.CL | upper.CL | p.value |
|:---|:---|---:|---:|---:|---:|---:|---:|
| B | RIC - RNO | 0.49497 | 0.21303 | 45.0000 | 0.06590 | 0.92404 | 0.02473 |
| C | RIC - RNO | 0.49497 | 0.21396 | 27.0000 | 0.05597 | 0.93397 | 0.02855 |
| Pooled | RIC - RNO | 0.49497 | 0.21303 | 45.0000 | 0.06590 | 0.92404 | 0.02473 |
| B | RIM - RNO | 0.19756 | 0.21303 | 45.0000 | -0.23151 | 0.62663 | 0.35869 |
| C | RIM - RNO | 0.19756 | 0.21396 | 27.0000 | -0.24144 | 0.63656 | 0.36400 |
| Pooled | RIM - RNO | 0.19756 | 0.21303 | 45.0000 | -0.23151 | 0.62663 | 0.35869 |
| B | Rolled minus tilled systems | -0.59183 | 0.13751 | 45.0000 | -0.86880 | -0.31487 | 0.00009 |
| C | Rolled minus tilled systems | -0.59183 | 0.15948 | 9.0000 | -0.95261 | -0.23106 | 0.00484 |
| Pooled | Rolled minus tilled systems | -0.59183 | 0.13751 | 45.0000 | -0.86880 | -0.31487 | 0.00009 |
| B | Rolled mowing minus tilled mowing | -0.44420 | 0.21303 | 45.0000 | -0.87327 | -0.01514 | 0.04276 |
| C | Rolled mowing minus tilled mowing | -0.44420 | 0.22834 | 27.6565 | -0.91219 | 0.02378 | 0.06196 |
| Pooled | Rolled mowing minus tilled mowing | -0.44420 | 0.21303 | 45.0000 | -0.87327 | -0.01514 | 0.04276 |
| B | TIC - TIM | 0.36183 | 0.21303 | 45.0000 | -0.06724 | 0.79090 | 0.09632 |
| C | TIC - TIM | 0.36183 | 0.21396 | 27.0000 | -0.07717 | 0.80083 | 0.10232 |
| Pooled | TIC - TIM | 0.36183 | 0.21303 | 45.0000 | -0.06724 | 0.79090 | 0.09632 |

Exploratory scientific contrasts

``` r
show_table(pairs_comparison |> arrange(contrast, model), "All pairs: unadjusted and Holm-adjusted tests", 5)
```

| model  | contrast  | estimate |      SE |      df | lower.CL | upper.CL | p.value |  p_holm |
|:-------|:----------|---------:|--------:|--------:|---------:|---------:|--------:|--------:|
| B      | RIC - TIC | -0.50862 | 0.21303 | 45.0000 | -0.93769 | -0.07955 | 0.02122 | 0.14856 |
| C      | RIC - TIC | -0.50862 | 0.22834 | 27.6565 | -0.97661 | -0.04063 | 0.03423 | 0.20540 |
| Pooled | RIC - TIC | -0.50862 | 0.21303 | 45.0000 | -0.93769 | -0.07955 | 0.02122 | 0.14856 |
| B      | RIC - TIM | -0.14679 | 0.21303 | 45.0000 | -0.57586 |  0.28228 | 0.49433 | 0.71738 |
| C      | RIC - TIM | -0.14679 | 0.22834 | 27.6565 | -0.61478 |  0.32120 | 0.52560 | 0.72800 |
| Pooled | RIC - TIM | -0.14679 | 0.21303 | 45.0000 | -0.57586 |  0.28228 | 0.49433 | 0.71738 |
| B      | RIM - RIC | -0.29741 | 0.21303 | 45.0000 | -0.72648 |  0.13166 | 0.16954 | 0.50861 |
| C      | RIM - RIC | -0.29741 | 0.21396 | 27.0000 | -0.73641 |  0.14159 | 0.17586 | 0.52758 |
| Pooled | RIM - RIC | -0.29741 | 0.21303 | 45.0000 | -0.72648 |  0.13166 | 0.16954 | 0.50861 |
| B      | RIM - TIC | -0.80603 | 0.21303 | 45.0000 | -1.23510 | -0.37696 | 0.00045 | 0.00409 |
| C      | RIM - TIC | -0.80603 | 0.22834 | 27.6565 | -1.27402 | -0.33805 | 0.00148 | 0.01328 |
| Pooled | RIM - TIC | -0.80603 | 0.21303 | 45.0000 | -1.23510 | -0.37696 | 0.00045 | 0.00409 |
| B      | RIM - TIM | -0.44420 | 0.21303 | 45.0000 | -0.87327 | -0.01514 | 0.04276 | 0.21379 |
| C      | RIM - TIM | -0.44420 | 0.22834 | 27.6565 | -0.91219 |  0.02378 | 0.06196 | 0.30979 |
| Pooled | RIM - TIM | -0.44420 | 0.21303 | 45.0000 | -0.87327 | -0.01514 | 0.04276 | 0.21379 |
| B      | RNO - RIC | -0.49497 | 0.21303 | 45.0000 | -0.92404 | -0.06590 | 0.02473 | 0.14856 |
| C      | RNO - RIC | -0.49497 | 0.21396 | 27.0000 | -0.93397 | -0.05597 | 0.02855 | 0.19986 |
| Pooled | RNO - RIC | -0.49497 | 0.21303 | 45.0000 | -0.92404 | -0.06590 | 0.02473 | 0.14856 |
| B      | RNO - RIM | -0.19756 | 0.21303 | 45.0000 | -0.62663 |  0.23151 | 0.35869 | 0.71738 |
| C      | RNO - RIM | -0.19756 | 0.21396 | 27.0000 | -0.63656 |  0.24144 | 0.36400 | 0.72800 |
| Pooled | RNO - RIM | -0.19756 | 0.21303 | 45.0000 | -0.62663 |  0.23151 | 0.35869 | 0.71738 |
| B      | RNO - TIC | -1.00359 | 0.21303 | 45.0000 | -1.43266 | -0.57452 | 0.00002 | 0.00024 |
| C      | RNO - TIC | -1.00359 | 0.22834 | 27.6565 | -1.47158 | -0.53560 | 0.00015 | 0.00148 |
| Pooled | RNO - TIC | -1.00359 | 0.21303 | 45.0000 | -1.43266 | -0.57452 | 0.00002 | 0.00024 |
| B      | RNO - TIM | -0.64176 | 0.21303 | 45.0000 | -1.07083 | -0.21269 | 0.00424 | 0.03394 |
| C      | RNO - TIM | -0.64176 | 0.22834 | 27.6565 | -1.10975 | -0.17377 | 0.00898 | 0.07184 |
| Pooled | RNO - TIM | -0.64176 | 0.21303 | 45.0000 | -1.07083 | -0.21269 | 0.00424 | 0.03394 |
| B      | TIM - TIC | -0.36183 | 0.21303 | 45.0000 | -0.79090 |  0.06724 | 0.09632 | 0.38530 |
| C      | TIM - TIC | -0.36183 | 0.21396 | 27.0000 | -0.80083 |  0.07717 | 0.10232 | 0.40929 |
| Pooled | TIM - TIC | -0.36183 | 0.21303 | 45.0000 | -0.79090 |  0.06724 | 0.09632 | 0.38530 |

All pairs: unadjusted and Holm-adjusted tests

``` r
# Verify against existing exported pairwise results when available.
ref_file <- here("output", "tables", "soybean_seed_weight", "split_plot_contrast_sensitivity.csv")
if (file.exists(ref_file)) {
  old_pairs <- read_csv(ref_file, show_col_types = FALSE) |>
    transmute(contrast = recode(contrast, "Rolled minus tilled packages" = "Rolled minus tilled systems"),
              old_SE = split_plot_SE, old_df = split_plot_df, old_p = split_plot_p)
  old_check <- c_fit$comparisons |> inner_join(old_pairs, by = "contrast") |>
    transmute(contrast, SE_difference = SE - old_SE, df_difference = df - old_df,
              p_difference = p.value - old_p)
  show_table(old_check, "Explicit Model C versus committed contrast results", 8)
}
```

| contrast                    | SE_difference | df_difference | p_difference |
|:----------------------------|--------------:|--------------:|-------------:|
| Rolled minus tilled systems |             0 |             0 |            0 |
| RNO - RIM                   |             0 |             0 |            0 |
| RNO - RIC                   |             0 |             0 |            0 |
| RNO - TIM                   |             0 |             0 |            0 |
| RNO - TIC                   |             0 |             0 |            0 |
| RIM - RIC                   |             0 |             0 |            0 |
| RIM - TIM                   |             0 |             0 |            0 |
| RIM - TIC                   |             0 |             0 |            0 |
| RIC - TIM                   |             0 |             0 |            0 |
| RIC - TIC                   |             0 |             0 |            0 |
| TIM - TIC                   |             0 |             0 |            0 |

Explicit Model C versus committed contrast results

# Original-assignment sensitivity

``` r
assigned <- dat |> mutate(treatment = treatment_assigned)
c_assigned <- fit_design(assigned, all_weights)
b_assigned <- update(mod_b, data = assigned)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
assignment_tests <- bind_rows(c_fit$tests |> mutate(assignment = "Implemented"),
  c_assigned$tests |> mutate(assignment = "Assigned"))
assignment_contrasts <- bind_rows(c_fit$comparisons |> mutate(assignment = "Implemented"),
  c_assigned$comparisons |> mutate(assignment = "Assigned")) |>
  mutate(kind = if_else(contrast %in% names(pair_weights), "All pairs", "Planned")) |>
  group_by(assignment, kind) |>
  mutate(p_holm = if (first(kind) == "All pairs") p.adjust(p.value, "holm") else NA_real_) |>
  ungroup()
assignment_B <- bind_rows(get_mixed(mod_b, "B", all_weights) |> mutate(assignment = "Implemented"),
  get_mixed(b_assigned, "B", all_weights) |> mutate(assignment = "Assigned"))
```

    ## NOTE: Results may be misleading due to involvement in interactions

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
show_table(assignment_tests, "Model C omnibus tests by assignment", 5)
```

| effect | num_df | den_df | F | p.value | assignment |
|:---|---:|---:|---:|---:|:---|
| System | 1 | 9 | 13.77130 | 0.00484 | Implemented |
| System x site-year | 2 | 9 | 0.88798 | 0.44467 | Implemented |
| Management within system | 3 | 27 | 2.76152 | 0.06142 | Implemented |
| Within-system management x site-year | 6 | 27 | 1.89494 | 0.11828 | Implemented |
| System | 1 | 9 | 13.77130 | 0.00484 | Assigned |
| System x site-year | 2 | 9 | 0.88798 | 0.44467 | Assigned |
| Management within system | 3 | 27 | 0.80539 | 0.50188 | Assigned |
| Within-system management x site-year | 6 | 27 | 0.64247 | 0.69546 | Assigned |

Model C omnibus tests by assignment

``` r
show_table(assignment_contrasts |> filter(kind == "Planned") |> arrange(contrast, assignment),
           "Model C planned comparisons by assignment", 5)
```

| model | contrast | estimate | SE | df | lower.CL | upper.CL | p.value | v_main_plot | v_subplot | assignment | kind | p_holm |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|---:|
| C | RIC - RNO | 0.14440 | 0.25336 | 27.00000 | -0.37545 | 0.66424 | 0.57344 | 0.00000 | 0.06419 | Assigned | Planned | NA |
| C | RIC - RNO | 0.49497 | 0.21396 | 27.00000 | 0.05597 | 0.93397 | 0.02855 | 0.00000 | 0.04578 | Implemented | Planned | NA |
| C | RIM - RNO | 0.02227 | 0.25336 | 27.00000 | -0.49758 | 0.54212 | 0.93061 | 0.00000 | 0.06419 | Assigned | Planned | NA |
| C | RIM - RNO | 0.19756 | 0.21396 | 27.00000 | -0.24144 | 0.63656 | 0.36400 | 0.00000 | 0.04578 | Implemented | Planned | NA |
| C | Rolled minus tilled systems | -0.59183 | 0.15948 | 9.00000 | -0.95261 | -0.23106 | 0.00484 | 0.02543 | 0.00000 | Assigned | Planned | NA |
| C | Rolled minus tilled systems | -0.59183 | 0.15948 | 9.00000 | -0.95261 | -0.23106 | 0.00484 | 0.02543 | 0.00000 | Implemented | Planned | NA |
| C | Rolled mowing minus tilled mowing | -0.44420 | 0.25076 | 31.93444 | -0.95502 | 0.06661 | 0.08603 | 0.02543 | 0.03744 | Assigned | Planned | NA |
| C | Rolled mowing minus tilled mowing | -0.44420 | 0.22834 | 27.65650 | -0.91219 | 0.02378 | 0.06196 | 0.02543 | 0.02670 | Implemented | Planned | NA |
| C | TIC - TIM | 0.36183 | 0.25336 | 27.00000 | -0.15802 | 0.88168 | 0.16472 | 0.00000 | 0.06419 | Assigned | Planned | NA |
| C | TIC - TIM | 0.36183 | 0.21396 | 27.00000 | -0.07717 | 0.80083 | 0.10232 | 0.00000 | 0.04578 | Implemented | Planned | NA |

Model C planned comparisons by assignment

``` r
show_table(assignment_contrasts |> filter(kind == "All pairs") |> arrange(contrast, assignment),
           "Model C pairwise comparisons by assignment", 5)
```

| model | contrast | estimate | SE | df | lower.CL | upper.CL | p.value | v_main_plot | v_subplot | assignment | kind | p_holm |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|---:|
| C | RIC - TIC | -0.68391 | 0.25076 | 31.93444 | -1.19472 | -0.17309 | 0.01028 | 0.02543 | 0.03744 | Assigned | All pairs | 0.08228 |
| C | RIC - TIC | -0.50862 | 0.22834 | 27.65650 | -0.97661 | -0.04063 | 0.03423 | 0.02543 | 0.02670 | Implemented | All pairs | 0.20540 |
| C | RIC - TIM | -0.32208 | 0.25076 | 31.93444 | -0.83289 | 0.18874 | 0.20823 | 0.02543 | 0.03744 | Assigned | All pairs | 0.83293 |
| C | RIC - TIM | -0.14679 | 0.22834 | 27.65650 | -0.61478 | 0.32120 | 0.52560 | 0.02543 | 0.02670 | Implemented | All pairs | 0.72800 |
| C | RIM - RIC | -0.12213 | 0.25336 | 27.00000 | -0.64197 | 0.39772 | 0.63367 | 0.00000 | 0.06419 | Assigned | All pairs | 1.00000 |
| C | RIM - RIC | -0.29741 | 0.21396 | 27.00000 | -0.73641 | 0.14159 | 0.17586 | 0.00000 | 0.04578 | Implemented | All pairs | 0.52758 |
| C | RIM - TIC | -0.80603 | 0.25076 | 31.93444 | -1.31685 | -0.29522 | 0.00299 | 0.02543 | 0.03744 | Assigned | All pairs | 0.02687 |
| C | RIM - TIC | -0.80603 | 0.22834 | 27.65650 | -1.27402 | -0.33805 | 0.00148 | 0.02543 | 0.02670 | Implemented | All pairs | 0.01328 |
| C | RIM - TIM | -0.44420 | 0.25076 | 31.93444 | -0.95502 | 0.06661 | 0.08603 | 0.02543 | 0.03744 | Assigned | All pairs | 0.51617 |
| C | RIM - TIM | -0.44420 | 0.22834 | 27.65650 | -0.91219 | 0.02378 | 0.06196 | 0.02543 | 0.02670 | Implemented | All pairs | 0.30979 |
| C | RNO - RIC | -0.14440 | 0.25336 | 27.00000 | -0.66424 | 0.37545 | 0.57344 | 0.00000 | 0.06419 | Assigned | All pairs | 1.00000 |
| C | RNO - RIC | -0.49497 | 0.21396 | 27.00000 | -0.93397 | -0.05597 | 0.02855 | 0.00000 | 0.04578 | Implemented | All pairs | 0.19986 |
| C | RNO - RIM | -0.02227 | 0.25336 | 27.00000 | -0.54212 | 0.49758 | 0.93061 | 0.00000 | 0.06419 | Assigned | All pairs | 1.00000 |
| C | RNO - RIM | -0.19756 | 0.21396 | 27.00000 | -0.63656 | 0.24144 | 0.36400 | 0.00000 | 0.04578 | Implemented | All pairs | 0.72800 |
| C | RNO - TIC | -0.82830 | 0.25076 | 31.93444 | -1.33912 | -0.31749 | 0.00236 | 0.02543 | 0.03744 | Assigned | All pairs | 0.02363 |
| C | RNO - TIC | -1.00359 | 0.22834 | 27.65650 | -1.47158 | -0.53560 | 0.00015 | 0.02543 | 0.02670 | Implemented | All pairs | 0.00148 |
| C | RNO - TIM | -0.46648 | 0.25076 | 31.93444 | -0.97729 | 0.04434 | 0.07208 | 0.02543 | 0.03744 | Assigned | All pairs | 0.50455 |
| C | RNO - TIM | -0.64176 | 0.22834 | 27.65650 | -1.10975 | -0.17377 | 0.00898 | 0.02543 | 0.02670 | Implemented | All pairs | 0.07184 |
| C | TIM - TIC | -0.36183 | 0.25336 | 27.00000 | -0.88168 | 0.15802 | 0.16472 | 0.00000 | 0.06419 | Assigned | All pairs | 0.82360 |
| C | TIM - TIC | -0.36183 | 0.21396 | 27.00000 | -0.80083 | 0.07717 | 0.10232 | 0.00000 | 0.04578 | Implemented | All pairs | 0.40929 |

Model C pairwise comparisons by assignment

# Decisions for review

The original analysis withheld five-treatment letters because both
omnibus strata did not pass its protected-LSD rule. That is a display
decision, not an absence of treatment differences. Consider reporting
the system contrast, within-system omnibus test and exploratory
comparisons separately. If a five-treatment display is desired, discuss
Holm-adjusted pairwise inference and consistency with the
manuscript-wide multiplicity strategy before changing the production
figures. Retain the full mixed model as a diagnostic reference; use
design-based inference if justified by the diagnostics and boundary
estimates. Do not choose a method because of its p-values.

# Export audit tables

``` r
out <- here("output", "tables", "soybean_seed_audit")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
outputs <- list(model_checks = model_checks, variance_components = variance_components,
  mixed_tests = model_tests, pooled_tests = pooled_tests, means = mean_check,
  residual_summary = residuals_by_site, design_tests = c_fit$tests,
  verification = verification, error_check = error_check, site_test = site_test,
  planned_comparison = planned_comparison, pairs_comparison = pairs_comparison,
  assignment_tests = assignment_tests, assignment_contrasts = assignment_contrasts,
  assignment_B = assignment_B)
if (exists("old_check")) outputs$previous_contrast_check <- old_check
iwalk(outputs, function(x, name) write_csv(x, file.path(out, paste0(name, ".csv"))))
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
    ## [19] carData_3.0-5       htmltools_0.5.8.1   yaml_2.3.10        
    ## [22] Formula_1.2-5       crayon_1.5.3        car_3.1-3          
    ## [25] pillar_1.11.1       nloptr_2.2.1        MASS_7.3-65        
    ## [28] reformulas_0.4.4    abind_1.4-8         boot_1.3-32        
    ## [31] multcomp_1.4-29     nlme_3.1-168        tidyselect_1.2.1   
    ## [34] digest_0.6.37       mvtnorm_1.3-3       stringi_1.8.7      
    ## [37] labeling_0.4.3      splines_4.5.2       rprojroot_2.1.1    
    ## [40] fastmap_1.2.0       grid_4.5.2          cli_3.6.5          
    ## [43] magrittr_2.0.4      survival_3.8-3      TH.data_1.1-4      
    ## [46] withr_3.0.2         scales_1.4.0        bit64_4.6.0-1      
    ## [49] timechange_0.3.0    estimability_1.5.1  rmarkdown_2.30     
    ## [52] bit_4.6.0           zoo_1.8-14          hms_1.1.4          
    ## [55] coda_0.19-4.1       evaluate_1.0.5      knitr_1.50         
    ## [58] rbibutils_2.3       rlang_1.1.6         Rcpp_1.1.0         
    ## [61] xtable_1.8-4        glue_1.8.0          vroom_1.6.6        
    ## [64] rstudioapi_0.17.1   minqa_1.2.8         R6_2.6.1
