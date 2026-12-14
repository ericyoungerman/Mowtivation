Mowtivation: in-row weed biomass audit
================

- [Question and experimental design](#question-and-experimental-design)
- [Setup](#setup)
- [Import and verify data](#import-and-verify-data)
- [Observed distributions](#observed-distributions)
- [Model B: Gaussian mixed-model
  candidates](#model-b-gaussian-mixed-model-candidates)
- [Mixed-model diagnostics](#mixed-model-diagnostics)
- [Mixed-model treatment estimates and
  contrasts](#mixed-model-treatment-estimates-and-contrasts)
- [Model C: explicit design-based
  partition](#model-c-explicit-design-based-partition)
  - [Check against existing Field V
    analysis](#check-against-existing-field-v-analysis)
  - [Design-based diagnostics](#design-based-diagnostics)
- [Compare candidate inference on the same
  scale](#compare-candidate-inference-on-the-same-scale)
- [Original-assignment sensitivity](#original-assignment-sensitivity)
- [Decisions for review](#decisions-for-review)
- [Export audit tables](#export-audit-tables)
- [Reproducibility](#reproducibility)

# Question and experimental design

Can we estimate defensible management-system differences in in-row weed
biomass across the three site-years? This audit is separate from
`weed_biomass.Rmd` and uses the validated candidate dataset. It does not
replace any manuscript results.

The split-plot RCBD has four blocks per site-year, with two tilled and
three rolled subplots per block. Site-year is fixed. Management is not
fully crossed with termination method. Implemented treatment is the
reference analysis; original assignments provide a sensitivity analysis.
The system contrast compares the represented management systems, not
termination alone.

The committed weed analysis found that both full Tweedie log-link models
passed its optimizer/Hessian checks but had extremely unstable estimates
for the all-zero O2 East RNO cell (log means -36.33 and -48.53; SE
approximately 11,982 and 15,166). This is an estimation problem, not
simply nonconvergence. The previous log1p model also had tail
departures. We therefore do not repeat those fits here. See
`analysis/weed_biomass.md`, Supplementary reassessment: in-row weed
biomass. The square-root transformation is a candidate, not a guaranteed
solution. No model is accepted on the basis of a significant p-value.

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
systems <- c("rolled", "rolled", "rolled", "tilled", "tilled")
planned <- list(
  "TIC - TIM" = c(0, 0, 0, -1, 1),
  "RIM - RNO" = c(-1, 1, 0, 0, 0),
  "RIC - RNO" = c(-1, 0, 1, 0, 0),
  "Rolled minus tilled systems" = c(1/3, 1/3, 1/3, -1/2, -1/2),
  "Rolled mowing minus tilled mowing" = c(0, 1, 0, -1, 0)
)
pair_index <- combn(seq_along(trt_levels), 2)
pair_weights <- setNames(lapply(seq_len(ncol(pair_index)), function(i) {
  w <- numeric(5); w[pair_index[, i]] <- c(1, -1); w
}), apply(pair_index, 2, function(i) paste(trt_levels[i], collapse = " - ")))
out <- here("output", "tables", "inrow_weed_biomass_audit")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
```

# Import and verify data

``` r
input <- here("data", "processed", "combined_processed_audit.rds")
baseline <- here("data", "processed", "combined_processed.rds")
stopifnot(file.exists(input), file.exists(baseline))
raw <- readRDS(input)
old <- readRDS(baseline)
stopifnot(all(names(old) %in% names(raw)), nrow(old) == nrow(raw),
          all(vapply(names(old), function(x) identical(old[[x]], raw[[x]]), logical(1))))
show_table(tibble(file = basename(c(input, baseline)),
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
            treatment_deviation, biomass = inrow_weed_biomass_kg_ha)
stopifnot(!anyNA(dat), all(is.finite(dat$biomass)), all(dat$biomass >= 0),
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
```

# Observed distributions

Biomass remains on the existing whole-quadrat area basis (kg/ha). A zero
is an observed zero, not missing data. Site-year panels use different
y-axis scales so the low-biomass 2024 observations remain visible. The
observed means and SEs are descriptive, not model-based treatment
contrast uncertainty.

``` r
observed <- dat |> group_by(site_year, treatment) |>
  summarise(n = n(), zeros = sum(biomass == 0), mean = mean(biomass),
            SD = sd(biomass), SE = SD/sqrt(n), median = median(biomass),
            min = min(biomass), max = max(biomass), .groups = "drop")
show_table(observed, "Observed in-row biomass (kg/ha)")
```

| site_year | treatment |   n | zeros |    mean |      SD |      SE | median |   min |    max |
|:----------|:----------|----:|------:|--------:|--------:|--------:|-------:|------:|-------:|
| V_2023    | RNO       |   4 |     0 |  24.225 |   8.201 |   4.100 |  25.90 |  13.2 |   31.9 |
| V_2023    | RIM       |   4 |     0 | 125.850 | 107.343 |  53.671 | 110.40 |  19.0 |  263.6 |
| V_2023    | RIC       |   4 |     0 | 170.050 | 126.495 |  63.247 | 195.75 |   9.9 |  278.8 |
| V_2023    | TIM       |   4 |     0 | 662.200 | 342.280 | 171.140 | 569.80 | 380.0 | 1129.2 |
| V_2023    | TIC       |   4 |     0 | 849.875 | 310.682 | 155.341 | 735.75 | 619.5 | 1308.5 |
| O2E_2024  | RNO       |   4 |     4 |   0.000 |   0.000 |   0.000 |   0.00 |   0.0 |    0.0 |
| O2E_2024  | RIM       |   4 |     3 |   0.125 |   0.250 |   0.125 |   0.00 |   0.0 |    0.5 |
| O2E_2024  | RIC       |   4 |     3 |   0.550 |   1.100 |   0.550 |   0.00 |   0.0 |    2.2 |
| O2E_2024  | TIM       |   4 |     0 |  16.850 |   9.984 |   4.992 |  18.30 |   4.1 |   26.7 |
| O2E_2024  | TIC       |   4 |     1 |  63.350 | 114.545 |  57.273 |   9.20 |   0.0 |  235.0 |
| O2W_2024  | RNO       |   4 |     2 |  30.325 |  50.844 |  25.422 |   7.75 |   0.0 |  105.8 |
| O2W_2024  | RIM       |   4 |     1 |  65.025 | 122.812 |  61.406 |   5.50 |   0.0 |  249.1 |
| O2W_2024  | RIC       |   4 |     3 |  53.825 | 107.650 |  53.825 |   0.00 |   0.0 |  215.3 |
| O2W_2024  | TIM       |   4 |     0 |  48.975 |  35.087 |  17.543 |  51.20 |   5.1 |   88.4 |
| O2W_2024  | TIC       |   4 |     1 |  11.700 |  21.945 |  10.972 |   1.10 |   0.0 |   44.6 |

Observed in-row biomass (kg/ha)

``` r
stopifnot(sum(observed$zeros) == 18L)
show_table(dat |> group_by(site_year) |>
             summarise(n = n(), zeros = sum(biomass == 0), mean = mean(biomass),
                       SD = sd(biomass), .groups = "drop"), "Site-year summaries")
```

| site_year |   n | zeros |    mean |      SD |
|:----------|----:|------:|--------:|--------:|
| V_2023    |  20 |     0 | 366.440 | 388.167 |
| O2E_2024  |  20 |    11 |  16.175 |  52.124 |
| O2W_2024  |  20 |     7 |  41.970 |  72.547 |

Site-year summaries

``` r
dat |> ggplot(aes(treatment, biomass)) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 123), size = 2) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 4) +
  facet_wrap(~site_year, scales = "free_y") +
  labs(x = "Management system", y = "In-row weed biomass (kg/ha)") +
  theme_classic(base_size = 16)
```

![](inrow_weed_biomass_audit_files/figure-gfm/observed-plot-1.png)<!-- -->

# Model B: Gaussian mixed-model candidates

Fit the same fixed effects and design-informed random intercepts as the
yield audit. Compare raw and square-root scales, with common and
site-year-specific residual variance. The square root permits zero
observations without a log-link boundary. On that scale, differences
refer to mean square roots, not differences in arithmetic biomass or
ratios. Squaring a transformed mean does not generally recover the
arithmetic mean. Do not compare AIC across response transformations. The
`lme` models use the same nested grouping structure as `lmer`; their
default containment df are not identical to Satterthwaite df. Model C
provides an independent check. Warnings are recorded; a fitted object is
not proof of adequacy. No random effect is removed automatically.

``` r
specs <- tribble(
  ~model, ~scale, ~variance,
  "B_raw", "Raw", "Common",
  "B_sqrt", "Square root", "Common",
  "B_raw_hetero", "Raw", "Site-year",
  "B_sqrt_hetero", "Square root", "Site-year"
)
fit_one <- function(d, scale, variance) {
  d <- d |> mutate(value = if (scale == "Raw") biomass else sqrt(biomass))
  notes <- character()
  fit <- tryCatch(withCallingHandlers({
    if (variance == "Common") {
      lmer(value ~ treatment * site_year + (1 | block_id) + (1 | main_plot_id),
           data = d, REML = TRUE)
    } else {
      nlme::lme(value ~ treatment * site_year, data = d,
                random = ~1 | block_id/main_plot_id,
                weights = nlme::varIdent(form = ~1 | site_year),
                method = "REML", control = nlme::lmeControl(msMaxIter = 200))
    }
  }, warning = function(w) {
    notes <<- c(notes, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = identity)
  list(fit = fit, warnings = notes, data = d)
}
fits <- setNames(lapply(seq_len(nrow(specs)), function(i) {
  fit_one(dat, specs$scale[i], specs$variance[i])
}), specs$model)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
fit_status <- imap_dfr(fits, function(obj, label) {
  m <- obj$fit
  ok <- !inherits(m, "error")
  is_lmer <- inherits(m, "merMod")
  msg <- if (is_lmer) paste(m@optinfo$conv$lme4$messages, collapse = "; ") else ""
  tibble(model = label, fitted = ok,
         singular_lmer = if (is_lmer) lme4::isSingular(m) else NA,
         optimizer_code = if (is_lmer) paste(m@optinfo$conv$opt, collapse = "; ") else NA_character_,
         lme_apVar_ok = if (inherits(m, "lme")) is.matrix(m$apVar) &&
           all(is.finite(m$apVar)) && all(eigen(m$apVar, symmetric = TRUE, only.values = TRUE)$values > 0) else NA,
         AIC = if (ok) AIC(m) else NA_real_,
         messages = paste(c(obj$warnings, msg, if (!ok) conditionMessage(m)), collapse = "; "))
}) |> left_join(specs, by = "model")
show_table(fit_status, "Fit status (AIC only comparable within scale)")
```

| model | fitted | singular_lmer | optimizer_code | lme_apVar_ok | AIC | messages | scale | variance |
|:---|:---|:---|:---|:---|---:|:---|:---|:---|
| B_raw | TRUE | TRUE | 0 | NA | 647.548 | boundary (singular) fit: see help(‘isSingular’) | Raw | Common |
| B_sqrt | TRUE | FALSE | 0 | NA | 337.836 |  | Square root | Common |
| B_raw_hetero | TRUE | NA | NA | TRUE | 614.258 |  | Raw | Site-year |
| B_sqrt_hetero | TRUE | NA | NA | TRUE | 340.212 |  | Square root | Site-year |

Fit status (AIC only comparable within scale)

``` r
variance_components <- imap_dfr(fits, function(obj, label) {
  m <- obj$fit
  if (inherits(m, "error")) return(tibble())
  if (inherits(m, "merMod")) {
    as.data.frame(VarCorr(m)) |> transmute(model = label, component = grp, SD = sdcor)
  } else {
    v <- nlme::VarCorr(m)
    tibble(model = label, component = c("block_id", "main_plot_id", "Residual"),
           SD = suppressWarnings(as.numeric(v[, "StdDev"]))[!is.na(suppressWarnings(as.numeric(v[, "StdDev"])))])
  }
})
show_table(variance_components, "Random effects and reference residual SD (model scale)")
```

| model         | component    |      SD |
|:--------------|:-------------|--------:|
| B_raw         | main_plot_id |   0.000 |
| B_raw         | block_id     |  47.070 |
| B_raw         | Residual     | 129.673 |
| B_sqrt        | main_plot_id |   1.468 |
| B_sqrt        | block_id     |   2.412 |
| B_sqrt        | Residual     |   3.736 |
| B_raw_hetero  | block_id     |  24.104 |
| B_raw_hetero  | main_plot_id |  42.589 |
| B_raw_hetero  | Residual     |  47.972 |
| B_sqrt_hetero | block_id     |   2.070 |
| B_sqrt_hetero | main_plot_id |   2.108 |
| B_sqrt_hetero | Residual     |   3.136 |

Random effects and reference residual SD (model scale)

``` r
for (label in names(fits)) {
  m <- fits[[label]]$fit
  if (inherits(m, "lme")) {
    cat("\n", label, ": residual SD multipliers by site-year\n")
    print(coef(m$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE))
  }
}
```

    ## 
    ##  B_raw_hetero : residual SD multipliers by site-year
    ##  O2E_2024  O2W_2024    V_2023 
    ## 1.0000000 0.8194472 4.5065669 
    ## 
    ##  B_sqrt_hetero : residual SD multipliers by site-year
    ## O2E_2024 O2W_2024   V_2023 
    ## 1.000000 1.008470 1.424932

``` r
# Capture inference failures rather than suppressing them or stopping the audit.
inference_errors <- tibble(model = character(), stage = character(), message = character())
safe_inference <- function(expr, label, stage) {
  tryCatch(expr, error = function(e) {
    inference_errors <<- bind_rows(inference_errors, tibble(model = label, stage = stage,
                                                           message = conditionMessage(e)))
    tibble()
  })
}
mixed_tests <- imap_dfr(fits, function(obj, label) {
  m <- obj$fit
  if (inherits(m, "error")) return(tibble())
  safe_inference({
    if (inherits(m, "merMod")) {
      as.data.frame(anova(m, type = 3, ddf = "Satterthwaite")) |>
        rownames_to_column("effect") |>
        transmute(effect, num_df = NumDF, den_df = DenDF, F = `F value`, p.value = `Pr(>F)`)
    } else {
      as.data.frame(anova(m, type = "marginal")) |>
        rownames_to_column("effect") |>
        filter(effect != "(Intercept)") |>
        transmute(effect, num_df = numDF, den_df = denDF, F = `F-value`, p.value = `p-value`)
    }
  } |> mutate(model = label, .before = 1), label, "omnibus")
})
show_table(mixed_tests, "Candidate omnibus tests (not model selection criteria)")
```

| model         | effect              | num_df | den_df |      F | p.value |
|:--------------|:--------------------|-------:|-------:|-------:|--------:|
| B_raw         | treatment           |      4 | 36.000 | 11.378 |   0.000 |
| B_raw         | site_year           |      2 |  9.000 | 27.322 |   0.000 |
| B_raw         | treatment:site_year |      8 | 36.000 | 10.353 |   0.000 |
| B_sqrt        | treatment           |      4 | 24.127 | 11.604 |   0.000 |
| B_sqrt        | site_year           |      2 |  8.925 | 24.122 |   0.000 |
| B_sqrt        | treatment:site_year |      8 | 24.127 |  6.572 |   0.000 |
| B_raw_hetero  | treatment           |      4 | 24.000 |  9.163 |   0.000 |
| B_raw_hetero  | site_year           |      2 |  9.000 | 19.541 |   0.001 |
| B_raw_hetero  | treatment:site_year |      8 | 24.000 |  5.534 |   0.001 |
| B_sqrt_hetero | treatment           |      4 | 24.000 |  9.489 |   0.000 |
| B_sqrt_hetero | site_year           |      2 |  9.000 | 23.749 |   0.000 |
| B_sqrt_hetero | treatment:site_year |      8 | 24.000 |  5.009 |   0.001 |

Candidate omnibus tests (not model selection criteria)

# Mixed-model diagnostics

Examine residual patterns, tails, standardized residual spread by
site-year, and fitted values for the all-zero cell. A Gaussian model can
predict negative biomass or square roots; this matters for adequacy,
especially at low biomass. Residuals are conditional on random effects.
With small cells, diagnostics have limited power. Do not use formal
normality tests as a sole decision rule.

``` r
resid_data <- imap_dfr(fits, function(obj, label) {
  m <- obj$fit
  if (inherits(m, "error")) return(tibble())
  r <- if (inherits(m, "lme")) resid(m, type = "normalized") else resid(m)/sigma(m)
  obj$data |> mutate(model = label, fitted = as.numeric(fitted(m)),
                     std_resid = as.numeric(r))
})
for (label in unique(resid_data$model)) {
  d <- resid_data |> filter(model == label)
  print(ggplot(d, aes(fitted, std_resid, colour = site_year)) +
    geom_hline(yintercept = 0, linetype = 2) + geom_point(size = 2) +
    facet_wrap(~site_year, scales = "free_x") +
    labs(title = label, x = "Conditional fitted value (model scale)", y = "Standardized residual") +
    theme_classic(base_size = 16) + theme(legend.position = "none"))
  print(ggplot(d, aes(sample = std_resid)) + stat_qq() + stat_qq_line() +
    facet_wrap(~site_year) + labs(title = label) + theme_classic(base_size = 16))
}
```

![](inrow_weed_biomass_audit_files/figure-gfm/mixed-diagnostics-1.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/mixed-diagnostics-2.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/mixed-diagnostics-3.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/mixed-diagnostics-4.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/mixed-diagnostics-5.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/mixed-diagnostics-6.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/mixed-diagnostics-7.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/mixed-diagnostics-8.png)<!-- -->

``` r
if (nrow(resid_data)) {
  residual_summary <- resid_data |> group_by(model, site_year, termination) |>
    summarise(n = n(), SD = sd(std_resid), max_abs = max(abs(std_resid)),
              negative_fitted = sum(fitted < 0), .groups = "drop")
} else residual_summary <- tibble()
show_table(residual_summary, "Conditional residual summary")
```

| model         | site_year | termination |   n |    SD | max_abs | negative_fitted |
|:--------------|:----------|:------------|----:|------:|--------:|----------------:|
| B_raw         | V_2023    | rolled      |  12 | 0.529 |   0.860 |               1 |
| B_raw         | V_2023    | tilled      |   8 | 2.163 |   3.334 |               0 |
| B_raw         | O2E_2024  | rolled      |  12 | 0.057 |   0.099 |               9 |
| B_raw         | O2E_2024  | tilled      |   8 | 0.543 |   1.225 |               0 |
| B_raw         | O2W_2024  | rolled      |  12 | 0.534 |   1.144 |               0 |
| B_raw         | O2W_2024  | tilled      |   8 | 0.222 |   0.362 |               1 |
| B_raw_hetero  | V_2023    | rolled      |  12 | 0.371 |   0.661 |               0 |
| B_raw_hetero  | V_2023    | tilled      |   8 | 1.353 |   2.081 |               0 |
| B_raw_hetero  | O2E_2024  | rolled      |  12 | 0.041 |   0.078 |               9 |
| B_raw_hetero  | O2E_2024  | tilled      |   8 | 1.238 |   2.475 |               3 |
| B_raw_hetero  | O2W_2024  | rolled      |  12 | 0.819 |   1.756 |               3 |
| B_raw_hetero  | O2W_2024  | tilled      |   8 | 0.647 |   0.994 |               0 |
| B_sqrt        | V_2023    | rolled      |  12 | 0.793 |   1.325 |               0 |
| B_sqrt        | V_2023    | tilled      |   8 | 1.173 |   1.736 |               0 |
| B_sqrt        | O2E_2024  | rolled      |  12 | 0.137 |   0.283 |               6 |
| B_sqrt        | O2E_2024  | tilled      |   8 | 1.081 |   2.188 |               0 |
| B_sqrt        | O2W_2024  | rolled      |  12 | 0.775 |   1.506 |               0 |
| B_sqrt        | O2W_2024  | tilled      |   8 | 0.814 |   1.306 |               0 |
| B_sqrt_hetero | V_2023    | rolled      |  12 | 0.682 |   1.197 |               0 |
| B_sqrt_hetero | V_2023    | tilled      |   8 | 0.999 |   1.502 |               0 |
| B_sqrt_hetero | O2E_2024  | rolled      |  12 | 0.132 |   0.250 |               5 |
| B_sqrt_hetero | O2E_2024  | tilled      |   8 | 1.251 |   2.408 |               0 |
| B_sqrt_hetero | O2W_2024  | rolled      |  12 | 0.712 |   1.381 |               0 |
| B_sqrt_hetero | O2W_2024  | tilled      |   8 | 0.894 |   1.474 |               0 |

Conditional residual summary

# Mixed-model treatment estimates and contrasts

Use equal site-year weights for overall contrasts. Because treatment
effects may vary across environments, also calculate contrasts within
each site-year. For `lmer` use Satterthwaite df; for `lme` use
containment df. The unadjusted planned and all-pairwise results are
exploratory, not protected Fisher LSD. Holm-adjusted p-values for all
ten pairs within each site-year (or overall) are also supplied. No CLDs
are generated until a model is scientifically accepted and an
inferential strategy agreed. Report contrasts on their fitted scale, not
as raw biomass differences when transformed.

``` r
get_emm <- function(m, by_site, d) {
  f <- if (by_site) ~ treatment | site_year else ~ treatment
  if (inherits(m, "lme")) emmeans(m, f, data = d, weights = "equal", mode = "containment")
  else emmeans(m, f, data = d, weights = "equal", lmer.df = "satterthwaite")
}
get_mixed <- function(obj, label, by_site, kind) {
  if (inherits(obj$fit, "error")) return(tibble())
  safe_inference({
    emm <- get_emm(obj$fit, by_site, obj$data)
    stopifnot(identical(unique(as.character(as.data.frame(emm)$treatment)), trt_levels))
    if (kind == "means") {
      ans <- as_tibble(summary(emm, infer = c(TRUE, FALSE), adjust = "none"))
    } else {
      ww <- if (kind == "planned") planned else pair_weights
      ans <- as_tibble(summary(contrast(emm, method = ww), infer = c(TRUE, TRUE), adjust = "none"))
    }
    if (!by_site) ans$site_year <- "Overall"
    ans |> mutate(site_year = as.character(site_year), model = label, .before = 1)
  }, label, paste(kind, if (by_site) "site-year" else "overall"))
}
mixed_means <- imap_dfr(fits, function(obj, label) bind_rows(
  get_mixed(obj, label, FALSE, "means"), get_mixed(obj, label, TRUE, "means")))
```

    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions

``` r
mixed_planned <- imap_dfr(fits, function(obj, label) bind_rows(
  get_mixed(obj, label, FALSE, "planned"), get_mixed(obj, label, TRUE, "planned")))
```

    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions

``` r
mixed_pairs <- imap_dfr(fits, function(obj, label) bind_rows(
  get_mixed(obj, label, FALSE, "pairs"), get_mixed(obj, label, TRUE, "pairs")))
```

    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions
    ## NOTE: Results may be misleading due to involvement in interactions

``` r
if (nrow(mixed_pairs)) mixed_pairs <- mixed_pairs |> group_by(model, site_year) |>
  mutate(p_holm = p.adjust(p.value, method = "holm")) |> ungroup()
show_table(mixed_means, "Candidate marginal means (model scale)")
```

| model         | treatment |  emmean |      SE |     df | lower.CL | upper.CL | site_year |
|:--------------|:----------|--------:|--------:|-------:|---------:|---------:|:----------|
| B_raw         | RNO       |  18.183 |  39.823 | 42.686 |  -62.145 |   98.512 | Overall   |
| B_raw         | RIM       |  63.667 |  39.823 | 42.686 |  -16.662 |  143.995 | Overall   |
| B_raw         | RIC       |  74.808 |  39.823 | 42.686 |   -5.520 |  155.137 | Overall   |
| B_raw         | TIM       | 242.675 |  39.823 | 42.686 |  162.347 |  323.003 | Overall   |
| B_raw         | TIC       | 308.308 |  39.823 | 42.686 |  227.980 |  388.637 | Overall   |
| B_raw         | RNO       |  24.225 |  68.976 | 42.686 | -114.908 |  163.358 | V_2023    |
| B_raw         | RIM       | 125.850 |  68.976 | 42.686 |  -13.283 |  264.983 | V_2023    |
| B_raw         | RIC       | 170.050 |  68.976 | 42.686 |   30.917 |  309.183 | V_2023    |
| B_raw         | TIM       | 662.200 |  68.976 | 42.686 |  523.067 |  801.333 | V_2023    |
| B_raw         | TIC       | 849.875 |  68.976 | 42.686 |  710.742 |  989.008 | V_2023    |
| B_raw         | RNO       |   0.000 |  68.976 | 42.686 | -139.133 |  139.133 | O2E_2024  |
| B_raw         | RIM       |   0.125 |  68.976 | 42.686 | -139.008 |  139.258 | O2E_2024  |
| B_raw         | RIC       |   0.550 |  68.976 | 42.686 | -138.583 |  139.683 | O2E_2024  |
| B_raw         | TIM       |  16.850 |  68.976 | 42.686 | -122.283 |  155.983 | O2E_2024  |
| B_raw         | TIC       |  63.350 |  68.976 | 42.686 |  -75.783 |  202.483 | O2E_2024  |
| B_raw         | RNO       |  30.325 |  68.976 | 42.686 | -108.808 |  169.458 | O2W_2024  |
| B_raw         | RIM       |  65.025 |  68.976 | 42.686 |  -74.108 |  204.158 | O2W_2024  |
| B_raw         | RIC       |  53.825 |  68.976 | 42.686 |  -85.308 |  192.958 | O2W_2024  |
| B_raw         | TIM       |  48.975 |  68.976 | 42.686 |  -90.158 |  188.108 | O2W_2024  |
| B_raw         | TIC       |  11.700 |  68.976 | 42.686 | -127.433 |  150.833 | O2W_2024  |
| B_sqrt        | RNO       |   2.806 |   1.352 | 32.848 |    0.054 |    5.557 | Overall   |
| B_sqrt        | RIM       |   5.136 |   1.352 | 32.848 |    2.384 |    7.887 | Overall   |
| B_sqrt        | RIC       |   5.295 |   1.352 | 32.848 |    2.544 |    8.047 | Overall   |
| B_sqrt        | TIM       |  11.841 |   1.352 | 32.848 |    9.089 |   14.592 | Overall   |
| B_sqrt        | TIC       |  12.108 |   1.352 | 32.848 |    9.357 |   14.860 | Overall   |
| B_sqrt        | RNO       |   4.861 |   2.342 | 32.848 |    0.096 |    9.626 | V_2023    |
| B_sqrt        | RIM       |  10.297 |   2.342 | 32.848 |    5.532 |   15.063 | V_2023    |
| B_sqrt        | RIC       |  11.847 |   2.342 | 32.848 |    7.082 |   16.612 | V_2023    |
| B_sqrt        | TIM       |  25.124 |   2.342 | 32.848 |   20.359 |   29.889 | V_2023    |
| B_sqrt        | TIC       |  28.828 |   2.342 | 32.848 |   24.063 |   33.593 | V_2023    |
| B_sqrt        | RNO       |   0.000 |   2.342 | 32.848 |   -4.765 |    4.765 | O2E_2024  |
| B_sqrt        | RIM       |   0.177 |   2.342 | 32.848 |   -4.588 |    4.942 | O2E_2024  |
| B_sqrt        | RIC       |   0.371 |   2.342 | 32.848 |   -4.394 |    5.136 | O2E_2024  |
| B_sqrt        | TIM       |   3.923 |   2.342 | 32.848 |   -0.843 |    8.688 | O2E_2024  |
| B_sqrt        | TIC       |   5.325 |   2.342 | 32.848 |    0.560 |   10.090 | O2E_2024  |
| B_sqrt        | RNO       |   3.556 |   2.342 | 32.848 |   -1.209 |    8.321 | O2W_2024  |
| B_sqrt        | RIM       |   4.933 |   2.342 | 32.848 |    0.167 |    9.698 | O2W_2024  |
| B_sqrt        | RIC       |   3.668 |   2.342 | 32.848 |   -1.097 |    8.433 | O2W_2024  |
| B_sqrt        | TIM       |   6.475 |   2.342 | 32.848 |    1.710 |   11.240 | O2W_2024  |
| B_sqrt        | TIC       |   2.172 |   2.342 | 32.848 |   -2.593 |    6.937 | O2W_2024  |
| B_raw_hetero  | RNO       |  18.183 |  40.059 | 11.000 |  -69.985 |  106.352 | Overall   |
| B_raw_hetero  | RIM       |  63.667 |  40.059 | 11.000 |  -24.502 |  151.835 | Overall   |
| B_raw_hetero  | RIC       |  74.808 |  40.059 | 11.000 |  -13.360 |  162.977 | Overall   |
| B_raw_hetero  | TIM       | 242.675 |  40.059 | 11.000 |  154.506 |  330.844 | Overall   |
| B_raw_hetero  | TIC       | 308.308 |  40.059 | 11.000 |  220.140 |  396.477 | Overall   |
| B_raw_hetero  | RNO       |  24.225 | 110.830 |  9.000 | -226.490 |  274.940 | V_2023    |
| B_raw_hetero  | RIM       | 125.850 | 110.830 |  9.000 | -124.865 |  376.565 | V_2023    |
| B_raw_hetero  | RIC       | 170.050 | 110.830 |  9.000 |  -80.665 |  420.765 | V_2023    |
| B_raw_hetero  | TIM       | 662.200 | 110.830 |  9.000 |  411.485 |  912.915 | V_2023    |
| B_raw_hetero  | TIC       | 849.875 | 110.830 |  9.000 |  599.160 | 1100.590 | V_2023    |
| B_raw_hetero  | RNO       |   0.000 |  34.264 |  9.000 |  -77.511 |   77.511 | O2E_2024  |
| B_raw_hetero  | RIM       |   0.125 |  34.264 |  9.000 |  -77.386 |   77.636 | O2E_2024  |
| B_raw_hetero  | RIC       |   0.550 |  34.264 |  9.000 |  -76.961 |   78.061 | O2E_2024  |
| B_raw_hetero  | TIM       |  16.850 |  34.264 |  9.000 |  -60.661 |   94.361 | O2E_2024  |
| B_raw_hetero  | TIC       |  63.350 |  34.264 |  9.000 |  -14.161 |  140.861 | O2E_2024  |
| B_raw_hetero  | RNO       |  30.325 |  31.385 |  9.000 |  -40.674 |  101.324 | O2W_2024  |
| B_raw_hetero  | RIM       |  65.025 |  31.385 |  9.000 |   -5.974 |  136.024 | O2W_2024  |
| B_raw_hetero  | RIC       |  53.825 |  31.385 |  9.000 |  -17.174 |  124.824 | O2W_2024  |
| B_raw_hetero  | TIM       |  48.975 |  31.385 |  9.000 |  -22.024 |  119.974 | O2W_2024  |
| B_raw_hetero  | TIC       |  11.700 |  31.385 |  9.000 |  -59.299 |   82.699 | O2W_2024  |
| B_sqrt_hetero | RNO       |   2.806 |   1.354 | 11.000 |   -0.174 |    5.785 | Overall   |
| B_sqrt_hetero | RIM       |   5.136 |   1.354 | 11.000 |    2.156 |    8.115 | Overall   |
| B_sqrt_hetero | RIC       |   5.295 |   1.354 | 11.000 |    2.316 |    8.275 | Overall   |
| B_sqrt_hetero | TIM       |  11.841 |   1.354 | 11.000 |    8.861 |   14.820 | Overall   |
| B_sqrt_hetero | TIC       |  12.108 |   1.354 | 11.000 |    9.129 |   15.088 | Overall   |
| B_sqrt_hetero | RNO       |   4.861 |   2.678 |  9.000 |   -1.198 |   10.920 | V_2023    |
| B_sqrt_hetero | RIM       |  10.297 |   2.678 |  9.000 |    4.239 |   16.356 | V_2023    |
| B_sqrt_hetero | RIC       |  11.847 |   2.678 |  9.000 |    5.788 |   17.906 | V_2023    |
| B_sqrt_hetero | TIM       |  25.124 |   2.678 |  9.000 |   19.065 |   31.183 | V_2023    |
| B_sqrt_hetero | TIC       |  28.828 |   2.678 |  9.000 |   22.769 |   34.887 | V_2023    |
| B_sqrt_hetero | RNO       |   0.000 |   2.154 |  9.000 |   -4.873 |    4.873 | O2E_2024  |
| B_sqrt_hetero | RIM       |   0.177 |   2.154 |  9.000 |   -4.696 |    5.050 | O2E_2024  |
| B_sqrt_hetero | RIC       |   0.371 |   2.154 |  9.000 |   -4.502 |    5.244 | O2E_2024  |
| B_sqrt_hetero | TIM       |   3.923 |   2.154 |  9.000 |   -0.951 |    8.796 | O2E_2024  |
| B_sqrt_hetero | TIC       |   5.325 |   2.154 |  9.000 |    0.452 |   10.198 | O2E_2024  |
| B_sqrt_hetero | RNO       |   3.556 |   2.164 |  9.000 |   -1.339 |    8.451 | O2W_2024  |
| B_sqrt_hetero | RIM       |   4.933 |   2.164 |  9.000 |    0.037 |    9.828 | O2W_2024  |
| B_sqrt_hetero | RIC       |   3.668 |   2.164 |  9.000 |   -1.227 |    8.563 | O2W_2024  |
| B_sqrt_hetero | TIM       |   6.475 |   2.164 |  9.000 |    1.580 |   11.370 | O2W_2024  |
| B_sqrt_hetero | TIC       |   2.172 |   2.164 |  9.000 |   -2.723 |    7.067 | O2W_2024  |

Candidate marginal means (model scale)

``` r
show_table(mixed_planned, "Candidate planned contrasts (unadjusted, model scale)")
```

| model | contrast | estimate | SE | df | lower.CL | upper.CL | t.ratio | p.value | site_year |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| B_raw | TIC - TIM | 65.633 | 52.939 | 36.000 | -41.732 | 172.998 | 1.240 | 0.223 | Overall |
| B_raw | RIM - RNO | 45.483 | 52.939 | 36.000 | -61.882 | 152.848 | 0.859 | 0.396 | Overall |
| B_raw | RIC - RNO | 56.625 | 52.939 | 36.000 | -50.740 | 163.990 | 1.070 | 0.292 | Overall |
| B_raw | Rolled minus tilled systems | -223.272 | 34.172 | 36.000 | -292.576 | -153.968 | -6.534 | 0.000 | Overall |
| B_raw | Rolled mowing minus tilled mowing | -179.008 | 52.939 | 36.000 | -286.373 | -71.643 | -3.381 | 0.002 | Overall |
| B_raw | TIC - TIM | 187.675 | 91.693 | 36.000 | 1.714 | 373.636 | 2.047 | 0.048 | V_2023 |
| B_raw | RIM - RNO | 101.625 | 91.693 | 36.000 | -84.336 | 287.586 | 1.108 | 0.275 | V_2023 |
| B_raw | RIC - RNO | 145.825 | 91.693 | 36.000 | -40.136 | 331.786 | 1.590 | 0.120 | V_2023 |
| B_raw | Rolled minus tilled systems | -649.329 | 59.187 | 36.000 | -769.367 | -529.292 | -10.971 | 0.000 | V_2023 |
| B_raw | Rolled mowing minus tilled mowing | -536.350 | 91.693 | 36.000 | -722.311 | -350.389 | -5.849 | 0.000 | V_2023 |
| B_raw | TIC - TIM | 46.500 | 91.693 | 36.000 | -139.461 | 232.461 | 0.507 | 0.615 | O2E_2024 |
| B_raw | RIM - RNO | 0.125 | 91.693 | 36.000 | -185.836 | 186.086 | 0.001 | 0.999 | O2E_2024 |
| B_raw | RIC - RNO | 0.550 | 91.693 | 36.000 | -185.411 | 186.511 | 0.006 | 0.995 | O2E_2024 |
| B_raw | Rolled minus tilled systems | -39.875 | 59.187 | 36.000 | -159.913 | 80.163 | -0.674 | 0.505 | O2E_2024 |
| B_raw | Rolled mowing minus tilled mowing | -16.725 | 91.693 | 36.000 | -202.686 | 169.236 | -0.182 | 0.856 | O2E_2024 |
| B_raw | TIC - TIM | -37.275 | 91.693 | 36.000 | -223.236 | 148.686 | -0.407 | 0.687 | O2W_2024 |
| B_raw | RIM - RNO | 34.700 | 91.693 | 36.000 | -151.261 | 220.661 | 0.378 | 0.707 | O2W_2024 |
| B_raw | RIC - RNO | 23.500 | 91.693 | 36.000 | -162.461 | 209.461 | 0.256 | 0.799 | O2W_2024 |
| B_raw | Rolled minus tilled systems | 19.388 | 59.187 | 36.000 | -100.650 | 139.425 | 0.328 | 0.745 | O2W_2024 |
| B_raw | Rolled mowing minus tilled mowing | 16.050 | 91.693 | 36.000 | -169.911 | 202.011 | 0.175 | 0.862 | O2W_2024 |
| B_sqrt | TIC - TIM | 0.268 | 1.525 | 28.760 | -2.853 | 3.389 | 0.176 | 0.862 | Overall |
| B_sqrt | RIM - RNO | 2.330 | 1.525 | 28.760 | -0.791 | 5.451 | 1.527 | 0.138 | Overall |
| B_sqrt | RIC - RNO | 2.490 | 1.525 | 28.760 | -0.631 | 5.611 | 1.632 | 0.114 | Overall |
| B_sqrt | Rolled minus tilled systems | -7.562 | 1.153 | 9.019 | -10.169 | -4.956 | -6.561 | 0.000 | Overall |
| B_sqrt | Rolled mowing minus tilled mowing | -6.705 | 1.639 | 26.424 | -10.071 | -3.339 | -4.091 | 0.000 | Overall |
| B_sqrt | TIC - TIM | 3.704 | 2.642 | 28.760 | -1.701 | 9.110 | 1.402 | 0.172 | V_2023 |
| B_sqrt | RIM - RNO | 5.436 | 2.642 | 28.760 | 0.031 | 10.842 | 2.058 | 0.049 | V_2023 |
| B_sqrt | RIC - RNO | 6.986 | 2.642 | 28.760 | 1.580 | 12.392 | 2.644 | 0.013 | V_2023 |
| B_sqrt | Rolled minus tilled systems | -17.974 | 1.996 | 9.019 | -22.489 | -13.459 | -9.003 | 0.000 | V_2023 |
| B_sqrt | Rolled mowing minus tilled mowing | -14.826 | 2.839 | 26.424 | -20.656 | -8.996 | -5.223 | 0.000 | V_2023 |
| B_sqrt | TIC - TIM | 1.403 | 2.642 | 28.760 | -4.003 | 6.808 | 0.531 | 0.600 | O2E_2024 |
| B_sqrt | RIM - RNO | 0.177 | 2.642 | 28.760 | -5.229 | 5.582 | 0.067 | 0.947 | O2E_2024 |
| B_sqrt | RIC - RNO | 0.371 | 2.642 | 28.760 | -5.035 | 5.776 | 0.140 | 0.889 | O2E_2024 |
| B_sqrt | Rolled minus tilled systems | -4.441 | 1.996 | 9.019 | -8.956 | 0.073 | -2.225 | 0.053 | O2E_2024 |
| B_sqrt | Rolled mowing minus tilled mowing | -3.746 | 2.839 | 26.424 | -9.576 | 2.084 | -1.320 | 0.198 | O2E_2024 |
| B_sqrt | TIC - TIM | -4.303 | 2.642 | 28.760 | -9.708 | 1.103 | -1.629 | 0.114 | O2W_2024 |
| B_sqrt | RIM - RNO | 1.377 | 2.642 | 28.760 | -4.029 | 6.782 | 0.521 | 0.606 | O2W_2024 |
| B_sqrt | RIC - RNO | 0.113 | 2.642 | 28.760 | -5.293 | 5.518 | 0.043 | 0.966 | O2W_2024 |
| B_sqrt | Rolled minus tilled systems | -0.272 | 1.996 | 9.019 | -4.786 | 4.243 | -0.136 | 0.895 | O2W_2024 |
| B_sqrt | Rolled mowing minus tilled mowing | -1.543 | 2.839 | 26.424 | -7.373 | 4.288 | -0.543 | 0.591 | O2W_2024 |
| B_raw_hetero | TIC - TIM | 65.633 | 53.012 | 24.000 | -43.778 | 175.045 | 1.238 | 0.228 | Overall |
| B_raw_hetero | RIM - RNO | 45.483 | 53.012 | 24.000 | -63.928 | 154.895 | 0.858 | 0.399 | Overall |
| B_raw_hetero | RIC - RNO | 56.625 | 53.012 | 24.000 | -52.786 | 166.036 | 1.068 | 0.296 | Overall |
| B_raw_hetero | Rolled minus tilled systems | -223.272 | 38.383 | 24.000 | -302.491 | -144.054 | -5.817 | 0.000 | Overall |
| B_raw_hetero | Rolled mowing minus tilled mowing | -179.008 | 55.790 | 24.000 | -294.154 | -63.862 | -3.209 | 0.004 | Overall |
| B_raw_hetero | TIC - TIM | 187.675 | 152.870 | 24.000 | -127.833 | 503.183 | 1.228 | 0.231 | V_2023 |
| B_raw_hetero | RIM - RNO | 101.625 | 152.870 | 24.000 | -213.883 | 417.133 | 0.665 | 0.513 | V_2023 |
| B_raw_hetero | RIC - RNO | 145.825 | 152.870 | 24.000 | -169.683 | 461.333 | 0.954 | 0.350 | V_2023 |
| B_raw_hetero | Rolled minus tilled systems | -649.329 | 103.170 | 24.000 | -862.262 | -436.397 | -6.294 | 0.000 | V_2023 |
| B_raw_hetero | Rolled mowing minus tilled mowing | -536.350 | 155.808 | 24.000 | -857.921 | -214.779 | -3.442 | 0.002 | V_2023 |
| B_raw_hetero | TIC - TIM | 46.500 | 33.922 | 24.000 | -23.511 | 116.511 | 1.371 | 0.183 | O2E_2024 |
| B_raw_hetero | RIM - RNO | 0.125 | 33.922 | 24.000 | -69.886 | 70.136 | 0.004 | 0.997 | O2E_2024 |
| B_raw_hetero | RIC - RNO | 0.550 | 33.922 | 24.000 | -69.461 | 70.561 | 0.016 | 0.987 | O2E_2024 |
| B_raw_hetero | Rolled minus tilled systems | -39.875 | 37.234 | 24.000 | -116.722 | 36.972 | -1.071 | 0.295 | O2E_2024 |
| B_raw_hetero | Rolled mowing minus tilled mowing | -16.725 | 45.361 | 24.000 | -110.345 | 76.895 | -0.369 | 0.716 | O2E_2024 |
| B_raw_hetero | TIC - TIM | -37.275 | 27.797 | 24.000 | -94.645 | 20.095 | -1.341 | 0.192 | O2W_2024 |
| B_raw_hetero | RIM - RNO | 34.700 | 27.797 | 24.000 | -22.670 | 92.070 | 1.248 | 0.224 | O2W_2024 |
| B_raw_hetero | RIC - RNO | 23.500 | 27.797 | 24.000 | -33.870 | 80.870 | 0.845 | 0.406 | O2W_2024 |
| B_raw_hetero | Rolled minus tilled systems | 19.388 | 35.055 | 24.000 | -52.962 | 91.737 | 0.553 | 0.585 | O2W_2024 |
| B_raw_hetero | Rolled mowing minus tilled mowing | 16.050 | 40.983 | 24.000 | -68.534 | 100.634 | 0.392 | 0.699 | O2W_2024 |
| B_sqrt_hetero | TIC - TIM | 0.268 | 1.487 | 24.000 | -2.801 | 3.337 | 0.180 | 0.859 | Overall |
| B_sqrt_hetero | RIM - RNO | 2.330 | 1.487 | 24.000 | -0.739 | 5.399 | 1.567 | 0.130 | Overall |
| B_sqrt_hetero | RIC - RNO | 2.490 | 1.487 | 24.000 | -0.579 | 5.558 | 1.675 | 0.107 | Overall |
| B_sqrt_hetero | Rolled minus tilled systems | -7.562 | 1.289 | 24.000 | -10.223 | -4.902 | -5.866 | 0.000 | Overall |
| B_sqrt_hetero | Rolled mowing minus tilled mowing | -6.705 | 1.718 | 24.000 | -10.251 | -3.159 | -3.903 | 0.001 | Overall |
| B_sqrt_hetero | TIC - TIM | 3.704 | 3.159 | 24.000 | -2.816 | 10.225 | 1.172 | 0.253 | V_2023 |
| B_sqrt_hetero | RIM - RNO | 5.436 | 3.159 | 24.000 | -1.084 | 11.957 | 1.721 | 0.098 | V_2023 |
| B_sqrt_hetero | RIC - RNO | 6.986 | 3.159 | 24.000 | 0.466 | 13.506 | 2.211 | 0.037 | V_2023 |
| B_sqrt_hetero | Rolled minus tilled systems | -17.974 | 2.526 | 24.000 | -23.188 | -12.760 | -7.115 | 0.000 | V_2023 |
| B_sqrt_hetero | Rolled mowing minus tilled mowing | -14.826 | 3.493 | 24.000 | -22.036 | -7.616 | -4.244 | 0.000 | V_2023 |
| B_sqrt_hetero | TIC - TIM | 1.403 | 2.217 | 24.000 | -3.173 | 5.978 | 0.633 | 0.533 | O2E_2024 |
| B_sqrt_hetero | RIM - RNO | 0.177 | 2.217 | 24.000 | -4.399 | 4.753 | 0.080 | 0.937 | O2E_2024 |
| B_sqrt_hetero | RIC - RNO | 0.371 | 2.217 | 24.000 | -4.205 | 4.947 | 0.167 | 0.869 | O2E_2024 |
| B_sqrt_hetero | Rolled minus tilled systems | -4.441 | 2.067 | 24.000 | -8.707 | -0.176 | -2.149 | 0.042 | O2E_2024 |
| B_sqrt_hetero | Rolled mowing minus tilled mowing | -3.746 | 2.672 | 24.000 | -9.260 | 1.768 | -1.402 | 0.174 | O2E_2024 |
| B_sqrt_hetero | TIC - TIM | -4.303 | 2.236 | 24.000 | -8.918 | 0.312 | -1.924 | 0.066 | O2W_2024 |
| B_sqrt_hetero | RIM - RNO | 1.377 | 2.236 | 24.000 | -3.238 | 5.992 | 0.616 | 0.544 | O2W_2024 |
| B_sqrt_hetero | RIC - RNO | 0.113 | 2.236 | 24.000 | -4.502 | 4.727 | 0.050 | 0.960 | O2W_2024 |
| B_sqrt_hetero | Rolled minus tilled systems | -0.272 | 2.075 | 24.000 | -4.554 | 4.011 | -0.131 | 0.897 | O2W_2024 |
| B_sqrt_hetero | Rolled mowing minus tilled mowing | -1.543 | 2.687 | 24.000 | -7.089 | 4.004 | -0.574 | 0.571 | O2W_2024 |

Candidate planned contrasts (unadjusted, model scale)

``` r
show_table(inference_errors, "Inference errors requiring review")
```

| model | stage | message |
|:------|:------|:--------|

Inference errors requiring review

# Model C: explicit design-based partition

Adapt the soybean yield design audit. Within each site-year, form four
paired rolled-minus-tilled main-plot differences and estimate their
variance (3 df). Center subplot observations on their own main-plot
mean. Within each site-year, 12 independent centered dimensions minus
three management dimensions leaves 9 subplot residual df. Pooled across
sites these are 9 and 27 df respectively.

Pooled tests assume common variance of paired differences and common
independent subplot error before centering. Given the visibly different
weed pressure, also estimate separate error variances by site-year as a
sensitivity. That analysis has very small variance-estimation df and
still assumes common subplot variance within a site-year. Zero variance
estimates are flagged, not interpreted as perfect certainty. These are
approximate parametric tests, not exact randomization tests. Raw and
square-root analyses answer different questions.

``` r
partition <- function(d, scale) {
  d <- d |> mutate(value = if (scale == "Raw") biomass else sqrt(biomass))
  wp <- d |> group_by(site_year, block_id, termination) |>
    summarise(wp_mean = mean(value), .groups = "drop") |>
    pivot_wider(names_from = termination, values_from = wp_mean) |>
    mutate(difference = rolled - tilled)
  centered <- d |> group_by(main_plot_id) |>
    mutate(z = value - mean(value)) |> ungroup() |>
    group_by(site_year, treatment) |> mutate(cell = mean(z)) |> ungroup() |>
    group_by(treatment) |> mutate(overall = mean(z)) |> ungroup()
  errors <- wp |> group_by(site_year) |>
    summarise(n_blocks = n(), wp_MS = var(difference), difference = mean(difference),
              wp_df = n() - 1L, .groups = "drop") |>
    left_join(centered |> group_by(site_year) |>
      summarise(sp_SS = sum((z-cell)^2), sp_df = n()-n_distinct(main_plot_id)-3L,
                sp_MS = sp_SS/sp_df, .groups = "drop"), by = "site_year")
  stopifnot(all(errors$wp_df == 3L), all(errors$sp_df == 9L))
  wp_ms <- weighted.mean(errors$wp_MS, errors$wp_df)
  sp_ms <- weighted.mean(errors$sp_MS, errors$sp_df)
  wp_fit <- lm(difference ~ site_year, data = wp)
  ss_management <- sum(centered$overall^2)
  ss_interaction <- sum((centered$cell-centered$overall)^2)
  stopifnot(isTRUE(all.equal(sum(centered$z^2), ss_management + ss_interaction + sum(errors$sp_SS))))
  f_ratio <- function(num, den) ifelse(den > 0, num/den, NA_real_)
  overall_tests <- tibble(site_year = "Overall", effect = c("System", "System x site-year",
      "Management within system", "Within-system management x site-year"),
    num_df = c(1, 2, 3, 6), den_df = c(9, 9, 27, 27),
    F = c(f_ratio(mean(wp$difference)^2, wp_ms/12),
          f_ratio(anova(wp_fit)["site_year", "Mean Sq"], wp_ms),
          f_ratio(ss_management/3, sp_ms), f_ratio(ss_interaction/6, sp_ms)),
    variance = "Pooled")
  site_tests <- imap_dfr(split(centered, centered$site_year), function(z, sy) {
    e <- errors |> filter(as.character(site_year) == sy)
    bind_rows(lapply(c("Pooled", "Site-year"), function(v) {
      tibble(site_year = sy, effect = c("System", "Management within system"),
             num_df = c(1, 3), den_df = if (v == "Pooled") c(9, 27) else c(3, 9),
             F = c(f_ratio(e$difference^2, (if (v == "Pooled") wp_ms else e$wp_MS)/4),
                   f_ratio(sum(z$cell^2)/3, if (v == "Pooled") sp_ms else e$sp_MS)),
             variance = v)
    }))
  })
  tests <- bind_rows(overall_tests, site_tests) |>
    mutate(scale = scale, p.value = pf(F, num_df, den_df, lower.tail = FALSE), .before = 1)
  means <- d |> group_by(site_year, treatment) |> summarise(mean = mean(value), .groups = "drop")
  list(scale = scale, wp = wp, centered = centered, errors = errors, means = means,
       wp_ms = wp_ms, sp_ms = sp_ms, tests = tests)
}

# For a contrast w, separate the coefficient on the paired main-plot difference
# (a) and the centered within-main-plot coefficients. Orthogonality requires
# common subplot variance within each site-year and independent Gaussian errors.
# Pooling uses shared variance estimates once, not once per site-year. With
# separate site variances, combine independent components with Satterthwaite df.
contrast_design <- function(fit, weights, kind) {
  imap_dfr(weights, function(w, label) {
    stopifnot(abs(sum(w)) < 1e-10)
    a <- sum(w[systems == "rolled"])
    wc <- w - ave(w, systems, FUN = mean)
    bind_rows(lapply(c("Overall", site_levels), function(sy) {
      e <- fit$errors
      means <- fit$means
      if (sy != "Overall") {
        e <- e |> filter(as.character(site_year) == sy)
        means <- means |> filter(as.character(site_year) == sy)
      }
      means <- means |> group_by(treatment) |> summarise(mean = mean(mean), .groups = "drop")
      stopifnot(identical(as.character(means$treatment), trt_levels))
      estimate <- sum(w * means$mean)
      k <- nrow(e)
      bind_rows(lapply(c("Pooled", "Site-year"), function(v) {
        if (v == "Pooled") {
          components <- c(a^2 * fit$wp_ms/(4*k), sum(wc^2)*fit$sp_ms/(4*k))
          dfs <- c(9, 27)
          degenerate <- any(c(fit$wp_ms, fit$sp_ms)[c(abs(a)>1e-12, sum(wc^2)>1e-12)] <= 0)
        } else {
          components <- c(a^2*e$wp_MS/(4*k^2), sum(wc^2)*e$sp_MS/(4*k^2))
          dfs <- c(e$wp_df, e$sp_df)
          degenerate <- (abs(a)>1e-12 && any(e$wp_MS <= 0)) ||
            (sum(wc^2)>1e-12 && any(e$sp_MS <= 0))
        }
        se <- sqrt(sum(components))
        df <- if (se > 0 && !degenerate) sum(components)^2/sum(components^2/dfs) else NA_real_
        crit <- qt(0.975, df)
        tibble(scale = fit$scale, variance = v, site_year = sy, contrast = label,
               kind = kind, estimate = estimate, SE = se, df = df,
               lower.CL = estimate - crit*se, upper.CL = estimate + crit*se,
               p.value = if (is.finite(df)) 2*pt(-abs(estimate/se), df) else NA_real_,
               zero_variance_warning = degenerate)
      }))
    }))
  })
}
```

``` r
design_fits <- setNames(lapply(c("Raw", "Square root"), function(s) partition(dat, s)),
                        c("Raw", "Square root"))
design_errors <- imap_dfr(design_fits, function(f, s) mutate(f$errors, scale = s, .before = 1))
design_tests <- map_dfr(design_fits, "tests")
design_planned <- map_dfr(design_fits, contrast_design, weights = planned, kind = "planned")
design_pairs <- map_dfr(design_fits, contrast_design, weights = pair_weights, kind = "pairs") |>
  group_by(scale, variance, site_year) |> mutate(p_holm = p.adjust(p.value, method = "holm")) |> ungroup()
show_table(design_errors, "Site-year error variance estimates (different strata and scales)")
```

| scale | site_year | n_blocks | wp_MS | difference | wp_df | sp_SS | sp_df | sp_MS |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| Raw | V_2023 | 4 | 17911.452 | -649.329 | 3 | 469093.402 | 9 | 52121.489 |
| Raw | O2E_2024 | 4 | 2769.821 | -39.875 | 3 | 22829.648 | 9 | 2536.628 |
| Raw | O2W_2024 | 4 | 7123.448 | 19.388 | 3 | 13323.984 | 9 | 1480.443 |
| Square root | V_2023 | 4 | 1.132 | -17.974 | 3 | 213.717 | 9 | 23.746 |
| Square root | O2E_2024 | 4 | 6.421 | -4.441 | 3 | 102.109 | 9 | 11.345 |
| Square root | O2W_2024 | 4 | 35.460 | -0.272 | 3 | 73.766 | 9 | 8.196 |

Site-year error variance estimates (different strata and scales)

``` r
show_table(design_tests, "Design-based omnibus tests")
```

| scale | p.value | site_year | effect | num_df | den_df | F | variance |
|:---|---:|:---|:---|---:|---:|---:|:---|
| Raw | 0.000 | Overall | System | 1 | 9 | 64.544 | Pooled |
| Raw | 0.000 | Overall | System x site-year | 2 | 9 | 59.136 | Pooled |
| Raw | 0.481 | Overall | Management within system | 3 | 27 | 0.845 | Pooled |
| Raw | 0.660 | Overall | Within-system management x site-year | 6 | 27 | 0.689 | Pooled |
| Raw | 0.000 | V_2023 | System | 1 | 9 | 181.967 | Pooled |
| Raw | 0.130 | V_2023 | Management within system | 3 | 27 | 2.052 | Pooled |
| Raw | 0.002 | V_2023 | System | 1 | 3 | 94.158 | Site-year |
| Raw | 0.556 | V_2023 | Management within system | 3 | 9 | 0.737 | Site-year |
| Raw | 0.429 | O2E_2024 | System | 1 | 9 | 0.686 | Pooled |
| Raw | 0.972 | O2E_2024 | Management within system | 3 | 27 | 0.077 | Pooled |
| Raw | 0.227 | O2E_2024 | System | 1 | 3 | 2.296 | Site-year |
| Raw | 0.650 | O2E_2024 | Management within system | 3 | 9 | 0.568 | Site-year |
| Raw | 0.697 | O2W_2024 | System | 1 | 9 | 0.162 | Pooled |
| Raw | 0.963 | O2W_2024 | Management within system | 3 | 27 | 0.094 | Pooled |
| Raw | 0.677 | O2W_2024 | System | 1 | 3 | 0.211 | Site-year |
| Raw | 0.367 | O2W_2024 | Management within system | 3 | 9 | 1.191 | Site-year |
| Square root | 0.000 | Overall | System | 1 | 9 | 47.863 | Pooled |
| Square root | 0.000 | Overall | System x site-year | 2 | 9 | 23.894 | Pooled |
| Square root | 0.371 | Overall | Management within system | 3 | 27 | 1.087 | Pooled |
| Square root | 0.201 | Overall | Within-system management x site-year | 6 | 27 | 1.548 | Pooled |
| Square root | 0.000 | V_2023 | System | 1 | 9 | 90.129 | Pooled |
| Square root | 0.042 | V_2023 | Management within system | 3 | 27 | 3.121 | Pooled |
| Square root | 0.000 | V_2023 | System | 1 | 3 | 1141.565 | Site-year |
| Square root | 0.201 | V_2023 | Management within system | 3 | 9 | 1.897 | Site-year |
| Square root | 0.044 | O2E_2024 | System | 1 | 9 | 5.503 | Pooled |
| Square root | 0.961 | O2E_2024 | Management within system | 3 | 27 | 0.097 | Pooled |
| Square root | 0.039 | O2E_2024 | System | 1 | 3 | 12.288 | Site-year |
| Square root | 0.944 | O2E_2024 | Management within system | 3 | 9 | 0.124 | Site-year |
| Square root | 0.889 | O2W_2024 | System | 1 | 9 | 0.021 | Pooled |
| Square root | 0.424 | O2W_2024 | Management within system | 3 | 27 | 0.963 | Pooled |
| Square root | 0.933 | O2W_2024 | System | 1 | 3 | 0.008 | Site-year |
| Square root | 0.237 | O2W_2024 | Management within system | 3 | 9 | 1.696 | Site-year |

Design-based omnibus tests

``` r
show_table(design_planned, "Design-based planned contrasts (unadjusted)")
```

| scale | variance | site_year | contrast | kind | estimate | SE | df | lower.CL | upper.CL | p.value | zero_variance_warning |
|:---|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| Raw | Pooled | Overall | TIC - TIM | planned | 65.633 | 55.846 | 27.000 | -48.954 | 180.220 | 0.250 | FALSE |
| Raw | Site-year | Overall | TIC - TIM | planned | 65.633 | 55.846 | 10.408 | -58.142 | 189.409 | 0.266 | FALSE |
| Raw | Pooled | V_2023 | TIC - TIM | planned | 187.675 | 96.729 | 27.000 | -10.796 | 386.146 | 0.063 | FALSE |
| Raw | Site-year | V_2023 | TIC - TIM | planned | 187.675 | 161.433 | 9.000 | -177.513 | 552.863 | 0.275 | FALSE |
| Raw | Pooled | O2E_2024 | TIC - TIM | planned | 46.500 | 96.729 | 27.000 | -151.971 | 244.971 | 0.635 | FALSE |
| Raw | Site-year | O2E_2024 | TIC - TIM | planned | 46.500 | 35.613 | 9.000 | -34.063 | 127.063 | 0.224 | FALSE |
| Raw | Pooled | O2W_2024 | TIC - TIM | planned | -37.275 | 96.729 | 27.000 | -235.746 | 161.196 | 0.703 | FALSE |
| Raw | Site-year | O2W_2024 | TIC - TIM | planned | -37.275 | 27.207 | 9.000 | -98.822 | 24.272 | 0.204 | FALSE |
| Raw | Pooled | Overall | RIM - RNO | planned | 45.483 | 55.846 | 27.000 | -69.104 | 160.070 | 0.423 | FALSE |
| Raw | Site-year | Overall | RIM - RNO | planned | 45.483 | 55.846 | 10.408 | -78.292 | 169.259 | 0.434 | FALSE |
| Raw | Pooled | V_2023 | RIM - RNO | planned | 101.625 | 96.729 | 27.000 | -96.846 | 300.096 | 0.303 | FALSE |
| Raw | Site-year | V_2023 | RIM - RNO | planned | 101.625 | 161.433 | 9.000 | -263.563 | 466.813 | 0.545 | FALSE |
| Raw | Pooled | O2E_2024 | RIM - RNO | planned | 0.125 | 96.729 | 27.000 | -198.346 | 198.596 | 0.999 | FALSE |
| Raw | Site-year | O2E_2024 | RIM - RNO | planned | 0.125 | 35.613 | 9.000 | -80.438 | 80.688 | 0.997 | FALSE |
| Raw | Pooled | O2W_2024 | RIM - RNO | planned | 34.700 | 96.729 | 27.000 | -163.771 | 233.171 | 0.723 | FALSE |
| Raw | Site-year | O2W_2024 | RIM - RNO | planned | 34.700 | 27.207 | 9.000 | -26.847 | 96.247 | 0.234 | FALSE |
| Raw | Pooled | Overall | RIC - RNO | planned | 56.625 | 55.846 | 27.000 | -57.962 | 171.212 | 0.320 | FALSE |
| Raw | Site-year | Overall | RIC - RNO | planned | 56.625 | 55.846 | 10.408 | -67.151 | 180.401 | 0.334 | FALSE |
| Raw | Pooled | V_2023 | RIC - RNO | planned | 145.825 | 96.729 | 27.000 | -52.646 | 344.296 | 0.143 | FALSE |
| Raw | Site-year | V_2023 | RIC - RNO | planned | 145.825 | 161.433 | 9.000 | -219.363 | 511.013 | 0.390 | FALSE |
| Raw | Pooled | O2E_2024 | RIC - RNO | planned | 0.550 | 96.729 | 27.000 | -197.921 | 199.021 | 0.996 | FALSE |
| Raw | Site-year | O2E_2024 | RIC - RNO | planned | 0.550 | 35.613 | 9.000 | -80.013 | 81.113 | 0.988 | FALSE |
| Raw | Pooled | O2W_2024 | RIC - RNO | planned | 23.500 | 96.729 | 27.000 | -174.971 | 221.971 | 0.810 | FALSE |
| Raw | Site-year | O2W_2024 | RIC - RNO | planned | 23.500 | 27.207 | 9.000 | -38.047 | 85.047 | 0.410 | FALSE |
| Raw | Pooled | Overall | Rolled minus tilled systems | planned | -223.272 | 27.791 | 9.000 | -286.140 | -160.404 | 0.000 | FALSE |
| Raw | Site-year | Overall | Rolled minus tilled systems | planned | -223.272 | 27.791 | 6.116 | -290.964 | -155.580 | 0.000 | FALSE |
| Raw | Pooled | V_2023 | Rolled minus tilled systems | planned | -649.329 | 48.136 | 9.000 | -758.220 | -540.438 | 0.000 | FALSE |
| Raw | Site-year | V_2023 | Rolled minus tilled systems | planned | -649.329 | 66.917 | 3.000 | -862.288 | -436.370 | 0.002 | FALSE |
| Raw | Pooled | O2E_2024 | Rolled minus tilled systems | planned | -39.875 | 48.136 | 9.000 | -148.766 | 69.016 | 0.429 | FALSE |
| Raw | Site-year | O2E_2024 | Rolled minus tilled systems | planned | -39.875 | 26.315 | 3.000 | -123.620 | 43.870 | 0.227 | FALSE |
| Raw | Pooled | O2W_2024 | Rolled minus tilled systems | planned | 19.387 | 48.136 | 9.000 | -89.503 | 128.278 | 0.697 | FALSE |
| Raw | Site-year | O2W_2024 | Rolled minus tilled systems | planned | 19.387 | 42.200 | 3.000 | -114.913 | 153.688 | 0.677 | FALSE |
| Raw | Pooled | Overall | Rolled mowing minus tilled mowing | planned | -179.008 | 50.908 | 35.563 | -282.299 | -75.717 | 0.001 | FALSE |
| Raw | Site-year | Overall | Rolled mowing minus tilled mowing | planned | -179.008 | 50.908 | 16.163 | -286.841 | -71.176 | 0.003 | FALSE |
| Raw | Pooled | V_2023 | Rolled mowing minus tilled mowing | planned | -536.350 | 88.176 | 35.563 | -715.255 | -357.445 | 0.000 | FALSE |
| Raw | Site-year | V_2023 | Rolled mowing minus tilled mowing | planned | -536.350 | 140.285 | 11.968 | -842.097 | -230.603 | 0.002 | FALSE |
| Raw | Pooled | O2E_2024 | Rolled mowing minus tilled mowing | planned | -16.725 | 88.176 | 35.563 | -195.630 | 162.180 | 0.851 | FALSE |
| Raw | Site-year | O2E_2024 | Rolled mowing minus tilled mowing | planned | -16.725 | 37.846 | 9.297 | -101.922 | 68.472 | 0.669 | FALSE |
| Raw | Pooled | O2W_2024 | Rolled mowing minus tilled mowing | planned | 16.050 | 88.176 | 35.563 | -162.855 | 194.955 | 0.857 | FALSE |
| Raw | Site-year | O2W_2024 | Rolled mowing minus tilled mowing | planned | 16.050 | 47.039 | 4.542 | -108.627 | 140.727 | 0.748 | FALSE |
| Square root | Pooled | Overall | TIC - TIM | planned | 0.268 | 1.551 | 27.000 | -2.914 | 3.450 | 0.864 | FALSE |
| Square root | Site-year | Overall | TIC - TIM | planned | 0.268 | 1.551 | 22.197 | -2.947 | 3.482 | 0.864 | FALSE |
| Square root | Pooled | V_2023 | TIC - TIM | planned | 3.704 | 2.686 | 27.000 | -1.807 | 9.215 | 0.179 | FALSE |
| Square root | Site-year | V_2023 | TIC - TIM | planned | 3.704 | 3.446 | 9.000 | -4.091 | 11.499 | 0.310 | FALSE |
| Square root | Pooled | O2E_2024 | TIC - TIM | planned | 1.403 | 2.686 | 27.000 | -4.109 | 6.914 | 0.606 | FALSE |
| Square root | Site-year | O2E_2024 | TIC - TIM | planned | 1.403 | 2.382 | 9.000 | -3.985 | 6.790 | 0.570 | FALSE |
| Square root | Pooled | O2W_2024 | TIC - TIM | planned | -4.303 | 2.686 | 27.000 | -9.814 | 1.208 | 0.121 | FALSE |
| Square root | Site-year | O2W_2024 | TIC - TIM | planned | -4.303 | 2.024 | 9.000 | -8.882 | 0.277 | 0.062 | FALSE |
| Square root | Pooled | Overall | RIM - RNO | planned | 2.330 | 1.551 | 27.000 | -0.852 | 5.512 | 0.145 | FALSE |
| Square root | Site-year | Overall | RIM - RNO | planned | 2.330 | 1.551 | 22.197 | -0.884 | 5.544 | 0.147 | FALSE |
| Square root | Pooled | V_2023 | RIM - RNO | planned | 5.436 | 2.686 | 27.000 | -0.075 | 10.948 | 0.053 | FALSE |
| Square root | Site-year | V_2023 | RIM - RNO | planned | 5.436 | 3.446 | 9.000 | -2.359 | 13.231 | 0.149 | FALSE |
| Square root | Pooled | O2E_2024 | RIM - RNO | planned | 0.177 | 2.686 | 27.000 | -5.334 | 5.688 | 0.948 | FALSE |
| Square root | Site-year | O2E_2024 | RIM - RNO | planned | 0.177 | 2.382 | 9.000 | -5.211 | 5.565 | 0.942 | FALSE |
| Square root | Pooled | O2W_2024 | RIM - RNO | planned | 1.377 | 2.686 | 27.000 | -4.134 | 6.888 | 0.612 | FALSE |
| Square root | Site-year | O2W_2024 | RIM - RNO | planned | 1.377 | 2.024 | 9.000 | -3.203 | 5.956 | 0.514 | FALSE |
| Square root | Pooled | Overall | RIC - RNO | planned | 2.490 | 1.551 | 27.000 | -0.692 | 5.672 | 0.120 | FALSE |
| Square root | Site-year | Overall | RIC - RNO | planned | 2.490 | 1.551 | 22.197 | -0.725 | 5.704 | 0.123 | FALSE |
| Square root | Pooled | V_2023 | RIC - RNO | planned | 6.986 | 2.686 | 27.000 | 1.475 | 12.497 | 0.015 | FALSE |
| Square root | Site-year | V_2023 | RIC - RNO | planned | 6.986 | 3.446 | 9.000 | -0.809 | 14.781 | 0.073 | FALSE |
| Square root | Pooled | O2E_2024 | RIC - RNO | planned | 0.371 | 2.686 | 27.000 | -5.140 | 5.882 | 0.891 | FALSE |
| Square root | Site-year | O2E_2024 | RIC - RNO | planned | 0.371 | 2.382 | 9.000 | -5.017 | 5.759 | 0.880 | FALSE |
| Square root | Pooled | O2W_2024 | RIC - RNO | planned | 0.113 | 2.686 | 27.000 | -5.399 | 5.624 | 0.967 | FALSE |
| Square root | Site-year | O2W_2024 | RIC - RNO | planned | 0.113 | 2.024 | 9.000 | -4.467 | 4.692 | 0.957 | FALSE |
| Square root | Pooled | Overall | Rolled minus tilled systems | planned | -7.562 | 1.093 | 9.000 | -10.035 | -5.090 | 0.000 | FALSE |
| Square root | Site-year | Overall | Rolled minus tilled systems | planned | -7.562 | 1.093 | 4.270 | -10.523 | -4.602 | 0.002 | FALSE |
| Square root | Pooled | V_2023 | Rolled minus tilled systems | planned | -17.974 | 1.893 | 9.000 | -22.257 | -13.691 | 0.000 | FALSE |
| Square root | Site-year | V_2023 | Rolled minus tilled systems | planned | -17.974 | 0.532 | 3.000 | -19.667 | -16.281 | 0.000 | FALSE |
| Square root | Pooled | O2E_2024 | Rolled minus tilled systems | planned | -4.441 | 1.893 | 9.000 | -8.724 | -0.158 | 0.044 | FALSE |
| Square root | Site-year | O2E_2024 | Rolled minus tilled systems | planned | -4.441 | 1.267 | 3.000 | -8.473 | -0.409 | 0.039 | FALSE |
| Square root | Pooled | O2W_2024 | Rolled minus tilled systems | planned | -0.272 | 1.893 | 9.000 | -4.554 | 4.011 | 0.889 | FALSE |
| Square root | Site-year | O2W_2024 | Rolled minus tilled systems | planned | -0.272 | 2.977 | 3.000 | -9.747 | 9.204 | 0.933 | FALSE |
| Square root | Pooled | Overall | Rolled mowing minus tilled mowing | planned | -6.705 | 1.612 | 29.147 | -10.001 | -3.409 | 0.000 | FALSE |
| Square root | Site-year | Overall | Rolled mowing minus tilled mowing | planned | -6.705 | 1.612 | 15.952 | -10.122 | -3.287 | 0.001 | FALSE |
| Square root | Pooled | V_2023 | Rolled mowing minus tilled mowing | planned | -14.826 | 2.792 | 29.147 | -20.534 | -9.118 | 0.000 | FALSE |
| Square root | Site-year | V_2023 | Rolled mowing minus tilled mowing | planned | -14.826 | 2.685 | 9.702 | -20.834 | -8.819 | 0.000 | FALSE |
| Square root | Pooled | O2E_2024 | Rolled mowing minus tilled mowing | planned | -3.746 | 2.792 | 29.147 | -9.454 | 1.962 | 0.190 | FALSE |
| Square root | Site-year | O2E_2024 | Rolled mowing minus tilled mowing | planned | -3.746 | 2.217 | 11.635 | -8.593 | 1.101 | 0.118 | FALSE |
| Square root | Pooled | O2W_2024 | Rolled mowing minus tilled mowing | planned | -1.543 | 2.792 | 29.147 | -7.251 | 4.166 | 0.585 | FALSE |
| Square root | Site-year | O2W_2024 | Rolled mowing minus tilled mowing | planned | -1.543 | 3.355 | 4.722 | -10.322 | 7.237 | 0.666 | FALSE |

Design-based planned contrasts (unadjusted)

## Check against existing Field V analysis

The committed Field V raw and square-root split-plot analysis used
site-specific error estimates. Reproduce its in-row results before
interpreting the extension.

``` r
reference <- tibble(scale = c("Raw", "Raw", "Square root", "Square root"),
                    effect = rep(c("System", "Management within system"), 2),
                    reference_F = c(94.1584, 0.7366, 1141.5654, 1.8967))
field_v_check <- design_tests |> filter(site_year == "V_2023", variance == "Site-year") |>
  left_join(reference, by = c("scale", "effect")) |>
  mutate(F_difference = F-reference_F)
show_table(field_v_check, "Field V reproduction check (reference rounded to four decimals)", 5)
```

| scale | p.value | site_year | effect | num_df | den_df | F | variance | reference_F | F_difference |
|:---|---:|:---|:---|---:|---:|---:|:---|---:|---:|
| Raw | 0.00232 | V_2023 | System | 1 | 3 | 94.15839 | Site-year | 94.1584 | -1e-05 |
| Raw | 0.55618 | V_2023 | Management within system | 3 | 9 | 0.73656 | Site-year | 0.7366 | -4e-05 |
| Square root | 0.00006 | V_2023 | System | 1 | 3 | 1141.56544 | Site-year | 1141.5654 | 4e-05 |
| Square root | 0.20065 | V_2023 | Management within system | 3 | 9 | 1.89673 | Site-year | 1.8967 | 3e-05 |

Field V reproduction check (reference rounded to four decimals)

``` r
stopifnot(nrow(field_v_check) == 4L, all(abs(field_v_check$F_difference) < 0.001))
```

## Design-based diagnostics

Within-main-plot centered residuals are correlated by construction. Use
their spread descriptively; the paired differences are independent
across blocks under the working design assumptions. Four blocks per
site-year limit diagnosis.

``` r
for (s in names(design_fits)) {
  f <- design_fits[[s]]
  print(ggplot(f$wp, aes(site_year, difference)) + geom_point(size = 2) +
    geom_hline(yintercept = 0, linetype = 2) + labs(title = s, y = "Paired main-plot difference") +
    theme_classic(base_size = 16))
  print(ggplot(f$centered, aes(cell, z-cell, colour = termination)) +
    geom_hline(yintercept = 0, linetype = 2) + geom_point(size = 2) +
    facet_wrap(~site_year, scales = "free") +
    labs(title = s, x = "Fitted centered value", y = "Centered residual") +
    theme_classic(base_size = 16))
}
```

![](inrow_weed_biomass_audit_files/figure-gfm/design-diagnostics-1.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/design-diagnostics-2.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/design-diagnostics-3.png)<!-- -->![](inrow_weed_biomass_audit_files/figure-gfm/design-diagnostics-4.png)<!-- -->

# Compare candidate inference on the same scale

Compare B and C using the same estimands and scale, not the smallest
p-value. Mixed-model means and design means can differ with
heterogeneous covariance. The pooled design model is a benchmark, not a
default when variance differs. All-pairwise results are exported but do
not imply a model has been accepted.

``` r
mixed_for_compare <- if (nrow(mixed_planned)) mixed_planned |>
  left_join(specs |> select(model, scale), by = "model") |>
  select(model, scale, site_year, contrast, estimate, SE, df, lower.CL, upper.CL, p.value) else tibble()
design_for_compare <- design_planned |>
  mutate(model = paste("C", variance)) |>
  select(model, scale, site_year, contrast, estimate, SE, df, lower.CL, upper.CL, p.value)
comparison <- bind_rows(mixed_for_compare, design_for_compare)
show_table(comparison |> filter(scale == "Square root") |>
             arrange(site_year, contrast, model), "Square-root candidate comparison")
```

| model | scale | site_year | contrast | estimate | SE | df | lower.CL | upper.CL | p.value |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|
| B_sqrt | Square root | O2E_2024 | RIC - RNO | 0.371 | 2.642 | 28.760 | -5.035 | 5.776 | 0.889 |
| B_sqrt_hetero | Square root | O2E_2024 | RIC - RNO | 0.371 | 2.217 | 24.000 | -4.205 | 4.947 | 0.869 |
| C Pooled | Square root | O2E_2024 | RIC - RNO | 0.371 | 2.686 | 27.000 | -5.140 | 5.882 | 0.891 |
| C Site-year | Square root | O2E_2024 | RIC - RNO | 0.371 | 2.382 | 9.000 | -5.017 | 5.759 | 0.880 |
| B_sqrt | Square root | O2E_2024 | RIM - RNO | 0.177 | 2.642 | 28.760 | -5.229 | 5.582 | 0.947 |
| B_sqrt_hetero | Square root | O2E_2024 | RIM - RNO | 0.177 | 2.217 | 24.000 | -4.399 | 4.753 | 0.937 |
| C Pooled | Square root | O2E_2024 | RIM - RNO | 0.177 | 2.686 | 27.000 | -5.334 | 5.688 | 0.948 |
| C Site-year | Square root | O2E_2024 | RIM - RNO | 0.177 | 2.382 | 9.000 | -5.211 | 5.565 | 0.942 |
| B_sqrt | Square root | O2E_2024 | Rolled minus tilled systems | -4.441 | 1.996 | 9.019 | -8.956 | 0.073 | 0.053 |
| B_sqrt_hetero | Square root | O2E_2024 | Rolled minus tilled systems | -4.441 | 2.067 | 24.000 | -8.707 | -0.176 | 0.042 |
| C Pooled | Square root | O2E_2024 | Rolled minus tilled systems | -4.441 | 1.893 | 9.000 | -8.724 | -0.158 | 0.044 |
| C Site-year | Square root | O2E_2024 | Rolled minus tilled systems | -4.441 | 1.267 | 3.000 | -8.473 | -0.409 | 0.039 |
| B_sqrt | Square root | O2E_2024 | Rolled mowing minus tilled mowing | -3.746 | 2.839 | 26.424 | -9.576 | 2.084 | 0.198 |
| B_sqrt_hetero | Square root | O2E_2024 | Rolled mowing minus tilled mowing | -3.746 | 2.672 | 24.000 | -9.260 | 1.768 | 0.174 |
| C Pooled | Square root | O2E_2024 | Rolled mowing minus tilled mowing | -3.746 | 2.792 | 29.147 | -9.454 | 1.962 | 0.190 |
| C Site-year | Square root | O2E_2024 | Rolled mowing minus tilled mowing | -3.746 | 2.217 | 11.635 | -8.593 | 1.101 | 0.118 |
| B_sqrt | Square root | O2E_2024 | TIC - TIM | 1.403 | 2.642 | 28.760 | -4.003 | 6.808 | 0.600 |
| B_sqrt_hetero | Square root | O2E_2024 | TIC - TIM | 1.403 | 2.217 | 24.000 | -3.173 | 5.978 | 0.533 |
| C Pooled | Square root | O2E_2024 | TIC - TIM | 1.403 | 2.686 | 27.000 | -4.109 | 6.914 | 0.606 |
| C Site-year | Square root | O2E_2024 | TIC - TIM | 1.403 | 2.382 | 9.000 | -3.985 | 6.790 | 0.570 |
| B_sqrt | Square root | O2W_2024 | RIC - RNO | 0.113 | 2.642 | 28.760 | -5.293 | 5.518 | 0.966 |
| B_sqrt_hetero | Square root | O2W_2024 | RIC - RNO | 0.113 | 2.236 | 24.000 | -4.502 | 4.727 | 0.960 |
| C Pooled | Square root | O2W_2024 | RIC - RNO | 0.113 | 2.686 | 27.000 | -5.399 | 5.624 | 0.967 |
| C Site-year | Square root | O2W_2024 | RIC - RNO | 0.113 | 2.024 | 9.000 | -4.467 | 4.692 | 0.957 |
| B_sqrt | Square root | O2W_2024 | RIM - RNO | 1.377 | 2.642 | 28.760 | -4.029 | 6.782 | 0.606 |
| B_sqrt_hetero | Square root | O2W_2024 | RIM - RNO | 1.377 | 2.236 | 24.000 | -3.238 | 5.992 | 0.544 |
| C Pooled | Square root | O2W_2024 | RIM - RNO | 1.377 | 2.686 | 27.000 | -4.134 | 6.888 | 0.612 |
| C Site-year | Square root | O2W_2024 | RIM - RNO | 1.377 | 2.024 | 9.000 | -3.203 | 5.956 | 0.514 |
| B_sqrt | Square root | O2W_2024 | Rolled minus tilled systems | -0.272 | 1.996 | 9.019 | -4.786 | 4.243 | 0.895 |
| B_sqrt_hetero | Square root | O2W_2024 | Rolled minus tilled systems | -0.272 | 2.075 | 24.000 | -4.554 | 4.011 | 0.897 |
| C Pooled | Square root | O2W_2024 | Rolled minus tilled systems | -0.272 | 1.893 | 9.000 | -4.554 | 4.011 | 0.889 |
| C Site-year | Square root | O2W_2024 | Rolled minus tilled systems | -0.272 | 2.977 | 3.000 | -9.747 | 9.204 | 0.933 |
| B_sqrt | Square root | O2W_2024 | Rolled mowing minus tilled mowing | -1.543 | 2.839 | 26.424 | -7.373 | 4.288 | 0.591 |
| B_sqrt_hetero | Square root | O2W_2024 | Rolled mowing minus tilled mowing | -1.543 | 2.687 | 24.000 | -7.089 | 4.004 | 0.571 |
| C Pooled | Square root | O2W_2024 | Rolled mowing minus tilled mowing | -1.543 | 2.792 | 29.147 | -7.251 | 4.166 | 0.585 |
| C Site-year | Square root | O2W_2024 | Rolled mowing minus tilled mowing | -1.543 | 3.355 | 4.722 | -10.322 | 7.237 | 0.666 |
| B_sqrt | Square root | O2W_2024 | TIC - TIM | -4.303 | 2.642 | 28.760 | -9.708 | 1.103 | 0.114 |
| B_sqrt_hetero | Square root | O2W_2024 | TIC - TIM | -4.303 | 2.236 | 24.000 | -8.918 | 0.312 | 0.066 |
| C Pooled | Square root | O2W_2024 | TIC - TIM | -4.303 | 2.686 | 27.000 | -9.814 | 1.208 | 0.121 |
| C Site-year | Square root | O2W_2024 | TIC - TIM | -4.303 | 2.024 | 9.000 | -8.882 | 0.277 | 0.062 |
| B_sqrt | Square root | Overall | RIC - RNO | 2.490 | 1.525 | 28.760 | -0.631 | 5.611 | 0.114 |
| B_sqrt_hetero | Square root | Overall | RIC - RNO | 2.490 | 1.487 | 24.000 | -0.579 | 5.558 | 0.107 |
| C Pooled | Square root | Overall | RIC - RNO | 2.490 | 1.551 | 27.000 | -0.692 | 5.672 | 0.120 |
| C Site-year | Square root | Overall | RIC - RNO | 2.490 | 1.551 | 22.197 | -0.725 | 5.704 | 0.123 |
| B_sqrt | Square root | Overall | RIM - RNO | 2.330 | 1.525 | 28.760 | -0.791 | 5.451 | 0.138 |
| B_sqrt_hetero | Square root | Overall | RIM - RNO | 2.330 | 1.487 | 24.000 | -0.739 | 5.399 | 0.130 |
| C Pooled | Square root | Overall | RIM - RNO | 2.330 | 1.551 | 27.000 | -0.852 | 5.512 | 0.145 |
| C Site-year | Square root | Overall | RIM - RNO | 2.330 | 1.551 | 22.197 | -0.884 | 5.544 | 0.147 |
| B_sqrt | Square root | Overall | Rolled minus tilled systems | -7.562 | 1.153 | 9.019 | -10.169 | -4.956 | 0.000 |
| B_sqrt_hetero | Square root | Overall | Rolled minus tilled systems | -7.562 | 1.289 | 24.000 | -10.223 | -4.902 | 0.000 |
| C Pooled | Square root | Overall | Rolled minus tilled systems | -7.562 | 1.093 | 9.000 | -10.035 | -5.090 | 0.000 |
| C Site-year | Square root | Overall | Rolled minus tilled systems | -7.562 | 1.093 | 4.270 | -10.523 | -4.602 | 0.002 |
| B_sqrt | Square root | Overall | Rolled mowing minus tilled mowing | -6.705 | 1.639 | 26.424 | -10.071 | -3.339 | 0.000 |
| B_sqrt_hetero | Square root | Overall | Rolled mowing minus tilled mowing | -6.705 | 1.718 | 24.000 | -10.251 | -3.159 | 0.001 |
| C Pooled | Square root | Overall | Rolled mowing minus tilled mowing | -6.705 | 1.612 | 29.147 | -10.001 | -3.409 | 0.000 |
| C Site-year | Square root | Overall | Rolled mowing minus tilled mowing | -6.705 | 1.612 | 15.952 | -10.122 | -3.287 | 0.001 |
| B_sqrt | Square root | Overall | TIC - TIM | 0.268 | 1.525 | 28.760 | -2.853 | 3.389 | 0.862 |
| B_sqrt_hetero | Square root | Overall | TIC - TIM | 0.268 | 1.487 | 24.000 | -2.801 | 3.337 | 0.859 |
| C Pooled | Square root | Overall | TIC - TIM | 0.268 | 1.551 | 27.000 | -2.914 | 3.450 | 0.864 |
| C Site-year | Square root | Overall | TIC - TIM | 0.268 | 1.551 | 22.197 | -2.947 | 3.482 | 0.864 |
| B_sqrt | Square root | V_2023 | RIC - RNO | 6.986 | 2.642 | 28.760 | 1.580 | 12.392 | 0.013 |
| B_sqrt_hetero | Square root | V_2023 | RIC - RNO | 6.986 | 3.159 | 24.000 | 0.466 | 13.506 | 0.037 |
| C Pooled | Square root | V_2023 | RIC - RNO | 6.986 | 2.686 | 27.000 | 1.475 | 12.497 | 0.015 |
| C Site-year | Square root | V_2023 | RIC - RNO | 6.986 | 3.446 | 9.000 | -0.809 | 14.781 | 0.073 |
| B_sqrt | Square root | V_2023 | RIM - RNO | 5.436 | 2.642 | 28.760 | 0.031 | 10.842 | 0.049 |
| B_sqrt_hetero | Square root | V_2023 | RIM - RNO | 5.436 | 3.159 | 24.000 | -1.084 | 11.957 | 0.098 |
| C Pooled | Square root | V_2023 | RIM - RNO | 5.436 | 2.686 | 27.000 | -0.075 | 10.948 | 0.053 |
| C Site-year | Square root | V_2023 | RIM - RNO | 5.436 | 3.446 | 9.000 | -2.359 | 13.231 | 0.149 |
| B_sqrt | Square root | V_2023 | Rolled minus tilled systems | -17.974 | 1.996 | 9.019 | -22.489 | -13.459 | 0.000 |
| B_sqrt_hetero | Square root | V_2023 | Rolled minus tilled systems | -17.974 | 2.526 | 24.000 | -23.188 | -12.760 | 0.000 |
| C Pooled | Square root | V_2023 | Rolled minus tilled systems | -17.974 | 1.893 | 9.000 | -22.257 | -13.691 | 0.000 |
| C Site-year | Square root | V_2023 | Rolled minus tilled systems | -17.974 | 0.532 | 3.000 | -19.667 | -16.281 | 0.000 |
| B_sqrt | Square root | V_2023 | Rolled mowing minus tilled mowing | -14.826 | 2.839 | 26.424 | -20.656 | -8.996 | 0.000 |
| B_sqrt_hetero | Square root | V_2023 | Rolled mowing minus tilled mowing | -14.826 | 3.493 | 24.000 | -22.036 | -7.616 | 0.000 |
| C Pooled | Square root | V_2023 | Rolled mowing minus tilled mowing | -14.826 | 2.792 | 29.147 | -20.534 | -9.118 | 0.000 |
| C Site-year | Square root | V_2023 | Rolled mowing minus tilled mowing | -14.826 | 2.685 | 9.702 | -20.834 | -8.819 | 0.000 |
| B_sqrt | Square root | V_2023 | TIC - TIM | 3.704 | 2.642 | 28.760 | -1.701 | 9.110 | 0.172 |
| B_sqrt_hetero | Square root | V_2023 | TIC - TIM | 3.704 | 3.159 | 24.000 | -2.816 | 10.225 | 0.253 |
| C Pooled | Square root | V_2023 | TIC - TIM | 3.704 | 2.686 | 27.000 | -1.807 | 9.215 | 0.179 |
| C Site-year | Square root | V_2023 | TIC - TIM | 3.704 | 3.446 | 9.000 | -4.091 | 11.499 | 0.310 |

Square-root candidate comparison

# Original-assignment sensitivity

Repeat design-based tests and planned contrasts using the originally
assigned labels. Also repeat the prespecified square-root heterogeneous
mixed-model candidate. These are sensitivity checks, not a decision to
retain that model. Original assignment does not change physical plot
identity or biomass.

``` r
assigned <- dat |> mutate(treatment = treatment_assigned)
assigned_design <- lapply(names(design_fits), function(s) partition(assigned, s))
assignment_tests <- bind_rows(design_tests |> mutate(assignment = "Implemented"),
  map_dfr(assigned_design, "tests") |> mutate(assignment = "Assigned"))
assignment_planned <- bind_rows(design_planned |> mutate(assignment = "Implemented"),
  map_dfr(assigned_design, contrast_design, weights = planned, kind = "planned") |>
    mutate(assignment = "Assigned"))
assigned_b <- fit_one(assigned, "Square root", "Site-year")
cat("Assigned heterogeneous square-root fit warnings:", paste(assigned_b$warnings, collapse = "; "), "\n")
```

    ## Assigned heterogeneous square-root fit warnings:

``` r
if (inherits(assigned_b$fit, "error")) print(conditionMessage(assigned_b$fit)) else {
  print(nlme::VarCorr(assigned_b$fit))
  cat("Assigned fit approximate variance covariance available:", is.matrix(assigned_b$fit$apVar), "\n")
}
```

    ##                Variance     StdDev  
    ## block_id =     pdLogChol(1)         
    ## (Intercept)    3.461005     1.860378
    ## main_plot_id = pdLogChol(1)         
    ## (Intercept)    5.600194     2.366473
    ## Residual       9.867109     3.141195
    ## Assigned fit approximate variance covariance available: TRUE

``` r
assigned_b_contrasts <- bind_rows(get_mixed(assigned_b, "B_sqrt_hetero", FALSE, "planned"),
                                 get_mixed(assigned_b, "B_sqrt_hetero", TRUE, "planned"))
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
show_table(assignment_tests |> filter(variance == "Site-year"), "Site-specific tests by assignment")
```

| scale | p.value | site_year | effect | num_df | den_df | F | variance | assignment |
|:---|---:|:---|:---|---:|---:|---:|:---|:---|
| Raw | 0.002 | V_2023 | System | 1 | 3 | 94.158 | Site-year | Implemented |
| Raw | 0.556 | V_2023 | Management within system | 3 | 9 | 0.737 | Site-year | Implemented |
| Raw | 0.227 | O2E_2024 | System | 1 | 3 | 2.296 | Site-year | Implemented |
| Raw | 0.650 | O2E_2024 | Management within system | 3 | 9 | 0.568 | Site-year | Implemented |
| Raw | 0.677 | O2W_2024 | System | 1 | 3 | 0.211 | Site-year | Implemented |
| Raw | 0.367 | O2W_2024 | Management within system | 3 | 9 | 1.191 | Site-year | Implemented |
| Square root | 0.000 | V_2023 | System | 1 | 3 | 1141.565 | Site-year | Implemented |
| Square root | 0.201 | V_2023 | Management within system | 3 | 9 | 1.897 | Site-year | Implemented |
| Square root | 0.039 | O2E_2024 | System | 1 | 3 | 12.288 | Site-year | Implemented |
| Square root | 0.944 | O2E_2024 | Management within system | 3 | 9 | 0.124 | Site-year | Implemented |
| Square root | 0.933 | O2W_2024 | System | 1 | 3 | 0.008 | Site-year | Implemented |
| Square root | 0.237 | O2W_2024 | Management within system | 3 | 9 | 1.696 | Site-year | Implemented |
| Raw | 0.002 | V_2023 | System | 1 | 3 | 94.158 | Site-year | Assigned |
| Raw | 0.733 | V_2023 | Management within system | 3 | 9 | 0.436 | Site-year | Assigned |
| Raw | 0.227 | O2E_2024 | System | 1 | 3 | 2.296 | Site-year | Assigned |
| Raw | 0.650 | O2E_2024 | Management within system | 3 | 9 | 0.568 | Site-year | Assigned |
| Raw | 0.677 | O2W_2024 | System | 1 | 3 | 0.211 | Site-year | Assigned |
| Raw | 0.286 | O2W_2024 | Management within system | 3 | 9 | 1.476 | Site-year | Assigned |
| Square root | 0.000 | V_2023 | System | 1 | 3 | 1141.565 | Site-year | Assigned |
| Square root | 0.749 | V_2023 | Management within system | 3 | 9 | 0.412 | Site-year | Assigned |
| Square root | 0.039 | O2E_2024 | System | 1 | 3 | 12.288 | Site-year | Assigned |
| Square root | 0.944 | O2E_2024 | Management within system | 3 | 9 | 0.124 | Site-year | Assigned |
| Square root | 0.933 | O2W_2024 | System | 1 | 3 | 0.008 | Site-year | Assigned |
| Square root | 0.144 | O2W_2024 | Management within system | 3 | 9 | 2.319 | Site-year | Assigned |

Site-specific tests by assignment

# Decisions for review

Before selecting a model, review the following in order:

1.  Did the candidate fit without serious numerical or
    parameter-estimation problems?
2.  Do residual plots, spread and low-biomass predictions support the
    Gaussian working model?
3.  Is common residual variance plausible, or is the heterogeneous model
    necessary?
4.  Do design-based comparisons support the same substantive conclusions
    on the same scale?
5.  Are the conclusions sensitive to original vs implemented assignment?
6.  Which contrasts, if any, can be reported with defensible
    uncertainty? Is an omnibus test and multiplicity strategy suitable
    for a five-system letter display?

No automatic selection, protected LSD, or CLD is performed. A finite
Gaussian estimate for the all-zero cell does not prove that its
confidence interval is well calibrated. If the candidate models remain
inadequate, report the observed means and justified restricted
comparisons rather than forcing comprehensive inference. A permutation
analysis would require verification of the original allocation
procedure; it is not included here.

# Export audit tables

``` r
outputs <- list(observed = observed, fit_status = fit_status,
  variance_components = variance_components, mixed_tests = mixed_tests,
  mixed_means = mixed_means, residual_summary = residual_summary,
  mixed_planned = mixed_planned, mixed_pairs = mixed_pairs,
  design_errors = design_errors, design_tests = design_tests,
  design_planned = design_planned, design_pairs = design_pairs,
  field_v_check = field_v_check, comparison = comparison,
  assignment_tests = assignment_tests, assignment_planned = assignment_planned,
  assigned_b_contrasts = assigned_b_contrasts, inference_errors = inference_errors)
iwalk(outputs, function(x, name) {
  if (ncol(x) == 0L) x <- tibble(status = "No results; review fit status and inference errors")
  write_csv(x, file.path(out, paste0(name, ".csv")))
})
```

# Reproducibility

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
