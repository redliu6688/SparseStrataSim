# SparseStrataSim

`SparseStrataSim` simulates calendar-time, event-driven randomized survival trials and compares analysis strategies for sparse randomization or analysis strata.

Author and maintainer: Honghong Liu (`hliu47@ncsu.edu`)  
Affiliation: Biostatistics and Data Management, Daiichi Sankyo, Inc., Basking Ridge, New Jersey, USA

## Main features

- Calendar-time enrollment and event-driven interim/final analyses.
- Weibull, exponential, log-normal, and log-logistic baseline survival models parameterized by reference-arm median survival.
- Exponential dropout specified by `dropout_rate` and `dropout_time_months`.
- Prognostic, predictive, combined, and noise factors with binary or multi-level structures.
- Unstratified, full-stratified, level-collapse, sparse-pooling, factor-removal, and partial-crossing analyses.
- Automatic matched-null simulation for type I error.
- Optional patient-level and replicate-level output.
- Optional plots by method or by number of planned strata.

## Installation from a checkout

From the repository root, use R 4.1 or later.

~~~r
install.packages(c("survival", "ggplot2", "remotes"))
remotes::install_local(".", upgrade = "never")
library(SparseStrataSim)
~~~

## A two-look example with 48 strata

Run the example after installation. The default five replicates per condition exercise the interface. Use a larger run and report Monte Carlo uncertainty for design evaluation.

~~~r
source(system.file("examples", "K4B1T.R", package = "SparseStrataSim"))
~~~

The example uses 600 patients, four binary factors, a three-level factor, and cuts at 200 and 400 events. The Weibull scale is 5 in the reference group, so its median is 5 times log(2) to the power 2/3. Dropout is 5% per time unit. The routine interprets all time inputs on one common scale.

## Interpretation

* Power and type I error are one-sided Cox Wald rejection rates at individual looks. Repeated testing at the nominal level can increase the probability of any rejection. The package does not compute a group-sequential decision.
* Effective information equals four times the null log-rank variance. It describes risk-set balance, even under an alternative.
* Within each original stratum, complete blocks contain equal arm totals. Remaining patients receive independent Bernoulli assignments. Tied enrollment times are ordered by patient ID.
* The generator tries up to 50 times to reach the final target. Inspect both retry rates in the full summary. Any retries condition the results on reaching that target. Failed Wald tests contribute no rejection. Inspect failure rates before interpreting operating characteristics.
* The research manuscript uses a separate C++ simulator for log-rank testing, monitoring and the high-precision null analyses. This companion package draws its own simulations.

## Quick example

```r
D <- make_factor(
  name = "D",
  prevalence = c(`0` = 0.50, `1` = 0.40, `2` = 0.10),
  role = "prognostic",
  reference_level = "0",
  prognostic_hr = c(`1` = 1.50, `2` = 2.25)
)

factors <- make_default_factor_set(
  n_prognostic = 1,
  n_noise = 1,
  binary_names = c("A", "B"),
  prevalence = c(0.25, 0.30),
  prognostic_hr = "moderate",
  custom_factors = list(D)
)

strategies <- list(
  strategy_unstratified(),
  strategy_full(),
  strategy_collapse(
    factor = "D",
    groups = list(D0 = "0", D12 = c("1", "2"))
  ),
  strategy_pool_sparse(cutoff = 5),
  strategy_remove_order(order = c("A", "D", "B"), cutoff = 5),
  strategy_partial_cross(factor = "D", rare_levels = "2")
)

result <- run_sparse_strata_sim(
  factors = factors,
  strategies = strategies,
  n_total = 300,
  event_targets = c(IA = 90, FA = 180),
  treatment_hr = 0.70,
  accrual = make_accrual_model(
    distribution = "uniform",
    duration_months = 18
  ),
  event_model = make_event_model(
    distribution = "weibull",
    median_months = 8,
    shape = 1.5
  ),
  censoring = make_censoring_model(
    dropout_rate = 0.05,
    dropout_time_months = 12
  ),
  block_size = 4,
  n_sim = 20,
  cores = 1,
  patient_output = "example",
  output = "full"
)
```

## Automatic matched-null type I error

Each call runs two sets of trials.

1. the primary simulation using the requested treatment effect.
2. a matched-null simulation using the same factors, accrual, survival distribution, censoring, randomization, event targets, and analysis methods, but setting every individual treatment HR to 1.

Therefore, `type1_error` is populated for every strategy and look, even when the primary design uses `treatment_hr = 0.70` or contains predictive factors. For predictive designs, prognostic effects remain in the matched null, while all treatment-effect modifiers are removed.

`n_sim = 20` means 20 primary replicates and 20 matched-null replicates.

## Summary output

```r
summary_table <- as.data.frame(result$summary)
View(summary_table)
```

Important columns include:

| Column | Meaning |
|---|---|
| `power` | Rejection probability in the primary simulation |
| `type1_error` | Rejection probability in the matched-null simulation |
| `mean_hr` | Mean estimated treatment HR |
| `empirical_se` | Empirical SD of estimated log-HR |
| `mean_model_based_se` | Mean Cox-model standard error |
| `loghr_bias` | Mean estimated log-HR minus reference log-HR when defined |
| `absolute_loghr_bias` | Absolute log-HR bias |
| `loghr_mse` | Log-HR mean squared error when a single reference HR exists |
| `coverage` | 95% confidence-interval coverage |
| `effective_information_ratio` | Effective information retained, `Deff/D` |
| `information_loss_ratio` | `1 - Deff/D` |
| `sparse_event_share` | Share of events in sparse analysis strata |
| `one_arm_event_strata_proportion` | Event-containing strata represented by only one treatment arm |
| `warning_rate` | Cox-model warning rate |
| `stable_fit_rate` | Stable-fit rate |

The summary contains both `n_reps` and `n_null_reps`.

## Full outputs

```r
View(as.data.frame(result$summary_full))
View(as.data.frame(result$look_summary))
View(as.data.frame(result$raw))
View(as.data.frame(result$null_raw))
View(as.data.frame(result$patient_data))
```

- `result$raw`: primary replicate-level analysis results.
- `result$null_raw`: matched-null replicate-level analysis results used to calculate type I error.
- `result$look_summary`: calendar-time summary for the primary simulation.
- `result$patient_data`: retained primary patient-level records.

## Optional plots

```r
plot_strategy_metric(result, metric = "power", look = "FA")
plot_strategy_metric(result, metric = "type1_error", look = "FA")
plot_strategy_metric(result, metric = "loghr_mse", look = "FA")
plot_strategy_metric(
  result,
  metric = "effective_information_ratio",
  look = "FA"
)
```

To compare designs with different numbers of planned strata:

```r
plot_metric_by_strata(
  results_by_strata,
  metric = "power",
  look = "FA"
)

plot_metric_by_strata(
  results_by_strata,
  metric = "type1_error",
  look = "FA"
)
```

## Export results

```r
write_sparse_strata_results(
  result,
  out_dir = "SparseStrataSim_results",
  prefix = "sparse_strata_demo"
)
```

When full output is retained, this exports the primary and matched-null raw results in separate CSV files.

## Detailed tutorial

Open `inst/examples/SparseStrataSim_tutorial.Rmd`. The simulation chunks are disabled by default for knitting and can be enabled through **Knit with Parameters**.

## Validation status

This package is a simulation prototype. Run a small smoke test, the package tests, and `R CMD check --as-cran` in the target environment before relying on large simulation runs.
