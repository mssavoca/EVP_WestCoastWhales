# Humpback whale population viability: catastrophic mortality

Revision 1.0 — 17 December 2026

## Decision and rationale

Extend the existing sustained-scenario experiment with acute stochastic mortality, without replacing the original model. Environmental productivity controls intrinsic growth, chronic entanglement and vessel strikes remove animals annually, and rare catastrophes remove a fraction of surviving abundance. Oil spills, disease and harmful algal blooms motivate the exploratory scenarios; they are not separately calibrated hazards. Avoid double-counting environmental events already represented by growth rates.

## Design

- Stocks: HI, MX-COW, CASM, as selected by existing stock parameters.
- Existing good, typical and bad environment and chronic mortality scenarios.
- Horizons: 10, 25, 50, 75 and 100 years, extracted from the same trajectories.
- Annual catastrophe probability: 1/10, 1/25, 1/50 or 1/100; plus no catastrophe.
- Event severity: 1%, 5%, 10% or 20% of abundance after annual growth and chronic removals.
- 17 catastrophe treatments per baseline scenario; 459 stock-scenarios for the existing 27 combinations.
- Default 1,000 replicates, seed 42. Event uniforms and chronic mortality draws are shared across catastrophe treatments within each stock and baseline scenario. Event occurrence is independent across stocks.

The annual update uses the existing logistic growth term r*N*(1-N/K), followed by chronic removals capped at available abundance, then acute proportional mortality. Extinction is absorbing. Paired trajectories omit catastrophes or omit all human/acute mortality. Chronic deaths remain absolute annual draws rather than scaling with abundance. Realized deaths are capped and allocated proportionally between chronic sources.

## Inputs and setup

Place `run_catastrophe_scenarios.R` in the existing project root alongside the sustained runner. Run from that root. The script uses existing files in `metadata/scenarios/`: `stock_parameters.csv`, `mortality_scenarios.csv`, `sustained_scenarios.csv`, `experiment_settings.csv`, `stock_apportionment.csv`. It also requires `metadata/derived/entanglement_apportionment.rds` and the existing pinned `ApportionMnStocks` package. It checks the package SHA and cached probabilities. No new R packages are required.

## Run in R

First perform a smoke test (separate output directory):

```r
source("run_catastrophe_scenarios.R")
test <- run_catastrophe_scenarios(n = 10, outdir = "outputs/catastrophe_test")
stopifnot(nrow(test$scenarios) == 459, nrow(test$summary) == 2295)
stopifnot(all(subset(test$summary, severity == 0)$mean_paired_catastrophe_loss < 1e-7))
```

Then run the full experiment:

```r
results <- run_catastrophe_scenarios(n = 1000, seed = 42)
head(results$summary)
subset(results$summary, horizon == 50 & environment == "typical" & mortality == "typical")
```

## Outputs

All full-run CSVs are written to `outputs/catastrophe/`; rerunning overwrites these files, not the sustained outputs.

- `catastrophe_scenarios.csv`: scenario identifiers and assumptions.
- `catastrophe_summary.csv`: horizon-specific abundance, annualized growth, terminal decline probabilities, ever-crossed extinction thresholds, cumulative realized deaths and paired abundance differences.
- `catastrophe_trajectories.csv`: annual abundance quantiles and counterfactual medians.
- `catastrophe_recovery.csv`: recovery after the first damaging event, including later events; recovery means returning to abundance immediately before acute mortality. Fractions include exposed trajectories with limited follow-up; median recovery time is conditional on observed recovery, not a censoring-adjusted estimate.
- `catastrophe_settings.csv`: seed, replicates, horizons and quasi-extinction threshold.

Recurrence `Inf` means no event. Severity is a fraction. Growth is percent per year. Decline probabilities refer to final abundance relative to initial abundance; extinction risk refers to any threshold crossing by the horizon. Death totals are cumulative means, not annual rates. The no-mortality counterfactual excludes both chronic and acute mortality. Paired differences are net abundance effects, not direct death counts.

## Limitations and next steps

Catastrophe frequency and severity are sensitivity assumptions, not estimated oil-spill risks. Environmental regimes are fixed; vessel-strike geography is provisionally borrowed from entanglements. The model does not yet include age structure, shared multi-stock events, prolonged reproductive effects, stochastic environmental productivity, or separate entanglement-only and strike-only counterfactuals. Continuous mitigation thresholds require a subsequent mortality-response experiment. Recovery estimates should later use censoring-aware methods. The script has not been executed in the authoring environment because R and project inputs are unavailable; run the smoke test before the full experiment.

## Shared plotting (revision 1.1)

Install ggplot2 if needed. Place `plot_population_scenarios.R` beside the runners.

```r
source("plot_population_scenarios.R")
plot_sustained_scenarios()
plot_catastrophe_scenarios()
plot_all_population_scenarios()
```

The catastrophe runner now defaults to `plots=TRUE`; use `plots=FALSE` to skip plotting. Test plots go inside the test output directory. Existing sustained CSVs can be plotted without rerunning. The sustained runner itself remains unchanged. PNG and PDF files use stable names in `plots/sustained/` and `plots/catastrophe/`. The plotting style adapts Savoca's classic theme and reference lines; colors encode mortality scenario, not realized growth direction. Ribbons show pointwise 10th–90th percentiles. Sustained trajectories are displayed through year 100, but their saved quasi-extinction risk retains the original simulation horizon. Sustained annualized growth is calculated from median abundance, not the mean of replicate growth rates. Catastrophe risk heatmaps show the full frequency/severity grid under typical chronic mortality; selected trajectory and recovery figures use a 25-year recurrence and 10% loss. Mitigation thresholds and horizon-specific sustained risk require additional simulations. Code has not been run in R here.

## Repository checkpoint (revision 1.2 — 17 December 2026)

The sustained plotting function has returned without an R error in the local project. The updated catastrophe runner has been sourced and its `plots` argument verified. Completion of the catastrophe smoke test and full experiment, and visual inspection of generated figures, remain to be confirmed.

From the project root, source both scripts before running:

```r
source("run_catastrophe_scenarios.R")
source("plot_population_scenarios.R")
plot_sustained_scenarios()
test <- run_catastrophe_scenarios(n = 10, seed = 42,
  outdir = "outputs/catastrophe_test", plots = TRUE)
stopifnot(nrow(test$scenarios) == 459, nrow(test$summary) == 2295)
results <- run_catastrophe_scenarios(n = 1000, seed = 42, plots = TRUE)
```

Version-control the scripts, README and reviewed scenario metadata. Keep test outputs, large generated products and sensitive source data out of commits unless explicitly approved. Review the staged diff and confirm the remote and branch before pushing. Generated figures can be rebuilt independently with `plot_all_population_scenarios()`.


## Figure revision 1.3

The full catastrophe run produced five CSVs and 22 figures in PDF and PNG format. Numerical validation remains pending. Plotting now uses Savoca's Figure 4/5 blue, ochre and red palette and heavier median lines. Regenerate from existing CSVs with `source("plot_population_scenarios.R")` and `plot_all_population_scenarios()`. No simulation rerun is required. Zero median abundance is marked separately in sustained growth plots; it is not survivor-only growth. Sustained mortality draws are averaged across environmental scenarios for display. Sustained quasi-extinction risk remains at its actual original horizon until replicate-level horizon summaries are available. The revised code has not been executed in R in the authoring environment.

## Demographic parameter validation — 2026-12-17

All 15 demographic parameters were checked against
Table 1 of Savoca et al.'s original manuscript draft.
Stock assignments and parameter values agree exactly.

Initial abundance estimates for MX-COW (3,477) and
CASM (1,496) were independently corroborated against
NOAA stock assessment documentation.

Carrying capacities, Hawaii initial abundance, and
some growth parameters require further source verification.

The 8.2% favorable growth rate for MX-COW and CASM
reflects a combined California Current estimate,
not independently estimated stock-specific growth.

The original parameters are retained for reproducibility.
Results remain exploratory pending full demographic
provenance and mortality coverage validation.
