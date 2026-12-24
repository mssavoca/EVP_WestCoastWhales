# EVP stock-specific population sensitivity experiment

Revision 1.6 — registry-driven independent mortality and climate treatments, plus an optional 3D response surface.

## Install into the existing EVP_stock_extension project

Copy only the following three files into the indicated locations; do not overwrite other metadata or the main repository README.

- `run_catastrophe_scenarios.R` → `EVP_stock_extension/`
- `run_population_sensitivity.R` → `EVP_stock_extension/`
- `metadata/scenarios/mortality_scenarios.csv` → `EVP_stock_extension/metadata/scenarios/`

Keep the original six chronic rows and their values; the extended registry adds climate, catastrophe and scaling rows. Existing sustained/catastrophe reference runners still select the original good/typical/bad entanglement/strike rows by source and state. Other rows are read by the full sensitivity analysis. The old baseline catastrophe grid is deliberately retained. The Python scripts and prior outputs are provenance; Python is not needed in RStudio.

## Registry structure

Each row declares one factor level. All valid levels are crossed: 3 entanglement × 3 vessel strike × 9 climate processes/profiles × 3 scaling × 29 catastrophe treatments × 3 stocks = 21,141 combinations; 5 horizons = 105,705 rows at 1,000 replicates. The earlier coupled (diagonal) results are preserved separately.

| source | required fields |
|---|---|
| entanglement or vessel_strike | unique mortality_state within source, min, max, normal_location, normal_sd |
| catastrophe | unique mortality_state, recurrence_years, severity (0–1) |
| scaling | unique mortality_state, alpha >=0 |
| climate | mortality_state (profile name), environment_mode (fixed/iid/persistent), p_good, p_typical, p_bad summing to one, fixed_state (good/typical/bad for fixed), persistence (0–1); unique profile/mode pair |

Keep exactly one no-catastrophe row (Inf recurrence, severity 0), one alpha=0 row, and unique parameter pairs for catastrophe and scaling. These are matched references. Keep historical chronic levels if legacy plots are desired. Add a new chronic level by copying a row and changing mortality_state and distribution fields, e.g. entanglement state `intermediate` min 10 max 20 location 15 SD 2. A no-mortality chronic treatment can be added with min=max=location=0, SD=1 (constant zero); it will pair with every strike or entanglement alternative. New levels increase computation multiplicatively. The reference distribution location is a scenario parameter, not the realized mortality mean or stock-specific death count. Fixed climate rows use the selected fixed state's probability 1, while stochastic rows use the entered stationary probabilities. Catastrophe rows represent actual treatment pairs rather than an implicit cross between recurrence and severity. Scaling applies to both chronic sources; the independently varied distribution parameters are separate.

## RStudio

```r
source("run_catastrophe_scenarios.R")
test <- run_catastrophe_scenarios(n=10, seed=42, baseline=FALSE,
  sensitivity=TRUE, sensitivity_outdir="outputs/sensitivity_registry_test", plots=FALSE)
stopifnot(nrow(test$sensitivity)==105705L)
results <- run_catastrophe_scenarios(n=1000, seed=42, baseline=FALSE,
  sensitivity=TRUE, plots=TRUE)
```

Set baseline=TRUE to run the original catastrophe analysis too. The default without sensitivity=TRUE retains legacy behavior. New R outputs are in `outputs/sensitivity_R_registry/`, preserving the previous `outputs/sensitivity_R/`. All R sensitivity plots are written into the existing `plots/catastrophe/` directory, alongside original catastrophe figures. CSVs remain in the output directory. Custom plotdir values are honored; use plots=FALSE for a smoke test. The original seed and replicate count are shared as settings, but actual random draw schedules differ between experiments; comparisons should use matching treatments within the new factorial.

## General bivariate response surface

All R plotting functions below default to the existing `plots/catastrophe/` directory; they do not create an additional plots folder inside outputs.

```r
source("run_population_sensitivity.R")
d <- read.csv("outputs/sensitivity_R_registry/sensitivity_summary.csv")
base <- list(environment_mode="persistent",alpha=0,recurrence_years=25,
             severity=.10,horizon=100)
plot_sensitivity_surface(d, "p_bad", "entanglement_reference",
  filters=c(base,list(strike_state="typical")), name="climate_entanglement")
plot_sensitivity_surface(d, "entanglement_reference", "strike_reference",
  filters=c(base,list(environment="bad")), name="entanglement_strike")
```

Choose other axes, including severity, recurrence_years, horizon, alpha, environment or named mortality states. Fix all other treatment dimensions via filters. No pooling is performed; duplicated cells cause an informative error. Use named scenario axes when multiple different distributions share the same location or climate profiles share the same bad-year probability. Gray cells indicate untested combinations. The default metric is quasi_extinction_risk; median_relative, mean_annualized_growth_pct, extinction_risk and decline50 are also available. Risk uses a uniform 0–100% color scale; grid axes are equally spaced treatment categories, not a continuous fitted density. Both default two-factor surfaces are drawn for absolute and proportional mortality. R code is not yet locally executed. Python full run completed successfully; an added entanglement row smoke test expanded the result to 140,940 rows at five horizons and three replicates (28,188 combinations). At alpha=0 and no catastrophe the paired effects are zero by construction and checked.

## Optional interactive 3D response surfaces

The existing 2D functions and simulation workflow are unchanged. Install Plotly once if you want interactive surfaces; the default run does not require Plotly or generate interactive HTML files.

```r
install.packages("plotly") # once, optional
source("run_population_sensitivity.R")
d <- read.csv("outputs/sensitivity_R_registry/sensitivity_summary.csv")
fixed <- list(environment_mode="persistent", environment="bad", alpha=0,
              recurrence_years=25, severity=.10, horizon=100)
p <- plot_sensitivity_surface_3d(
  d, x="entanglement_reference", y="strike_reference",
  filters=fixed, stock="CASM", metric="quasi_extinction_risk",
  x_slice=32.5, y_slice=22,
  file="plots/catastrophe/CASM_entanglement_strike_3d.html")
p
```

The red dashed traces are conditional response sections on the surface; black traces project the same response values onto the minimum-coordinate side walls. Set wall="max" for the opposite walls. Axes must be finite numeric treatment parameters, and slice coordinates must be actual simulated levels; omit slices to use the middle levels. Missing treatment combinations stay missing and duplicate grid cells are rejected. The surface joins neighboring simulated vertices visually; it is not a kernel density estimate, statistical interpolation or extrapolation. Risk responses use a 0–100% scale by default; points mark the actual simulated grid. The function returns an interactive Plotly widget, optionally saved as HTML via htmlwidgets. For climate versus entanglement use x="p_bad", y="entanglement_reference" and replace the environment filter with strike_state="typical". Narrative climate probability axes should use stochastic environment modes. R and Plotly were unavailable for execution here; the actual data grid and conditional vectors were independently checked.

## Outputs and provenance

- `outputs/sensitivity_registry/`: executed 1,000-replicate registry-based Python sensitivity results; scenario_registry.csv is the exact expanded metadata snapshot.
- `plots/sensitivity_registry/`: four verified bivariate figures in PDF and PNG format.
- `outputs/sensitivity/` and `plots/sensitivity/`: prior paired-only run and figures, retained for comparison, not regenerated from the expanded registry.
- R outputs on your Mac will use the separate folder above; R and Python RNG streams are not identical.
- The archival data inputs included in the bundle are the saved project metadata, not necessarily the most recent local Git checkout. Do not copy other metadata over your local inputs.

## Previous paired-only experiment (historical context)

The following notes describe the earlier 7,047-combination experiment before independent entanglement and strike levels were crossed. Run paths and counts below refer to that historical experiment, not the new registry-based run.

## Decisions

Revision 1.1 retains all existing catastrophe severities and adds 15%, 25% and 30% event losses. These are fixed loss fractions per treatment, not a random severity distribution. Earlier treatment combinations use the same underlying Python random draws (seed 42).
Full factorial: three stocks × three environmental profiles × three annual-environment processes × three chronic mortality regimes × three abundance-scaling exponents × 29 catastrophe treatments = 7,047 combinations. Each has 1,000 replicates, with summaries at years 10, 25, 50, 75 and 100 (35,235 rows). The original CSVs and scripts are not replaced.

- Fixed environmental states retain the original catastrophe model's environmental assumption.
- Independent annual states: favorable profile 60/30/10, typical 25/50/25, unfavorable 10/30/60 percent good/typical/bad years. These are exploratory **not fitted historical probabilities**.
- Persistent annual states: initial state drawn from the specified profile; each subsequent year retains previous state with probability 0.5, otherwise draws from profile. Thus the transition matrix is 0.5 I + 0.5 1 p, with stationary distribution p. Environmental state sequences are shared across stocks as a regional scenario assumption, not a reconstruction of actual exposure.
- Annual reference entanglement and strike counts are rounded truncated normal regional draws and apportioned jointly across stocks using existing probabilities (including MX-NP, not projected). Vessel-strike geography still provisionally uses entanglement apportionment.
- Both sources scale by (N_t/N0)^alpha using start-of-year abundance. Alpha=0 preserves absolute deaths; 0.5 partial scaling; 1 fully proportional. **Deaths increase with abundance above N0** in proportional scenarios, as well as declining below N0. Scaled counts represent continuous expected removals, not integer individual outcomes. This assumption adds no extra demographic stochasticity. Actual deaths capped proportionally at available abundance. No redistribution of excess to other stocks.
- Logistic population growth, then chronic removals, then catastrophe removes given fraction of survivors. Catastrophe frequency is annual independent Bernoulli with 10, 25, 50, 100-year mean recurrence, severity 1, 5, 10, 15, 20, 25, 30%; no catastrophe reference. Independent events across stocks, common event uniforms across treatments within stock. These are sensitivity assumptions, not estimated oil spill frequencies.
- All treatments in each stock share underlying environmental, mortality and catastrophe random draws as appropriate. All horizons use same trajectories. Zero abundance is absorbing.
- Both entanglement and vessel strikes are present in every treatment. This experiment does not yet isolate the causal effect of either source alone; their separately realized cumulative removals are recorded.

## Run in existing EVP_stock_extension
Copy the two R/Python runners and Python plot script to the existing extension folder. Existing project metadata/scenarios inputs are authoritative; bundled copies are the saved Dec 17 metadata used in this standalone run, **not replacements for your local inputs**.

RStudio (from EVP_stock_extension):
```r
source("run_population_sensitivity.R")
test <- run_population_sensitivity(n=10, outdir="outputs/sensitivity_R_test")
results <- run_population_sensitivity(n=1000, seed=42)
```
R runner is base R, with independent PDF/PNG base graphics (no ggplot2/S7 requirement); output goes to outputs/sensitivity_R by default. It checks the original pinned apportionment package/cache if present. **The R port has not been executed because R was unavailable in the authoring environment.** Run the smoke test before the full run. Different RNGs in R and Python mean results will agree only in Monte Carlo expectation, not exactly.

Python (tested run; needs numpy/pandas/scipy/matplotlib):
```bash
python run_population_sensitivity.py --n 1000 --seed 42
python plot_population_sensitivity.py
```
The Python run reads the exact saved CSV parameter values; it does not rerun or verify the pinned apportionment package/cache, which was unavailable. No claim is made that the local Git checkout has identical files. Original demographic provenance remains pending verification. The Python summary and plots in this bundle were executed using the supplied input snapshots.

## Outputs
- outputs/sensitivity/sensitivity_summary.csv: 35,235 rows; unique keys stock, environment, environment_mode, mortality, alpha, recurrence_years, severity, horizon.
- environment_profiles.csv and sensitivity_settings.csv: assumptions, seed, thresholds.
- median_relative: terminal median abundance divided by N0; q10/q90 in whales. Annualized median growth is NA if median is zero, unlike mean annualized growth (extinct replicates included as -100%). Quasi-extinction risk is probability abundance ever falls to <=10% of N0 through the horizon; extinction risk is analogous at zero. Decline50 is terminal probability. Cumulative mean death counts are not annual rates. Paired catastrophe loss = mean no-catastrophe abundance minus actual abundance at same alpha; paired scaling difference = mean abundance minus same-hazard alpha=0 abundance. Positive scaling difference is beneficial; not guaranteed when populations rise above N0.
- plots/sensitivity: 30 comparison figures, PDF and PNG; each contrasts three environmental processes, absolute/partial/proportional removals, with no catastrophe (dashed) and 25-year mean recurrence/10% severity (solid). Typical and high chronic mortality, all three profiles, median relative abundance and cumulative quasi-extinction probability. 18 additional severity-response figures compare all seven event-loss levels and the no-event baseline at 25-year mean recurrence and a 100-year horizon, across environmental processes and chronic mortality regimes. All other hazard combinations are in summary.
- Validation: row count, unique scenarios, nonnegative finite abundance, zero paired catastrophe loss for no catastrophe, zero scaling difference for alpha=0; fixed environment / alpha=0 implements original annual equation but not original random sequence. Monte Carlo risk 0/1000 is not proof of zero risk. Model is continuous deterministic growth with stochastic forcing, not an individual-based population model; no age structure or explicit demographic stochasticity.

## Repository
New experiment: do not overwrite or replace run_catastrophe_scenarios.R or its outputs. Commit new scripts and documentation separately; large generated outputs can remain ignored unless reviewed and deliberately added.

## Catastrophe intensity surfaces (revision 1.2)

The existing R runner now calls `plot_catastrophe_surfaces()` automatically when `plots=TRUE`. To regenerate surfaces using existing results without rerunning simulations:

```r
source("run_population_sensitivity.R")
results <- read.csv("outputs/sensitivity_R/sensitivity_summary.csv")
plot_catastrophe_surfaces(results, mode="persistent", horizon=100, recurrence=25)
```

For outputs generated by the bundled Python run use `outputs/sensitivity/sensitivity_summary.csv` instead. Two nine-page PDFs (one page for each environmental profile x chronic mortality regime) and two PNG stress-case previews show quasi-extinction probability (uniform 0–100% color scale). Rows = stocks, columns = abundance-scaling assumption. The recurrence/intensity plots hold horizon fixed; the projection horizon/intensity plots hold mean recurrence fixed. Mode can also be "iid" or "fixed". Tiles correspond to actual sampled grid points, displayed as equally spaced scenario categories, not an interpolated probability density or event chronology. The stored summaries do not track the actual year of individual catastrophe events. The no-catastrophe treatment is excluded from the recurrence surface because it has no finite recurrence interval. Python plotting entry point also generates both surfaces. R plotting remains untested locally here because R is unavailable.
