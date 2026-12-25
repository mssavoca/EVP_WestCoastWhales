# EVP stock-specific population sensitivity experiment

Revision 2.5 — retain the complete independent-factor sensitivity analysis; report the agreed 108 management scenarios in Matt’s 12-figure layout.

## Install into the existing EVP_stock_extension project

For revision 2.5, update the sensitivity runner and extension README. Keep the previous label-only plot_population_scenarios.R revision 1.5, existing catastrophe runner and independent-exponent mortality registry; no model parameters have changed.

- `run_population_sensitivity.R` → `EVP_stock_extension/`
- `plot_population_scenarios.R` → `EVP_stock_extension/` (revision 1.5 from the previous update, if not already installed)
- This README → `EVP_stock_extension/README.md`

Keep the original six anthropogenic rows and their values; the extended registry adds climate, catastrophe and scaling rows. Existing sustained/catastrophe reference runners still select the original good/typical/bad entanglement/strike rows by source and state. Other rows are read by the full sensitivity analysis. The old baseline catastrophe grid is deliberately retained. The Python scripts and prior outputs are provenance; Python is not needed in RStudio.

## Plotting quick start (RStudio)

Use this section from the existing `EVP_stock_extension/` working directory after the full independent-exponent simulation has finished. Most commands generate figures from saved results. Figure 1 may require a short year-1 run; the new Figure 5 requires a separate focused annual simulation. Neither overwrites the full experiment. Run only the plotting blocks you need.

### 0. Load the plotting code and complete results

```r
source("run_population_sensitivity.R")

d <- read.csv(
    "outputs/sensitivity_R_registry/sensitivity_summary.csv"
)
```

If this CSV does not exist, first run the full sensitivity simulation described in the RStudio simulation section below. With the default registry it contains 246,645 rows (49,329 scenarios × five management horizons); the focused report functions check that all required treatments are present.

### 1. Matt's 12-page report: no catastrophe

```r
management <- summarize_management_scenarios(
    d,
    environment_mode = "fixed"
)

stopifnot(nrow(management) == 108L * length(unique(d$horizon)))

plot_management_scenarios(
    d,
    environment_mode = "fixed",
    metric = "median_abundance",
    show_interval = TRUE
)
```

Output: `plots/sensitivity/management_regimes_median_abundance_fixed.pdf`. One 12-page PDF, nine panels per page, 108 scenarios. The focused CSV is `outputs/sensitivity_R_registry/management_summary_fixed.csv`.

### 2. Matt's 12-page report: with catastrophe

This example uses a **50-year mean recurrence interval**, 10%, 20% and 30% event mortality, and 10th–90th percentile shading. Each panel includes the matched no-catastrophe curve.

```r
plot_management_catastrophe_scenarios(
    d,
    environment_mode = "fixed",
    recurrence = 50,
    severities = c(0.10, 0.20, 0.30),
    metric = "median_abundance",
    show_interval = TRUE
)
```

Output: `plots/sensitivity/management_catastrophe_R50_median_abundance_fixed.pdf`. To compare a 25-year mean recurrence, change `recurrence = 25` (or 10 or 100 for other simulated intervals). The output filename changes with recurrence. Set `show_interval = FALSE` to remove overlapping uncertainty bands. For either 12-page report use `separate = TRUE` only if individual PDFs are needed, or `figures = c(1, 10)` to select particular figures.

### 3. Five potential manuscript figures

**Figure 1 — First-year population growth reduction**

```r
first <- if (1 %in% d$horizon) d else
    run_population_sensitivity(
        n = 1000,
        seed = 42,
        horizons = 1,
        save = FALSE
    )

plot_manuscript_first_year(first)
```

The supplementary one-year run is only needed if year 1 was not saved. It does not overwrite any existing files. Management regimes are arranged horizontally, with mean growth (%) on the vertical axis. The open-to-filled-point gap is a percentage-point reduction. Each regime is labeled with regional annual reference mortality ranges read directly from the registry.

| Mortality intensity | Entanglement | Vessel strike |
|---|---:|---:|
| Improved (good) | 3–10 | 5–20 |
| Typical | 20–45 | 15–30 |
| Heightened (bad) | 70–100 | 30–60 |

These are regional annual reference deaths before stock allocation and abundance scaling, not deaths in any individual DPS. Typical is retained in the full simulation but not plotted in the four focused management regimes.

**Figure 2 — Realized mortality by source and density dependence**

```r
plot_manuscript_mortality(
    d,
    horizon = 25,
    beta_strike = c(0, 0.5)
)

# Optional: standardize by initial stock abundance
# plot_manuscript_mortality(d, horizon = 25, per_initial = TRUE)
```

One page with nine panels, each containing six stacked bars per management regime. Entanglement β = 0, 0.5, 1 uses light, medium and dark blue; vessel strike β = 0, 0.5 uses light and dark ochre. Within each of the three entanglement-beta pairs, the first bar is vessel-strike β = 0 and the second is β = 0.5. Every bar represents one actual jointly simulated treatment. This requires the full independent-exponent output, not the 108-scenario subset. Annual deaths are cumulative realized removals divided by the projection horizon.

**Figure 3 — Management effectiveness and population abundance**

```r
plot_manuscript_trajectories(
    d,
    beta_entanglement = 0.5,
    metric = "median_relative"
)
```

Use `metric = "median_abundance"` for absolute population abundance; choose another simulated entanglement beta if desired.

**Figure 4 — Density dependence and quasi-extinction risk**

```r
plot_manuscript_density_heatmap(
    d,
    horizon = 100,
    metric = "quasi_extinction_risk"
)
```

Use `metric = "median_relative"` for relative population abundance.

**Figure 5 — Population abundance with a single randomly timed catastrophe**

```r
single_event <- run_manuscript_single_catastrophe(
    n = 1000,
    seed = 42,
    years = 100,
    event_window = 50,
    severities = c(0.10, 0.20, 0.30)
)

plot_manuscript_catastrophe_trajectories(
    single_event,
    strike_state = "bad",
    entanglement_state = "bad",
    beta_entanglement = 0.5,
    show_interval = TRUE
)
```

Exactly one event is scheduled in a uniformly random integer year between 1 and `event_window` in each event-treatment replicate. Matched no-event, 10%, 20% and 30% mortality curves share the underlying stochastic inputs and event year within each stock. The event removes that fraction of the surviving abundance after annual growth and anthropogenic mortality. The dashed vertical line marks the end of the event window, not the event date. The figure shows median **absolute abundance (whales)**, with annual 10th–90th percentile intervals when requested. Median curves can smooth an abrupt event because different replicates experience it in different years.

Change `event_window = 25` for an event randomly within the next 25 years, and choose `years = 50` for a 50-year projection. The window cannot exceed the projection. Change the mortality states to `"good"` for improved management. The separate annual experiment uses the existing engine and the focused 108 management combinations, with four event treatments (432 combinations total at the default losses). It uses fixed environmental conditions by default and does not overwrite the full recurring-catastrophe simulation. The existing recurrence experiment and `plot_manuscript_catastrophe()` remain available for separate questions.

### Output files

All requested figures are saved in the existing `plots/sensitivity/` directory.

| Figure / report | Filename (for the settings above) |
|---|---|
| 12-page report, no catastrophe | management_regimes_median_abundance_fixed.pdf |
| 12-page report, 50-year mean catastrophe recurrence | management_catastrophe_R50_median_abundance_fixed.pdf |
| 1. First-year growth | manuscript_01_first_year_growth.pdf |
| 2. Realized mortality | manuscript_02_mortality_25yr_fixed.pdf |
| 3. Management trajectories | manuscript_03_trajectories_beta0.5_median_relative_fixed.pdf |
| 4. Density dependence | manuscript_04_density_quasi_extinction_risk_100yr_fixed.pdf |
| 5. Single-catastrophe abundance | manuscript_05_single_catastrophe_window50_100yr_bad_bad_beta0.5_fixed.pdf |

No additional plotting packages are required for these figures. Sourcing the script produces no automatic plots. The full simulation and scenario registry are unchanged.

## Focused reporting: 108 management scenarios

**Run the whole experiment; summarize only the agreed subset.** The full factorial and all catastrophe scenarios remain available in the existing sensitivity summary. The focused report uses no catastrophe, two vessel-strike mortality intensities with β = 0, two entanglement mortality intensities with β = 0, 0.5 or 1, three environmental conditions and three populations: 2 × 1 × 2 × 3 × 3 × 3 = 108 distinct treatments. Typical anthropogenic mortality is retained in the full experiment, not the focused subset. Choose one environmental process for the focused summary: fixed (default, sustained productivity), iid, or persistent. Do not mix them; each gives a separate set of 108 treatments. Mortality draws remain stochastic even when β = 0 (independent of abundance). At five horizons there are 540 report rows.

Presentation terminology (raw keys remain unchanged so earlier filters and metadata continue to work):

| Raw keys | Anthropogenic mortality | Environment |
|---|---|---|
| good | Improved | Favorable |
| typical | Typical | Typical |
| bad | Heightened | Unfavorable |

Use density independent (β = 0), partial density dependence (β = 0.5), proportional density dependence (β = 1). The positive exponents scale expected deaths with abundance as described below, not the per-capita death rate. Raw alpha columns and the original stock identifiers remain available; the report adds explicit beta columns, human-readable population names (HI = Hawaii; MX-COW = Mexico; CASM = Central America), and mortality and environment labels.

Use **Quick start, section 1** to summarize the existing run and generate the 12 figures.

This writes one focused CSV in `outputs/sensitivity_R_registry/management_summary_fixed.csv` and, only if explicitly requested, one 12-page PDF in `plots/sensitivity/management_regimes_median_abundance_fixed.pdf`. Each page is one management figure. Rows are Hawaii, Mexico, Central America; columns are Favorable, Typical, Unfavorable environmental conditions. The figure order is:

| Figures | Vessel-strike mortality | Entanglement mortality | Entanglement β (in order) |
|---|---|---|---|
| 1–3 | Improved | Improved | 0, 0.5, 1 |
| 4–6 | Improved | Heightened | 0, 0.5, 1 |
| 7–9 | Heightened | Improved | 0, 0.5, 1 |
| 10–12 | Heightened | Heightened | 0, 0.5, 1 |

Vessel-strike β = 0 throughout. The CSV contains matching figure and panel numbers. Population-specific y limits are held constant across all 12 figures. Points correspond to actual reporting horizons; lines connect those points, not reconstructed annual trajectories. For median abundance, shading joins the simulated 10th and 90th percentile endpoints at each horizon. Set `show_interval=FALSE` to omit shading. Use `figures=c(1,10)` to export only selected figures, or `separate=TRUE` to save numbered individual PDFs instead of the combined one. Use `metric="mean_annualized_growth_pct"` or `metric="quasi_extinction_risk"` only for additional requested figures. The previous three-page comparison is still available as `plot_management_comparison(d)`. No automatic figures or new output folders are created.

The focused summary validates every combination, and stops if the registry is still using shared exponents only. The full results include the catastrophe cases so specific treatments can be selected later. No catastrophe effect is included in this management summary.

## Matched catastrophe comparison (R; explicit plotting only)

Use the full saved sensitivity CSV, not the 108-scenario no-catastrophe summary. No new simulation is needed. Each of the 12 figures retains Matt's nine panels and adds matched curves for no catastrophe and the chosen event-loss fractions, at one mean recurrence interval.

Use **Quick start, section 2** for the 50-year recurrence example with uncertainty intervals.

The quick-start example produces one 12-page PDF in `plots/sensitivity/management_catastrophe_R50_median_abundance_fixed.pdf`. Event fractions are of abundance surviving growth and anthropogenic removals in the event year; 50 years is the mean recurrence interval, not an event scheduled in year 50. The four curves represent 432 treatments (2,160 horizon rows with the usual five horizons); the code checks the full matched grid. Population-specific y limits are constant across all selected catastrophe treatments and all 12 figures. No-catastrophe and event treatments are paired within the original simulation. By default, plot medians without overlapping percentile bands; set `show_interval=TRUE` for the bands. Use `separate=TRUE` for individual PDFs, `figures=c(1,10)` for selected pages, or `metric="quasi_extinction_risk"` / `metric="mean_annualized_growth_pct"` for alternative responses. Only request the figures you need.

To save the small matched CSV, use `summarize_management_catastrophe_scenarios(d, recurrence=25, severities=c(.10,.20,.30), save=TRUE)`. No outputs from the full simulation are overwritten.

## Potential manuscript figures (R; only generate requested figures)

All five functions are in `run_population_sensitivity.R`, use the selected management treatments (Figure 2 additionally examines vessel-strike β = 0.5; Figure 5 uses a separate single-event experiment), and write PDF files into the existing `plots/sensitivity/` directory. No automatic plots; no new packages. The default complete simulation still has 49,329 combinations and five reporting horizons. A new optional `save=FALSE` on the sensitivity runner allows a supplemental year-1 run without overwriting any outputs.

Use **Quick start, section 3** for the five complete R calls.

Call individual lines as desired; nothing runs on source(). The figures retain Improved / Typical / Heightened anthropogenic mortality, Favorable / Typical / Unfavorable environmental conditions, and the agreed density-dependence terminology. In abundance and growth trajectory panels, a red X denotes zero median abundance at that reporting horizon, not extinction of every replicate. Figures 3 and 5 stop each curve at its first zero-median observation; any Figure 5 uncertainty band also stops there. Only one red X is drawn per panel, at the earliest zero-median observation across its scenarios. Later-extinguishing curves end at their own zero without another X; surviving curves continue to the end of the projection. Figure 3 uses saved reporting horizons, so the first zero may occur between saved years; Figure 5 uses annual summaries. Partial density dependence does not guarantee persistence, especially when the other mortality source is density independent.

**Figure 1.** Open points are exact no-anthropogenic-mortality first-year growth; filled points are modeled mean growth. The gap is a **percentage-point** reduction (not a percent). At initial abundance N0, the density-dependence multiplier is one for every beta. The reference is validated by first-year mortality mass balance. The short year-1 stochastic run uses its own random draw schedule, but paired treatments within it share appropriate forcing. Fixed environment only.

**Figure 2.** Within each management regime, six stacked bars show all independent combinations: entanglement beta 0, 0.5 and 1 (light, medium, dark blue), paired with vessel-strike beta 0 and 0.5 (light and dark ochre). All six combinations appear side by side in the same panel; the total stack is the realized anthropogenic mortality in that treatment. The default figure therefore compares 216 treatments per horizon, not just the 108 focused treatments. Bar heights are mean cumulative realized removals divided by the reporting horizon; not prescribed draws or instantaneous rates. Set `per_initial=TRUE` for annual deaths per 1,000 **initial** whales (not per current abundance). Compare stocks with this alternative normalization.

**Figure 3.** Population abundance relative to initial abundance in percent, four management regimes, a selected entanglement beta; use `metric="median_abundance"` for absolute abundance. Relative panels share a common y-axis; absolute panels use population-specific limits.

**Figure 4.** Actual simulated heatmap cells, with stocks in rows and entanglement beta in columns; within each panel, environmental conditions on x and four regimes on y. Choose `metric="median_relative"` for abundance as percentage of initial abundance. Risk is probability of ever reaching the quasi-extinction threshold through the chosen horizon, not terminal extinction.

**Figure 5.** Absolute median abundance over time with one event randomly scheduled within the specified window. This is a different prospective question from the retained Bernoulli recurrence analysis: exactly one scheduled event rather than zero, one or multiple events. Event severity is 10%, 20% or 30% in the example. The plot uses actual annual summaries from the focused supplemental run (including the known year-zero starting abundance); the other figures connect saved reporting horizons, not reconstructed annual trajectories. The old paired-loss figure is available via `plot_manuscript_catastrophe()` if explicitly requested.

No population growth or anthropogenic mortality equations have changed, and the default full experiment is unchanged. The optional single-event experiment changes only catastrophe scheduling and the selected treatment grid. The revised R rendering and annual simulation need to be executed in RStudio for validation.

## Registry structure

Each anthropogenic mortality distribution is crossed independently: good, typical and bad entanglement × good, typical and bad vessel strike (all nine combinations, including opposing mortality states). Each is crossed with all climate and catastrophe alternatives and all scaling pairs.

| Factor | Options |
|---|---|
| Entanglement mortality intensity | Improved, Typical, Heightened |
| Vessel-strike mortality intensity | Improved, Typical, Heightened |
| Entanglement scaling exponent | 0, 0.5, 1 |
| Vessel-strike scaling exponent | 0, 0.5 |
| Environment | Favorable, Typical, Unfavorable, each fixed, iid and persistent |
| Catastrophe | 29 treatments including no catastrophe |

The six requested independent scaling pairs are supplemented by the previous shared (1, 1) proportional case for backward compatibility. The other two shared cases (0, 0) and (0.5, 0.5) are already members of the factorial and are not duplicated. Total: 3 stocks × 9 intensity pairs × 9 climate settings × 7 scaling pairs × 29 catastrophe treatments = 49,329 trajectories of scenario-level distributions; 5 reporting horizons = 246,645 summary rows (each based on 1,000 replicates in the full run). Of these, 211,410 rows belong to the requested independent factorial; 35,235 belong to the legacy (1,1) scaling case. No extra figures are generated.

| source | required fields |
|---|---|
| entanglement or vessel_strike | unique mortality_state within source, min, max, normal_location, normal_sd |
| catastrophe | unique mortality_state, recurrence_years, severity (0–1) |
| scaling_entanglement | unique mortality_state and alpha >=0; includes 0 |
| scaling_strike | unique mortality_state and alpha >=0; includes 0 |
| scaling | legacy shared alpha >=0, unique mortality_state and alpha; only adds diagonal pairs not already in the independent factorial |
| climate | mortality_state (profile name), environment_mode (fixed/iid/persistent), p_good, p_typical, p_bad summing to one, fixed_state (good/typical/bad for fixed), persistence (0–1); unique profile/mode pair |

Keep exactly one no-catastrophe row (Inf recurrence, severity 0), an alpha=0 row in each source-specific scaling set, and unique parameter pairs for catastrophe and scaling. These are matched references. Keep historical anthropogenic levels if legacy plots are desired. Add a new anthropogenic level by copying a row and changing mortality_state and distribution fields, e.g. entanglement state `intermediate` min 10 max 20 location 15 SD 2. A no-mortality anthropogenic treatment can be added with min=max=location=0, SD=1 (constant zero); it will pair with every strike or entanglement alternative. New levels increase computation multiplicatively. The reference distribution location is a scenario parameter, not the realized mortality mean or stock-specific death count. Fixed climate rows use the selected fixed state's probability 1, while stochastic rows use the entered stationary probabilities. Catastrophe rows represent actual treatment pairs rather than an implicit cross between recurrence and severity. The model scales the separately drawn annual reference removals using start-of-year abundance:
`E_t = E_ref,t * (N_t/N0)^alpha_entanglement`;
`V_t = V_ref,t * (N_t/N0)^alpha_strike`.
An exponent of 0 keeps reference removals independent of abundance; 0.5 gives square-root scaling; 1 gives proportional scaling. Above N0, positive exponents increase expected removals. Anthropogenic removals are capped jointly at available abundance, as before. Scaling is not a percentage reduction in mortality. To expand the factorial, append a row to the corresponding source-specific scaling set, for example alpha=1.5 under scaling_entanglement.

The summary includes `alpha_entanglement` and `alpha_strike` as explicit scenario identifiers. The legacy `alpha` column is populated only when the two exponents match; it is NA for mixed pairs. Existing shared-alpha plots and filters still select diagonal treatments. Paired scaling difference uses the same intensity, climate and catastrophe treatment with both exponents zero. Paired catastrophe loss uses the same two exponents, intensities and climate treatment with no catastrophe.

## RStudio

```r
source("run_catastrophe_scenarios.R")
test <- run_catastrophe_scenarios(n=10, seed=42, horizons=10, baseline=FALSE,
  sensitivity=TRUE, sensitivity_outdir="outputs/sensitivity_registry_test", plots=FALSE)
stopifnot(nrow(test$sensitivity)==49329L)
stopifnot(nrow(unique(test$sensitivity[c("alpha_entanglement","alpha_strike")]))==7L)
stopifnot(nrow(unique(test$sensitivity[c("entanglement_state","strike_state")]))==9L)
results <- run_catastrophe_scenarios(n=1000, seed=42, baseline=FALSE,
  sensitivity=TRUE, plots=FALSE)
```

Set baseline=TRUE to run the original catastrophe analysis too. The default without sensitivity=TRUE retains legacy behavior. New R outputs are in `outputs/sensitivity_R_registry/`, preserving the previous `outputs/sensitivity_R/`. The full run replaces the existing sensitivity registry CSVs at their usual paths; back up those CSVs first if you need their old revision. The output count and smoke-test expectations above assume the supplied registry. Sensitivity runs write CSVs only, regardless of the previous plots argument. The original catastrophe/sustained plotting behavior remains unchanged. Request individual interactive 3D sensitivity surfaces explicitly and save them in the existing `plots/sensitivity/` directory. Matt's original catastrophe figures remain in `plots/catastrophe/`. No bulk sensitivity figures are regenerated. The original seed and replicate count are shared as settings, but actual random draw schedules differ between experiments; comparisons should use matching treatments within the new factorial.

## Legacy 2D response surface (manual only)

The legacy 2D functions are retained for backward compatibility only. They are not called by either runner. The preferred workflow is the explicitly requested 3D surface below. Legacy catastrophe/2D plot destinations are unchanged. The 3D sensitivity function exports bare filenames to the existing `plots/sensitivity/` directory. Explicit paths are honored, and omitting file means no HTML is written.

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

Choose other axes, including severity, recurrence_years, horizon, alpha_entanglement, alpha_strike, shared alpha, environment or named mortality states. Fix all other treatment dimensions via filters. No pooling is performed; duplicated cells cause an informative error. Use named scenario axes when multiple different distributions share the same location or climate profiles share the same bad-year probability. Gray cells indicate untested combinations. The default metric is quasi_extinction_risk; median_relative, mean_annualized_growth_pct, extinction_risk and decline50 are also available. Risk uses a uniform 0–100% color scale; grid axes are equally spaced treatment categories, not a continuous fitted density. These 2D functions produce figures only if invoked directly; the current sensitivity runner does not invoke them. The new independent-exponent R revision has been statically checked, but R was unavailable in the authoring environment; run the smoke test before the full experiment.

## Optional interactive 3D response surfaces

The existing 2D functions retain shared-alpha comparisons; the 3D function accepts both separate scaling columns as filters or numeric axes. The 3D function automatically installs missing CRAN packages (Plotly and, for HTML export, htmlwidgets) on first use. You can also explicitly call `install_sensitivity_plot_packages()` to install/check dependencies and return version numbers. The default simulation and 2D plots do not install packages. The first-time installation needs internet access and a writable R library; set `install_missing=FALSE` to prohibit automatic installation. Package versions are not pinned.

```r
source("run_population_sensitivity.R")
install_sensitivity_plot_packages() # optional explicit setup; otherwise automatic
d <- read.csv("outputs/sensitivity_R_registry/sensitivity_summary.csv")
fixed <- list(environment_mode="persistent", environment="bad",
              alpha_entanglement=1, alpha_strike=0.5,
              recurrence_years=25, severity=.10, horizon=100)
p <- plot_sensitivity_surface_3d(
  d, x="entanglement_reference", y="strike_reference",
  filters=fixed, stock="CASM", metric="quasi_extinction_risk",
  x_slice=32.5, y_slice=22,
  file="CASM_entanglement_strike_e1_v0.5_3d.html")
p
```

The red dashed traces are conditional response sections on the surface; black traces project the same response values onto the minimum-coordinate side walls. Set wall="max" for the opposite walls. Axes must be finite numeric treatment parameters, and slice coordinates must be actual simulated levels; omit slices to use the middle levels. Missing treatment combinations stay missing and duplicate grid cells are rejected. The surface joins neighboring simulated vertices visually; it is not a kernel density estimate, statistical interpolation or extrapolation. Risk responses use a 0–100% scale by default; points mark the actual simulated grid. The function returns an interactive Plotly widget, optionally saved as HTML via htmlwidgets. For climate versus entanglement use x="p_bad", y="entanglement_reference" and replace the environment filter with strike_state="typical". Narrative climate probability axes should use stochastic environment modes. R and Plotly were unavailable in the authoring environment for this revision.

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
Full factorial: three stocks × three environmental profiles × three annual-environment processes × three anthropogenic mortality regimes × three abundance-scaling exponents × 29 catastrophe treatments = 7,047 combinations. Each has 1,000 replicates, with summaries at years 10, 25, 50, 75 and 100 (35,235 rows). The original CSVs and scripts are not replaced.

- Fixed environmental states retain the original catastrophe model's environmental assumption.
- Independent annual states: favorable profile 60/30/10, typical 25/50/25, unfavorable 10/30/60 percent good/typical/bad years. These are exploratory **not fitted historical probabilities**.
- Persistent annual states: initial state drawn from the specified profile; each subsequent year retains previous state with probability 0.5, otherwise draws from profile. Thus the transition matrix is 0.5 I + 0.5 1 p, with stationary distribution p. Environmental state sequences are shared across stocks as a regional scenario assumption, not a reconstruction of actual exposure.
- Annual reference entanglement and strike counts are rounded truncated normal regional draws and apportioned jointly across stocks using existing probabilities (including MX-NP, not projected). Vessel-strike geography still provisionally uses entanglement apportionment.
- Both sources scale by (N_t/N0)^alpha using start-of-year abundance. Alpha=0 preserves absolute deaths; 0.5 partial scaling; 1 fully proportional. **Deaths increase with abundance above N0** in proportional scenarios, as well as declining below N0. Scaled counts represent continuous expected removals, not integer individual outcomes. This assumption adds no extra demographic stochasticity. Actual deaths capped proportionally at available abundance. No redistribution of excess to other stocks.
- Logistic population growth, then anthropogenic removals, then catastrophe removes given fraction of survivors. Catastrophe frequency is annual independent Bernoulli with 10, 25, 50, 100-year mean recurrence, severity 1, 5, 10, 15, 20, 25, 30%; no catastrophe reference. Independent events across stocks, common event uniforms across treatments within stock. These are sensitivity assumptions, not estimated oil spill frequencies.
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
- plots/sensitivity: 30 comparison figures, PDF and PNG; each contrasts three environmental processes, absolute/partial/proportional removals, with no catastrophe (dashed) and 25-year mean recurrence/10% severity (solid). Typical and high anthropogenic mortality, all three profiles, median relative abundance and cumulative quasi-extinction probability. 18 additional severity-response figures compare all seven event-loss levels and the no-event baseline at 25-year mean recurrence and a 100-year horizon, across environmental processes and anthropogenic mortality regimes. All other hazard combinations are in summary.
- Validation: row count, unique scenarios, nonnegative finite abundance, zero paired catastrophe loss for no catastrophe, zero scaling difference for alpha=0; fixed environment / alpha=0 implements original annual equation but not original random sequence. Monte Carlo risk 0/1000 is not proof of zero risk. Model is continuous deterministic growth with stochastic forcing, not an individual-based population model; no age structure or explicit demographic stochasticity.

## Repository
New experiment: do not overwrite or replace run_catastrophe_scenarios.R or its outputs. Commit new scripts and documentation separately; large generated outputs can remain ignored unless reviewed and deliberately added.

## Catastrophe intensity surfaces (revision 1.2)

Historical note: older revisions called `plot_catastrophe_surfaces()` automatically. This has been disabled. The legacy 2D function below remains available only for explicit manual use:

```r
source("run_population_sensitivity.R")
results <- read.csv("outputs/sensitivity_R/sensitivity_summary.csv")
plot_catastrophe_surfaces(results, mode="persistent", horizon=100, recurrence=25)
```

For outputs generated by the bundled Python run use `outputs/sensitivity/sensitivity_summary.csv` instead. Two nine-page PDFs (one page for each environmental profile x anthropogenic mortality regime) and two PNG stress-case previews show quasi-extinction probability (uniform 0–100% color scale). Rows = stocks, columns = abundance-scaling assumption. The recurrence/intensity plots hold horizon fixed; the projection horizon/intensity plots hold mean recurrence fixed. Mode can also be "iid" or "fixed". Tiles correspond to actual sampled grid points, displayed as equally spaced scenario categories, not an interpolated probability density or event chronology. The stored summaries do not track the actual year of individual catastrophe events. The no-catastrophe treatment is excluded from the recurrence surface because it has no finite recurrence interval. Python plotting entry point also generates both surfaces. R plotting remains untested locally here because R is unavailable.
