# West Coast humpback whale population simulations

**EVP stock extension — revision 2.5**

This project explores how three humpback whale populations (Hawaii, Mexico and Central America) respond to environmental conditions, vessel strikes, fishing-gear entanglement and catastrophic mortality. It also tests whether annual human-caused deaths decrease as whale abundance declines.

The simulations are scenarios, not forecasts of what will definitely happen. The full experiment runs all combinations in a scenario table; the reports and manuscript figures select comparisons from those results.

## 1. Start here — no R experience required

### Get the project

If you already have the GitHub project on your computer, open Terminal (Mac) and go to the project's `EVP_WestCoastWhales` folder. Update your copy:

```bash
git switch stock-extension
git pull origin stock-extension
```

If you do not have a local copy yet, open Terminal and run this from a folder where you want to keep the project:

```bash
git clone --branch stock-extension https://github.com/mssavoca/EVP_WestCoastWhales.git
cd EVP_WestCoastWhales/EVP_stock_extension
```

### Open RStudio and set the folder

1. Install R and RStudio Desktop if they are not already installed: [R](https://cran.r-project.org/) and [RStudio](https://posit.co/download/rstudio-desktop/).
2. Open RStudio. The **Console** is where you paste R commands (not Terminal). Do not copy the `>` prompt that RStudio displays.
3. In RStudio choose **Session → Set Working Directory → Choose Directory…** and select the `EVP_stock_extension` folder **inside** the `EVP_WestCoastWhales` project.
4. Paste these lines into the R Console and press Enter:

```r
getwd()
list.files()
```

The folder printed by `getwd()` should end in `EVP_stock_extension`. You should see `run_population_sensitivity.R`, `run_catastrophe_scenarios.R`, `install_stock_dependencies.R`, `plot_population_scenarios.R` and the `metadata` folder. If those are missing, you are probably in the wrong directory or on the wrong Git branch.

### Install the dependency (first time only)

Copy and paste this block into the R Console:

```r
if (!requireNamespace("ApportionMnStocks", quietly = TRUE)) {
    source("install_stock_dependencies.R")
}
```

This installs the stock-apportionment dependency using the existing project installer. Allow internet access for the installation. The simulator checks that the installed package's Git commit matches the saved stock-apportionment cache if that cache exists. If it reports a mismatch, use the project installer again to restore the pinned version.

Most current plots use standard R graphics and require no additional packages. The optional interactive 3D plots install Plotly and htmlwidgets on request; the older Savoca-style plots use ggplot2 and scales (see Section 8).

### A note on copying and running code

Each R code block below can be pasted straight into the Console. Wait for the `>` prompt to return before running the next block. The entire simulation may take a while, depending on the computer. Do not close RStudio while it runs. The message about provisional vessel-strike allocation is an expected modeling warning, not a failed simulation.

## 2. Run the entire simulation

**Start with this block if you have not run the current simulations yet.** It runs all population and recurring-catastrophe scenarios, not just the 108 scenarios selected for the report. It also includes the no-catastrophe comparisons.

```r
source("run_catastrophe_scenarios.R")
source("run_population_sensitivity.R")

results <- run_catastrophe_scenarios(
    n = 1000,
    seed = 42,
    horizons = c(10, 25, 50, 75, 100),
    baseline = FALSE,
    sensitivity = TRUE,
    plots = FALSE
)

d <- results$sensitivity
dim(d)
```

What those settings mean:

| Setting | Meaning |
|---|---|
| `n = 1000` | 1,000 replicate simulations per treatment |
| `seed = 42` | Repeatable random draws with the same code, inputs and R settings |
| `horizons` | Simulate through year 100, save summaries at years 10, 25, 50, 75 and 100 |
| `baseline = FALSE` | Skip the separate, older catastrophe runner; **no-catastrophe scenarios are still included in the full sensitivity analysis** |
| `sensitivity = TRUE` | Run the full sensitivity registry, including both mortality sources, environmental variability, independent abundance scaling and recurring catastrophes |
| `plots = FALSE` | Do not automatically create figures |

With the current registry, `dim(d)` should report 246,645 rows and 35 columns. There are 49,329 unique combinations, each summarized at five horizons. If you have intentionally added treatments to the registry, the row count will change.

**The run automatically creates `outputs/sensitivity_R_registry/`.** It replaces the existing summary and input-registry snapshots in that folder, so copy those files elsewhere before rerunning if you need to preserve an earlier analysis.

### Optional: a quick test before the full run

Use this if you are setting up the project for the first time and want to check that it works. It runs only 10 replicates for 10 years, in a separate test folder. It is not the final scientific analysis.

```r
source("run_catastrophe_scenarios.R")

test <- run_catastrophe_scenarios(
    n = 10, seed = 42, horizons = 10,
    baseline = FALSE, sensitivity = TRUE, plots = FALSE,
    sensitivity_outdir = "outputs/sensitivity_registry_test"
)

stopifnot(nrow(test$sensitivity) == 49329L)
```

### Already ran the simulation? Do not rerun it just to make figures.

After closing and reopening RStudio, or after receiving the saved result CSV, run:

```r
source("run_population_sensitivity.R")
d <- read.csv("outputs/sensitivity_R_registry/sensitivity_summary.csv")
```

This reads the existing results. The variable `d` is the full table of simulation summaries in memory. All figure commands below use it.

If the CSV is missing, run the full simulation first. To check that you have the independent mortality scaling version:

```r
dim(d)
with(d, table(alpha_entanglement, alpha_strike))
with(d, table(entanglement_state, strike_state))
```

You should see seven scaling pairs (six independent combinations plus the legacy 1,1 case) and all nine combinations of the two mortality intensity levels. There should be off-diagonal scaling entries, not just the three diagonal pairs. The focused report deliberately selects fewer combinations than the full run.

## 3. Generate the two 12-page reports

Run either report separately, or run both commands below. The simulation does not need to be rerun. R automatically creates `plots/sensitivity/`.

### Report A — Population projections without catastrophe

```r
management <- summarize_management_scenarios(d, environment_mode = "fixed")

plot_management_scenarios(
    d,
    environment_mode = "fixed",
    metric = "median_abundance",
    show_interval = TRUE
)
```

**Read the figure:** Each page is one management regime and one entanglement scaling assumption. There are nine panels per page: populations in rows (Hawaii, Mexico, Central America) and environmental conditions in columns (Favorable, Typical, Unfavorable). The x-axis is years and the y-axis is median abundance in whales. Shading is the 10th–90th percentile range among simulations, not a confidence interval for the mean.

The report covers the four combinations of improved/heightened vessel strikes and entanglement. Within each combination, entanglement β = 0, 0.5 and 1 are plotted on separate pages. Vessel-strike β = 0 throughout. The 12 pages contain 108 distinct treatments, or 540 rows at five horizons. Typical anthropogenic mortality is retained in the full simulation but intentionally omitted from the focused report.

### Report B — Population projections with recurring catastrophes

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

**Read the figure:** The layout is the same as Report A, but each panel shows four curves: no catastrophe and 10%, 20%, or 30% mortality per event. The catastrophe scenarios are paired with the no-catastrophe reference using common stochastic inputs. The example uses a 50-year **mean recurrence interval**, not a guaranteed event in year 50. Each year has a 1/50 chance of an event; zero, one or multiple events can occur during the projection.

The 12 pages contain 432 treatments, or 2,160 horizon rows in the selected comparison. Choose `recurrence = 10`, `25`, `50`, or `100` to change the hazard frequency. Use `show_interval = FALSE` if the uncertainty bands obscure the lines. This report does not include the separate single-event experiment in manuscript Figure 05.

### Report settings and page order

| Pages | Vessel-strike mortality | Entanglement mortality | Entanglement β |
|---|---|---|---|
| 1–3 | Improved | Improved | 0, 0.5, 1 |
| 4–6 | Improved | Heightened | 0, 0.5, 1 |
| 7–9 | Heightened | Improved | 0, 0.5, 1 |
| 10–12 | Heightened | Heightened | 0, 0.5, 1 |

The same stock-specific y-axis limits are used across all selected pages within each report. Points are genuine saved reporting horizons; connecting lines do not reconstruct annual values. The reports can show alternative outcomes using `metric = "median_relative"`, `"mean_annualized_growth_pct"`, `"quasi_extinction_risk"`, `"extinction_risk"`, or `"decline50"`. Uncertainty shading is supported for median absolute abundance only.

For a 25-year recurrence, just change the `recurrence` value. To make only pages 1 and 10, add `figures = c(1, 10)` inside the plotting call. Add `separate = TRUE` for one PDF file per page. To use independently varying or persistent environment years instead of fixed conditions, change `environment_mode` to `"iid"` or `"persistent"` in either plotting function (or the matching summary function).

Optional: save the matched catastrophe comparison table as well:

```r
cat_management <- summarize_management_catastrophe_scenarios(
    d, recurrence = 50, severities = c(0.10, 0.20, 0.30),
    environment_mode = "fixed", save = TRUE
)
```

This creates `outputs/sensitivity_R_registry/management_catastrophe_comparison_R50_fixed.csv`. The no-catastrophe management summary is saved by `summarize_management_scenarios()`.

## 4. Generate the five manuscript figures

### Copy-and-paste block for all five figures

First complete Section 2 or reload the saved full results. Paste this entire block into the R Console to generate the five PDFs. It does not rerun the full experiment. Figures 01 and 05 need separate supplemental simulations, which are included in this block and do not overwrite the existing full results.

```r
source("run_population_sensitivity.R")
d <- read.csv("outputs/sensitivity_R_registry/sensitivity_summary.csv")

# FIGURE 01 — First-year growth
first <- if (1 %in% d$horizon) d else
    run_population_sensitivity(
        n = 1000, seed = 42, horizons = 1, save = FALSE
    )
plot_manuscript_first_year(first)

# FIGURE 02 — Anthropogenic mortality by source
plot_manuscript_mortality(
    d, horizon = 25,
    beta_strike = c(0, 0.5),
    per_initial = FALSE
)

# FIGURE 03 — Population trajectories across management regimes
plot_manuscript_trajectories(
    d, beta_entanglement = 0.5,
    metric = "median_abundance"
)

# FIGURE 04 — Quasi-extinction risk
plot_manuscript_density_heatmap(
    d, horizon = 100,
    metric = "quasi_extinction_risk"
)

# FIGURE 05 — Population trajectories with one randomly timed catastrophe
single_event <- run_manuscript_single_catastrophe(
    n = 1000, seed = 42,
    years = 100, event_window = 50,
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

To regenerate an individual figure, run just its plotting command (and its supplemental run if needed). In particular, if RStudio still has `single_event` in memory, you can rerender Figure 05 without simulating again. To keep the supplemental annual results for another R session, optionally save and reload them:

```r
saveRDS(single_event, "outputs/sensitivity_R_registry/single_event_window50_100yr.rds")
# In a later RStudio session:
single_event <- readRDS("outputs/sensitivity_R_registry/single_event_window50_100yr.rds")
```

### Figure 01 — Immediate population growth reduction

- **Question:** How much does anthropogenic mortality reduce population growth in the first year?
- **Layout:** Nine population × environment panels. Four management regimes on the x-axis; first-year growth (%) on the y-axis.
- **Open circles:** Exact growth without anthropogenic mortality, calculated from the stock's initial abundance, carrying capacity and growth coefficient.
- **Filled circles:** Mean simulated growth with entanglement and vessel strikes. The vertical gap is the reduction in **percentage points**, not a relative percent reduction.
- **Labels:** Prescribed annual regional death ranges for both sources (see Section 6). Typical intensity is retained in the full run, not the four plotted management regimes.
- **Interpretation:** All β values start with the same abundance multiplier of 1 in the first year; changing β cannot alter first-year mortality at that starting abundance with identical forcing. No catastrophic mortality is included. The code checks first-year mortality mass balance. The supplemental year-one run shares forcing within that run, but does not use exactly the same random draws as the full 100-year run.

### Figure 02 — Realized annual mortality by source

- **Question:** How many whales are removed by each anthropogenic source, and how does abundance scaling affect the realized mortality?
- **Layout:** Nine population × environment panels. Four management groups on the x-axis. Each contains six side-by-side stacked bars, one for each independently simulated combination of entanglement and vessel-strike β values.
- **Colors:** Entanglement β = 0, 0.5, 1 in increasingly dark blues; vessel-strike β = 0, 0.5 in light and dark ochre. Within each entanglement-beta pair, vessel-strike β = 0 is first and β = 0.5 second.
- **Y-axis:** Mean cumulative realized deaths divided by the reporting horizon (deaths/year). The full stack gives total anthropogenic deaths for that treatment. No catastrophe.
- **Interpretation:** These are realized deaths, not prescribed mortality draws or death rates per current whale. A reduced population can have fewer realized deaths because fewer whales remain available. Change `horizon = 25` to another saved horizon. Set `per_initial = TRUE` to express annual deaths per 1,000 initial whales, useful for stock comparisons. The figure contains 216 treatments per horizon and must use the full saved results, not the focused 108-scenario CSV.

### Figure 03 — Population trajectories under different management regimes

- **Question:** How does changing entanglement and vessel-strike management affect abundance over time?
- **Layout:** Nine population × environment panels; four lines for the four management regimes. Vessel-strike β = 0, and a selected entanglement β (0.5 in the example). No catastrophe.
- **Axes:** Saved years and median population abundance in whales. Use `metric = "median_relative"` to show percentage of initial abundance (100% represents the starting abundance). Absolute panels use population-specific y-axis limits; relative panels share a common y-axis.
- **Interpretation:** A red X marks the earliest zero median among scenarios in a panel. Each curve ends at its own first zero. Later-extinguishing curves end without a second X; surviving curves continue. A red X does not mean every replicate went extinct. With five saved horizons, this is the first **reported** zero, not necessarily the exact extinction year.
- **Options:** Change `beta_entanglement` to 0 or 1 to compare the other scaling assumptions. Positive β does not guarantee persistence.

### Figure 04 — Quasi-extinction risk and density dependence

- **Question:** Which combinations of management, environmental conditions and entanglement scaling lead to high risk of a very small population?
- **Layout:** Population rows and entanglement β columns. Within panels, environmental conditions are along the x-axis and management regimes along the y-axis. The vessel-strike β is 0.
- **Response:** Probability of ever reaching the quasi-extinction threshold by the chosen horizon (100 years in the example). Colors and numbers in tiles are simulated probabilities from 0% to 100%, not interpolated values. A value of 0% means none of the simulated replicates crossed the threshold, not proof of no risk.
- **Options:** Use `horizon = 25` or another saved horizon. Change `metric = "median_relative"` to show median abundance as percentage of initial abundance instead of risk.

### Figure 05 — Population abundance with a single randomly timed catastrophe

- **Question:** What happens to population size if exactly one event occurs randomly in the next 50 years?
- **Layout:** Nine population × environment panels; curves for no event and 10%, 20%, 30% event mortality. The example uses heightened entanglement and vessel-strike mortality, entanglement β = 0.5, strike β = 0, fixed environment.
- **Axes:** Actual annual summaries through 100 years, plus initial abundance at year zero; median population size in whales. Shading is the annual 10th–90th percentile range.
- **Event timing:** One event year per replicate is sampled uniformly from years 1–50, shared across paired severity treatments within each stock. The dashed vertical line indicates the end of the event window, not the event year. The median curves can appear smooth because event years differ among replicates.
- **Interpretation:** The single red X marks the earliest zero median in a panel; individual curves and shading end at their own first zero. Later-extinguishing curves have no additional X. An event scheduled after extinction cannot kill more whales. This is different from the recurring-event model used in Report B.
- **Options:** Set `event_window = 25` for a catastrophe randomly occurring in the next 25 years. Change `years = 50` for a 50-year projection (the event window must not exceed the projection). Change both mortality states to `"good"` for improved management, or choose another simulated entanglement β. To use stochastic environments, choose `environment_mode = "iid"` or `"persistent"` in the supplemental runner. The supplemental run uses the 108 focused management scenarios × four catastrophe alternatives = 432 treatments, summarized annually. It does not replace the main results.

## 5. Find the results and figures

Open the project folder in Finder. Output folders are created automatically. The main products are:

| File or folder (relative to EVP_stock_extension) | Contents |
|---|---|
| `outputs/sensitivity_R_registry/sensitivity_summary.csv` | Full summary of all treatments |
| `outputs/sensitivity_R_registry/scenario_registry.csv` | Exact copy of the mortality/scenario registry used |
| `outputs/sensitivity_R_registry/environment_profiles.csv` | Environmental profiles from the run |
| `outputs/sensitivity_R_registry/sensitivity_settings.csv` | Seed, replicate count, quasi-extinction threshold and engine |
| `outputs/sensitivity_R_registry/management_summary_fixed.csv` | Focused no-catastrophe report table (if requested) |
| `outputs/sensitivity_R_registry/management_catastrophe_comparison_R50_fixed.csv` | Focused recurring-catastrophe table (if explicitly saved) |
| `plots/sensitivity/` | Current reports, manuscript PDFs and requested interactive surfaces |

Default PDF filenames for the exact commands shown above:

| Report or figure | Filename in plots/sensitivity |
|---|---|
| Report A | `management_regimes_median_abundance_fixed.pdf` |
| Report B | `management_catastrophe_R50_median_abundance_fixed.pdf` |
| 01 | `manuscript_01_first_year_growth.pdf` |
| 02 | `manuscript_02_mortality_25yr_fixed.pdf` |
| 03 | `manuscript_03_trajectories_beta0.5_median_abundance_fixed.pdf` |
| 04 | `manuscript_04_density_quasi_extinction_risk_100yr_fixed.pdf` |
| 05 | `manuscript_05_single_catastrophe_window50_100yr_bad_bad_beta0.5_fixed.pdf` |

If you change a setting that changes the default filename, look for the corresponding new PDF. R prints the saved path when a manuscript figure is complete. Re-running a plot with the same filename replaces that PDF. No figures are generated automatically by the current full simulator.

## 6. Understand the simulations

### Populations and input files

The authoritative input values are the CSV files in `metadata/scenarios/`. Read them from R (they can also be opened as spreadsheets):

```r
read.csv("metadata/scenarios/stock_parameters.csv")
read.csv("metadata/scenarios/mortality_scenarios.csv")
read.csv("metadata/scenarios/stock_apportionment.csv")
read.csv("metadata/scenarios/experiment_settings.csv")
```

| Stock key | Population plotted |
|---|---|
| HI | Hawaii |
| MX-COW | Mexico |
| CASM | Central America |

MX-NP (Mexico-North Pacific) is included in the mortality apportionment, but not projected in the present three-population experiment. The initial abundance (`N0`), carrying capacity (`K`) and growth coefficients (`r_good`, `r_typical`, `r_bad`) come from `stock_parameters.csv`, not the plotting code. The flag `project_population` selects which stocks are simulated. The quasi-extinction threshold comes from `experiment_settings.csv` (the original configuration used 10% of N0; verify the value in your checkout). Do not replace these input files with older copies from other experiments.

### Environmental conditions

There are three productivity levels and three ways to model their occurrence over time:

| Profile | Favorable years | Typical years | Unfavorable years |
|---|---:|---:|---:|
| Favorable | 60% | 30% | 10% |
| Typical | 25% | 50% | 25% |
| Unfavorable | 10% | 30% | 60% |

- **Fixed:** Every year has the selected productivity level. The first, second or third growth coefficient is used every year.
- **Independent (`iid`):** Each year is randomly drawn using the probabilities in the table.
- **Persistent:** The initial state is drawn from the same probabilities. Each following year has a 50% chance of keeping the previous state; otherwise it is drawn again from the profile. This generates sequences of favorable or unfavorable years while retaining the specified long-run probabilities.

These probabilities and persistence are exploratory, not fitted to a historical climate time series. Regional environmental sequences are shared across stocks; growth responses differ by stock. Fixed means the growth coefficient is held constant, not that annual deaths are constant.

### Anthropogenic mortality

Improved (raw CSV key `good`), typical (`typical`) and heightened (`bad`) management are separately defined for each source and crossed in all nine combinations.

| Scenario | Entanglement regional annual deaths | Entanglement distribution location | Vessel-strike regional annual deaths | Vessel-strike distribution location |
|---|---:|---:|---:|---:|
| Improved | 3–10 | 6.5 | 5–20 | 10 |
| Typical | 20–45 | 32.5 | 15–30 | 22 |
| Heightened | 70–100 | 85 | 30–60 | 44 |

These are regional **reference** mortality distributions. Counts are drawn from rounded truncated normal distributions and then allocated across stocks using the probabilities in `stock_apportionment.csv`. The location is a distribution parameter, not necessarily the realized mean of the truncated draws. Hawaii receives a relatively small share of the regional mortality; this is not zero mortality. Vessel-strike allocation provisionally uses entanglement geography because separate strike geography is not yet resolved. This assumption should be clearly identified in the paper.

The annual reference deaths are scaled separately for each source according to start-of-year abundance:

```
E = reference entanglement deaths × (N / N0)^beta_entanglement
V = reference vessel-strike deaths × (N / N0)^beta_strike
```

| β | Description | If abundance falls to half of N0 |
|---|---|---|
| 0 | Density independent: absolute expected removals do not scale with abundance | 100% of reference removals |
| 0.5 | Partial density dependence | About 71% of reference removals |
| 1 | Proportional density dependence | 50% of reference removals |

When abundance rises above N0, positive β **increases** expected absolute deaths relative to the reference. When abundance falls, mortality decreases, but per-capita mortality increases for β below 1. Neither a positive β nor lowering one source guarantees persistence. Actual removals are capped by abundance available after growth. This model scales expected deaths, not an instantaneous per-capita death rate. Code/CSV use `alpha_entanglement` and `alpha_strike` for the same exponents labeled β in figures.

### Annual population equation

Each replicate begins at N0. In each year:

1. Select the environmental growth coefficient r and calculate logistic growth: available abundance = max(0, N + r × N × (1 − N/K)).
2. Calculate abundance-scaled reference entanglement and strike deaths. If their total exceeds available abundance, proportionally reduce both mortality sources so the total cannot exceed available abundance.
3. Subtract the realized anthropogenic removals.
4. If a catastrophe occurs, remove its specified fraction of the remaining abundance.
5. The remaining number becomes the next year's abundance. Zero abundance is absorbing (no recovery from zero).

The simulation is a continuous abundance model with stochastic environmental/mortality/event forcing, not an age-structured or individual-based population model. It does not add explicit demographic stochasticity, migration or redistribution of excess removals across populations. A count may be fractional after scaling. Growth slows toward carrying capacity in favorable conditions, so a lower annualized growth rate over long horizons does not necessarily mean population decline.

### Catastrophes: two different questions

| Experiment | Event timing | Where used |
|---|---|---|
| Main recurrence analysis | Independent annual event probability 1/R, R = 10, 25, 50 or 100 years | Full sensitivity analysis, Report B |
| Focused single-event analysis | Exactly one scheduled event, uniform random integer year from 1 through the event window | Manuscript Figure 05 |

The main grid includes the no-event baseline and all combinations of the four recurrence intervals with event mortality 1%, 5%, 10%, 15%, 20%, 25% and 30% (29 treatments in total). The event severity is fixed per treatment, not sampled from a severity distribution. An event removes a fraction of abundance **after** growth and anthropogenic mortality that year. Recurrence intervals are hypothetical mean frequencies, not estimates of actual oil-spill occurrence. Events are independently sampled across stocks and matched within a stock across treatments using common event uniforms.

### How many scenarios are simulated?

| Factor | Number |
|---|---:|
| Projected whale populations | 3 |
| Entanglement management levels | 3 |
| Vessel-strike management levels | 3 |
| Environmental profiles × processes | 3 × 3 = 9 |
| Abundance-scaling pairs | 7 |
| Catastrophe settings (including none) | 29 |
| **Full registry treatments** | **49,329** |

The six independent scaling pairs are entanglement β = 0, 0.5, 1 crossed with vessel-strike β = 0, 0.5. The seventh pair is the older shared proportional case (1,1), retained for earlier comparison plots. The shared (0,0) and (0.5,0.5) cases are already present and are not duplicated. Each treatment has 1,000 replicates and five reporting horizons. The full result contains the smaller 108-scenario focused management subset; it does not exclusively simulate that subset.

### What the CSV results mean

One row corresponds to one treatment at one reporting horizon, not one individual year or replicate. Results are summarized across the replicates, and all reporting horizons within a full run share the same underlying trajectories.

| Column(s) | Interpretation |
|---|---|
| stock, environment, environment_mode | Population, productivity profile, and annual environmental process |
| entanglement_state, strike_state | Independent anthropogenic mortality levels |
| entanglement_reference, strike_reference | Regional reference distribution locations |
| mortality | Combined mortality label; individual source columns are the authoritative treatment keys |
| p_good, p_typical, p_bad, persistence | Environmental probabilities and persistence (fixed profiles have effective probability 1 for the fixed state) |
| alpha_entanglement, alpha_strike | Source-specific β scaling |
| alpha | Shared β only when the two exponents match; NA for mixed pairs |
| scaling_state, catastrophe_state | Registry treatment labels |
| recurrence_years, severity | Mean recurrence and fraction of remaining abundance removed per event; no-event = Inf and 0 |
| horizon, replicates | Years elapsed and number of replicate simulations |
| median_abundance, q10, q90 | Terminal median and 10th/90th percentile abundance in whales |
| median_relative | Terminal median abundance divided by N0; multiply by 100 for percent |
| annualized_median_growth_pct | Annualized growth from terminal median and N0; NA when median is zero |
| mean_annualized_growth_pct | Mean replicate-level annualized growth; extinct replicates contribute −100% |
| quasi_extinction_risk | Fraction of replicates ever at or below the configured N0 threshold through the horizon |
| extinction_risk | Fraction of replicates ever reaching zero through the horizon |
| decline50 | Fraction with terminal abundance at or below half of N0 |
| mean_entanglement_deaths, mean_strike_deaths, mean_catastrophe_deaths | Mean cumulative realized removals through the horizon (not annual rates); divide by horizon for mean annual deaths |
| mean_paired_catastrophe_loss | Mean paired difference: no-event abundance minus event-treatment abundance at the same horizon |
| mean_paired_scaling_difference | Mean paired difference: given scaling treatment minus matching treatment with both exponents 0 |

The single-event result adds `catastrophe_process = "single_uniform"` and `event_window`, has annual horizons and uses recurrence = Inf because it is not a recurrence process. A positive paired scaling difference is beneficial; it is not guaranteed if populations increase above the reference abundance. Risks are Monte Carlo estimates; zero estimated risk is not proof of safety. The 10th–90th percentile band describes variation across replicates, not parameter uncertainty or a confidence interval for the median. Separately recorded mortality removals are not causal counterfactual effects of eliminating either source; such a comparison requires appropriate zero-source reference treatments.

## 7. Optional: interactive 3D sensitivity surfaces

Skip this section if you only need the reports and manuscript figures. These plots are made only when explicitly requested. They are **response surfaces**, not kernel density estimates: x and y are simulated treatment values and z is a chosen population response. No new simulation is needed.

Install the optional plotting dependencies once (the plotting function can do this automatically):

```r
install_sensitivity_plot_packages()
```

### Example A — Environmental conditions versus entanglement mortality

```r
p <- plot_sensitivity_surface_3d(
    d,
    x = "p_bad", y = "entanglement_reference",
    stock = "CASM",
    filters = list(
        environment_mode = "persistent",
        strike_state = "typical",
        alpha_entanglement = 1, alpha_strike = 0,
        recurrence_years = 25, severity = 0.10,
        horizon = 100
    ),
    metric = "mean_annualized_growth_pct",
    x_slice = 0.25, y_slice = 32.5,
    file = "CASM_climate_entanglement_beta1_growth_3d.html"
)
p
```

### Example B — Entanglement versus vessel-strike mortality

```r
p <- plot_sensitivity_surface_3d(
    d,
    x = "entanglement_reference", y = "strike_reference",
    stock = "CASM",
    filters = list(
        environment_mode = "persistent", environment = "bad",
        alpha_entanglement = 1, alpha_strike = 0.5,
        recurrence_years = 25, severity = 0.10,
        horizon = 100
    ),
    metric = "quasi_extinction_risk",
    x_slice = 32.5, y_slice = 22,
    file = "CASM_entanglement_strike_e1_v0.5_3d.html"
)
p
```

**Read the plot:** Colored points represent actual simulated treatment coordinates; the surface connects neighboring vertices for visualization. The red dashed lines show slices through fixed x and y values; black lines project those slices onto the side walls. Missing combinations are left missing; duplicated cells cause an error rather than pooling results. Choose `metric = "median_abundance"` for number of whales, `"median_relative"` for percentage of N0, `"mean_annualized_growth_pct"` for growth, or `"quasi_extinction_risk"` for probability of falling below the threshold.

The HTML files go to `plots/sensitivity/` and can be opened in a web browser. Specify a distinct filename for each metric or treatment. The `x_slice` and `y_slice` values must be actual simulated values; omit either to choose the middle available value. Axes must have finite numeric values and at least two levels. If varying recurrence on an axis, exclude no-event rows (Inf recurrence). Filters must fix all other dimensions that create duplicate grid cells; use source-specific alpha columns rather than legacy shared alpha for mixed pairs. To compare exponents, rerun a plotting call with a different simulated exponent and filename.

## 8. Other optional plots and original analyses

These are not needed to reproduce the five manuscript figures or the two reports. Do not run these unless they answer a specific question. Older plot functions may select only shared exponents or same-state mortality regimes.

### Compact three-page management comparison

```r
plot_management_comparison(d, environment_mode = "fixed", metric = "median_abundance")
```

One page per stock, columns for environment, rows for vessel-strike management; colors represent entanglement β values and line types represent entanglement intensity. Same focused no-event treatment subset as Report A.

### Alternative recurring-catastrophe impact plot

```r
plot_manuscript_catastrophe(
    d, horizon = 100,
    strike_state = "bad", entanglement_state = "bad",
    beta_entanglement = 0.5,
    recurrences = c(10, 25, 50, 100),
    severities = c(0.10, 0.20, 0.30),
    metric = "paired_abundance_loss_pct"
)
```

This plots additional mean paired abundance loss as a percentage of N0 versus event magnitude, with lines for recurrence intervals. Use `metric = "quasi_extinction_risk_difference"` for differences in risk in percentage points. This is the earlier Figure 05 alternative, not the preferred randomly timed single-event abundance figure.

### Legacy 2D and shared-exponent plots (manual only)

For backward compatibility, these functions remain available. To keep current optional sensitivity outputs together, specify the existing sensitivity plot folder. They are **not** called automatically.

```r
base <- list(
    environment_mode = "persistent", alpha = 0,
    recurrence_years = 25, severity = 0.10, horizon = 100
)
# Legacy 2D response grid (only if explicitly wanted)
plot_sensitivity_surface(
    d, "p_bad", "entanglement_reference",
    filters = c(base, list(strike_state = "typical")),
    plotdir = "plots/sensitivity", name = "climate_entanglement"
)
```

This 2D grid uses discrete simulated treatments, not a continuous density. Other historical functions, `plot_population_sensitivity()`, `plot_catastrophe_severity_sensitivity()` and `plot_catastrophe_surfaces()`, create batches of PDF/PNG figures, primarily for shared-alpha and historical mortality-regime comparisons. Their default path is `plots/catastrophe/`. They are intentionally not included in the standard figure commands.

### Original catastrophe and sustained-scenario plots

The current registry is the recommended analysis. If reproducing the older paired-state catastrophe experiment for comparison, run the original runner separately:

```r
source("run_catastrophe_scenarios.R")
legacy <- run_catastrophe_scenarios(
    n = 1000, seed = 42,
    horizons = c(10, 25, 50, 75, 100),
    baseline = TRUE, sensitivity = FALSE, plots = FALSE
)

# Install the old plotting packages only if missing:
for (pkg in c("ggplot2", "scales")) {
    if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

source("plot_population_scenarios.R")
plot_catastrophe_scenarios()
```

The original runner writes the legacy summary, trajectories, scenarios, recovery and settings CSVs to `outputs/catastrophe/`. This is a different, smaller experiment with the earlier hazard grid and density-independent mortalities. Its plots (growth, abundance trajectories, terminal decline risks, quasi-extinction risk, recovery after the first damaging event and mortality by source) go to `plots/catastrophe/`.

If the existing sustained-scenario CSVs are already available, these commands redraw the original sustained figures:

```r
source("plot_population_scenarios.R")
plot_sustained_scenarios()
# Entanglement-only variants, if the corresponding legacy CSVs exist:
plot_sustained_scenarios(include_strikes = FALSE)
```

Those plots use pre-existing `outputs/sustained_summary_*.csv` and `outputs/sustained_trajectories_*.csv`. They do not generate new sustained simulation results. They show initial growth, trajectories, relative abundance, annual growth, quasi-extinction risk and prescribed mortality sources, using the retained visual style. The main independent-factor simulation in Section 2 already includes the current no-catastrophe projections.

## 9. Advanced: changing scenario assumptions

Edit only the authoritative `metadata/scenarios/mortality_scenarios.csv` file for new mortality, scaling, climate or recurrence/severity scenarios. Copy an existing row of the relevant source type and change its name and parameters. Save the CSV and rerun Section 2. Adding rows increases the number of treatment combinations; the general simulation reads the registry dynamically, while the report and manuscript functions intentionally select their named standard scenarios.

| Registry source | Required fields |
|---|---|
| entanglement, vessel_strike | Unique mortality_state within source, min, max, normal_location, normal_sd |
| scaling_entanglement, scaling_strike | Unique mortality_state, unique nonnegative alpha; include 0 for each |
| scaling | Legacy shared nonnegative alpha; duplicate pairs are not rerun |
| climate | Profile name, environment_mode, p_good/p_typical/p_bad summing to one, fixed_state, persistence between 0 and 1 |
| catastrophe | Unique mortality_state and unique recurrence_years/severity pair |

Keep the original good/typical/bad rows and one no-event row (recurrence = Inf, severity = 0), and keep the zero/zero scaling reference. All positive-severity recurrence settings must have finite recurrence ≥ 1 and severity ≤ 1. There must be a positive normal SD even for a constant mortality value. To isolate one source, a new reference mortality row with min = max = normal_location = 0 and normal_sd = 1 represents constant zero reference deaths. To test a new exponent, add a source-specific scaling row; it will be crossed with the other source's exponents. A new arbitrary scenario does not automatically appear in Matt's selected report layout.

## 10. Troubleshooting and reproducibility

| What you see | What to do |
|---|---|
| Cannot open an R script or metadata file | Check `getwd()`; it must end in EVP_stock_extension. Check branch with `git branch --show-current` in Terminal. |
| ApportionMnStocks is missing or cache validation fails | Source install_stock_dependencies.R and verify the pinned package version. If GitHub authentication fails, fix the expired GitHub token/credentials before retrying. Do not paste credentials into shared code or messages. |
| Provisional vessel-strike geography warning | Expected; this is a documented assumption, not a failed run. |
| Incomplete or duplicated 108-scenario grid / unexpected row count | Make sure you loaded the full current sensitivity_summary.csv, not a test result or management summary. Confirm the independent scaling rows; rerun Section 2 with the current registry. |
| Year 1 not saved | Run the supplemental Figure 01 block in Section 4. |
| single_event not found | Run the supplemental Figure 05 block (or reload an RDS you previously saved). |
| Can't find plots | Figure commands must be run separately; see plots/sensitivity/ for current figures. |
| Plotly/htmlwidgets missing, or HTML export fails | Run install_sensitivity_plot_packages(). First use requires internet and a writable R library. Self-contained HTML may require Pandoc; if unavailable use selfcontained = FALSE in the plotting call and keep the HTML and associated files together. |
| RStudio becomes busy during simulation | Wait for the Console prompt; the full run simulates a large grid. Test with the small separate smoke test if needed. |
| Pull or push fails due to local changes | Run git status first. Commit or stash intentional edits; do not discard files or force-push to resolve a conflict. |

The simulation checks nonnegative finite abundance, unique treatment keys, the expected row count from the registry, zero paired catastrophe loss for the no-event reference, and zero paired scaling differences for β = 0 in both sources. These are consistency checks, not independent validation against observed populations. Keep the Git commit, input CSVs, saved registry, settings and R session/package versions with any manuscript analysis. To record the environment after a successful run:

```r
writeLines(capture.output(sessionInfo()),
           "outputs/sensitivity_R_registry/R_session_info.txt")
```

Earlier standalone Python and shared-alpha sensitivity experiments (including the 7,047-treatment/35,235-row run) are historical provenance only. Their output paths, and older bundled parameter snapshots, are not the current R workflow or its expected row counts. R and Python random-number streams do not produce identical replicate results. The current R code was inspected against this README; exact current rendering and runtime should be checked in your local RStudio. Original parameter calibration and independent validation of vessel-strike apportionment remain scientific work, not completed by this documentation.

## 11. Sharing changes through Git (optional)

In Terminal, from the EVP_stock_extension folder, check that the correct branch is active and commit only files you intended to change:

```bash
git status
git add README.md
git commit -m "Update reproducible simulation and figure guide"
git pull --rebase origin stock-extension
git push origin stock-extension
```

Add the relevant R or input CSV filenames explicitly if their contents have also changed. Do not use `git add .` to include all generated outputs, PDFs, ZIP files or macOS .DS_Store files by accident. Collaborators can update from the repository with `git pull origin stock-extension`. No R package installation or simulation is triggered by Git.
