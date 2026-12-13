<h1 align="center">When Context Looks Like Coupling</h1>
<p align="center"><em> Modeling Multiscale Temporal Dynamics in Psychological Systems</em></p>

<p align="center">
  <img src="https://img.shields.io/badge/language-R-276DC3?logo=r&logoColor=white" alt="Language: R">
  <img src="https://img.shields.io/badge/license-GPL--3.0-blue" alt="License: GPL-3.0">
  <img src="https://img.shields.io/badge/status-in%20revision-yellow" alt="Status: in revision">
</p>

<p align="center">
  <img src="figs/slow-fast-model-illustration_v4.png" width="650" alt="Slow-fast model schematic. A fast binary symptom network is coupled to a slower context process, with feedback from symptoms back to context.">
</p>

This repository has the code, cached results and figures for the paper "When Context Looks Like Coupling". The paper is under revision at PNAS Nexus. The manuscript is written in Overleaf and is not part of this repository.

The model has two layers. The fast layer is a network of nine binary symptoms. Each symptom has a threshold (`tau`), couplings with other symptoms (`omega`) and a sensitivity to context (`gamma`). The slow layer is a context process `P` that drifts back to a baseline and can be shocked. Symptoms can also feed back into context.

## What is used in the paper

Everything for the current paper is in `R/revision_2026/`, `res/revision_2026/` and `figs/revision_2026/`. The two exceptions are the model schematic and the NCT figures, which are in `figs/`, and the NCT results in `res/NCT_analysis/`.

`archive/` holds code, results and figures from an earlier Curie–Weiss version of the model and two exploratory checks from the revision. They are kept for the record and are not used in the paper.

| Analysis | Simulation script | Figure script |
|---|---|---|
| Parameters | `00_parameters_uncentered01.R` | |
| Simulation 1. Context shifts symptom activation | `01_sim_context_baseline.R` | `figures/fig2_context_baseline.R` |
| Simulation 2. Shock and recovery | `02_sim_stress_recovery.R` | `figures/fig3_perturbation_recovery.R` |
| Simulation 2 coupling check (supplement) | `02b_sim_stress_recovery_coupling_sensitivity.R` | `02c_sim2_coupling_sensitivity_figure.R` |
| Simulation 3. Feedback slows recovery | `03_sim_feedback.R`, `03c_sim_feedback_shock_grid_extended.R`, `05_supp_regime_history_dependence.R` | `figures/fig3_regimes.R` |
| Simulation 4. Network estimation with omitted context | `04_sim_network_estimation.R`, `04b_sim_network_estimation_replicated.R` | `figures/fig4_network_trio.R`, `figures/fig4_metric_strip.R` |
| Simulation 5. Measuring context (supplement) | `07_sim_context_measurement.R` | `figures/fig5_context_measurement.R` |
| Simulation 6. Lagged networks with persistent context | `08_sim_lagged_context.R` | `figures/fig6_lagged_context.R` |
| HELIUS application | `empirical/01_data.R` to `empirical/04_discriminating_tests.R` | `figures/fig_helius_mechanisms.R`, `figures/fig_helius_discriminating.R` |
| NCT check (supplement) | `09_supp_nct_analysis.R` | same script |

All paths in the table are relative to `R/revision_2026/`. Figure files keep their original names, so the numbers in the file names do not always match the figure numbers in the paper.

## Running the code

Run each script from the repository root in a fresh R session. For example

```sh
Rscript R/revision_2026/01_sim_context_baseline.R
Rscript R/revision_2026/figures/fig2_context_baseline.R
```

The results were produced with R 4.4.2. Package versions are in `package-versions.tsv`, and the R version and platform are in `session-info.txt`. Install the packages loaded at the top of each script before running it. Several scripts use `parallel::mclapply`, which needs macOS or Linux. Keep the number of workers fixed when you reproduce a parallel simulation, because the random streams depend on it. Simulation 6 sets a seed per replicate, so its results do not depend on the number of workers.

The shared fast-layer update and the network estimator are in `utils_uncentered01_model.R`. The fast layer updates symptoms one at a time in random order. Each update uses the current states of the other symptoms.

Simulation 4 fits each network to 10,000 simulated people. The network diagrams in the paper show one run. The numbers and metric panels use 30 replicates from `04b`.

Simulation 5 has six scenarios, two sample sizes and 500 repetitions per combination. This gives 6,000 two-group datasets, and five methods are fitted to each. It needs Rcpp and lpSolve. RcppArmadillo and a C++ compiler make it faster. Without them it falls back to plain R.

```sh
Rscript R/revision_2026/07_sim_context_measurement.R 500 4
Rscript R/revision_2026/figures/fig5_context_measurement.R
Rscript validation/check_sim5_independent.R
```

Use `2 1 R` as arguments for a quick test. Runs with fewer than 500 repetitions write to `res/revision_2026/sim5_pilot` and leave the paper's results alone. Use one worker on Windows. The design of Simulation 5 was written down before it was run, in `R/revision_2026/sim5_design.txt`. This is not a public preregistration.

## Simulation 6

Simulation 6 was added for the PNAS Nexus revision. It asks whether a persistent context that is not measured can create false lagged links between symptoms. It also asks whether adjusting for earlier symptom levels or for stable differences between people (person-specific intercepts) removes them. It uses a lagged version of the fast layer, in which all symptoms are updated together from the previous occasion. This is a methodological experiment and not a simulation of the paper's own fast layer. The design is in `R/revision_2026/sim6_design.txt`. It was written before the first run.

The final runs use 200 replicates per condition, once with no true own lag (`res/revision_2026/sim6`) and once with an own lag of 1 (`res/revision_2026/sim6_phi1`). The pilot with 20 replicates is kept in `res/revision_2026/sim6_pilot`. It was only used to set the size of the final run.

```sh
Rscript R/revision_2026/08_sim_lagged_context.R 200 8 0
Rscript R/revision_2026/08_sim_lagged_context.R 200 8 1
Rscript R/revision_2026/figures/fig6_lagged_context.R res/revision_2026/sim6
Rscript R/revision_2026/figures/fig6_lagged_context.R res/revision_2026/sim6_phi1
Rscript validation/check_sim6_burnin.R
```

The arguments of the simulation script are the number of replicates, the number of workers and the true own lag. The summary tables are written by `08b_summarise_sim6.R`, which the simulation script calls at the end. It can also be run alone on saved results. Simulation 6 only needs dplyr and base R. The figure script also needs ggplot2 and patchwork.

## HELIUS data

The HELIUS participant data are not included and cannot be shared here. Access goes through the HELIUS data access procedure. The repository only has aggregate results, such as fitted parameters and their covariance matrices, and simulated summaries.

With access, put `helius.sav` in `inputs/perspective/data/`. That folder is ignored by git. You can also set `SLOWFAST_PERSPECTIVE_DIR` to a local copy of the perspective project. Then run

```sh
Rscript R/revision_2026/empirical/02_fit_context_models.R
Rscript R/revision_2026/empirical/03_sim_mechanisms.R
Rscript R/revision_2026/empirical/04_discriminating_tests.R
Rscript R/revision_2026/figures/fig_helius_mechanisms.R
Rscript R/revision_2026/figures/fig_helius_discriminating.R
```

Without access, set `SLOWFAST_DATA_MODE=synthetic`. This runs the pipeline on artificial data built from the aggregate inputs. It only checks that the code runs. It does not reproduce the HELIUS results. The two HELIUS figure scripts read the cached results in `res/`, so they show the real aggregate results in either mode.

The HELIUS data are cross-sectional. The empirical models describe how symptoms co-occur across people. They do not estimate recovery over time or feedback from symptoms to context.

## Checks

`validation/` has numerical checks for Simulations 5 and 6 and for the self-persistence argument in SI S1. `validation/README.txt` says what each one does.

## License

GPL-3.0. See `LICENSE`.
