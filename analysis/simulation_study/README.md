# Simulation study

This directory contains the controlled simulation study used by
`article/main.tex`.

## Scientific scope

The current scenarios test the behavior of the generative diagnostic engine
under controlled candidate structures. Parameters and state paths are supplied
or constructed by the scenario code. The embedded run does not re-estimate a
complete HMM-SSF for every replicate data set. Its results therefore measure
diagnostic calibration and sensitivity conditional on these controlled
objects, not the combined effect of model fitting and generative checking.

Scenario S6 is retained in the design catalogue but is not executed because an
article-level adapter to the published `gmov` barrier workflow has not been
implemented.

## Files

- `scenario_designs.R`: shared configuration, kernels, transition structures,
  and simulation helpers.
- `run_scenarios.R`: scenario implementations S0 to S8.
- `summarise_results.R`: status, diagnostic, rejection, and calibration tables.
- `render_article_assets.R`: generated LaTeX tables, narrative, and figures.
- `render_existing_results.R`: regenerates article assets from tracked CSV
  evidence without rerunning simulations.
- `validate_scenario_designs.R`: structural and execution checks for S0 to S8.
- `run_all.R`: end-to-end entry point.

## Reproducible commands

Install the current package source first:

```sh
Rscript -e 'devtools::install(".")'
```

Run the structural scenario validation:

```sh
Rscript analysis/simulation_study/validate_scenario_designs.R
```

Run the lightweight end-to-end workflow:

```sh
SIM_MODE=smoke Rscript analysis/simulation_study/run_all.R
```

Regenerate the article assets from the tracked article results:

```sh
Rscript analysis/simulation_study/render_existing_results.R
```

## Run modes

The defaults in `scenario_designs.R` are:

| Setting | `smoke` | `article` |
| --- | ---: | ---: |
| Replicate data sets | 2 | 500 |
| Monte Carlo simulations per diagnostic | 19 | 199 |
| Trajectory length | 180 | 750 |
| Workers | 1 | 4 |

Every value can be overridden explicitly:

```sh
SIM_MODE=article \
SIM_REPLICATES=25 \
SIM_N_SIMS=49 \
SIM_N_STEPS=350 \
SIM_WORKERS=2 \
Rscript analysis/simulation_study/run_all.R
```

The currently embedded article run used exactly the values in this reduced
command. Its Monte Carlo p-value resolution is `1 / (49 + 1) = 0.02`.

The 500-replicate default is expensive. Full diagnosis objects are not saved by
default. Set `SIM_SAVE_FULL=TRUE` only when the storage cost has been assessed.

## Versioned and ignored outputs

The repository versions the compact CSV evidence required to regenerate the
article outputs:

- `results/article/simulation_run_metadata.csv`
- `results/article/simulation_status.csv`
- `results/article/simulation_diagnostics.csv`
- `results/article/simulation_rejection_summary.csv`
- `results/article/simulation_calibration_summary.csv`

Large RDS objects, checkpoints, logs, intermediate runs, and smoke outputs are
ignored. Generated LaTeX and figures are versioned under `article/generated/`
and `article/figures/` so the manuscript compiles without rerunning simulations.
