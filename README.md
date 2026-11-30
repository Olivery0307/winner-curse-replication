# Winner's Curse: Replicating Bias Correction for Online Experiments

This repository reproduces the simulation in Section 4 of Lee and Shen's *Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments* (KDD 2018). It is a course project for STAT GR5293, Design and Analysis of Online Experiments.

When teams launch only features with statistically significant positive A/B test results, adding those measured effects tends to overstate the features' true combined impact. The notebook simulates that selection process and compares the naive sum, a selected-only correction, and the paper's proposed correction.

## Run the notebook

You need Python 3.9 or newer and a Jupyter-compatible notebook editor. The analysis uses Python's standard library; the editor supplies the IPython display functions used for inline tables and figures.

1. Open [winner_curse_replication.ipynb](winner_curse_replication.ipynb).
2. Run the cells from top to bottom. The notebook starts with a small data preview and estimator checks, then runs the full simulation and displays the tables and figures.
3. To change the run, edit `OUTER_RUNS`, `BOOTSTRAP_DRAWS`, or `SEED` in the settings cell before rerunning. The full simulation reports progress every 100 runs and writes its outputs to `results/`.

The committed results use **1,000 simulation runs**, **1,000 bootstrap draws per run**, a positive two-sided **5% significance cutoff**, and seed `20261130`. Rerunning with those settings should reproduce the committed outputs.

## Data and method

**No external dataset is required.** Each simulation run generates 30 true effects from a truncated normal distribution, 30 variances from an inverse-gamma distribution, and noisy observed effects from normal distributions. Experiments are selected when their positive test statistic exceeds the significance cutoff. The notebook then compares each estimator with the known true total for the selected experiments.

The separate Airbnb example in the paper uses company data and is outside this simulation replication. The paper does not supply its random seed, so exact published rows and scatterplot points are not expected. The assignment also specifies 1,000 bootstrap draws instead of the paper's 160,000.

## Results at a glance

| Mean across 1,000 runs | Paper | This repository |
|---|---:|---:|
| Naive sum of selected effects | 6.72 | 6.97 |
| Proposed corrected estimate | 3.86 | 4.12 |
| True selected total | 4.07 | 4.21 |

The naive sum is substantially high in both studies, while the proposed correction is close to the true total. See the [replication check](docs/replication_check.md) for the full Table 1 and Table 2 comparison, figure checks, and the largest discrepancy: 90% naive interval coverage.

## Repository contents

| Path | Contents |
|---|---|
| [winner_curse_replication.ipynb](winner_curse_replication.ipynb) | Self-contained, step-by-step simulation and visualizations |
| [results/](results/) | Generated run-level CSV, Tables 1–2, Figures 3–5, and run settings |
| [docs/topic_primer.md](docs/topic_primer.md) | Plain-language topic introduction and prerequisite concepts |
| [docs/project_plan.md](docs/project_plan.md) | Assignment requirements and implementation plan |
| [docs/replication_check.md](docs/replication_check.md) | Design audit and comparison with the paper |
| [references/](references/) | Supplied project requirements and paper PDFs |

The CSV files in `results/` can be opened in a spreadsheet program. The figures are SVG files and can be opened in a browser or inserted into the report.

## Source

Minyong R. Lee and Milan Shen (2018), *Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments*, KDD. The [supplied paper](<references/winner curse_upload.pdf>) and [project requirements](<references/Final project requirements.pdf>) are included for reference.
