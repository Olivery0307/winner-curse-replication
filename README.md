# Winner's curse project replication

## Where the data comes from

The assigned Section 4 analysis uses **simulated data**, not a public dataset. Each run generates 30 true feature effects, 30 experiment variances, and 30 observed A/B test estimates from the distributions specified in the paper. The observed estimates are then used to select significant positive experiments. The paper's later Airbnb example uses company experiment results, but those are not needed to reproduce Tables 1–2 or Figures 3–5.

## Run the replication

Open [winner_curse_replication.ipynb](winner_curse_replication.ipynb) in Jupyter or another notebook editor and run its cells from top to bottom. The notebook separates data generation, estimator checks, bootstrap checks, the full simulation, tables, and figures. The full simulation cell reports progress every 100 runs.

Its defaults follow the assignment: 1,000 simulation runs, 1,000 bootstrap draws per run, a two-sided 5% significance cutoff with positive selection, and random seed `20261130`. You can edit `OUTER_RUNS`, `BOOTSTRAP_DRAWS`, and `SEED` in the settings cell. The analysis code uses only Python's standard library; Jupyter supplies the inline display functions.

The `results/` directory contains `simulation_runs.csv`, `table_1.csv`, `table_2.csv`, `figure_3.svg`, `figure_4.svg`, `figure_5.svg`, and `run_settings.txt`. The CSV files can be opened in Excel or another spreadsheet program; the SVG figures can be opened in a browser or inserted into a report.

For the assignment details and statistical interpretation, see [project_plan.md](project_plan.md) and [topic_primer.md](topic_primer.md).
