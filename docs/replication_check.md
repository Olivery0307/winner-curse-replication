# Replication check against Lee and Shen (2018)

## Verdict

The notebook reproduces the **Section 4 simulation design and its main qualitative finding**: summing only positive significant results substantially overstates the selected features' true total effect; the paper's all-experiment bias correction brings the mean estimate close to the mean true total. The numerical results are close to the published tables, but they are **not identical**. The largest notable difference is the naive interval's 90% coverage. This is a replication of the method and outcome, not a reconstruction of the authors' exact random draws.

## Design audit

| Design element | Paper / assignment | Notebook |
|---|---|---|
| Experiments per outer run | 30 | 30 |
| True effect | Normal mean 0.2, SD 0.7, truncated to (-1.5, 2) | Same, by rejection sampling |
| Variance | Inverse-gamma shape 3, scale 1 | Same, generated as `1 / Gamma(3, 1)` |
| Observed effect | Normal around true effect with sampled variance | Same |
| Selection | Positive statistically significant experiments | `X_i / sigma_i > 1.9599639845`, the positive two-sided 5% cutoff |
| Outer runs | 1,000 | 1,000 |
| Bootstrap draws per run | Paper: 160,000; assignment: 1,000 | 1,000 |
| Estimators | Naive total, selected-only conditional correction, proposed all-experiment correction, true total, oracle bias | All calculated and saved |
| Required outputs | Tables 1–2; Figures 3–5 | All saved and displayed in the notebook |

The paper does not state the Section 4 test cutoff explicitly. The two-sided positive 5% cutoff is supported by its mean selected count of 4.19; a one-sided 5% cutoff selects roughly 5.75 under the stated distributions, whereas our 1.96 cutoff selects 4.29 in the 1,000-run result. The notebook also documents its interpretation of the paper's terse bootstrap percentile instructions.

## Table 1: means across 1,000 simulations

| Statistic | Paper | Notebook | Difference |
|---|---:|---:|---:|
| Number selected `|A|` | 4.19 | 4.29 | +0.10 |
| Naive total `S_A` | 6.72 | 6.97 | +0.25 |
| Conditional correction | 5.63 | 5.87 | +0.24 |
| Proposed correction | 3.86 | 4.12 | +0.26 |
| True selected total `T_A` | 4.07 | 4.21 | +0.14 |
| Oracle expected bias | 2.73 | 2.74 | +0.01 |

The paper's main comparisons hold. Our naive total exceeds the true total by **2.76** on average. The paper's expected-bias identity is supported independently: the simulated mean `S_A - T_A` is **2.758**, while the mean oracle bias formula is **2.740**. Our proposed correction averages **4.12**, only **0.09** below the mean true total **4.21**. The conditional correction remains **1.65** above the mean true total.

The paper gives no random seed, so exact Table 1 values, extrema, or scatterplot points cannot be reproduced. The notebook's full Table 1 includes all six published summary rows for comparison.

## Table 2: empirical coverage

Each cell is `paper / notebook`.

| Target coverage | Naive | Bootstrap | Debiased bootstrap |
|---:|---:|---:|---:|
| 70% | 0.481 / 0.492 | 0.150 / 0.162 | 0.525 / 0.515 |
| 80% | 0.684 / 0.711 | 0.251 / 0.259 | 0.693 / 0.690 |
| 90% | 0.878 / 0.915 | 0.449 / 0.462 | 0.896 / 0.894 |
| 95% | 0.966 / 0.974 | 0.605 / 0.624 | 0.968 / 0.964 |

The debiased bootstrap column closely follows the paper at every target level. The largest gap is the **90% naive interval: 0.915 versus 0.878**, or 3.7 percentage points. The smaller bootstrap size cannot explain that particular gap because the naive interval does not use bootstrap draws. As a diagnostic, an additional 100,000-run simulation of the naive interval under the documented design gave **0.908** coverage at 90% (notebook Section 10), close to the notebook's 0.915. The paper does not provide enough implementation detail or a random seed to determine why its reported value is lower. The report should disclose this difference.

## Figures 3–5: pattern check

The notebook uses the same pairing as the paper: `T_A` horizontally, each estimate vertically, a `y=x` reference line, and point size for number selected. In the notebook's 1,000 runs:

| Figure | Estimate | Share of points above `y=x` | Mean estimate minus truth |
|---|---|---:|---:|
| 3 | Naive total | 97.3% | +2.76 |
| 4 | Conditional correction | 90.4% | +1.65 |
| 5 | Proposed correction | 43.1% | -0.09 |

These patterns reproduce the paper's visual conclusion: a large upward shift in Figure 3, a remaining upward shift in Figure 4, and substantially better alignment in Figure 5.

## What to claim in the final report

> We replicated the paper's Section 4 simulation design with the assignment's required 1,000 bootstrap draws per run. Our Table 1 means and Figures 3–5 reproduce the winner's curse and the improvement from the proposed correction. Our Table 2 shows the same relative performance of the intervals, although numerical coverage is not identical; the largest discrepancy is the naive 90% interval (91.5% versus 87.8% in the paper).

Sources: [Final project requirements](<../references/Final project requirements.pdf>), pp. 1–2; Lee and Shen, *Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments*, Sections 3–4 and Tables 1–2 in [the supplied paper](<../references/winner curse_upload.pdf>).
