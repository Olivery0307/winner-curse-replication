# Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments

STAT GR5293-006 Design and Analysis of Online Experiments, Final Project, Fall 2026

| Name | UNI | Contribution |
|---|---|---|
| Chung-Yeh Yang | [UNI] | Simulation implementation and testing |
| Nan Tang (Gigi) Wu | nw2608 | Report write-up |

Paper: Lee, M. R. and Shen, M. (2018), *Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments*, KDD 2018.

## 1. Context

**Problem.** Companies run many A/B tests at the same time, launch the features that come back with a significant positive result, and then add up the measured lifts of those features to report the total impact of the launches. The paper shows that this sum is biased upward. Each measured lift is the true effect plus noise, and a feature is more likely to pass the significance test when its noise happens to be positive, so the launched features carry more positive noise than negative. The paper calls this the winner's curse.

**Why it matters.** The summed number is what goes into quarterly reporting, goal setting and team credit, so an inflated total leads to growth expectations that the product never actually reaches. For example, if the selected features add up to 7% but the real combined effect is closer to 4%, the gap is hard to explain later because no single experiment looks wrong on its own.

**Challenges.** The same noisy estimate is used both to decide which features to launch and to measure how much they helped, and the true effects are never observed. Any correction has to estimate how much selection noise went into the total using only the observed effects and their standard errors.

## 2. Executive summary

Across 1,000 simulated rounds of 30 experiments, summing the significant results gave an average of 6.97 while the true total of the selected features averaged 4.21, an overestimate of about 65%. The paper's correction brought the average down to 4.12, and its debiased bootstrap interval covered the true total 89.4% of the time at a 90% target compared with 46.2% for the plain bootstrap. The main learning is that the bias comes from the selection rule applied to all experiments, so the correction needs every experiment that was run and not only the ones that were launched.

## 3. Methodology review

### 3.1 Setup

For experiment *i*, *a_i* is the true effect and *X_i* is the observed estimate, modeled as normal with mean *a_i* and known standard deviation *σ_i*. A feature is selected for launch if its z-statistic passes a positive cutoff *b*:

A = { i : X_i / σ_i > b }

- **S_A** = sum of *X_i* over selected features, the naive total that a team would report
- **T_A** = sum of *a_i* over the same selected features, the true total

Since *A* depends on the noise, *T_A* is also random, and the goal of the correction is to estimate its expected value.

### 3.2 Bias of the naive total

Writing *X_i = a_i + σ_i Z_i* with *Z_i* standard normal, the overestimate in one round is

S_A − T_A = Σ_i σ_i Z_i · 1{X_i / σ_i > b}

so an experiment only adds noise to the total when it gets selected, which happens when *Z_i* is large. For a standard normal, E[Z · 1{Z > c}] = φ(c), which gives the expected bias

β = E[S_A − T_A] = Σ_{i=1}^{n} σ_i · φ(b − a_i / σ_i)

Experiments close to the cutoff contribute the most bias because a small amount of noise decides whether they are selected, while experiments far above or far below the cutoff contribute almost nothing. The sum runs over all *n* experiments including the ones that were not selected, since before the tests are run any of them could have passed.

### 3.3 Proposed correction

The true *a_i* is unknown, so the paper plugs in *X_i*:

β̂ = Σ_{i=1}^{n} σ_i · φ(b − X_i / σ_i),  T̂ = S_A − β̂

T̂ targets the expected bias of the whole selection process and not the noise in one particular round, so for a single round it can be off in either direction (it can even be negative when nothing is selected), but on average it should be close to E[T_A].

### 3.4 Conditional correction

An alternative is to correct each selected experiment on its own. Given that experiment *i* passed the cutoff, its expected overestimate is σ_i · φ(u_i) / (1 − Φ(u_i)) with u_i = b − a_i / σ_i, and plugging in *X_i* and summing over selected experiments gives T̂_cond.

This correction ends up too small because every selected experiment has X_i / σ_i > b, so the plugged-in u_i is always negative and the formula treats each experiment as if it passed easily. The borderline experiments that passed because of noise are the ones that need the most correction, but their inflated *X_i* hides that, so T̂_cond removes only part of the bias.

### 3.5 Confidence intervals

The paper compares three intervals for the true total:

1. **Naive interval:** S_A ± z · Σ_{i∈A} σ_i, the form printed in the paper. A textbook standard error for a sum of independent estimates would use √(Σ σ_i²) instead, so this interval is wider than usual.
2. **Bootstrap interval:** within each round, redraw X_i* ~ N(X_i, σ_i²) for all 30 experiments, reselect with the same cutoff to get A*, and record Σ_{i∈A*} X_i, using the original *X_i* in place of the unknown truth. The interval is the percentiles of these values.
3. **Debiased bootstrap interval:** same redraws, but record T̂* = S_A* − Σ_i σ_i φ(b − X_i* / σ_i) and take its percentiles.

Coverage is the fraction of rounds in which an interval contains that round's true *T_A*.

### 3.6 Implementation choices

The paper leaves a few details open, so we fixed the following:

- **Cutoff:** the paper says 5% significance without stating one- or two-sided. We used b = 1.96 (positive side of a two-sided test), which selects 4.29 experiments per round on average compared with 4.19 in the paper. A one-sided cutoff of 1.645 would select about 5.75.
- **W_i:** Section 3.4 of the paper writes the bootstrap as N(X_i, W_i) while defining W_i as a standard deviation, and we treated it as a standard deviation.
- **Naive interval:** used as printed, with Σ σ_i.
- **Bootstrap size:** B = 1,000 per round as required by the assignment (the paper used 160,000).

## 4. Analysis

### 4.1 Simulation parameters

Each of the 1,000 outer rounds draws 30 independent experiments:

- True effect: a_i ~ N(0.2, 0.7²), truncated to (−1.5, 2)
- Variance: σ_i² ~ Inverse-Gamma(shape 3, scale 1), generated as 1 / Gamma(3, 1)
- Observed effect: X_i ~ N(a_i, σ_i²)
- Selection: X_i / σ_i > 1.96
- Bootstrap: 1,000 draws per round
- Seed: 20261130

Effects are in percent as in the paper. The code is in `winner_curse_replication.ipynb` and the per-round output is in `results/simulation_runs.csv`.

### 4.2 Table 1

| Statistic | Min | Q1 | Median | Mean | Q3 | Max | Paper mean |
|---|---:|---:|---:|---:|---:|---:|---:|
| \|A\| (number selected) | 0 | 3 | 4 | 4.29 | 5 | 10 | 4.19 |
| S_A (naive) | 0.00 | 4.65 | 6.64 | 6.97 | 9.10 | 20.18 | 6.72 |
| T̂_cond (conditional) | 0.00 | 3.83 | 5.56 | 5.87 | 7.70 | 16.82 | 5.63 |
| T̂ (proposed) | −4.43 | 1.95 | 3.77 | 4.12 | 6.14 | 16.24 | 3.86 |
| T_A (true) | −0.27 | 2.68 | 4.14 | 4.21 | 5.49 | 11.22 | 4.07 |
| β (expected bias) | 1.44 | 2.41 | 2.73 | 2.74 | 3.05 | 4.84 | 2.73 |

Quartiles use linear interpolation. The paper does not report a seed, so we compare means and overall patterns rather than exact values.

The ordering matches the paper: the naive total is 2.76 above the true total on average, the conditional correction is still 1.65 above, and the proposed correction is 0.09 below. Most of our means are 0.1 to 0.26 higher than the paper's, which lines up with our slightly higher average number of selected experiments. The mean of S_A − T_A across rounds is 2.758 against 2.740 from the bias formula with the true a_i, so the formula agrees with the simulated bias to within 0.02.

### 4.3 Figures 3, 4 and 5

Each point is one round, with the true total T_A on the x-axis, the estimate on the y-axis, point size showing the number of selected experiments, and a y = x reference line. All three figures use the same axis range.

![Figure 3: naive total S_A vs true total T_A](../results/figure_3.svg)

![Figure 4: conditional correction vs true total T_A](../results/figure_4.svg)

![Figure 5: proposed correction vs true total T_A](../results/figure_5.svg)

| Figure | Estimate | Rounds above y = x | Mean (estimate − truth) |
|---|---|---:|---:|
| 3 | Naive S_A | 97.3% | +2.76 |
| 4 | Conditional T̂_cond | 90.4% | +1.65 |
| 5 | Proposed T̂ | 43.1% | −0.09 |

Figure 3 sits almost entirely above the line, Figure 4 shifts down slightly but still mostly overestimates, and Figure 5 is centered around the line, which matches the paper. The spread in Figure 5 is still wide since the correction fixes the average bias and not the noise in each round.

### 4.4 Table 2

Coverage of each interval, shown as paper / ours:

| Target | Naive | Bootstrap | Debiased bootstrap |
|---:|---:|---:|---:|
| 70% | 0.481 / 0.492 | 0.150 / 0.162 | 0.525 / 0.515 |
| 80% | 0.684 / 0.711 | 0.251 / 0.259 | 0.693 / 0.690 |
| 90% | 0.878 / 0.915 | 0.449 / 0.462 | 0.896 / 0.894 |
| 95% | 0.966 / 0.974 | 0.605 / 0.624 | 0.968 / 0.964 |

**Bootstrap:** coverage is far below target at every level (62.4% at 95%). The interval is built from the original *X_i*, which already include the selection noise, so it sits too high. In a separate check, every miss had the true total below the interval.

**Debiased bootstrap:** within about one point of the paper at every level. It undercovers at 70% and 80% (0.515 and 0.690) in both our results and the paper's, so this seems to come from the method itself, and it gets close to target at 90% and 95%.

**Naive:** our 90% coverage is 0.915 against 0.878 in the paper. The standard error of a coverage near 0.9 over 1,000 rounds is about 0.009, so this 3.7 point gap is larger than sampling noise, and it can't come from the bootstrap size since the naive interval does not use the bootstrap. Rerunning only the naive interval for 100,000 rounds gave 0.910, so our value is stable under our setup. Our guess is that the paper computed this interval slightly differently from the printed formula, but the paper does not give enough detail to confirm.

## 5. Conclusions

We replicated the Section 4 simulation and got the same patterns as the paper with means close to the published values. Summing the significant results overstated the true total by about 2.8 on a true total of about 4.2, the proposed correction removed nearly all of that bias on average, and the bias formula matched the simulated bias to within 0.02.

**Key learnings:**

- The conditional correction looks like the more careful approach since it adjusts each selected feature, but it has to plug in the same inflated estimates it is trying to correct, which makes borderline features look safe. The proposed correction works better because it estimates the bias of the selection rule across all experiments, so in practice teams need to keep results for the experiments they did not launch.
- A bootstrap that ignores selection produces intervals that look reasonable but sit too high (46.2% coverage at a 90% target), and debiasing each bootstrap draw fixes most of this.

**Limitations:**

- Assumes normal estimates with known standard deviations, while in practice σ_i is estimated.
- Assumes effects are additive, which may not hold when features interact or lifts are large.
- Selection is one rule on one metric, while real launch decisions use several metrics and judgment.
- The correction is accurate on average but can be off by several points in a single round (Figure 5).
- We used 1,000 bootstrap draws instead of 160,000, and without the paper's seed exact values cannot be matched.
- The set of experiments must be fixed before looking at results, and choosing which experiments to include afterward adds bias that this method does not handle.

## References

Lee, M. R. and Shen, M. (2018). Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments. *KDD '18: Proceedings of the 24th ACM SIGKDD International Conference on Knowledge Discovery & Data Mining*, London. https://doi.org/10.1145/3219819.3219905
