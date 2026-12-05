# Winner's Curse: Replicating the Bias Correction for Total Effects in Online Experiments

STAT GR5293-006, Design and Analysis of Online Experiments, Final Project, Fall 2026

| Name | UNI | Contribution |
|---|---|---|
| Chung-Yeh Yang | [UNI] | Implementation and testing of the simulation |
| Nan Tang (Gigi) Wu | nw2608 | Report write-up |

Paper: Minyong R. Lee and Milan Shen, *Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments*, KDD 2018.

## 1. Context

A product team runs A/B tests on 30 new features in a quarter. They ship the ones that show a significant positive lift, then add up those lifts to report how much the launches grew the product. Say the shipped features measured +2%, +1.5% and +3%. The team reports +6.5%.

That number is usually too high. Every A/B test result is the true effect plus some random noise. A feature is more likely to pass the significance test when its noise happens to be positive, so the features that get shipped tend to be the ones that got lucky. Adding up their measured lifts adds up the luck too. The paper calls this the winner's curse.

This matters because the summed number gets used. It goes into planning, into goal setting, and into how teams get credit for their work. If the total is inflated, the company expects growth that never shows up, and nobody can tell which part of the gap came from the overcount.

The hard part is that the same noisy number is used twice: once to decide which features to ship, and again to measure how much they helped. We never see the true effects, so we can't just subtract the noise. Any correction has to estimate how much luck went into the selection using only the observed results and their standard errors.

## 2. Executive summary

In 1,000 simulated rounds of 30 experiments, adding up the significant winners gave an average total of 6.97 when the true total was 4.21, about 65% too high. The paper's correction brought the average down to 4.12, and its debiased bootstrap intervals covered the truth close to their target rate (89.4% for a 90% interval), while the plain bootstrap covered it only 46% of the time at the same 90% target. The main lesson is that the bias comes from the selection process as a whole, so the correction has to look at every experiment that was run, including the ones that were not shipped.

## 3. Methodology review

### Setup

Each experiment *i* has a true effect *a_i* that we never observe. The test gives us an estimate *X_i*, which we treat as normal with mean *a_i* and a known standard deviation *σ_i*. A feature is shipped when its test statistic clears a cutoff *b*:

A = { i : X_i / σ_i > b }

Two totals matter:

- **S_A**, the sum of the observed *X_i* over shipped features. This is what the team reports.
- **T_A**, the sum of the true *a_i* over the same shipped features. This is what the team actually got.

The set *A* is random, since it depends on the noise. So *T_A* changes from one round to the next, and the target of the correction is its expected value.

### Where the bias comes from

Write *X_i = a_i + σ_i Z_i* with *Z_i* standard normal. The overcount is

S_A − T_A = Σ_i σ_i Z_i · 1{X_i / σ_i > b}

A feature only contributes noise to the total when it is selected, and it is selected when *Z_i* is large. Taking the expectation of one term gives σ_i times E[Z · 1{Z > b − a_i/σ_i}], and for a standard normal that expectation is just the normal density at the cutoff. Summing over experiments:

β = E[S_A − T_A] = Σ_{i=1}^{n} σ_i · φ(b − a_i / σ_i)

Each experiment adds a piece of bias based on how close it sits to the cutoff. Experiments right at the edge add the most, since a small push of noise decides whether they get in. Experiments far above or far below the cutoff add almost nothing. The sum runs over all experiments, including those that were not shipped, because before the test is run any of them could have been.

### The proposed correction

We don't know *a_i*, so the paper plugs in *X_i*:

β̂ = Σ_{i=1}^{n} σ_i · φ(b − X_i / σ_i)
T̂ = S_A − β̂

It estimates the expected bias of the whole process, so it won't match the luck in any one round. When nothing gets shipped it can even push the total below zero. Averaged over many rounds it should land close to E[T_A].

### The conditional correction, and why it falls short

A more obvious approach is to correct each shipped feature on its own. Given that a feature passed the cutoff, its expected overestimate is σ_i · φ(u_i) / (1 − Φ(u_i)), where u_i = b − a_i/σ_i. Plugging in *X_i* for *a_i* and summing over shipped features gives *T̂_cond*.

The problem is the plug-in step. Every shipped feature has X_i/σ_i > b, so u_i is always negative. With a negative u_i the formula treats the feature as one that would have passed easily, and gives it only a small correction. The features most in need of a correction are the borderline ones that passed because of noise, and the inflated *X_i* hides exactly that. So *T̂_cond* removes some of the bias but leaves a lot of it in.

### Confidence intervals

The paper compares three intervals for the true total.

1. **Naive:** S_A ± z · Σ_{i∈A} σ_i. This is the form printed in the paper. A usual standard error for a sum of independent estimates would use the square root of Σ σ_i², so this interval is wider than a textbook version.
2. **Bootstrap:** inside each round, redraw X_i* ~ N(X_i, σ_i²) for all 30 experiments, reapply the cutoff to get a new set A*, and record Σ_{i∈A*} X_i. Here the original *X_i* stands in for the unknown truth. Take percentiles of these values.
3. **Debiased bootstrap:** same redraws, but record T̂* = S_A* − Σ_i σ_i φ(b − X_i*/σ_i) and take percentiles of that.

Coverage is the share of rounds where the interval contains that round's actual *T_A*.

### Choices we had to make

The paper leaves a few details open, so we picked the following and kept them fixed.

- **Cutoff.** The paper says "5% significance" but not whether the test is one- or two-sided. We used b = 1.96, the positive side of a two-sided test. It selects 4.29 experiments per round on average, close to the paper's 4.19. A one-sided cutoff of 1.645 selects about 5.75.
- **W_i.** Section 3.4 writes the bootstrap as N(X_i, W_i) while defining W_i as a standard deviation. We treated it as a standard deviation.
- **Naive interval.** We used the formula as printed, with Σ σ_i.
- **Bootstrap size.** The assignment sets B = 1,000 draws per round. The paper used 160,000.

## 4. Analysis

### Simulation settings

Each of the 1,000 rounds draws 30 independent experiments:

- true effect a_i ~ N(0.2, 0.7²), truncated to (−1.5, 2)
- variance σ_i² ~ Inverse-Gamma(shape 3, scale 1), generated as 1 / Gamma(3, 1)
- observed effect X_i ~ N(a_i, σ_i²)

Effects are in percent, as in the paper. Selection uses X_i / σ_i > 1.96. Each round also runs 1,000 bootstrap draws for Table 2. The random seed is 20261130. The code is in `winner_curse_replication.ipynb` and the raw output for every round is in `results/simulation_runs.csv`.

### Table 1: summary over 1,000 rounds

| Statistic | Min | Q1 | Median | Mean | Q3 | Max | Paper mean |
|---|---:|---:|---:|---:|---:|---:|---:|
| \|A\| (number shipped) | 0 | 3 | 4 | 4.29 | 5 | 10 | 4.19 |
| S_A (naive sum) | 0.00 | 4.65 | 6.64 | 6.97 | 9.10 | 20.18 | 6.72 |
| T̂_cond (conditional) | 0.00 | 3.83 | 5.56 | 5.87 | 7.70 | 16.82 | 5.63 |
| T̂ (proposed) | −4.43 | 1.95 | 3.77 | 4.12 | 6.14 | 16.24 | 3.86 |
| T_A (true total) | −0.27 | 2.68 | 4.14 | 4.21 | 5.49 | 11.22 | 4.07 |
| β (expected bias, true a_i) | 1.44 | 2.41 | 2.73 | 2.74 | 3.05 | 4.84 | 2.73 |

Quartiles use linear interpolation. The paper gives no random seed, so we compare patterns and means rather than exact values.

Most of our means sit 0.1 to 0.26 above the paper's, in line with us selecting slightly more experiments per round. The ordering is the same as in the paper. The naive sum is 2.76 above the true total. The conditional correction is still 1.65 above. The proposed correction is 0.09 below.

As a check on the bias formula itself, the average of S_A − T_A over the 1,000 rounds is 2.758. The formula, computed with the true a_i, predicts 2.740. The formula holds up.

### Figures 3 to 5: estimate against truth

Each point is one round. The horizontal axis is the true total T_A, the vertical axis is the estimate, and the line is y = x. Point size shows how many experiments were shipped. All three use the same axis range so they can be compared directly.

![Figure 3: naive sum S_A against true total T_A](../results/figure_3.svg)

![Figure 4: conditional correction against true total T_A](../results/figure_4.svg)

![Figure 5: proposed correction against true total T_A](../results/figure_5.svg)

| Figure | Estimate | Rounds above y = x | Mean of estimate − truth |
|---|---|---:|---:|
| 3 | Naive sum S_A | 97.3% | +2.76 |
| 4 | Conditional T̂_cond | 90.4% | +1.65 |
| 5 | Proposed T̂ | 43.1% | −0.09 |

Figure 3 sits almost entirely above the line. Figure 4 moves down a bit but most points are still above. Figure 5 is spread around the line. This matches what the paper shows. The spread in Figure 5 is still wide, since the correction fixes the average and does nothing about the noise in any single round.

### Table 2: interval coverage

Each cell is paper / ours.

| Target | Naive | Bootstrap | Debiased bootstrap |
|---:|---:|---:|---:|
| 70% | 0.481 / 0.492 | 0.150 / 0.162 | 0.525 / 0.515 |
| 80% | 0.684 / 0.711 | 0.251 / 0.259 | 0.693 / 0.690 |
| 90% | 0.878 / 0.915 | 0.449 / 0.462 | 0.896 / 0.894 |
| 95% | 0.966 / 0.974 | 0.605 / 0.624 | 0.968 / 0.964 |

The plain bootstrap misses badly. It sums the original observed X_i, which already carry the selection luck, so its intervals sit too high. Even the 95% interval only caught the truth 62% of the time. The debiased bootstrap tracks the paper within about one point at every level.

The debiased intervals undercover at 70% and 80% (0.515 and 0.690). Both studies show this, so it looks like a property of the method and not a bug on our side. At 90% and 95% it gets close to the target.

The naive interval is the one place we differ from the paper by more than sampling noise: 0.915 against 0.878 at 90%. With 1,000 rounds, the standard error of a coverage near 0.9 is about 0.009, so a 3.7-point gap is too big to be chance. The bootstrap size can't explain it either, because the naive interval doesn't use the bootstrap. We reran just the naive interval for 100,000 rounds and got 0.910, so our number is stable under our setup. Our best guess is that the paper computed this interval slightly differently from the formula it printed, but we can't confirm that from the text.

## 5. Conclusions

We rebuilt the simulation in Section 4 of the paper and got the same results in pattern and close to the same in value. Summing the measured lifts of significant winners overstated the true total by about 2.8 points on a true total of about 4.2. The paper's correction removed nearly all of that on average. The bias formula matched the simulated bias to within 0.02.

The biggest thing we took from this is why the per-feature correction falls short. It sounds like the more careful method, since it corrects each shipped feature individually. But it has to plug in the same inflated estimates it is trying to correct, and that makes the borderline features look safe. The proposed method avoids this by estimating the bias of the selection rule across every experiment. In practice a team needs to keep the results of the experiments they didn't ship, along with the winners.

The second takeaway is about intervals. A bootstrap that ignores selection gives intervals that look reasonable but sit too high, catching the truth only 46% of the time at a 90% target. Debiasing each bootstrap draw fixes most of that.

**Limitations.**

- The correction assumes normal estimates with known standard deviations. In real tests σ_i is estimated.
- It treats effects as additive. Features that interact, or large percentage lifts, break this.
- Selection here is one rule on one metric. Real launch decisions use several metrics and judgment calls the formula can't model.
- The correction is right on average. In any single quarter it can be off by several points, as Figure 5 shows.
- We used 1,000 bootstrap draws instead of 160,000, and the paper gives no seed, so exact values can't be matched.
- The set of experiments has to be fixed before looking at results. Picking which experiments to include afterward adds bias this method doesn't handle.

## References

Lee, M. R., and Shen, M. (2018). Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments. *KDD '18: Proceedings of the 24th ACM SIGKDD International Conference on Knowledge Discovery & Data Mining*, London. https://doi.org/10.1145/3219819.3219905
