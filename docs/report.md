# Replicating Lee and Shen (2018): Winner's Curse Bias in the Total Effect of Launched Features

STAT GR5293-006 Design and Analysis of Online Experiments, Final Project, Fall 2026

| Name | UNI | Contribution |
|---|---|---|
| Chung-Yeh Yang | cy2816 | Paper selection, simulation implementation and testing |
| Nan Tang (Gigi) Wu | nw2608 | Methodology review and report write-up |

## 1. Context

Online companies run many A/B tests at once and usually launch the ones with a significant positive result. To report the impact of those launches, a natural approach is to add up the measured effects of the launched features. Lee and Shen (2018) call this the attribution process and note that teams use it to judge the business impact and ROI of a product direction.

The problem is that this sum overestimates the true combined effect. Each measured effect is the true effect plus noise, and a feature is more likely to pass the significance test when its noise is positive, so the launched features tend to be the lucky ones. The paper calls this the winner's curse, after the auction effect where the winning bidder tends to overpay. As an illustration (our own numbers), a team could report a combined lift of 7% from its launches when the real effect is closer to 4%, and set targets or credit teams based on growth that never shows up.

The difficulty is that the same noisy estimate is used both to pick the features and to measure them, and the true effects are never observed. A correction has to estimate the size of this selection bias using only the observed effects and their standard errors.

## 2. Executive summary

In 1,000 simulated rounds of 30 experiments, the naive sum of significant results averaged 6.97 while the true total averaged 4.21, about 65% too high. The paper's correction brought the average to 4.12, and its debiased bootstrap interval covered the truth 89.4% of the time at a 90% target, compared with 46.2% for the plain bootstrap. The main takeaway is that the bias comes from the selection rule applied to every experiment, so the correction needs all experiments that were run, including the ones that were not launched.

## 3. Methodology review

### 3.1 Setup

Suppose we run $n$ experiments. For experiment $i$, $a_i$ is the true effect and $X_i \sim N(a_i, \sigma_i^2)$ is its estimate, with $\sigma_i$ treated as known. A feature is launched if its z-statistic passes a positive cutoff $b$, giving the launched set

$$A = \{\, i : X_i / \sigma_i > b \,\}. \tag{1}$$

The naive total is $S_A = \sum_{i \in A} X_i$ and the true total of the same features is $T_A = \sum_{i \in A} a_i$. Since $A$ depends on the noise, $T_A$ is random too, and the target is $E[T_A]$.

### 3.2 Expected bias

Write $X_i = a_i + \sigma_i Z_i$ with $Z_i$ standard normal. Then

$$S_A - T_A = \sum_{i=1}^{n} \sigma_i Z_i \, \mathbf{1}\{X_i/\sigma_i > b\}, \tag{2}$$

so an experiment adds its noise to the total only when it is selected, which is more likely when $Z_i$ is large. Experiment $i$ is selected when $Z_i > b - a_i/\sigma_i$, and for a standard normal $E[Z\,\mathbf{1}\{Z > c\}] = \phi(c)$, so taking the expectation of (2) gives

$$\beta = E[S_A - T_A] = \sum_{i=1}^{n} \sigma_i \, \phi\!\left(b - \frac{a_i}{\sigma_i}\right). \tag{3}$$

Experiments near the cutoff contribute the most, since a small amount of noise decides whether they get in. Experiments far above or below the cutoff contribute almost nothing. The sum runs over all $n$ experiments, not only the launched ones, because before testing any of them could have passed.

### 3.3 Proposed correction

Since $a_i$ is unknown, the paper plugs in $X_i$:

$$\hat\beta = \sum_{i=1}^{n} \sigma_i \, \phi\!\left(b - \frac{X_i}{\sigma_i}\right), \qquad \hat T = S_A - \hat\beta. \tag{4}$$

$\hat\beta$ estimates the average bias of the selection process and not the noise in a specific round, so $\hat T$ targets $E[T_A]$. In one round it can miss in either direction, and it can be negative when nothing is launched, but on average it should be close to $E[T_A]$. The derivation treats $\sigma_i$ as known, and the paper notes it still holds when the estimated standard deviation is independent of $X_i$. Section 4.3 checks what happens if the sum only covers launched experiments.

### 3.4 Conditional correction

The paper also compares a per-experiment correction. Given that experiment $i$ passed, its expected overestimate is $\sigma_i\,\phi(u_i)/(1-\Phi(u_i))$ with $u_i = b - a_i/\sigma_i$. Plugging in $X_i$ for $a_i$ and summing over $A$ gives

$$\hat T_{\text{cond}} = S_A - \sum_{i \in A} \sigma_i \frac{\phi(u_i)}{1 - \Phi(u_i)}, \qquad u_i = b - \frac{X_i}{\sigma_i}. \tag{5}$$

The paper argues that this estimator targets a different quantity, the effects of experiments given that they were selected, and so does not account for the risk of false discoveries. Our own reading points to the plug-in step. Since experiment $i$ is selected with probability $1-\Phi(u_i)$, the expected size of this correction with the true $a_i$ would be exactly $\beta$. With $X_i$ plugged in, every launched experiment has $X_i/\sigma_i > b$, so the plugged-in $u_i$ is always negative, and the formula treats each experiment as if it passed easily. The borderline experiments that only passed because of noise need the most correction, but their inflated $X_i$ hides this.

### 3.5 Confidence intervals

The paper compares three intervals for $T_A$. Coverage is the share of rounds where the interval contains that round's $T_A$.

**Naive.** $S_A \pm z_{1-\alpha/2} \sum_{i \in A} \sigma_i$, as printed in the paper. A standard error for a sum of independent estimates would normally be $\sqrt{\sum \sigma_i^2}$, so this interval is wider than the textbook version.

**Bootstrap.** Within a round, draw $X_i^{\ast} \sim N(X_i, \sigma_i^2)$ for all experiments, reselect with the same cutoff to get $A^{\ast}$, and record $\sum_{i \in A^{\ast}} X_i$, with the observed $X_i$ standing in for the unknown truth. The interval is the percentile interval of these values (Efron and Tibshirani, 1993).

**Debiased bootstrap.** The same draws, but recording $\hat T^{\ast} = S_{A^{\ast}} - \sum_i \sigma_i \phi(b - X_i^{\ast}/\sigma_i)$.

### 3.6 Implementation choices

The paper leaves a few details open. For the cutoff, it says 5% significance but not whether the test is one- or two-sided. We used $b = 1.96$, the positive side of a two-sided test, since it selects 4.29 experiments per round against the paper's 4.19, while a one-sided cutoff of 1.645 selects about 5.75. Section 3.4 of the paper writes the bootstrap as $N(X_i, W_i)$ while defining $W_i$ as a standard deviation, and we treated it as a standard deviation. We used the naive interval as printed, and $B = 1{,}000$ bootstrap draws per round as the assignment requires (the paper used 160,000).

## 4. Analysis

### 4.1 Simulation parameters

Each of 1,000 rounds draws 30 independent experiments, following Section 4 of the paper:

- $a_i \sim N(0.2, 0.7^2)$ truncated to $(-1.5, 2)$
- $\sigma_i^2 \sim \text{Inverse-Gamma}(3, 1)$, generated as $1/\text{Gamma}(3, 1)$
- $X_i \sim N(a_i, \sigma_i^2)$, selected if $X_i/\sigma_i > 1.96$
- $B = 1{,}000$ bootstrap draws per round, seed 20261130

Effects are in percent. The code is in `winner_curse_replication.ipynb`, and Section 10 of the notebook contains the extra checks cited below.

### 4.2 Bias of the estimators

**Table 1.** Summary of each estimator over 1,000 rounds, ours against the paper's (reproduces Table 1 of Lee and Shen, 2018). Our quartiles use linear interpolation.

| Statistic | Source | Min | Q1 | Median | Mean | Q3 | Max |
|---|---|---:|---:|---:|---:|---:|---:|
| $\lvert A \rvert$ | Ours | 0 | 3 | 4 | 4.29 | 5 | 10 |
| | Paper | 0 | 3 | 4 | 4.19 | 5 | 10 |
| $S_A$ | Ours | 0.00 | 4.65 | 6.64 | 6.97 | 9.10 | 20.18 |
| | Paper | 0 | 4.31 | 6.45 | 6.72 | 8.88 | 19.49 |
| $\hat T_{\text{cond}}$ | Ours | 0.00 | 3.83 | 5.56 | 5.87 | 7.70 | 16.82 |
| | Paper | 0 | 3.58 | 5.35 | 5.63 | 7.58 | 17.43 |
| $\hat T$ | Ours | −4.43 | 1.95 | 3.77 | 4.12 | 6.14 | 16.24 |
| | Paper | −3.62 | 1.62 | 3.64 | 3.86 | 6.00 | 16.19 |
| $T_A$ | Ours | −0.27 | 2.68 | 4.14 | 4.21 | 5.49 | 11.22 |
| | Paper | −0.25 | 2.57 | 3.90 | 4.07 | 5.40 | 11.51 |
| $\beta$ | Ours | 1.44 | 2.41 | 2.73 | 2.74 | 3.05 | 4.84 |
| | Paper | 1.47 | 2.42 | 2.72 | 2.73 | 3.06 | 4.23 |

The ordering matches the paper. In Table 1 the naive mean is 6.97 against a true mean of 4.21, an average overestimate of 2.76, which is close to the mean of $\beta$ (2.74). This means the bias formula in equation (3) (equation (2) in the paper) holds in our simulation. The conditional correction (5.87) is still 1.65 above the true mean, while the proposed correction (4.12) is 0.09 below it.

Our means are not identical to the paper's. The standard errors of our means are about 0.06 to 0.10, and our $S_A$, $\hat T_{\text{cond}}$, $\hat T$ and $T_A$ means sit 2.2 to 2.6 standard errors above the paper's. The paper's means carry their own Monte Carlo error as well, so the gap is borderline. It is in line with us selecting slightly more experiments per round (4.29 vs 4.19). The full rows show the same thing: our quartiles for these four statistics are shifted up by a similar small amount (about 0.1 to 0.35), while the whole distribution of $\beta$ lines up closely with the paper's. Min and max values come from single extreme rounds, so we do not read much into their differences. Since the paper does not report a seed, we focus on patterns and not exact values.

**Figures 1 to 3.** Estimate against true total $T_A$ for each round, with a $y = x$ reference line and point size showing $\lvert A \rvert$. All three use the same axis range.

![Figure 1. Naive total $S_A$ vs $T_A$ (reproduces Figure 3 of Lee and Shen, 2018).](../results/figure_3.svg)

![Figure 2. Conditional correction $\hat T_{\text{cond}}$ vs $T_A$ (reproduces Figure 4).](../results/figure_4.svg)

![Figure 3. Proposed correction $\hat T$ vs $T_A$ (reproduces Figure 5).](../results/figure_5.svg)

**Table 2.** Share of rounds above $y = x$ and mean error for each figure.

| Figure | Estimate | Rounds above $y = x$ | Mean (estimate − truth) |
|---|---|---:|---:|
| 1 | $S_A$ | 97.3% | +2.76 |
| 2 | $\hat T_{\text{cond}}$ | 90.4% | +1.65 |
| 3 | $\hat T$ | 43.1% | −0.09 |

Figure 1 sits almost entirely above the line, Figure 2 shifts down but still mostly overestimates, and Figure 3 is centered on the line, as in the paper. The spread in Figure 3 is still wide because the correction removes the average bias and not the noise in each round.

### 4.3 Why the correction needs every experiment

Equation (4) sums over all 30 experiments, including the ones that were not launched. To see whether this matters, we also tried subtracting the bias term only for launched experiments, $S_A - \sum_{i \in A} \sigma_i \phi(b - X_i/\sigma_i)$, on the same 1,000 rounds. This comparison is our own and is not in the paper.

**Table 3.** Mean of each correction over the same 1,000 rounds.

| Correction | Mean | Mean − true total |
|---|---:|---:|
| Bias term for launched experiments only | 6.25 | +2.03 |
| Bias term for all experiments (proposed $\hat T$) | 4.12 | −0.09 |
| True total $T_A$ | 4.21 | |

Launched experiments make up only 0.73 of the average bias estimate of 2.85 (about 25%), so dropping the rest leaves most of the bias in place. Each term in equation (4) is an average over repeated runs, covering both the runs where that experiment passes and the runs where it does not. When an experiment does pass, its actual overestimate is much larger than its term, and the terms from experiments that did not pass this time make up the difference.

### 4.4 Interval coverage

**Table 4.** Coverage of each interval, shown as paper / ours (reproduces Table 2 of Lee and Shen, 2018).

| Target | Naive | Bootstrap | Debiased bootstrap |
|---:|---:|---:|---:|
| 70% | 0.481 / 0.492 | 0.150 / 0.162 | 0.525 / 0.515 |
| 80% | 0.684 / 0.711 | 0.251 / 0.259 | 0.693 / 0.690 |
| 90% | 0.878 / 0.915 | 0.449 / 0.462 | 0.896 / 0.894 |
| 95% | 0.966 / 0.974 | 0.605 / 0.624 | 0.968 / 0.964 |

The plain bootstrap is far below target at every level, with only 62.4% coverage at 95%. It is built from the observed $X_i$, which already carry the selection noise, so the interval sits too high. Replaying the same 1,000 rounds confirmed this: every miss had the true total below the interval (e.g. 538 of 538 misses at 90%).

The debiased bootstrap is within about one point of the paper at every level. It undercovers at 70% and 80% in both our results and the paper's, which the paper also notes, so this seems to come from the method and not our code.

The naive interval is the one result that differs from the paper by more than sampling noise: 0.915 against 0.878 at 90%. With 1,000 rounds the standard error is about 0.009, so a 3.7 point gap is unlikely to be chance, and the bootstrap size cannot explain it because the naive interval does not use the bootstrap. A separate run of 100,000 rounds gave 0.908 (standard error 0.001), which confirms our value under our setup. One possible explanation is that the paper computed this interval differently from the printed formula, but the paper does not give enough detail to check.

## 5. Conclusions

We replicated the Section 4 simulation and found the same patterns as the paper. Adding up the significant results overstated the true total by about 2.8 on a true total of about 4.2, the proposed correction removed almost all of this bias on average, and the bias formula matched the simulated bias to within 0.02.

The most useful thing we learned is why the conditional correction falls short. It looks more careful because it adjusts each launched feature, but it relies on the same inflated estimates it is trying to correct. The proposed correction avoids this by looking at the selection rule across all experiments, which in practice means a team has to keep the results of the features it did not launch. When we subtracted the bias term only for launched experiments, the average stayed at 6.25, so most of the correction comes from experiments that were not launched. We also saw that a bootstrap that ignores selection gives intervals that look reasonable but sit too high, and that debiasing each bootstrap draw fixes most of the problem.

The method has several limitations. It assumes normal estimates with known standard deviations, while in practice $\sigma_i$ is estimated. It treats effects as additive, which may not hold when features interact or lifts are large (Kohavi et al., 2020). It models launch decisions as one rule on one metric. It is accurate on average but can be off by several points in a single round, as Figure 3 shows. Finally, the set of experiments has to be fixed before looking at results, since choosing which experiments to include afterward adds a bias this method does not cover. On our side, we used 1,000 bootstrap draws instead of 160,000, and without the paper's seed exact values cannot be matched.

## References

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. Chapman and Hall/CRC.

Kohavi, R., Tang, D. and Xu, Y. (2020). *Trustworthy Online Controlled Experiments: A Practical Guide to A/B Testing*. Cambridge University Press.

Lee, M. R. and Shen, M. (2018). Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments. In *KDD '18: Proceedings of the 24th ACM SIGKDD International Conference on Knowledge Discovery & Data Mining*, 491–499. https://doi.org/10.1145/3219819.3219905
