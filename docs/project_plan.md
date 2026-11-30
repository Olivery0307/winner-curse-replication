# Project plan: replicate the winner's curse simulation

## Required result

Submit a **PDF report** and **source code or notebook** by **December 9, 2026, midnight Eastern Time**. The report needs team members' names and UNIs, each member's contribution, Context, a 2–3 sentence Executive summary, Methodology review in your own words, Analysis, and Conclusions. The Analysis must reproduce **Table 1, Table 2, and Figures 3, 4, and 5** from Section 4 of the paper. Use **1,000 outer simulation runs**, **1,000 bootstrap draws per run** (the assignment overrides the paper's 160,000), and a **5% experiment significance level**.

**Data source:** No download is needed for Section 4. Generate the synthetic experiment-level data from the distributions below. The Airbnb application in Section 5 uses real company data, but it is a separate illustration and is not required for this replication.

## 1. Lock down the simulation choices

Use one independent set of 30 experiments per outer run. For each experiment:

```text
a_i       ~ Normal(0.2, 0.7^2), truncated to -1.5 < a_i < 2
sigma_i^2 ~ Inverse-Gamma(shape=3, scale=1)
sigma_i   = sqrt(sigma_i^2)
X_i       ~ Normal(a_i, sigma_i^2)
```

All effects and totals are in percentage-point units as in the paper's simulation. Draw the inverse-gamma variance as `1 / Gamma(shape=3, scale=1)` when the gamma generator uses a **scale** parameter. Do not confuse `sigma_i^2` with `sigma_i`.

Select `A = {i : X_i / sigma_i > b}`. Start with **`b = 1.9599639845`**, the positive cutoff for a two-sided 5% z test. Section 4 says positive significant experiments but does not spell out whether its 5% test is one- or two-sided. This choice matches the paper's Table 1 much better than the one-sided cutoff `1.6448536269`: a small independent check under the paper's distributions gave mean selected counts of about 4.26 versus 5.75, compared with the paper's 4.19. State the convention explicitly in the report.

Set and report a random seed. Choose the set of 30 experiments before looking at their results. Preserve the same sampled `a_i` and `sigma_i` when comparing estimators within a run.

## 2. Implement the estimators

For every outer run, save:

```text
count        = |A|
S_A          = sum_{i in A} X_i
T_A          = sum_{i in A} a_i                 # known only in simulation
beta_oracle  = sum_{i=1}^30 sigma_i * phi(b - a_i/sigma_i)
beta_hat     = sum_{i=1}^30 sigma_i * phi(b - X_i/sigma_i)
T_hat        = S_A - beta_hat
T_hat_cond   = S_A - sum_{i in A} sigma_i * phi(u_i)/(1-Phi(u_i))
u_i          = b - X_i/sigma_i
```

The paper's Table 1 column `beta` is the expected bias computed using true `a_i`, so keep it separate from the implementable `beta_hat`. Compute the normal survival probability `1-Phi(u_i)` with a numerically stable survival function if available. An empty `A` gives `S_A = T_A = T_hat_cond = 0`, while `T_hat` can be negative because the all-experiment correction is still applied.

## 3. Reproduce Table 1 and Figures 3–5

- Run the outer simulation **1,000** times.
- Table 1: for `|A|`, `S_A`, `T_hat_cond`, `T_hat`, `T_A`, and `beta_oracle`, report minimum, first quartile, median, mean, third quartile, and maximum. Use a stated quantile convention.
- Figure 3: scatter `S_A` (vertical) against `T_A` (horizontal).
- Figure 4: scatter `T_hat_cond` against `T_A`.
- Figure 5: scatter `T_hat` against `T_A`.
- Add the `y = x` reference line and encode `|A|` by point size, as the paper does. Keep axis ranges comparable across the three figures so the remaining bias is visible.
- Compare **patterns**, not exact rows or points: the paper gives no random seed. Its Table 1 means are approximately `|A|=4.19`, `S_A=6.72`, `T_hat_cond=5.63`, `T_hat=3.86`, `T_A=4.07`, and `beta=2.73`.

## 4. Reproduce Table 2

Inside each outer run, use the observed `X_i` as the plug-in bootstrap center and the known `sigma_i` as the bootstrap standard deviation. For each of **B = 1,000** draws, sample `X_i* ~ Normal(X_i, sigma_i^2)` for all 30 experiments, reapply the same significance rule to get `A*`, and recompute bootstrap statistics.

For each nominal coverage `c` in `{0.70, 0.80, 0.90, 0.95}`:

1. **Naive interval:** follow the paper's stated form `S_A ± z_(1-(1-c)/2) * sum_{i in A} sigma_i`. This is its printed formula; flag it in the methodology as a paper-specific choice, since a conventional independent-sum standard error would use `sqrt(sum sigma_i^2)`.
2. **Bootstrap interval:** use the lower and upper percentile cutoffs of bootstrap `T_A* = sum_{i in A*} X_i`, where the original observed `X_i` plays the role of the unknown true effect.
3. **Debiased bootstrap interval:** use the corresponding percentiles of `T_hat* = S_A* - sum_{i=1}^30 sigma_i * phi(b - X_i*/sigma_i)`.
4. For each interval, record whether it contains the outer run's actual `T_A`. The fraction of the 1,000 outer runs containing `T_A` is estimated coverage.

Section 3.4 is terse about the percentile construction and uses `Normal(X_i, W_i)` despite defining `W_i` as a standard deviation. The interpretation above uses `W_i` as the standard deviation and explicitly defines the bootstrap truth surrogate. Document these choices. If Table 2 differs materially, inspect these conventions first and report the discrepancy instead of silently changing the method. The paper's Table 2 coverage rows (naive / bootstrap / debiased) are `0.481 / 0.150 / 0.525` at 70%, `0.684 / 0.251 / 0.693` at 80%, `0.878 / 0.449 / 0.896` at 90%, and `0.966 / 0.605 / 0.968` at 95%. With only 1,000 bootstrap draws, exact agreement is not expected.

## 5. Check the implementation and interpret the results

- Verify that the selected count and `S_A` means are near Table 1 before adding bootstrap code. Large deviations suggest a wrong significance cutoff, inverse-gamma parameterization, or variance/standard-deviation mix-up.
- Check across runs that `mean(S_A - T_A)` is close to `mean(beta_oracle)`. This checks the paper's bias identity without assuming the plug-in correction is exact.
- Compare `mean(S_A)`, `mean(T_hat_cond)`, and `mean(T_hat)` with `mean(T_A)`. Inspect the scatterplots for overestimation relative to `y=x`.
- Interpret Table 2 as empirical interval coverage, and distinguish nominal coverage from observed coverage. Sampling error matters: for coverage near 95% over 1,000 runs, the Monte Carlo standard error is about 0.7 percentage points, before accounting for bootstrap approximation.
- Explain any mismatch with the published results using the documented seed, quantile convention, bootstrap size, and ambiguities above.

## 6. Write and package the report

1. **Context:** explain the launch-and-add problem in plain language, why overstating total impact matters, and the challenge created by selecting on the same noisy estimates used for attribution.
2. **Methodology review:** define `A`, `S_A`, and `T_A`; explain why selection favors positive noise; derive or explain the normal-density bias formula; distinguish the all-experiment correction from the conditional selected-only correction; describe the bootstrap.
3. **Analysis:** give the simulation parameters and seed, Table 1, Figures 3–5, Table 2, comparisons to the paper, and the 5% threshold convention.
4. **Executive summary:** write 2–3 sentences *after* seeing the results, giving the main quantitative finding and learning.
5. **Conclusions:** summarize what the implementation showed and limitations (normality, additive effects, one-metric launch rule, approximate plug-in correction, smaller bootstrap).
6. **Final checks:** include names, UNIs, and individual contributions; label units and figure axes; cite the paper; make sure the PDF and notebook/source both run and agree with the displayed results.

## Sources

- [Final project requirements](<../references/Final project requirements.pdf>), pp. 1–2.
- Lee and Shen, *Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments* (KDD 2018), Sections 3–4 and Tables 1–2 in [the supplied paper](<../references/winner curse_upload.pdf>).
