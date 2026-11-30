# Topic primer: the winner's curse in online experiments

## The question in plain language

Imagine a product team tests 30 features and launches only the ones whose A/B tests show a statistically significant improvement. The team then adds the measured improvements of the launched features to estimate their combined impact. That sum tends to be too large: features are more likely to pass the launch rule when random noise makes their measured effects look unusually good. The paper calls this **the winner's curse**.

This project asks whether we can estimate the total benefit of the *selected* features more accurately, and whether the paper's correction works in a controlled simulation. The practical value is better attribution: a team can avoid claiming more growth from launched features than the experiments support.

## What you should know before implementing it

1. **A/B tests and effect estimates.** Random assignment lets a treatment-control difference estimate the causal effect of one feature. The estimate varies from sample to sample. Its standard error describes that uncertainty.
2. **Hypothesis tests and selection.** A feature is selected only if its estimated effect clears a positive significance threshold. At a 5% *two-sided* level, a positive normal test statistic must exceed about 1.96. Passing the test does not guarantee that the estimated effect is close to the true effect.
3. **Selection bias.** Even when each experiment's estimate is unbiased before selection, summing only significant positive estimates creates upward bias. The selection rule favors positive noise.
4. **Normal distributions.** The paper models each measured effect as normal around its true effect. Know the standard normal density `phi`, cumulative distribution `Phi`, and why `phi` appears in the expected value of a truncated normal variable.
5. **Standard deviation versus variance.** The simulation draws a *variance* from an inverse-gamma distribution, then takes its square root to obtain the standard deviation used in tests and corrections.
6. **Monte Carlo simulation and bootstrap.** The outer simulation generates many independent sets of experiments with known truth. A parametric bootstrap generates new measurements around the observed effects inside each outer run to construct confidence intervals.
7. **Coverage.** A nominal 95% interval has 95% coverage if it contains the target in about 95% of repeated simulations. The project's Table 2 also compares nominal 70%, 80%, and 90% intervals.

## The paper's setup and notation

For experiment `i = 1, ..., n`:

- `a_i`: its fixed but unknown true effect within one simulation run.
- `X_i`: its observed effect, modeled as `Normal(a_i, sigma_i^2)`.
- `sigma_i`: the standard deviation of `X_i`; the simulation treats it as known.
- `A = {i : X_i / sigma_i > b}`: the experiments selected for launch, with positive significance cutoff `b`.
- `S_A = sum_{i in A} X_i`: the naive sum of observed effects.
- `T_A = sum_{i in A} a_i`: the true sum for the experiments selected in that run. Because selection changes from run to run, `T_A` is itself random.

The central comparison is `S_A` versus `T_A`. Across repeated runs, `E[S_A] > E[T_A]`: the naive sum is upward biased. For normally distributed estimates, the *expected* bias of the entire selection process is

```text
beta = E[S_A - T_A]
     = sum_{i=1}^n sigma_i * phi(b - a_i / sigma_i).
```

Every experiment contributes to this bias calculation, including experiments that were **not** selected in the observed run. The correction substitutes `X_i` for the unknown `a_i` and the estimated standard deviation `W_i` for `sigma_i`:

```text
beta_hat = sum_{i=1}^n W_i * phi(b - X_i / W_i)
T_hat   = S_A - beta_hat.
```

This plug-in correction aims at the **expected total true effect across the selection process**, `E[T_A]`. It is approximate because it substitutes noisy estimates for unknown parameters; it is not a guarantee that `T_hat` equals the particular run's `T_A`.

## Why the paper compares two corrections

A different approach corrects each selected experiment for the fact that it passed the threshold, then adds only those corrected effects. The paper calls the result `T_hat_cond`. With `u_i = b - X_i / W_i`, its formula is

```text
T_hat_cond = S_A - sum_{i in A} W_i * phi(u_i) / (1 - Phi(u_i)).
```

That method addresses bias **conditional on selection of each experiment**. The paper's proposed `T_hat` instead estimates the bias of the full selection process and therefore includes all 30 experiments in its correction. Keeping these two targets distinct is essential to explaining Tables 1–2 and Figures 3–5.

## A small intuition check

Suppose one feature's true effect is zero and its measurement happens to be positive enough to pass the launch threshold. Its observed contribution to `S_A` is positive, but its contribution to `T_A` is zero. Repeating this across many tests produces positive false discoveries and also exaggerates the measured effects of genuinely beneficial features that happened to get favorable noise.

## Assumptions and limits to mention in the report

- Effects are treated as additive. This is most natural for successive features without interactions; percentage lifts are only approximately additive when small.
- Selection depends on one positive significance rule. Real launch decisions can involve other metrics and business constraints.
- The simulation assumes normal effect estimates and known standard deviations. Real standard errors are estimated and may depend on the effect estimate.
- The full set of experiments must be chosen before seeing results. Selecting the attribution set afterward adds bias that this correction does not handle.
- The paper's Section 4 is a synthetic test of the method, not an estimate of any real company's impact.

## Sources

- [Final project requirements](<../references/Final project requirements.pdf>), pp. 1–2.
- Minyong R. Lee and Milan Shen, *Winner's Curse: Bias Estimation for Total Effects of Features in Online Controlled Experiments* (KDD 2018), especially Sections 3–4, pp. 492–496 in [the supplied paper](<../references/winner curse_upload.pdf>).
