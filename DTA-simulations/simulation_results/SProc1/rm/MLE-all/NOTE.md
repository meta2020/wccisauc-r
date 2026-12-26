# Simulation note: selection process (S1), Ω estimated by ML vs Ω true

These results were generated on 2026/12/07.

## Objectives

1. **Compare the conditional and unconditional variance:** the results were similar.
2. **Compare Assumptions (A4.1)–(A4.3):** the results were similar.
3. **Compare Ω fixed at its true value with Ω estimated by ML:** see below.

The summary below is for code assumption 3, i.e. $(\beta_1,\beta_2)=(0,1)$ = the paper's (A4.2), with the conditional variance, 1000 replicates per scenario. (Code numbering: 1 = (1,1) = paper (A4.3); 2 = (1,0) = paper (A4.1); 3 = (0,1) = paper (A4.2).) The selection process used $(\beta_1,\beta_2)=(1,1)$, so this ordering does not match it; by the finding that the orderings give the same results under (A3#), this should not matter, but it should be confirmed with code assumption 1.

**Caveat (found 2026/12/07):** in these runs `comp()` passed the true $\lambda$ to `wc_sauc_analysis()` even when $\boldsymbol\Omega$ was estimated, so the "estimated $\boldsymbol\Omega$" arm used estimated $\boldsymbol\Sigma_i$ but the true SROC slope $\lambda$; the uncertainty of $\hat\lambda$ is not included. Ranges are over the 8 scenarios; scenarios 1 and 5 are the null scenarios (true SAUC = 0.5).

## Results

| | True Ω | Estimated Ω (ML) |
|---|---|---|
| 95% WCCI coverage | 0.964–0.996 (mean 0.980) | 0.913–0.939 (mean 0.929) |
| WCB coverage (bias only) | 0.624–0.859 | 0.537–0.748 |
| Size, $H_0$: SAUC = 0.5 (scenarios 1, 5) | 0.006, 0.032 | 0.079, 0.077 |
| Power (other scenarios) | 0.734–0.995 | 0.810–0.998 |
| Mean WCCI width | 0.344 | 0.302 (ratio 0.87 on average) |
| Mean bias of $\hat\tau_2^2$ (true 0.5) | — | −0.103 |
| Mean bias of $\hat\tau_{12}$ | — | −0.010 |
| Failed replicates | 0 | 6–41 per scenario (139 of 8000) |

## Interpretation

1. **With Ω known, the method works as the theory says.**
   - The WCCI covers at or above 95% in every scenario, and the test is conservative (size 0.6% and 3.2%), as a worst-case method should be.
   - The bias bound alone covers only 62–86%. This is the main justification for the paper: the WCB is not enough, and the WCCI is needed.
2. **With Ω estimated, coverage falls below nominal.**
   - Coverage drops to 91–94%. In 6 of 8 scenarios it is more than 2 Monte Carlo SEs below 0.95 (z from −1.6 to −5.2, MCSE ≈ 0.007).
   - The size rises to about 8%, significantly above 5% (z ≈ 4).
   - The higher power is therefore not a gain; it comes with the inflated size.
3. **Why: $\hat{\boldsymbol\Omega}$ is treated as fixed.**
   - $\hat\tau_2^2$ is biased downward by about 0.10, i.e. about 20% of the true 0.5: the usual small-sample downward bias of ML, possibly made worse by selection.
   - A smaller $\hat\tau_2^2$ means smaller $\boldsymbol\Sigma_i$ and a narrower interval, 13% narrower on average.
   - On top of that, the interval ignores the sampling variability of $\hat{\boldsymbol\Omega}$ and of $\hat\lambda=\hat\tau_{12}/\hat\tau_2^2$.
   - This is the limitation already stated in the paper's Discussion; this simulation quantifies it.
