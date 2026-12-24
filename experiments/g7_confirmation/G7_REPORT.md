# G7 — Final confirmatory mechanism experiment

**All 25 paired batches completed.** Protocol and source frozen before training (see G7_PROTOCOL.md and pre_run_SHA256SUMS). 5 fresh seeds × 24 networks × 5 rules = 600 training trajectories, paired on 120 initial networks. Original model and manuscript unchanged. No remote repository changes.

## Results

| Rule | Perfect /120 | By seed | Mean accuracy | Mean damped distance / nominal λ | Within 0.01λ | Different basin /7800 | Cumulative crossings |
|---|---:|---|---:|---:|---:|---:|---:|
| L | 45 | 9, 13, 9, 5, 9 | 77.956% | 0.0217459 | 64.62% | 2200 | 15878 |
| P | 0 | 0, 0, 0, 0, 0 | 3.867% | 0.1454560 | 20.96% | 3894 | 187719 |
| R | 0 | 0, 0, 0, 0, 0 | 40.091% | 0.0012020 | 95.23% | 0 | 0 |
| F | 119 | 23, 24, 24, 24, 24 | 99.792% | 0.0013036 | 98.56% | 1625 | 6221 |
| S | 116 | 23, 23, 23, 24, 23 | 99.714% | 0.0006094 | 99.32% | 1592 | 5816 |

## Paired primary comparisons

- F vs L: F-only 75, other-only 1, both 44, neither 0. Risk difference 61.67 percentage points. Exact McNemar p=2.038e-21, Holm-adjusted p=2.038e-21.

- F vs P: F-only 119, other-only 0, both 0, neither 1. Risk difference 99.17 percentage points. Exact McNemar p=3.009e-36, Holm-adjusted p=9.028e-36.

- F vs R: F-only 119, other-only 0, both 0, neither 1. Risk difference 99.17 percentage points. Exact McNemar p=3.009e-36, Holm-adjusted p=9.028e-36.

- F vs S: F-only 4, other-only 1, both 115, neither 0. Risk difference 2.50 percentage points. Exact McNemar p=0.375 (secondary comparison; not an equivalence test).

These paired tests assume adequate independent pairs conditional on the design. The 24 networks share a batched settling criterion and each seed defines a random-stream block; do not treat per-link outcomes as independent. Every seed shows a positive F−L/P/R risk difference. With only five seed blocks, seed-block bootstrap intervals are descriptive rather than reliable asymptotic inference; exact two-sided sign test across five seed directions alone has minimum p=0.0625. S is not formally equivalent to F; there was no noninferiority margin. Its 116/120 successful networks nevertheless establish that the log transform is not necessary to obtain high success under these simulated conditions.

## Interpretation

1. R alone gives close-to-harmonic geometry (95.23% of links within 0.01λ), zero actual true basin crossings during all 500 steps, and zero perfect XOR networks. In the specified finite-step map this agrees with the previously derived basin-invariance property of the free-state-reference remainder. This is not a theorem about any algebraic decomposition or arbitrary parameter regime.
2. P alone has roughly 188,000 cumulative crossings across 7800 links and no complete XOR solution. L has partial success. Neither being in a harmonic basin nor moving between basins is sufficient for functional learning.
3. F and S both select functional configurations and concentrate near harmonics. S retains intensity S while removing the geometric derivative contribution; it retains the joint nonlinear correlation normalization. Therefore amplitude invariance itself is not necessary for high success here, and the logarithm is not uniquely necessary. S's lower mean distance does not establish general superiority.
4. Results support the practical contribution of the complete normalized, contrastive update in this benchmark; they do not prove that the nonlinear denominator is necessary in every rule, or that raw V failures have a single universal cause. Both V and lnV share exact harmonic stationary points in the continuum. Distinguish stationary points from stability and the full stochastic map. Keep reference dependence explicit: the A1/A2 split is about the free state, and is not two independent physical forces. At r=0 the remainder vanishes in that representation.
5. Same fixed natural scale across rules, not matched RMS or optimized gains. G6 tested a single median calibration. No claim of universal failure of P or R at arbitrary gain. No new gain search or additional tasks were introduced in G7.
6. The results are frozen-endpoint, equal-duration counterfactual small-amplitude continuum simulations, with thresholded teacher. They do not solve the live-probe, nonlinear, depth or exact-gradient limitations.

## Verification

CG's audit checked every run and all 600 networks: exact match of pre-run SHA256 hashes, identical initialization and training RNG digests within each seed, zero inactive-branch difference, and zero difference in reconstructing the final lengths from the last pre-update snapshot and its rule. Native F identity max error 2.25e-15. Native S alternative identity max error 3.78e-15. All individual hits and angular errors are consistent; strictly re-scored 120 stored final networks (seed 60413, all five rules) using the inherited score function, with bit-exact integer counts. This is a separate evaluation, not a separate training implementation. Claude's independent audit remains pending. All 62 length-bound encounters are retained in raw output, not excluded. No model edits or manuscript edits.

## Decision

Conditional close pending C8. The prespecified predictions were supported: F outperforms the tested isolated and linear rules, R stays in true basins while quantizing, and S also solves the task. A precise mechanistic account of the successful normalized contrast can be written without claiming a general task-error gradient, uniquely necessary logarithm, independent physical force decomposition, or universal conditions. Do not rewrite the manuscript until Erasmo and Claude have reviewed this narrower scope. See CLAUDE_C8_TASK.md for independent tasks.
