# G9 — completed results, pending independent C11 audit

All 100 seed-rule jobs completed (2,400 networks). Frozen protocol/source hashes verified; G8 LL/LF replay exact for L0, final lengths, hits and angles. No original model or manuscript edits.

| Rule | Perfect / 240 | Mean accuracy | Mean damped harmonic distance / lambda | Mean realized length step |
|---|---:|---:|---:|---:|
| LL | 89 | 0.78730 | 0.023125 | 0.067012 |
| LM | 143 | 0.89212 | 0.008148 | 0.088385 |
| LS | 42 | 0.86504 | 0.063675 | 0.218569 |
| LT | 159 | 0.91406 | 0.002842 | 0.040239 |
| LF | 211 | 0.96868 | 0.003347 | 0.058518 |
| LR | 0 | 0.56810 | 0.136091 | 0.384943 |
| LSH | 174 | 0.92858 | 0.005795 | 0.074254 |
| LI | 191 | 0.95280 | 0.001009 | 0.030160 |
| T1 | 162 | 0.92038 | 0.001811 | 0.017322 |
| FF | 231 | 0.99271 | 0.001214 | 0.030761 |

## Frozen primary and secondary comparisons
Positive difference favors first rule. Seed-block sign flip with Holm correction is primary inference; pooled McNemar is descriptive.

| Comparison | Difference (pp) | Seed t 95% interval (pp) | Seed Holm p |
|---|---:|---:|---:|
| LT-LM | +6.67 | [-1.79, +15.12] | 0.128906 |
| LF-LS | +70.42 | [+61.26, +79.57] | 0.0078125 |
| LS-LM | -42.08 | [-48.89, -35.28] | 0.0078125 |
| LF-LT | +21.67 | [+12.69, +30.64] | 0.0078125 |
| LT-LSH | -6.25 | [-12.73, +0.23] | 0.0859375 |
| LR-LM | -59.58 | [-65.55, -53.61] | 0.00976562 |
| LM-LL | +22.50 | [+12.95, +32.05] | 0.00976562 |
| T1-LL | +30.42 | [+23.53, +37.31] | 0.00976562 |
| FF-T1 | +28.75 | [+21.00, +36.50] | 0.00976562 |
| LT-LF | -21.67 | [-30.64, -12.69] | descriptive |
| T1-FF | -28.75 | [-36.50, -21.00] | descriptive |
| LM-LF | -28.33 | [-37.42, -19.25] | descriptive |
| LI-LT | +13.33 | [+4.14, +22.53] | descriptive |

## Provisional interpretation (not independent audit)
- Taught factor benefits full-vs-free weighting (LF-LS: +70.42 pp), but LT-LM is not significant after primary seed-block Holm adjustment. LT fails preregistered noninferiority to LF; T1 fails noninferiority to FF.
- Shuffled weights LSH outperform LT numerically; LT-LSH is negative and not significant after secondary Holm. The anticipated benefit of retaining the association is not supported by this comparison.
- Strong positive factorial interaction (+63.75 pp, seed t interval [51.18,76.32] pp); free-state factor is detrimental alone yet beneficial with taught-state factor. This is policy-level interaction, not proof of a physical mechanism.
- Same-state LF-relative matched movement is accurate aside from 12 nontrivial deficits in LI. Overall actual movements differ between trajectories; the experiment does not equate totals across arms.
- Shuffling eligibility: LSH network-steps with at least two active examples average 63.93%; actual per-link weight changes should be audited at saved checkpoints.
- No claim that a simpler rule matches F. LI is exploratory/descriptive, not a physically autonomous rule. XOR only, one gain and frozen-endpoint partial derivative. No new training or post hoc change to protocol.

## Audit package
Full raw checkpoint arrays for prespecified seed 91009 (all ten arms); all 100 per-run JSON files, frozen code/protocol, reference and reference-replay files, full aggregate JSON and logs. For other 90 runs, evaluation arrays, initial/final lengths, crossings, motion_history and step-zero states are preserved in reduced NPZ files; the original checkpoint archives remain in the experimental work directory. SHA256SUMS_full_runs refers to the original full files; SHA256SUMS_package to the actual archive members. Do not confuse reduced NPZ files with full original checkpoints.
