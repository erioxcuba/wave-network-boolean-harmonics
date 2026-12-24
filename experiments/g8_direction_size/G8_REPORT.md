# G8 — Direction versus state-dependent step magnitude
## Executive result
Under the specified continuous frozen-end, equal-duration XOR protocol, borrowing the logarithmic step magnitudes while retaining the linear contrast signs recovered most of the performance difference. The reverse exchange improved performance less. This is a controlled intervention on the numerical update, not a demonstration of two independent physical forces or a global learning-rate effect. Independent C9 audit pending.

## Design and provenance
Frozen protocol: G8_PROTOCOL.md, pre-run SHA256SUMS, source commit 5edcdd809e44a22aea0f1a7a20d8d85653ee0dba. Five new seeds 73129, 73139, 73141, 73156, 73167; 24 paired networks per seed, four conditions; 500 updates; 64 strict XOR evaluation trials per network. In each arm both donor signals are computed from that arm's identical pair of free and taught states. L uses linear correlation contrast, F full logarithmic energy contrast. With d_j=1.5 tanh(10g_j), XY uses sign(d_X) times abs(d_Y) before length bounds. LL and FF are the original donor rules. No original model or manuscript changed. No tuning or selective stopping.

## Results
| Arm (direction, magnitude) | Perfect /120 | By seed | Mean trial accuracy | Mean distance to damped r extrema / wavelength | Within 0.01 wavelength | Final changed basins /7800 | Total crossings |
|---|---:|---|---:|---:|---:|---:|---:|
| LL | 41 | 13,5,7,10,6 | 0.7861 | 0.0232293 | 63.56% | 2196 | 16940 |
| LF | 107 | 22,23,21,21,20 | 0.9755 | 0.0029033 | 96.19% | 1836 | 8365 |
| FL | 67 | 11,15,13,14,14 | 0.8849 | 0.0076098 | 83.21% | 1848 | 8228 |
| FF | 109 | 20,22,23,21,23 | 0.9790 | 0.0014991 | 98.40% | 1603 | 5735 |

Primary paired network comparisons; differences are percentage points, p values exact McNemar, adjusted across the four prespecified contrasts.
| Contrast | First-only / second-only perfect | Difference | Raw p | Holm p |
|---|---:|---:|---:|---:|
| FL−LL (direction at L size) | 45/19 | +21.67 | 0.001563 | 0.003126 |
| FF−LF (direction at F size) | 12/10 | +1.67 | 0.8318 | 0.8318 |
| LF−LL (size at L direction) | 73/7 | +55.00 | 5.795e-15 | 2.318e-14 |
| FF−FL (size at F direction) | 47/5 | +35.00 | 1.285e-9 | 3.854e-9 |

Both F-magnitude effects are positive in all five seeds. The effect of F direction is positive in four of five seeds at L size and mixed at F size. Descriptive average direction effect +11.67 points, magnitude effect +45 points, interaction −20 points (FF−LF−FL+LL). Five-seed bootstrap descriptive intervals are in JSON, not robust population confidence intervals. Shared batch and five seed blocks limit inference; paired network McNemar treats pairs as independent and should not be interpreted as a seed-level test. A two-sided sign test with five positive blocks has p=0.0625. No equivalence/noninferiority margin was prespecified, hence 107 versus 109 does not establish equality.

## Diagnostics
All of 480 final lengths, initial state pairs and saved snapshots pass local audit, with exact reconstruction of hybrid steps and zero inactive leakage. Native logarithmic identity error <=9.72e-16. 96 final networks (all four arms seed 73129) re-evaluated with inherited evaluator; not an independent integrator. No clipping was observed in 15.6 million proposed individual link updates or sign-zero/magnitude-nonzero exceptions. Actual and proposed mean magnitudes agree. Sign disagreement among nonzero proposals across each trajectory: LL 22.37%, LF 15.54%, FL 19.60%, FF 13.32%. The mean absolute realized step for each arm was LL 0.06637, LF 0.05732, FL 0.03659, FF 0.02984. Thus successful F-size arms need not exhibit greater average movement across their entire divergent trajectories. At each arm's current states, mean |d_F|/mean |d_L| is 2.87, 2.11, 2.82, 1.78, respectively. This ratio is a diagnostic, not a separate causal variable. Teacher intervention fractions 64.13%,40.44%,52.67%,33.91%, respectively, are downstream of the intervention.

## Interpretation
1. F signs alone do not reproduce full F performance at L step magnitude; they do contribute. Linear signs are compatible with high performance when provided with F per-link magnitudes. The direction effect is smaller at F magnitude.
2. The large and consistent magnitude effects make it untenable to explain F's benefit solely by the direction of the contrast or sign changes between examples. This complements (does not replace) the exact G5/G6 geometry/normalization algebra. 
3. What is identified is the contribution of the state-dependent magnitudes of post-tanh, batch-aggregated steps under the tested protocol. F magnitudes themselves incorporate correlations, teacher information, and nonlinearly weighted contributions of conflicting examples. They are not a task-blind scalar gain, not the A2 rectification component, and not independent of the trajectory. The experiment does not distinguish adaptive magnitude information from generic gain in all protocols; does not establish exact-gradient alignment, an autonomous physical implementation, or superiority/equivalence at arbitrary gains.
4. On the available evidence the broad claim should be: the contrast and its nonlinear weighting influence both harmonic organization and task performance through the direction and especially the state-dependent magnitude of updates in this model. The log is one way to obtain this structure; G7 S shows the log itself is not necessary. Conditional close pending C9. No new training needed unless the audit finds a material discrepancy.

## Files
G8_results.json (all scores, paired statistics, geometry and diagnostics); runs/ (all 20 cells, saved states and final lengths); G8_run.log; G8_audit.json and log; audit_g8_outputs.py; G8_summary.png and plot_g8.py. CLAUDE_C9_TASK.md defines the external audit.
