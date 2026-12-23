# Consolidated audit for v2 — CG, Claude C1 and Gemini G1

**Status:** scientific results consolidated; editorial integration pending author approval. This is an audit/reference document, not manuscript text. The published v1.1.0 and main are unchanged.

## 1. Provenance and audit scope

- CG continuum comparison (source branch: [experiment/continuous-string-comparison](https://github.com/erioxcuba/wave-network-boolean-harmonics/tree/experiment/continuous-string-comparison)): scripts, three reports and corresponding JSON summaries; baseline, frequency jump, observable ablation and random teacher from scratch.
- [Claude C1 audit and adenda](https://github.com/erioxcuba/wave-network-boolean-harmonics/tree/audit/claude-c1/audit): C1_audit_claude.md and c1_audit_check.py.
- [Gemini G1 boundary validation](https://github.com/erioxcuba/wave-network-boolean-harmonics/tree/experiment/g1-boundary-term-validation/experiments): G1_BOUNDARY_VALIDATION.md, g1_boundary_validation.py and g1_boundary_results.json.

All fourteen source files were obtained from GitHub. The three branches add only their experimental/audit files relative to their merge bases. G1 forks from an earlier base than the current main, but SHA comparison confirms identical theory.py, network.py, params.py, train.py, frequency_jump_controls.py, final_verification.py and observable_ablation.py across all four refs. Main inspected at adedb2c9b4578a7d4cb2a3a63aa68a2cf3cb507f.

CG audited the actual source, recalculated the counts, means (recovering exact 64-trial fractions from rounded scores) and all six stored paired McNemar tests from the individual G1 score arrays. All native rows and jump-group score counts/means agree with the JSON. CG reran Claude's C1 script and Gemini's verify_model_sanity() on Linux, and directly compared both continuum implementations. All eight arrays/scalars (L_grid, self_grid, cross_grid, P_grid, R_grid, dP_grid, dR_grid, lam) were bit-identical in the same environment. The G1 sanity quadrature errors were 7.01e-15 for P and 1.55e-13 for R; zero-teacher leakage was exactly zero in each of five models. Claude's independent power balance error was 5.81e-15. C1 emits harmless ComplexWarning messages due to complex dtype with mathematically real values; its last diagnostic print still contains the superseded first-moment-only condition. The corrected §8, not that print, governs interpretation.

**Not a full independent rerun of G1:** expensive training was not repeated. G1's archived JSON has individual native scores and paired native discordances, but no per-network transfer scores or final length arrays; the current script records transfer scores on future executions, as declared in its report. The reported cross-evaluation totals are supported by the stored per-seed counts, not auditable at individual-network level. CG's local detailed runs retain length arrays, and their published summaries match the archived values. No new training or manuscript changes were needed.

## 2. Physical model and exact harmonic candidates

Use the continuum linear damped wave equation with time dependence exp(i omega t). Let C=T+i omega rho eta_in and k^2=rho(omega^2-i omega gamma_air)/C. The force coefficients are s=-C k cot(kL), x=C k csc(kL); the harmonic shape is [u_a sin(k(L-x))+u_b sin(kx)]/sin(kL). Elastic energy is T A^2/4 times the spatial integral of |U'|^2: **use real T, not complex C**. Closed-form P and R were independently verified against quadrature by all three implementations. With identical endpoint boundary conditions, reflection symmetry makes R real. With nonzero losses, |R|<P (strict Cauchy-Schwarz for independent endpoint profile derivatives), so 1+r c>0 for nonzero endpoint intensity.

Write V=P S(1+r c), S=|u_a|^2+|u_b|^2, c=2 Re(u_a u_b*)/S and r=R/P. Frozen-end differentiation of ln V cancels P'/P in the contrast and yields g=-r'(L) A_c, where A_c=(c_taught-c_alone)/[(1+r c_taught)(1+r c_alone)] (averaged over the examples). No wavelength enters this update.

For k=k_r-i beta (beta>0), Claude derives:
- L_m=m pi/k_r=m lambda_eff/2, r'(L_m)=0;
- r_m=-(-1)^m/cosh(beta L_m);
- r''_m=(-1)^m |k|^2/cosh(beta L_m);
- r_m r''_m=-|k|^2/cosh^2(beta L_m)<0.

The independent C1 rerun found |r'|<=1.1e-11 and errors <=2.2e-16 in r_m and 1.0e-9 in r''_m across m=1..10. At omega=3, lambda=36.6669, lambda_eff=36.6500. Damped extrema shift by -0.00023 m lambda approximately. Do not call every candidate an attractor unconditionally. In the lossless limiting formula the resonant energy itself can be singular; the ratio has a limit.

At a joint interior harmonic configuration (all r'_k=0), the ideal smooth contrastive field has diagonal linearization if the endpoint response/teacher branch is differentiable there; the off-diagonal terms multiply r'_k. With X_k=r''_k Abar_k, expected-field stability requires E[X_k]>0; the discrete local multiplier is 1-h X_k, h=10 eta. Mean multiplier condition: 0<h E[X_k]<2. Mean-square condition: h E[X_k^2]<2 E[X_k], under independent multiplicative sampling; this form handles both parities, unlike dividing the condition by r'' without tracking its sign. Almost-sure criterion E log|1-h X_k|<0 requires the relevant stationary/ergodic multiplicative assumptions and is not established by the experiments. Hard gates, clipping, finite grid, changing sampled states and limit cycles restrict applicability. A bounded update plus explicit length clipping is not proof of asymptotic stability or a stationary distribution. The derivative tables interpolate P', R' separately, so exact continuum stationary points need not be exact fixed points of the discretized-in-L update.

For small Delta c, with a=1+r c_alone, E[A_c]=E[Delta c/a^2]-r E[(Delta c)^2/a^3]+higher order. Since r r''<0, the variance contribution to r'' E[A_c] is stabilizing for both parities. Symmetry of Delta c conditional on c_alone (or vanishing weighted first moment), not mere unconditional zero mean, is needed to eliminate the first term. At fixed c_alone and symmetric +/-delta, E[A_c]=-r delta^2/[a(a^2-r^2 delta^2)] exactly. This explains the potential for fluctuation-induced stabilization, not a universal guarantee. The curvature scales as sech(beta L); the product -r r'' scales as sech^2, e.g. ~0.166 at m=10 relative to k_r^2 (not 0.166 for r'' alone).

If teaching is off in both counterfactual branches, their states/updates coincide: update zero, continuous eigenvalue zero and discrete multiplier one in an interior region with the gate persistently off. A perfect 45-degree evaluation does not imply all future training gates (35 degrees with fresh initial phases and detuning) stay off. Random teacher B1 intervention is externally scheduled by A, not a gate guaranteed always open. No claim of exact EP or of true global loss optimization.

## 3. Core numerical results (CG and G1)

All scratch multiseed runs use 5 published seeds (10,20,30,42,99), 24 networks/seed, H=16, K=65, fixed thickness=.020, L0 uniform [36,74], 500 lessons, equal-duration post-base branches and 16 evaluation starts x 4 XOR cases at 45 degrees. The baseline discrete and continuum perfect counts are reproduced across teams. Every continuum score agrees at the underlying 64-trial fraction between CG and G1, not necessarily identical lengths: reported nominal mean distances differ slightly (.0020845 vs .0021205 lambda), with platform/rounding a plausible but not causally verified explanation. These are replications on the same seeds, not a new holdout.

| Model (G1) | Perfect | Per seed | Mean acc | Nominal d/lambda | Transfer to continuum | Transfer to d100 |
|---|---:|---|---:|---:|---:|---:|
| d100 original | 91/120 | 19,19,15,18,20 | .961719 | .001888 | 117/120 | 91/120 |
| d100 minus end | 116/120 | 23,24,23,23,23 | .988932 | .002558 | 116/120 | 89/120 |
| d400 | 115/120 | 24,22,24,23,22 | .994141 | .001609 | 118/120 | 96/120 |
| continuum | 116/120 | 23,23,24,22,24 | .995443 | .002120 | 116/120 | 87/120 |
| continuum plus end100 | 90/120 | 19,18,16,20,17 | .966406 | .001284 | 117/120 | 82/120 |

The headline is robust harmonic organization, not accuracy superiority. Report 116/120 under the specified continuum protocol alongside the published 91/120 discrete baseline and four continuum failures. No hyperparameters were optimized separately.

### Observable selection (CG, seed 42, same continuum physics)

From scratch, separate fresh rng(42) after generating L0 (different from the multiseed stream). Upper jump: common pretraining at 3.0 for 450 lessons then 450 lessons at 3.75; A correct teacher, B1 randomized targets with stepwise probability schedule from A-lnV. Both B1 rules use identical random targets and intervention masks.

| Rule | Scratch perfect / d | Upper jump A perfect / d | Upper jump B1 perfect / d |
|---|---|---|---|
| ln V | 23/24 / .00227 | 24/24 / .00041 | 0/24 / .01462 |
| V | 0/24 / .12388 | 0/24 / .11911 | 0/24 / .14340 |
| P constant, retain S | 7/24 / .01419 | 16/24 / .00833 | 0/24 / .04141 |
| P constant, S=1 | 7/24 / .02395 | 17/24 / .01382 | 0/24 / .07035 |

These ablations change update scales before tanh, and the A teacher's endogenous intervention rate; not orthogonal proof of separate effects. Exactness of cancellation comes from algebra; ablations support the mechanism.

### Random teacher from scratch (CG, seed 42; 24 networks)

Initial lengths are untrained and uniform in [36,74]. The actual initial sample has d=.119389 lambda and 5.58% of links within .01 lambda of nominal harmonic; generic uniform modulo half-wave baseline is 4%, d=.125 lambda. Same random targets and interventions for both observables; realized rate 32.825%.

| Rule | Perfect XOR | Mean accuracy | d/lambda | Links within .01 lambda |
|---|---:|---:|---:|---:|
| ln V | 0/24 | .19336 | .024498 | 82.95% |
| V | 0/24 | .04036 | .146406 | 19.62% |

Thus ln V produces strong but incomplete harmonic organization even from untrained lengths with incorrect targets; V also has some near-harmonic links above initial baseline, but no comparable concentration. These are proportions of dependent links, not independent networks. One seed, no task acquisition. Random teacher is an external perturbation, not absence of teacher.

## 4. Frequency changes: retain the negative result

G1 reproduces exact published protocol (450 pre-jump seed 42, 450 post-jump seed 100), including previous discrete results. Earlier 1/24 at low frequency used 500 pre-jump steps and reused seed 42 post-jump; this discrepancy is resolved. Same starting lengths within a model across groups (not identical trained L1 across models), C snaps to the nearest nominal harmonic, C2 preserves nominal half-wave parity and needs wavelength knowledge. Results are perfect network counts, out of 24.

| Model | Up A/B1/C/C2 | Down A/B1/C/C2 |
|---|---|---|
| d100 | 12/0/0/22 | 3/0/0/5 |
| d100 minus end | 24/0/0/24 | 5/0/2/11 |
| d400 | 24/0/0/24 | 5/0/0/12 |
| continuum | 24/0/0/24 | 10/0/2/10 |
| continuum plus end100 | 11/0/0/24 | 3/0/0/8 |

All pre-trained models fail on strict criterion immediately after either frequency change (0/24); re-adaptation restores exact classification for the upper jump in continuum, but only 10/24 for lower jump. The informed C2 lower control also fails in 14/24. No general frequency robustness claim. The cause of the residual downward-jump failure is unresolved; one seed does not justify attributing 10 vs 5 to the continuum. Published NAND, BPTT, teacherless/multi-pattern and 2D results not rerun here must retain their discrete/other-model labels.

## 5. Boundary-term experiment and statistics (G1 and C1)

For dx=L/N, kappa=C/dx and the discrete wave increment z, s_d=-kappa sin(z) cot(Nz) -rho(omega^2-i omega gamma_air)dx/2 exactly. The second term is the missing half-cell inertial/drag load per endpoint, NOT extra positive mass. In the envelope matrix its contribution is
Delta M_ii= h_th rho/(2N) sum_{k incident to i} L_k (i omega+gamma_air).
It adds positive imaginary detuning and a positive real contribution (less damping). Output degree 17, hidden degree 4. The C1 rerun shows median self error at N100 9.062% (1.352% after correcting), cross error 1.922%, P error .682%; at N400, 2.327%, .085%, .120%, .0425%. Scaling is O(1/N) for the boundary and O(1/N^2) for remaining interior terms (at fixed L and parameters). Correction changes diagonal dynamics, not cross impedance or energy table; continuum inverse insertion is symmetric. It is an intentional model variant, not a numerical bug fix that retroactively invalidates v1.

G1 removal and injection give robust aggregate causal evidence in the tested protocol: 91->116 and 116->90, with gains in all five seeds when removing the term and losses in all five when injecting. The term explains most of the observed aggregate gap, not all individual trajectories. Native paired exact McNemar recomputed:

| Contrast A vs B | Both | Only A | Only B | Neither | p (conditional) |
|---|---:|---:|---:|---:|---:|
| d100 vs continuum | 88 | 3 | 28 | 1 | 4.649e-6 |
| d100 vs d100 minus end | 90 | 1 | 26 | 3 | 4.172e-7 |
| continuum vs continuum plus end | 86 | 30 | 4 | 0 | 6.165e-6 |
| d100 vs continuum plus end | 77 | 14 | 13 | 16 | 1 |
| d100 minus end vs continuum | 113 | 3 | 3 | 1 | 1 |
| d400 vs continuum | 111 | 4 | 5 | 0 | 1 |

Paired comparisons share initial random streams; all per-seed counts and discordance directions are retained in accompanying audit JSON. Exact p-values assume independent exchangeable discordant pairs; networks in a batch share a global early-stopping test (max over batch), so this assumption is not guaranteed. Treat p as conditional/descriptive, not definitive population inference. At five seed clusters all differences align, but two-sided seed sign test is .0625. No fresh seeds, no prospective superiority study. p=1 does not establish equivalence. If multiplicity adjustment is used, specify contrasts and assumptions; the two intervention contrasts are most informative, but selected for a diagnostic study, not preregistered.

The inertial-vs-dissipative split is one seed: no term 22/24 scratch,24/24 up; real (inertial) only 18/24,10/24; imaginary (drag) only 23/24,23/24; both 20/24,11/24. This supports the inertial component as dominant in the tested upward jump, not an exhaustive causal attribution across seeds. Mean Im(M_out) changes .07649 -> .04944 on removal and .04973 -> .07758 on insertion. G1 angular diagnostic is mean/median of the worst of four patterns **for one start (seed 99)**, not mean error across all 64 evaluation trials. Its interpretation as margin loss is consistent, but gate mechanism not isolated.

Cross-evaluation is particularly informative: d100 configurations score 91/120 natively and 117/120 on continuum without retraining; all five groups reach 116–118/120 evaluated on continuum. For d100, at least 26 and at most 29 original failing networks recover (0–3 previously passing networks may fail). Stored aggregate transfer totals cannot identify exact recovered individuals; do not assert all recovered parities or identify all original failures as not learning failures. Within their native dynamics those failures are real.

## 6. Distances and speed

Maintain two distinct metrics: (a) nominal nearest m lambda/2, used throughout published tables, and (b) distance to stationary candidates r'(L)=0 for a specific model. G1 d_own measures sampled minima of V with fixed c=+/-1, not r extrema. Do not substitute it for (b); both grid resolution and target function differ. With CG's archived local continuum lengths, direct analytic positions m pi/k_r give mean distances .00141028 lambda baseline and .00022226 lambda2 up A, vs .00208450 and .00041191 to nominal respectively. These reproduce the numerical minimization. G1 final lengths are not in JSON, so its per-model exact r-extrema distances cannot be recalculated from that file. Report nominal metric for comparisons and CG continuum actual metric separately; no universal precision floor.

Original pilot: 6000 length evaluations, median force 1.020 vs .438 ms (2.3x), energy 70.35 vs .549 ms (128x), initialization 68.87 vs 1.37 ms (50x). Actual two paired 24-network batches of full training 67.26 vs 68.42 s; no demonstrated end-to-end acceleration because both use lookup tables. Parallel G1 timings are not benchmarks.

## 7. Editorial decision and boundaries

Recommend continuum linear response as principal formulation **because of parsimonious closed form and absence of spatial mesh parameter, not because it scored higher**. The original discrete result remains a valid finite-chain numerical result. Do not equate continuous linear response to nonlinear real-time mechanics. The 6000-point length table, frozen-end derivative and equal-duration numerical counterfactual remain. Keep existing limitations: not exact EP; live free-end dithering failed; nonlinear 2D validation of discrete-trained solutions succeeds 8/8 at A=.1, only 2/8 at A=.5; not training from scratch on real hardware. Avoid implying that exact continuum dynamics have been checked against nonlinear strings in matched new training runs. Two-dimensional results remain explicitly labeled as inherited.

**Proposed v2 structure, for author approval:**
1. Abstract: same question, continuum numerical results alongside transparent discrete comparison; no new mechanism, no gradient-superiority claims.
2. Introduction: retain approved clear-language structure, fixed thickness; avoid adding boundary mechanics as a new research problem.
3. Section 2: describe continuum string and complex response, then discrete and nonlinear validation; same oscillator dynamics and numerical protocol.
4. Section 3: derivation V=P S(1+r c), log cancellation, damped harmonic candidates, conditional/stochastic stability and neutral no-teacher cases.
5. Section 4: compact continuum baseline, randomized-from-scratch and V vs ln V controls; both frequency jumps and informed C2. One brief boundary/convergence result with cross-evaluation.
6. Section 5: scope, finite-chain sensitivity, failure at lower frequency and amplitude, actual unresolved implementation.
7. Supplement/reproducibility: full five-model and paired tables, endpoint derivation, detailed metrics and speed, inherited discrete conditions, all source commits. Preserve published v1.1.0 and DOI history, new release only after author approval.

**Decision: ready to resume paragraph-by-paragraph editorial review.** No further training required for the central claim. Missing transfer arrays and exact G1 r-extrema metric are limitations of the archived data, not a reason to block review. Do not claim more than the measured protocol.