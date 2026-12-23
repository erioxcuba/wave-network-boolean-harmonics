# Task G1 — Physical Validation and Causal Diagnosis of the Boundary-Term Difference (Discrete vs. Continuum String Models)

**Branch:** `experiment/g1-boundary-term-validation`  
**Script:** `experiments/g1_boundary_validation.py`  
**Raw & per-network data:** `experiments/g1_boundary_results.json`  
**Scope boundary:** No files in `isonet/`, `manuscript/`, or `main` were modified. This report documents the causal mechanism behind the discrete–continuum performance gap without deciding which formulation should be primary in a future revision.

---

## 1. Mathematical Origin of the Discrepancy and Sanity Checks

In the published discrete chain (`isonet/theory.py`, $N = 100$ segments of length $\Delta x = L/N$), the steady-state self-impedance of a unit-thickness string is:

$$s_{\text{disc}}(L) = -\kappa \sin(z)\cot(Nz) - \kappa(1 - \cos z), \qquad \kappa = \frac{T + i\omega\rho\eta}{\Delta x}$$

From the dispersion relation $1 - \cos z = \frac{\rho(\omega^2 - i\omega\gamma_{\mathrm{air}})\Delta x}{2\kappa}$, the second term is an exact $O(1/N)$ forward-difference boundary contribution equal to the inertia and air drag of one half-segment attached directly to the endpoint oscillator:

$$\Delta s_{\text{end}}(L) = -\frac{1}{2}\rho(\omega^2 - i\omega\gamma_{\mathrm{air}})\,\frac{L}{N}$$

When mapped into the Stuart–Landau coupling matrix via $M = -\frac{i}{\omega}\tau\sum s$ ($\tau = 0.020$, $\rho = 0.1$, $\gamma_{\mathrm{air}} = 0.25$, $\omega = 3.0$), every string attached to node $i$ adds:

$$\Delta M_{ii,\text{end}} = \sum_{k \ni i} \frac{\tau \rho L_k}{2N}\big(i\omega + \gamma_{\mathrm{air}}\big)$$

Two asymmetries follow immediately from the parameters:
1. **Inertial vs. dissipative ratio:** $\omega / \gamma_{\mathrm{air}} = 3.0 / 0.25 = 12$, and the inertial part acts on $\mathrm{Im}(M_{ii})$ (frequency detuning, baseline $\approx +0.05\text{ rad/s}$ on the output node), whereas the dissipative part acts on $\mathrm{Re}(M_{ii})$ (damping, baseline $\approx -1.46\text{ s}^{-1}$, a $\sim 0.16\%$ perturbation).
2. **Degree concentration at the output node:** The output oscillator connects to $17$ strings (vs. $4$ per hidden oscillator). At mean length $\bar{L} \approx 54$ ($N = 100$), $\Delta\mathrm{Im}(M_{\text{out}}) \approx +0.0275\text{ rad/s}$ (+55% above the continuum baseline).

### Single-String Error Relative to Continuum (`L ∈ [12, 180]`, 6,000 grid points, `ω = 3.0`)

| Model | `self` median err | `self` p99 err | `cross` median err | `P` median err |
|---|---:|---:|---:|---:|
| `discrete_100` | 9.058% | 15.586% | 1.921% | 0.680% |
| `discrete_100_minus_end` | **1.314%** | **3.300%** | 1.921% | 0.680% |
| `discrete_400` | 2.327% | 3.998% | 0.120% | 0.043% |
| `continuum` | 0.000% | 0.000% | 0.000% | 0.000% |
| `continuum_plus_end100` | **9.200%** | **16.546%** | 0.000% | 0.000% |

### Pre-Run Verification Checks
- **Continuum closed-form energy vs. 128-point Gauss–Legendre quadrature:** max relative error `6.67e-15` on $P(L)$ and `2.05e-13` on $R(L)$.
- **Bit-for-bit table identity with CG (`origin/experiment/continuous-string-comparison`):** max absolute difference `0.000e+00` (`exact_eq = True`) on `L_grid`, `self_grid`, `cross_grid`, `P_grid`, `R_grid`, `dP_grid`, `dR_grid`, and `lam`.
- **Zero-teacher equal-duration contrast leak** across all 5 models: exact **`0.00e+00`**.
- **Environment:** Python `3.12.4`, NumPy `2.0.0rc2`, `Windows-11-10.0.26300-SP0`; total wall time `1279.0 s`.

---

## 2. Part A — 5-Model Symmetric Crossover Across All 5 Published Seeds (120 Networks/Model)

All 5 models were run with identical paired initial lengths $L_0$, identical RNG streams across the 5 published seeds (`10, 20, 30, 42, 99`; `B = 24` per seed → `120` networks/model), `500` training steps, equal-duration counterfactual contrast, fixed thickness `0.020`, and strict `16`-start evaluation (`seed = 99`, output phase within `45°` of target across all 4 XOR patterns). No model was tuned separately.

### Aggregate Results (120 Paired Networks per Model)

| Model | Perfect XOR | Per-seed (`10,20,30,42,99`) | Mean acc (±seed std) | `d_hl` (to $m\lambda/2$) | `d_own` (to grid min of $V$) | Eval on `d100` | Eval on `cont` | `Im(M_out)` (rad/s) | Mean worst ang err |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `discrete_100` | **91/120 (75.8%)** | 19, 19, 15, 18, 20 | 0.9617 ± 0.0087 | 0.00189λ | 0.00067λ | 91/120 | **117/120** | `+0.0765` | 36.27° |
| `discrete_100_minus_end` | **116/120 (96.7%)** | 23, 24, 23, 23, 23 | 0.9889 ± 0.0068 | 0.00256λ | 0.00135λ | 89/120 | **116/120** | `+0.0494` | 22.02° |
| `discrete_400` | **115/120 (95.8%)** | 24, 22, 24, 23, 22 | 0.9941 ± 0.0084 | 0.00161λ | 0.00114λ | 96/120 | **118/120** | `+0.0575` | 24.07° |
| `continuum` | **116/120 (96.7%)** | 23, 23, 24, 22, 24 | 0.9954 ± 0.0042 | 0.00212λ | 0.00166λ | 87/120 | **116/120** | `+0.0497` | 20.96° |
| `continuum_plus_end100` | **90/120 (75.0%)** | 19, 18, 16, 20, 17 | 0.9664 ± 0.0103 | 0.00128λ | 0.00082λ | 82/120 | **117/120** | `+0.0776` | 36.59° |

Additional diagnostics (5-seed averages):
- `Re(M_out)` remains nearly constant across all 5 models (`-1.4574` to `-1.4651 s⁻¹`).
- Median worst-pattern output phase error increases by **+15°** whenever the boundary term is present: `19.60°` (`continuum`) and `19.09°` (`discrete_100_minus_end`) vs. `34.18°` (`discrete_100`) and `35.48°` (`continuum_plus_end100`), pressing directly against the `45°` classification threshold.
- Mean teacher intervention rate drops from `0.4066` (`discrete_100`) and `0.4038` (`continuum_plus_end100`) to `0.3358` (`discrete_100_minus_end`) and `0.3357` (`continuum`).

### Observed Concordance, Individual Paired Discordances, and Cross-Evaluation Breakdown

A two-sided exact McNemar test checks only whether discordant pairs (`only_a` vs. `only_b`) are directionally asymmetric; a large $p$-value (such as $p = 1.000$) indicates **absence of a detectable directional bias**, **not** formal statistical or trajectory equivalence. Both concordance and individual-network discordances are therefore reported explicitly below (full per-network IDs `(seed, net_idx, score_a, score_b)` are preserved in `experiments/g1_boundary_results.json` under `paired_mcnemar_120`):

| Paired comparison (A vs. B, 120 identical initial nets) | Both pass | Only A | Only B | Neither | Concordance | Discordance | Exact McNemar $p$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `discrete_100` vs. `continuum` | 88 | 3 | 28 | 1 | 74.2% | 25.8% (31 nets) | $4.65 \times 10^{-6}$ |
| `discrete_100` vs. `discrete_100_minus_end` | 90 | 1 | 26 | 3 | 77.5% | 22.5% (27 nets) | $4.17 \times 10^{-7}$ |
| `continuum` vs. `continuum_plus_end100` | 86 | 30 | 4 | 0 | 71.7% | 28.3% (34 nets) | $6.16 \times 10^{-6}$ |
| `discrete_100` vs. `continuum_plus_end100` | 77 | 14 | 13 | 16 | **77.5%** | **22.5% (27 nets)** | $1.000$ |
| `discrete_100_minus_end` vs. `continuum` | 113 | 3 | 3 | 1 | **95.0%** | **5.0% (6 nets)** | $1.000$ |
| `discrete_400` vs. `continuum` | 111 | 4 | 5 | 0 | **92.5%** | **7.5% (9 nets)** | $1.000$ |

**Individual-level discordances to note explicitly:**
- `discrete_100_minus_end` vs. `continuum` show high individual concordance (`114/120` = `95.0%`), with 6 balanced discordant networks: only A passes on `s20#9`, `s42#9`, `s42#14`; only B passes on `s30#17`, `s42#4`, `s99#20`.
- `discrete_400` vs. `continuum` show high individual concordance (`111/120` = `92.5%`), with 9 balanced discordant networks: only A passes on `s10#21`, `s20#9`, `s42#9`, `s42#14`; only B passes on `s20#10`, `s20#22`, `s42#2`, `s99#4`, `s99#10`.
- `discrete_100` vs. `continuum_plus_end100` show nearly identical aggregate pass counts (`91/120` vs. `90/120`) and symmetric directional flips (`14` vs. `13`), **but substantial per-network discordance (`27/120` = `22.5%`)**. This is physically consistent: both share the $O(1/N)$ boundary degradation in aggregate, while still differing in $O(1/N^2)$ interior dispersion and `1.92%` cross-impedance error, which alters individual trajectories near the `45°` margin.

### Per-Seed Cross-Evaluation Matrix (Trained Model Evaluated on `discrete_100` and `continuum`)

| Trained model | Native (`10,20,30,42,99`) | Eval on `discrete_100` (`10,20,30,42,99`) | Eval on `continuum` (`10,20,30,42,99`) |
|---|---|---|---|
| `discrete_100` | `19, 19, 15, 18, 20` (**91/120**) | `19, 19, 15, 18, 20` (91/120) | `24, 24, 24, 22, 23` (**117/120**) |
| `discrete_100_minus_end` | `23, 24, 23, 23, 23` (**116/120**) | `18, 18, 17, 17, 19` (89/120) | `23, 24, 23, 23, 23` (**116/120**) |
| `discrete_400` | `24, 22, 24, 23, 22` (**115/120**) | `22, 18, 20, 17, 19` (96/120) | `24, 24, 24, 24, 22` (**118/120**) |
| `continuum` | `23, 23, 24, 22, 24` (**116/120**) | `19, 18, 18, 17, 15` (87/120) | `23, 23, 24, 22, 24` (**116/120**) |
| `continuum_plus_end100` | `19, 18, 16, 20, 17` (**90/120**) | `18, 15, 15, 19, 15` (**82/120**) | `22, 24, 24, 24, 23` (**117/120**) |

- **Key cross-evaluation finding:** Every model — including `discrete_100` (`91/120`) and `continuum_plus_end100` (`90/120`) — reaches **`116–118/120` (`96.7–98.3%`)** when its learned lengths are evaluated on `continuum`, and every model drops to **`82–96/120`** when evaluated on `discrete_100`. Notice also the net `-8` drop when `continuum_plus_end100` (`90/120` native) is cross-evaluated on `discrete_100` (`82/120`), reflecting again that residual $O(1/N^2)$ interior differences still shift individual borderline networks.
- **Audit note on stored JSON granularity:** In the completed run (`g1_boundary_results.json`), individual 24-network score arrays (`120 × 5` networks) and exact per-network paired discordances (`only_a_nets`, `only_b_nets`, `neither_nets`) are preserved for all native evaluations; cross-backend transfers (`→d100`, `→cont`) were saved at per-seed count and mean-accuracy granularity. `g1_boundary_validation.py` has been updated to also record full per-network `transfer_on_d100_scores`, `transfer_on_cont_scores`, and per-network transfer flip lists on any future re-run (not re-run here to avoid redundant training after G1 closure).

---

## 3. Reconciliation of Harmonic Distance Metrics with CG (`continuum_controls` & `continuum_mechanism_controls`)

Comparing our `continuum` run against CG's independent runs on `origin/experiment/continuous-string-comparison` reveals two small, fully explained numerical differences:

1. **Nominal half-wavelength distance `d_hl` (`0.002120λ` in G1 vs. `0.002085λ` in CG across 5 seeds; `0.000494λ₂` vs. `0.000412λ₂` on upward jump `3.0 → 3.75` Group A):**
   - All 7 precomputed continuum tables (`L_grid`, `self_grid`, `cross_grid`, `P_grid`, `R_grid`, `dP_grid`, `dR_grid`) and `lam` are **bit-for-bit identical** (`0.000e+00`) between CG's and G1's `ContinuumIsoNet`, and both use the same formula `|L/λ - round(2L/λ)/2|.mean()` and `train_logged()` on the 5-seed baseline.
   - Across all `120/120` networks in the 5-seed baseline, **every single individual evaluation score is bit-for-bit identical** between CG and G1 (`23, 23, 24, 22, 24` = `116/120`, `mean_acc = 0.995443`).
   - The tiny `0.000035λ` shift in `d_hl` (and `~0.0003` shift in mean intervention rate, e.g., `0.334917` vs. `0.335167` in seed 10) arises from **cross-platform floating-point / BLAS rounding** (`Linux x86_64 / Python 3.12.16 / NumPy 2.3.5` in CG vs. `Windows 11 / Python 3.12.4 / NumPy 2.0.0rc2` in G1): an $O(10^{-15})$ difference in `u @ M` or `tol=1e-4` early stopping occasionally flips a borderline step on the hard `35°` teacher gate, nudging a small number of final lengths without changing any accuracy score. On the upward jump `A`, CG also invoked `observable_ablation.compute_g` while G1 used `net.energy_and_grad`, starting from their respective platform `pre` trajectories; both give `24/24` (`1.000`).
2. **Model-specific attractor distance: G1 `d_own` (`0.00166λ` baseline; `0.00050λ₂` jump A) vs. CG continuous damped `r`-extrema (`0.00141λ` baseline; `0.00022λ₂` jump A):**
   - G1's `own_energy_minima()` locates the **discrete grid argmin** of $V(L) = 2(P \pm \mathrm{Re}\,R)$ on the 6,000-point `L_grid`. Because the grid step is $\Delta L = 0.0280 \approx 0.000764\lambda$ at $\omega = 3.0$, grid-bin quantization alone introduces up to $\pm 0.00038\lambda$ offset from the continuous extremum (e.g., at $1.5\lambda$, the grid minimum sits at `1.49964λ` vs. CG's continuous $r$-extremum at `1.499310λ`, a `+0.00033λ` shift).
   - CG's `extrema_diagnostic()` continuously optimizes the **analytic ratio** $r(L) = \mathrm{Re}(R)/P$ (`scipy.optimize.minimize_scalar`, `xatol = 1e-11`), avoiding grid quantization and directly targeting the stationary points $r'(L) = 0$ of $\partial_L \ln V$ (whereas $V'(L) = 0$ includes the small envelope derivative $P'(L)$).
   - Consequently, CG's continuous $r$-extrema metric is the cleaner attractor-floor diagnostic; G1's `d_own` still confirms Claude's metric observation qualitatively (`discrete_100`: `d_hl = 0.00189λ` vs. `d_own = 0.00067λ`, a `0.00122λ` downward shift of discrete minima relative to $m\lambda/2$).

---

## 4. Part D — Inertial vs. Dissipative Decomposition of the Boundary Term

Per CG's note that $\Delta s_{\text{end}} = -\frac{1}{2}\rho\omega^2\Delta x + \frac{i}{2}\rho\omega\gamma_{\mathrm{air}}\Delta x$ contains both inertial and dissipative terms, each component was injected **separately** into `ContinuumIsoNet` (`seed = 42`, `B = 24`) for both XOR from scratch (`500` steps) and the upward frequency jump `3.0 → 3.75` (`450/450` steps):

| Model (`seed = 42`, `B = 24`) | XOR from scratch | XOR mean acc | Jump `3.0 → 3.75` Group A | Jump Group A mean acc | Jump Group C2 |
|---|---:|---:|---:|---:|---:|
| `continuum` (reference, neither term) | 22/24 | 0.9922 | 24/24 | 1.000 | 24/24 |
| `continuum_plus_dissipative_only` ($+\frac{i}{2}\rho\omega\gamma_{\mathrm{air}}\Delta x$) | **23/24** | **0.9896** | **23/24** | **0.999** | 24/24 |
| `continuum_plus_inertial_only` ($-\frac{1}{2}\rho\omega^2\Delta x$) | **18/24** | **0.9512** | **10/24** | **0.880** | 23/24 |
| `continuum_plus_end100` (both terms) | 20/24 | 0.9746 | 11/24 | 0.885 | 24/24 |
| `discrete_100` (original) | 18/24 | 0.9518 | 12/24 | 0.907 | 22/24 |

**Result:** Injecting **only the inertial component** reproduces the degradation on both XOR from scratch (`18/24`, `0.9512`) and the upward jump (`10/24`, `0.880`). Injecting **only the dissipative component** causes virtually no degradation (`23/24` on both tasks, `0.999` on upward jump).

---

## 5. Part C — Upward Frequency Jump `XOR 3.0 → 3.75` (Exact Published Protocol)

Exact published protocol from `experiments/final_verification.py`: `B = 24`, `450` pre-jump steps (`seed = 42`) at $\omega_1 = 3.0$, followed by `450` post-jump steps (`seed = 100`) at $\omega_2 = 3.75$.

| Model | Pre-jump | Unadapted | Group A (correct teacher) | `d_hl` / `d_own` (A, $\lambda_2$) | `Im(M_out)` / ang err (A) | Group B1 (random teacher) | Group C (nearest snap) | Group C2 (same-parity snap) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `discrete_100` | 18/24 | 0/24 (0.405) | **12/24 (0.907)** | 0.0021 / 0.0007 | `+0.0637` / 45.7° | 0/24 (d=0.0105) | 0/24 (0.534) | 22/24 (0.991) |
| `discrete_100_minus_end` | 23/24 | 0/24 (0.540) | **24/24 (1.000)** | 0.0022 / 0.0008 | `+0.0395` / 17.9° | 0/24 (d=0.0160) | 0/24 (0.613) | 24/24 (1.000) |
| `discrete_400` | 23/24 | 0/24 (0.456) | **24/24 (1.000)** | 0.0010 / 0.0009 | `+0.0257` / 23.4° | 0/24 (d=0.0134) | 0/24 (0.574) | 24/24 (1.000) |
| `continuum` | 22/24 | 0/24 (0.504) | **24/24 (1.000)** | 0.0005 / 0.0005 | `+0.0354` / 18.7° | 0/24 (d=0.0116) | 0/24 (0.584) | 24/24 (1.000) |
| `continuum_plus_end100` | 19/24 | 0/24 (0.378) | **11/24 (0.885)** | 0.0005 / 0.0005 | `+0.0823` / 44.9° | 0/24 (d=0.0084) | 0/24 (0.529) | 24/24 (1.000) |

**Result:**
- `discrete_100` reproduces published Table III bit-for-bit (`A = 12/24`, `0.907`; `C2 = 22/24`, `0.991`).
- The same causal crossover holds at $\omega_2 = 3.75$: removing the boundary term raises Group A from `12/24` to **`24/24`** (identical aggregate count to `discrete_400` and `continuum`, all `24/24`), while injecting it into `continuum` lowers Group A from `24/24` to **`11/24`** (`10/24` inertial-only; `23/24` dissipative-only).
- Because the spurious inertial shift scales linearly with frequency ($\Delta\mathrm{Im}(M_{ii}) \propto \omega$), the degradation at $\omega_2 = 3.75$ is even sharper than at $\omega = 3.0$: mean worst angular error increases from `18.7°` (`continuum`) to `45.7°` (`discrete_100`) and `44.9°` (`continuum_plus_end100`).
- Group B1 (random teacher) remains at `0/24` across all 5 models while quantizing to `0.008–0.016 λ₂`, preserving the separation between geometric self-organization and supervised task selection.

---

## 6. Part B — Downward Frequency Jump `XOR 3.0 → 2.25` and Forensic Resolution of `1/24` vs. `3/24`

### Exact Published Protocol (`450` pre-jump `seed = 42` + `450` post-jump `seed = 100`, `B = 24`)

| Model | Pre-jump | Unadapted | Group A (correct teacher) | `d_hl` / `d_own` (A, $\lambda_2$) | `Im(M_out)` / ang err (A) | Group B1 (random teacher) | Group C (nearest snap) | Group C2 (same-parity snap) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `discrete_100` | 18/24 | 0/24 (0.490) | **3/24 (0.676)** | 0.0083 / 0.0071 | `+0.1073` / 66.8° | 0/24 (d=0.0235) | 0/24 (0.596) | 5/24 (0.783) |
| `discrete_100_minus_end` | 23/24 | 0/24 (0.511) | **5/24 (0.730)** | 0.0070 / 0.0058 | `+0.0873` / 58.2° | 0/24 (d=0.0224) | 2/24 (0.647) | 11/24 (0.891) |
| `discrete_400` | 23/24 | 0/24 (0.495) | **5/24 (0.688)** | 0.0063 / 0.0053 | `+0.0980` / 61.7° | 0/24 (d=0.0216) | 0/24 (0.601) | 12/24 (0.883) |
| `continuum` | 22/24 | 0/24 (0.520) | **10/24 (0.817)** | 0.0064 / 0.0054 | `+0.0867` / 54.0° | 0/24 (d=0.0200) | 2/24 (0.646) | 10/24 (0.884) |
| `continuum_plus_end100` | 19/24 | 0/24 (0.526) | **3/24 (0.619)** | 0.0064 / 0.0055 | `+0.0948` / 67.5° | 0/24 (d=0.0204) | 0/24 (0.573) | 8/24 (0.818) |

### Forensic Resolution of the Earlier `1/24` vs. Published `3/24` Discrepancy
Verified directly in the same script (`adhoc_1_vs_3_check`):
- **Published protocol** (`experiments/final_verification.py`: `450` pre-jump steps with `seed = 42`, then `450` post-jump steps with `seed = 100`): reproduces **`3/24` (`0.6764`)** bit-for-bit (`Group C2 = 5/24`, `0.7832`).
- **Earlier ad-hoc check** (`500` pre-jump steps with `seed = 42`, then `450` post-jump steps reusing `seed = 42`): yields **`1/24` (`0.6582`)**.

There was no bug in the published code or in the equal-duration protocol; the `1/24` vs. `3/24` difference came solely from mismatched pre-jump length (`500` vs. `450`) and post-jump RNG seed (`42` vs. `100`).

---

## 7. Physical Synthesis: Demonstrated Mechanisms vs. Open Questions & Negative Results

### A. Mechanisms Demonstrated Causally
1. **The $O(1/N)$ half-segment boundary term accounts for the aggregate discrete–continuum performance gap in XOR from scratch (`ω = 3.0`) and upward jump (`3.0 → 3.75`).**
   - Removing it from `discrete_100` raises XOR from `91/120` to `116/120` ($p = 4.17 \times 10^{-7}$) and upward jump from `12/24` to `24/24`, reaching `95.0%` individual concordance (`114/120`, 3 vs. 3 discordant) with `continuum` (`116/120`, `24/24`).
   - Re-injecting it into `continuum` lowers XOR from `116/120` to `90/120` ($p = 6.16 \times 10^{-6}$) and upward jump from `24/24` to `11/24`, reproducing the aggregate degradation of `discrete_100` (`91/120`, `12/24`) with balanced directional flips (`14` vs. `13`) while preserving `22.5%` individual-network discordance (`27/120`) from residual $O(1/N^2)$ interior differences.
   - Refining the grid ($N = 100 \to 400$) scales the boundary term down by $4\times$, recovering `115/120` (`92.5%` individual concordance with `continuum`, 4 vs. 5 discordant) and `24/24`.
2. **Specifically the inertial (reactive) part of the boundary term — not its dissipative air-drag part — drives the degradation.**
   - Part D isolates both pieces directly: inertial-only reproduces the collapse (`18/24` XOR, `10/24` upward jump), whereas dissipative-only leaves both essentially intact (`23/24` XOR, `23/24` upward jump).
3. **Most `v1.1.0` discrete failures were evaluation-time phase-margin losses, not learning failures.**
   - Cross-evaluating the `91/120` `discrete_100` networks on `continuum` immediately lifts them to **`117/120` (`97.5%`)** (and `continuum_plus_end100` lifts from `90/120` to **`117/120`**). The inertial term adds `+0.027 rad/s` of spurious detuning to the 17-link output oscillator (`Im(M_out): +0.0497 → +0.0765 rad/s`), increasing median worst-pattern phase error by `+15°` (`19.6° → 34.2°`) and pushing ~26/120 otherwise-valid parity configurations past the `45°` cutoff.

### B. Negative Results, Residual Anomalies, and Hypotheses Not Yet Demonstrated
1. **Downward frequency jump `3.0 → 2.25` remains largely unsolved even in the exact continuum model (`10/24` perfect, 14/24 fail).**
   - Even ideal parity-preserving snapping (`Group C2`) reaches only `10/24` in `continuum` (`11/24` in `discrete_100_minus_end`, `12/24` in `discrete_400`).
   - *Hypothesis (consistent with diagnostics, not yet causally isolated):* At lower frequency $\omega_2 = 2.25$, the **intrinsic** damping-induced self-detuning of the continuum string grows (`Im(M_out) = +0.0867 rad/s`, `worst_ang_err = 54.0°` even with zero boundary artifact) while the longer wavelength ($\lambda_2 \approx 48.9$ vs. $\lambda_1 \approx 36.7$) increases phase-shift loading and reduces available low-order harmonics in $[12, 180]$.
2. **Unexplained `10/24` (`continuum`) vs. `5/24` (`discrete_100_minus_end` and `discrete_400`) gap on `3.0 → 2.25` Group A.**
   - Because `discrete_100_minus_end` and `discrete_400` both score `5/24` while `continuum` scores `10/24` on a single `B = 24` batch, the boundary term alone does **not** explain the full `3/24 → 10/24` shift at $\omega_2 = 2.25$. With `worst_ang_err ≈ 54°–62°` straddling the `45°` threshold, small trajectory or $O(1/N^2)$ differences can flip multiple networks; multi-seed testing would be needed before attributing `10/24` vs. `5/24` to anything beyond single-seed variance.
3. **Unchanged physical-realization limitations.**
   - Eliminating spatial discretization does **not** alter the previously documented limits of the model: small-amplitude linear-response validity (`A = 0.1` vs. failure at `A ≥ 0.5` in 2D nonlinear strings), equal-duration counterfactual duplication, non-equivalence to exact Equilibrium Propagation, and unresolved live free-endpoint probing.
