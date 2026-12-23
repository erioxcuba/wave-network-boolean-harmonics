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
- **Zero-teacher equal-duration contrast leak** across all 5 models: exact **`0.00e+00`**.
- **Environment:** Python `3.12.4`, NumPy `2.0.0rc2`, `Windows-11-10.0.26300-SP0`; total wall time `1279.0 s`.

---

## 2. Part A — 5-Model Symmetric Crossover Across All 5 Published Seeds (120 Networks/Model)

All 5 models were run with identical paired initial lengths $L_0$, identical RNG streams across the 5 published seeds (`10, 20, 30, 42, 99`; `B = 24` per seed → `120` networks/model), `500` training steps, equal-duration counterfactual contrast, fixed thickness `0.020`, and strict `16`-start evaluation (`seed = 99`, output phase within `45°` of target across all 4 XOR patterns). No model was tuned separately.

### Aggregate Results (120 Paired Networks per Model)

| Model | Perfect XOR | Per-seed (`10,20,30,42,99`) | Mean acc (±seed std) | `d_hl` (to $m\lambda/2$) | `d_own` (to own min of $V$) | Eval on `d100` | Eval on `cont` | `Im(M_out)` (rad/s) | Mean worst ang err |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `discrete_100` | **91/120 (75.8%)** | 19, 19, 15, 18, 20 | 0.9617 ± 0.0087 | 0.00189λ | 0.00067λ | 91/120 | **117/120** | `+0.0765` | 36.27° |
| `discrete_100_minus_end` | **116/120 (96.7%)** | 23, 24, 23, 23, 23 | 0.9889 ± 0.0068 | 0.00256λ | 0.00135λ | 89/120 | **116/120** | `+0.0494` | 22.02° |
| `discrete_400` | **115/120 (95.8%)** | 24, 22, 24, 23, 22 | 0.9941 ± 0.0084 | 0.00161λ | 0.00114λ | 96/120 | **118/120** | `+0.0575` | 24.07° |
| `continuum` | **116/120 (96.7%)** | 23, 23, 24, 22, 24 | 0.9954 ± 0.0042 | 0.00212λ | 0.00166λ | 87/120 | **116/120** | `+0.0497` | 20.96° |
| `continuum_plus_end100` | **90/120 (75.0%)** | 19, 18, 16, 20, 17 | 0.9664 ± 0.0103 | 0.00128λ | 0.00082λ | 82/120 | **117/120** | `+0.0776` | 36.59° |

Additional diagnostics (5-seed averages):
- `Re(M_out)` stays virtually unchanged across all 5 models (`-1.4574` to `-1.4651 s⁻¹`).
- Median worst-pattern output phase error jumps by **+15°** whenever the boundary term is present: `19.60°` (`continuum`) and `19.09°` (`discrete_100_minus_end`) vs. `34.18°` (`discrete_100`) and `35.48°` (`continuum_plus_end100`), pressing directly against the `45°` classification threshold.
- Mean teacher intervention rate drops from `0.4066` (`discrete_100`) and `0.4038` (`continuum_plus_end100`) to `0.3358` (`discrete_100_minus_end`) and `0.3357` (`continuum`).
- Measuring against each model's own minima (`d_own`) confirms Claude's metric observation: on `discrete_100`, `d_hl = 0.00189λ` vs. `d_own = 0.00067λ` (`0.00122λ` shift of discrete minima below $m\lambda/2$), whereas on `continuum`, `d_hl = 0.00212λ` vs. `d_own = 0.00166λ`.

### Exact Paired McNemar Tests (120 Identical Initial Networks)

| Comparison (A vs. B) | Both pass | Only A | Only B | Neither | Exact two-sided $p$ |
|---|---:|---:|---:|---:|---:|
| `discrete_100` vs. `continuum` | 88 | 3 | 28 | 1 | **$4.65 \times 10^{-6}$** |
| `discrete_100` vs. `discrete_100_minus_end` | 90 | 1 | 26 | 3 | **$4.17 \times 10^{-7}$** |
| `continuum` vs. `continuum_plus_end100` | 86 | 30 | 4 | 0 | **$6.16 \times 10^{-6}$** |
| `discrete_100` vs. `continuum_plus_end100` | 77 | 14 | 13 | 16 | **$1.000$** |
| `discrete_100_minus_end` vs. `continuum` | 113 | 3 | 3 | 1 | **$1.000$** |
| `discrete_400` vs. `continuum` | 111 | 4 | 5 | 0 | **$1.000$** |

**Key crossover finding:**
- **Removal control:** Subtracting ONLY the $O(1/N)$ boundary term from `discrete_100` raises performance from `91/120` to `116/120` ($p = 4.17 \times 10^{-7}$), matching `continuum` (`116/120`, paired $p = 1.000$).
- **Reverse injection control:** Adding ONLY that same term to `continuum` collapses performance from `116/120` to `90/120` ($p = 6.16 \times 10^{-6}$), matching `discrete_100` (`91/120`, paired $p = 1.000$).
- **Grid convergence:** Raising $N = 100 \to 400$ cuts the boundary term by $4\times$ and recovers `115/120` (paired $p = 1.000$ vs. `continuum`).
- **Cross-evaluation insight:** Every single model — including `discrete_100` (`91/120`) and `continuum_plus_end100` (`90/120`) — scores **`116–118/120` (`96.7–98.3%`)** when its final learned lengths $L$ are evaluated on `continuum`. Conversely, every model drops to **`82–96/120`** when evaluated on `discrete_100`. Thus, roughly **26 of the 29 failures** in the published `v1.1.0` discrete model (`91/120`) were **not** failures to learn valid XOR harmonic parities; they were evaluation-time phase-margin failures induced by the spurious output detuning.

---

## 3. Part D — Inertial vs. Dissipative Decomposition of the Boundary Term

Per CG's note that $\Delta s_{\text{end}} = -\frac{1}{2}\rho\omega^2\Delta x + \frac{i}{2}\rho\omega\gamma_{\mathrm{air}}\Delta x$ contains both inertial and dissipative terms, we injected each component **separately** into `ContinuumIsoNet` (`seed = 42`, `B = 24`) for both XOR from scratch (`500` steps) and the upward frequency jump `3.0 → 3.75` (`450/450` steps):

| Model (`seed = 42`, `B = 24`) | XOR from scratch | XOR mean acc | Jump `3.0 → 3.75` Group A | Jump Group A mean acc | Jump Group C2 |
|---|---:|---:|---:|---:|---:|
| `continuum` (reference, neither term) | 22/24 | 0.9922 | 24/24 | 1.000 | 24/24 |
| `continuum_plus_dissipative_only` ($+\frac{i}{2}\rho\omega\gamma_{\mathrm{air}}\Delta x$) | **23/24** | **0.9896** | **23/24** | **0.999** | 24/24 |
| `continuum_plus_inertial_only` ($-\frac{1}{2}\rho\omega^2\Delta x$) | **18/24** | **0.9512** | **10/24** | **0.880** | 23/24 |
| `continuum_plus_end100` (both terms) | 20/24 | 0.9746 | 11/24 | 0.885 | 24/24 |
| `discrete_100` (original) | 18/24 | 0.9518 | 12/24 | 0.907 | 22/24 |

**Result:** Injecting **only the inertial component** reproduces the entire degradation on both XOR from scratch (`18/24`, `0.9512`) and the upward jump (`10/24`, `0.880`). Injecting **only the dissipative component** causes virtually zero degradation (`23/24` on both tasks, `0.999` on upward jump).

---

## 4. Part C — Upward Frequency Jump `XOR 3.0 → 3.75` (Exact Published Protocol)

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
- The same causal crossover holds cleanly at $\omega_2 = 3.75$: removing the boundary term raises Group A from `12/24` to **`24/24`** (matching `discrete_400` and `continuum`, both `24/24`), while injecting it into `continuum` collapses Group A from `24/24` to **`11/24`** (`10/24` inertial-only; `23/24` dissipative-only).
- Note that `Im(M_out)` scales linearly with $\omega$ for the spurious half-segment term ($\Delta\mathrm{Im}(M_{ii}) \propto \omega$), which explains why the upward-jump degradation (`12/24 → 24/24`) is even sharper than at $\omega = 3.0$: mean worst angular error jumps from `18.7°` (`continuum`) to `45.7°` (`discrete_100`) and `44.9°` (`continuum_plus_end100`).
- Group B1 (random teacher) still achieves `0/24` across all 5 models while quantizing to `0.008–0.016 λ₂`, preserving the separation between geometric self-organization and supervised selection.

---

## 5. Part B — Downward Frequency Jump `XOR 3.0 → 2.25` and Forensic Resolution of `1/24` vs. `3/24`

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

## 6. Physical Synthesis: Demonstrated Mechanisms vs. Open Questions & Negative Results

### A. Mechanisms Demonstrated Causally
1. **The $O(1/N)$ half-segment boundary term is necessary and sufficient for the discrete–continuum gap in XOR from scratch (`ω = 3.0`) and upward jump (`3.0 → 3.75`).**
   - Removing it from `discrete_100` recovers `116/120` (XOR) and `24/24` (upward jump), statistically indistinguishable from `continuum` (`p = 1.000`).
   - Re-injecting it into `continuum` reproduces the full collapse to `90/120` (XOR, `p = 6.16e-6`) and `11/24` (upward jump), statistically indistinguishable from `discrete_100` (`p = 1.000`).
   - Refining the grid ($N = 100 \to 400$) scales the term down by $4\times$ and recovers `115/120` (`p = 1.000` vs. `continuum`) and `24/24`.
2. **Specifically the inertial (reactive) part of the boundary term — not its dissipative air-drag part — causes the degradation.**
   - Part D isolates both pieces directly: inertial-only reproduces the collapse (`18/24` XOR, `10/24` upward jump), whereas dissipative-only leaves both intact (`23/24` XOR, `23/24` upward jump).
3. **Most `v1.1.0` discrete failures were evaluation-time phase-margin losses, not learning failures.**
   - Cross-evaluating the `91/120` `discrete_100` networks on `continuum` immediately lifts them to **`117/120` (`97.5%`)** (and `continuum_plus_end100` lifts from `90/120` to **`117/120`**). The inertial term adds `+0.027 rad/s` of spurious detuning to the 17-link output oscillator (`Im(M_out): +0.0497 → +0.0765 rad/s`), increasing median worst-pattern phase error by `+15°` (`19.6° → 34.2°`) and pushing ~26/120 otherwise-valid parity configurations past the `45°` cutoff.

### B. Negative Results, Residual Anomalies, and Hypotheses Not Yet Demonstrated
1. **Downward frequency jump `3.0 → 2.25` remains largely unsolved even in the exact continuum model (`10/24` perfect, 14/24 fail).**
   - Even ideal parity-preserving snapping (`Group C2`) reaches only `10/24` in `continuum` (`11/24` in `discrete_100_minus_end`, `12/24` in `discrete_400`).
   - *Hypothesis (consistent with diagnostics, not yet causally isolated):* At lower frequency $\omega_2 = 2.25$, the **intrinsic** damping-induced self-detuning of the continuum string grows (`Im(M_out) = +0.0867 rad/s`, `worst_ang_err = 54.0°` even with zero boundary artifact) while the longer wavelength ($\lambda_2 \approx 48.9$ vs. $\lambda_1 \approx 36.7$) increases total phase-shift loading and reduces available low-order harmonics in $[12, 180]$.
2. **Unexplained `10/24` (`continuum`) vs. `5/24` (`discrete_100_minus_end` and `discrete_400`) gap on `3.0 → 2.25` Group A.**
   - Because `discrete_100_minus_end` and `discrete_400` both score `5/24` while `continuum` scores `10/24` on a single `B = 24` batch, the boundary term alone does **not** explain the full `3/24 → 10/24` upward shift at $\omega_2 = 2.25$. With `worst_ang_err ≈ 54°–62°` straddling the `45°` threshold, small trajectory or $O(1/N^2)$ differences can flip multiple networks; testing across 5 seeds would be required before attributing `10/24` vs. `5/24` to anything beyond single-seed variance.
3. **Unchanged physical-realization limitations.**
   - Eliminating spatial discretization does **not** alter the previously documented limits of the model: small-amplitude linear-response validity (`A = 0.1` vs. failure at `A ≥ 0.5` in 2D nonlinear strings), equal-duration counterfactual duplication, non-equivalence to exact Equilibrium Propagation, and unresolved live free-endpoint probing.
