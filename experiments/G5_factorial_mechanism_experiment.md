# Task G5 — Experimental Dissection of the Logarithmic Contrastive Rule (`2×2×2×2` Factorial & Scale Control)

**Branch:** `experiment/g5-factorial-mechanism`  
**Script:** `experiments/g5_factorial_mechanism_experiment.py`  
**Numerical data (individual & aggregate):** `experiments/g5_factorial_results.json`  
**Intermediate physical states (steps `0, 50, 100, 200, 500` for `ln V` and `V`):** `experiments/g5_intermediate_states.npz`  
**Figures:** `experiments/g5_figures/` (`fig1`–`fig3`)  
**Scope boundary:** Validated continuum model (`ContinuumIsoNet`); no files in `isonet/`, `manuscript/`, or `main` were modified; no auxiliary heuristics were added to rescue failing variants; branch not merged into `main`.

---

## 1. Algebraic & Dimensional Audit of CG's 4-Switch Family (Phase A)

Starting from $V(L; a, b) = P(L)\,S\,(1 + r(L)\,c)$ with $p = P'/P$, $d = 1 + rc$, $w = r'c$, and $C[F] = \langle F_{\text{taught}} - F_{\text{alone}}\rangle_{\text{examples}}$, the update signal matching the sign convention of `isonet/train.py` ($L^{(t+1)} = \mathrm{clip}(L^{(t)} + 1.5\tanh(10 g), 14, 178)$) requires a **leading minus sign**:

$$g(a, b, f, e) = -P(L)^e \cdot C\!\Big[ S^b \, d^{1-f} \, \big(a \cdot p + w / d\big) \Big]$$

### Phase A Verification Checks (Zero Training)
1. **Exact reproduction of published rules on step-0 states (`B = 24, seed = 42`):**
   - `(a=1, b=1, f=0, e=1)` vs. `isonet` `V` contrast (`-C[dV/dL]`): max abs diff **`4.16 × 10⁻¹⁷`**.
   - `(a=1, b=0, f=1, e=0)` vs. `isonet` `ln V` contrast (`-C[d(ln V)/dL]`): max abs diff **`5.13 × 10⁻¹⁶`**.
   - `(a=0, b=0, f=0, e=0)` reproduces linear correlation contrast `-r' C[c]`.
2. **Exact algebraic redundancies (16 → 14 distinct conditions):** When $b = 0$ and $f = 1$, $S^0 d^0 = 1$, so $a\cdot p(L)$ depends only on $L$ and cancels identically in $C[\cdot]$:
   - `(1,0,1,0)` vs. `(0,0,1,0)`: max abs diff **`0.0`**.
   - `(1,0,1,1)` vs. `(0,0,1,1)`: max abs diff **`0.0`**.
3. **Dimensional / scale audit:** Variants with `e = 0` carry units `1/length`, while `e = 1` multiplies by $P(L)$ (units `energy/length`, scaling with $A^2 = 0.01$ so step-0 median `|g|` is `5.3×` to `20.6×` smaller than `ln V`). This confirms why Phase C constant-gain calibration is indispensable before interpreting `e = 1` vs. `e = 0`.
4. **Independent 8th-order finite-difference check** of `p = P'/P` and `r'` against `ContinuumIsoNet`'s 6,000-point lookup table over `[18, 170]`: median relative error `2.50 × 10⁻⁵` (`p`) and `1.39 × 10⁻⁵` (`r'`).
5. **Inactive-teacher branch equality:** pre-run zero-teacher state difference **`0.0`** (`exact_equal = True`) and `max |g| = 0.0` across all 14 conditions; also verified bit-for-bit (`0.0`) on every quiet example during all 27 training runs (`Phase B + C`), with zero non-finite values.
6. **Analytical stability at damped harmonics $L_m^* = m\lambda_d/2$** under symmetric correlation fluctuations ($c_{\text{ta}} = \pm 0.7, c_{\text{al}} = 0$) with amplitude boost ($S_{\text{ta}} = 1.5, S_{\text{al}} = 1.0$) partitions the 14 conditions into **three exact classes**:
   - **4 Attractors (`f = 1`, `NOT(a = 1 ∧ b = 1)`):** `(1,0,1,0)`, `(1,0,1,1)`, `(0,1,1,0)`, `(0,1,1,1)`.
   - **4 Repellers (`a = 1 ∧ b = 1`):** `(1,1,0,1)`, `(1,1,0,0)`, `(1,1,1,0)`, `(1,1,1,1)`.
   - **6 Neutrals (`f = 0`, `NOT(a = 1 ∧ b = 1)`):** `(0,0,0,0)`, `(0,0,0,1)`, `(1,0,0,0)`, `(1,0,0,1)`, `(0,1,0,0)`, `(0,1,0,1)`.
7. **Pre-registered Phase C calibration rule (defined strictly from step 0 before running training):**
   Constant scalar $\gamma_c = \mathrm{median}(|g_{\ln V}|_{\text{step }0,\text{active}}) / \mathrm{median}(|g_c|_{\text{step }0,\text{active}})$ applied as $g \leftarrow \gamma_c g$ with zero adaptive normalization during training.

---

## 2. Complete Phase B (Uncalibrated) and Phase C (Step-0 Calibrated) Results

`ContinuumIsoNet`, `B = 24` paired networks, `seed = 42`, `H = 16`, `500` steps, $\beta = 2.0$, gate `35°`, fixed thickness `0.020`, equal-duration branches, strict `16`-start evaluation (`seed = 99`, `45°`).

| Condition `(a,b,f,e)` | Formula | Phase B: Perfect / Acc / Med. ang err | Phase B: `d_r` / `<0.01λ` / Cum. par. flips | Pre-reg. $\gamma_c$ | Phase C: Perfect / Acc / Med. ang err | Phase C: `d_r` / `<0.01λ` / Cum. par. flips |
|---|---|---:|---:|---:|---:|---:|
| **`a1_b0_f1_e0`** *(ref `ln V`)* | `-C[w/d]` | **22/24** / 0.9922 / 18.7° | `0.00092λ` / 98.7% / 0.77 | `1.00×` | **22/24** / 0.9922 / 18.7° | `0.00092λ` / 98.7% / 0.77 |
| **`a0_b1_f1_e0`** | `-C[S w/d]` | **24/24** / 1.0000 / 18.6° | `0.00043λ` / 99.3% / 0.73 | `0.62×` | **22/24** / 0.9805 / 16.5° | `0.00094λ` / 98.8% / 0.68 |
| **`a1_b0_f1_e1`** | `P · g_lnV` | `1/24` / 0.6543 / 59.4° | `0.05230λ` / 66.9% / 0.40 | `9.12×` | **20/24** / 0.9688 / 31.8° | `0.00570λ` / 91.0% / 0.85 |
| **`a0_b1_f1_e1`** | `-P C[S w/d]` | `7/24` / 0.8503 / 46.0° | `0.03324λ` / 79.6% / 0.49 | `5.90×` | **19/24** / 0.9629 / 31.3° | `0.00349λ` / 92.7% / 0.75 |
| `a1_b0_f0_e0` | `-(R'/P) C[c]` | `9/24` / 0.8281 / 44.4° | `0.02083λ` / 82.4% / 3.33 | `0.86×` | **14/24** / 0.8952 / 42.9° | `0.01933λ` / 83.2% / 3.00 |
| `a0_b0_f0_e1` | `-P r' C[c]` | `0/24` / 0.4961 / 77.8° | `0.10827λ` / 18.1% / 0.54 | `20.63×` | **14/24** / 0.8555 / 39.5° | `0.01520λ` / 82.2% / 2.72 |
| `a0_b1_f0_e0` | `-r' C[Sc]` | `5/24` / 0.7168 / 47.2° | `0.01573λ` / 75.6% / 2.25 | `1.55×` | **12/24** / 0.8125 / 45.2° | `0.01061λ` / 80.0% / 2.07 |
| `a0_b1_f0_e1` | `-P r' C[Sc]` | `0/24` / 0.5228 / 73.5° | `0.09001λ` / 29.3% / 0.82 | `13.35×` | **11/24** / 0.8216 / 46.0° | `0.01281λ` / 83.6% / 2.44 |
| `a0_b0_f0_e0` | `-r' C[c]` | `8/24` / 0.7435 / 48.7° | `0.02138λ` / 65.0% / 1.87 | `2.43×` | **10/24** / 0.8249 / 47.5° | `0.01137λ` / 77.8% / 2.05 |
| `a1_b0_f0_e1` | `-R' C[c]` | `0/24` / 0.6543 / 52.4° | `0.10223λ` / 38.0% / 0.64 | `8.12×` | `4/24` / 0.7057 / 55.9° | `0.05120λ` / 65.1% / 3.14 |
| `a1_b1_f1_e0` | `-C[S(p+w/d)]` | `11/24` / 0.8249 / 44.5° | `0.02222λ` / 85.4% / 3.01 | `0.60×` | `4/24` / 0.6549 / 52.1° | `0.03093λ` / 79.7% / 2.88 |
| `a1_b1_f1_e1` | `-P C[S(p+w/d)]` | `0/24` / 0.2148 / 89.3° | `0.09213λ` / 42.4% / 1.06 | `5.70×` | `1/24` / 0.3835 / 71.1° | `0.04869λ` / 66.5% / 2.94 |
| `a1_b1_f0_e0` | `-C[dV/dL] / P` | **`0/24`** / 0.1810 / 82.2° | `0.07440λ` / 49.3% / 12.16 | `0.56×` | **`0/24`** / 0.1191 / 81.1° | `0.07686λ` / 47.0% / 8.15 |
| **`a1_b1_f0_e1`** *(ref `V`)* | `-C[dV/dL]` | **`0/24`** / 0.1126 / 86.9° | `0.12099λ` / 28.8% / 1.34 | `5.32×` | **`0/24`** / 0.0599 / 95.8° | `0.11281λ` / 34.1% / 7.15 |

*(Even/odd parity balance stays near `51–54%` even across all working rules; fraction of links changing parity vs. $L_0$ is `19–22%` for the top 4 rules vs. `35–45%` churn in the failing `a=1, b=1` rules.)*

![Fig. 1](g5_figures/fig1_factorial_phaseB_vs_phaseC.png)

---

## 3. Mechanism Diagnostics Across Steps `0, 50, 100, 200, 500`

Direct decomposition of the active updates (`F_tot = mean(-g · sign(L − L*))`, split into `F_geom` from `a·p` and `F_corr` from `w/d`, where positive = restoring toward nearest damped harmonic and negative = repulsive away from harmonics):

| Condition | Step | Mean $\Delta S$ (`>0 %`) | Mean $\Delta c$ (`|Δc|`) | `|g_geom|/|g_corr|` | Restoring % | `F_tot` | `F_geom` | `F_corr` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`ln V` `(1,0,1,0)`** | `0` | `+0.103` (68%) | `-0.002` (0.448) | `0.00` | 45.7% | `+3.75e-4` | `0.00` | `+3.75e-4` |
| | `50` | `+0.137` (75%) | `-0.004` (0.294) | `0.00` | **73.3%** | **`+4.44e-3`** | `0.00` | `+4.44e-3` |
| | `100` | `+0.146` (78%) | `-0.012` (0.222) | `0.00` | **71.4%** | **`+2.38e-3`** | `0.00` | `+2.38e-3` |
| | `500` | `+0.152` (80%) | `-0.006` (0.196) | `0.00` | 40.4%* | `+6.30e-4` | `0.00` | `+6.30e-4` |
| **`V` `(1,1,0,1)`** | `0` | `+0.103` (68%) | `-0.002` (0.448) | `2.71` | **37.4%** | **`-4.79e-3`** | **`-4.58e-3`** | `-2.10e-4` |
| | `50` | `+0.106` (72%) | `+0.006` (0.373) | `1.05` | 51.0% | **`-8.02e-5`** | **`-3.97e-4`** | `+3.17e-4` |
| | `100` | `+0.107` (75%) | `-0.003` (0.381) | `0.90` | 52.7% | **`-7.16e-5`** | **`-5.92e-4`** | `+5.21e-4` |
| | `500` | `+0.121` (81%) | `+0.007` (0.380) | `1.09` | 51.2% | **`-4.10e-4`** | **`-1.29e-3`** | `+8.84e-4` |
| **`-C[dV/dL]/P` `(1,1,0,0)`** | `0` | `+0.103` (68%) | `-0.002` (0.448) | `1.53` | **37.4%** | **`-2.77e-2`** | **`-2.59e-2`** | `-1.75e-3` |
| | `100` | `+0.100` (78%) | `+0.001` (0.351) | `0.99` | 47.7% | **`-9.83e-4`** | **`-6.02e-3`** | `+5.04e-3` |
| | `500` | `+0.110` (79%) | `+0.001` (0.328) | `1.02` | 45.0% | **`-5.40e-3`** | **`-1.08e-2`** | `+5.43e-3` |
| **`-C[S(p+w/d)]` `(1,1,1,0)`** | `0` | `+0.103` (68%) | `-0.002` (0.448) | `0.39` | **36.3%** | **`-1.83e-2`** | **`-2.21e-2`** | `+3.77e-3` |
| | `50` | `+0.139` (81%) | `+0.009` (0.304) | `0.52` | 56.6% | `+3.76e-3` | **`-2.13e-2`** | `+2.51e-2` |
| | `500` | `+0.152` (82%) | `+0.001` (0.217) | `0.79` | 43.9% | **`-2.68e-3`** | **`-3.17e-2`** | `+2.90e-2` |
| **`-C[Sw/d]` `(0,1,1,0)`** | `50` | `+0.146` (77%) | `-0.011` (0.253) | `0.00` | **69.6%** | **`+6.68e-3`** | `0.00` | `+6.68e-3` |
| **`-r' C[c]` `(0,0,0,0)`** | `50` | `+0.138` (74%) | `-0.002` (0.363) | `0.00` | 58.0% | `+1.06e-3` | `0.00` | `+1.06e-3` |

*\*At steps `200–500` in `ln V`, >94% of strings are already converged to `|ε| < 0.005λ`, so `rest%` reflects tiny sign jitter of the few remaining active links while mean `F_tot` remains strictly positive (`+6.3e-4`).*

![Fig. 2](g5_figures/fig2_time_evolution_phaseB.png)
![Fig. 3](g5_figures/fig3_mechanism_diagnostics.png)

---

## 4. Causal Synthesis: What Actually Explains `ln V` vs. `V`?

The 14-condition factorial + Phase C scale control cleanly isolates every factor and **rules out two overly simple explanations**:

1. **Why `V` fails (`0/24`, both uncalibrated and `×5.32` scale-calibrated, and `0/24` when divided by `P`):**
   - The teacher systematically boosts endpoint intensity (`ΔS = +0.10` to `+0.15`, positive on `68–82%` of active examples).
   - Whenever **both** `a = 1` ($p = P'/P$) **and** `b = 1` ($S$) are active simultaneously (`a · b = 1`), the resulting term $-p\,\Delta S$ generates a **persistently repulsive force `F_geom < 0` away from harmonics at every step `0..500`**, overwhelming or competing with `F_corr > 0` and driving chaotic parity churn (`7–12` cumulative parity flips/string in `V` calibrated and `-C[dV/dL]/P`).
   - Crucially, **scale does NOT cause `V` to fail** (Phase C `V × 5.32` drops further to `0/24`, `5.99%` accuracy; `-C[dV/dL]/P` scores `0/24` in both phases).
2. **Factor B (removing `S` alone) is NOT independently required once `a · b` is broken:**
   - Keeping `S` (`b = 1`) while removing `p` (`a = 0`) in **`(0,1,1,0)` (`-C[S w/d]`)** achieves **`24/24` (`100.0%`, `d = 0.00043λ`)** in Phase B and **`22/24` (`98.05%`, `d = 0.00094λ`, `16.5°` median error)** in Phase C — matching `ln V` (`22/24`, `0.00092λ`).
   - Thus, the role of removing `S` in `ln V` is **not** that `S`-weighting harms correlation updates; it is that setting `b = 0` (with `f = 1`) **algebraically annihilates the `a · b` repulsive interaction** ($C[p] \equiv 0$).
3. **Factor C (`f = 1`, nonlinear normalization `1/(1 + rc)`) is the decisive amplifier from partial learning to sharp harmonic quantization and near-perfect XOR:**
   - Breaking `a · b` *without* `f = 1` (the linear-correlation family `f = 0`, Phase C) already lifts XOR from `0/24` to **`10–14/24` (`81–90%` accuracy, `d = 0.011–0.019λ`, `78–84%` within `0.01λ`)** — proving that first-order supervised correlation contrast alone supports substantial XOR learning!
   - Turning on `f = 1` (without `a · b`) lifts every corresponding variant from **`10–14/24` (`d ≈ 0.011–0.019λ`, `ang ≈ 40–47°`)** to **`19–22/24` (`96–99%`, `d ≈ 0.0009–0.0057λ`, `ang ≈ 16.5–31.8°`)**, cutting harmonic residual by `~12×` and cutting parity churn by `~3×` (`2.1–3.0` → `0.7–0.85` flips/string).
4. **Factor D (`e = 1`, multiplicative gain `P(L)`) was largely a step-scale confound in Phase B:**
   - Uncalibrated Phase B made `P · g_lnV` (`1/24`), `-P C[S w/d]` (`7/24`), and `-P r' C[c]` (`0/24`) look broken only because $P(L)$ shrinks median `|g|` by `6×–21×`.
   - Under pre-registered step-0 constant calibration (Phase C), those three jump to **`20/24` (`96.9%`)**, **`19/24` (`96.3%`)**, and **`14/24` (`85.6%`)** respectively. A real secondary penalty of spatially varying $P(L)$ remains (`20/24` vs. `22/24`, `d = 0.0057λ` vs. `0.0009λ`, `2.5%` tanh saturation near low-$m$ peaks), and `(1,0,0,1)` (`-R' C[c]`) remains weak (`4/24`, `d = 0.051λ`) because $R' = P' r + P r'$ spikes strongly near harmonics (`1.66%` saturation).

---

## 5. Recommendations for Follow-Up Controls (Not Selected Solely by Performance)

Based strictly on mechanistic roles (not highest accuracy), the most informative subset for next-stage confirmation is:
1. **Multi-seed confirmation (5 published seeds `10, 20, 30, 42, 99`, Phase C calibrated):**
   - `(1,0,1,0)` (`ln V`, baseline), `(0,1,1,0)` (`-C[Sw/d]`, tests whether `b = 0` is truly redundant once `a = 0`), `(1,0,1,1)` (`P·g_lnV`, isolates spatially varying `P(L)` gain), `(0,0,0,0)` (`-r' C[c]`, pure linear correlation baseline without `f = 1`), `(1,1,1,0)` (`-C[S(p+w/d)]`, tests tug-of-war between `f = 1` attraction and `a·b` repulsion), and `(1,1,0,1)` / `(1,1,0,0)` (`V` and `V/P`, negative controls).
2. **Randomized targets from untrained uniform lengths ($L_0 \sim U[36, 74]$):**
   - Compare `(1,0,1,0)` [`f=1`], `(0,1,1,0)` [`b=1, f=1`], `(0,0,0,0)` [`f=0`], `(1,1,1,0)` [`a=1, b=1, f=1`], and `(1,1,0,1)` [`V`]. Under random targets, `(0,0,0,0)` has zero first-moment bias and zero second-moment rectification — so contrasting `(0,0,0,0)` against `(1,0,1,0)` and `(0,1,1,0)` cleanly separates **first-moment supervised learning** (which already gave `10–14/24` in XOR!) from **second-moment nonlinear fluctuation rectification**!
3. **Direct first-moment vs. second-moment split of `ln V`:**
   - Replace exact $\mathcal{A} = \Delta c / [(1+rc_{\text{ta}})(1+rc_{\text{al}})]$ by its symmetric linearized version $\Delta c / (1 + r c_{\text{al}})^2$ (keeps the state-dependent gain $1/(1+rc_{\text{al}})^2$ near harmonics WITHOUT the second-order Jensen asymmetry!) vs. exact $\mathcal{A}$, testing both XOR from scratch and random targets.

**Scope limit:** All Phase B/C runs here are single-seed (`seed = 42, B = 24`) pilots at $\omega = 3.0$ in the linear continuum model; multi-seed and random-target controls remain pending joint decision.
