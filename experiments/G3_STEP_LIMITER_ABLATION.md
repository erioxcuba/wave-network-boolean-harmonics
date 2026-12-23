# Task G3 — Length-Update Function (`tanh` vs. Linear vs. Hard Clip) Ablation on the Continuum String Model

**Branch:** `experiment/g3-step-limiter-ablation`  
**Script:** `experiments/g3_step_limiter_ablation.py`  
**Raw & per-network data:** `experiments/g3_step_limiter_results.json`  
**Scope boundary:** No files in `isonet/`, `manuscript/`, or `main` were modified. Hyperparameters were not recalibrated across conditions; the sole purpose is to test whether spontaneous harmonic quantization survives removal or replacement of `tanh(10g)`.

---

## 1. Experimental Protocol

All 6 conditions ran on the validated analytical continuum backend (`ContinuumIsoNet`, `L_grid = linspace(12, 180, 6000)`, $\omega = 3.0$, $\lambda = 36.666871$, fixed thickness `0.020`, `motor = 0.5`) using identical paired initial lengths $L_0 \sim U[36, 74]$ (`B = 24`, `seed = 42`) and identical per-step RNG streams across `500` steps:
- **Teacher & contrast:** $\beta = 2.0$, intervention gate `> 35°`, `mistune = 0.05`, equal-duration counterfactual branches (`base`: `140 s`, `tol = 1e-4`; `alone` and `taught`: `55 s`, `tol = 0.0`).
- **Physical length bounds:** `[14.0, 178.0]` preserved in all 6 conditions.
- **Strict evaluation:** `16` random initial phase starts (`seed = 99`), `45°` threshold across all 4 XOR patterns.
- **Step functions** (identical linear slope `15.0` at $g = 0$):
  - `tanh`: $\Delta L = 1.5 \tanh(10g)$ (original)
  - `linear`: $\Delta L = 15g$ (no step limiter)
  - `hard_clip`: $\Delta L = \mathrm{clip}(15g, -1.5, +1.5)$
- **Continuous continuum harmonics:** exact damped extrema of $r(L) = \mathrm{Re}(R(L))/P(L)$ located to `< 1e-12` (`0.499770λ, 0.999540λ, 1.499310λ, 1.999080λ, 2.498850λ, 2.998620λ, ...`), matching CG's `extrema_diagnostic`.
- **Environment:** Python `3.12.4`, NumPy `2.0.0rc2`, `Windows-11-10.0.26300-SP0`; wall time `121.0 s` (6 parallel single-thread workers). Zero non-finite values (`NaN`/`Inf`) occurred in any condition.

---

## 2. Core Results: Accuracy and Harmonic Quantization (Items 1–3)

| Condition | Perfect XOR | Mean acc | `d_r` mean / median (to damped $r$-extrema) | `< 0.01λ` (to $r$-extrema) | `d_hl` mean (to $m\lambda/2$) | `< 0.01λ` (to $m\lambda/2$) | Mean teach rate |
|---|---:|---:|---:|---:|---:|---:|---:|
| `lnV` + `tanh` | **22/24** | 0.9922 | `0.00099λ` / `6.29e-7λ` | **98.7%** | `0.00166λ` | 98.8% | 0.3286 |
| `lnV` + `linear` | **24/24** | 1.0000 | `0.00158λ` / `6.29e-7λ` | **98.5%** | `0.00225λ` | 98.4% | 0.3318 |
| `lnV` + `hard_clip` | **23/24** | 0.9967 | `0.00113λ` / `6.29e-7λ` | **99.1%** | `0.00181λ` | 99.1% | 0.3228 |
| `V` + `tanh` | **0/24** | 0.1172 | `0.12122λ` / `0.15268λ` | **29.3%** | `0.12155λ` | 29.2% | 0.9063 |
| `V` + `linear` | **0/24** | 0.0990 | `0.12205λ` / `0.15056λ` | **28.7%** | `0.12237λ` | 28.5% | 0.9029 |
| `V` + `hard_clip` | **0/24** | 0.1048 | `0.12272λ` / `0.15267λ` | **29.1%** | `0.12304λ` | 29.0% | 0.9033 |

**Primary finding:**
- **Harmonic quantization survives intact when `tanh(10g)` is completely removed (`ΔL = 15g`) or replaced by a hard clamp (`clip(15g, -1.5, +1.5)`).** All three `ln V` conditions place **`98.5–99.1%`** of strings within `0.01λ` of the continuum damped $r(L)$ extrema, with an identical median residual of **`6.29 × 10⁻⁷ λ`** (set by the 6,000-point `L_grid` interpolation resolution).
- **All three `V` conditions fail identically (`0/24`, `9.9–11.7%` accuracy, `28.7–29.3%` within `0.01λ`, mean distance `0.121–0.123λ`),** confirming that the `V` vs. `ln V` dichotomy is not caused by `tanh` saturation.
- **No superiority claim among `ln V` step functions:** On a single seed (`B = 24`), `22/24` vs. `23/24` vs. `24/24` differs by 1–2 borderline networks, while `lnV__linear` shows a slightly larger mean `d_r` (`0.00158λ` vs. `0.00099λ`) due to a small tail of slower-settling strings after early large steps.

---

## 3. Signal & Step Magnitude Distributions and Limit-Hit Frequencies (Items 4–5)

Because solved networks have zero teacher intervention (`g = 0` identically), distributions are reported over **active network-steps** (steps where the teacher intervened on at least 1 of the 4 XOR patterns; all-step distributions are also archived in `g3_step_limiter_results.json`):

| Condition | Active updates | `|g|` p90 / p99 / max | `|15g|` p90 / p99 / p99.9 / max | `|ΔL|` post-limiter p99 / max | `|15g| ≥ 1.5` (act / all) | `|15g| ≥ 3.0` (act) | Hit `[14, 178]` (all steps) | Final pinned at `[14, 178]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `lnV__tanh` | 580,905 | `0.0073` / `0.0534` / `0.303` | `0.110` / `0.801` / `1.670` / `4.54` | `0.732` / `1.493` | `0.149%` / `0.111%` | `0.0033%` | **`0.000%`** | **`0.00%`** (`[18.33, 73.30]`) |
| `lnV__linear` | 591,045 | `0.0066` / `0.0506` / `0.424` | `0.099` / `0.759` / `1.687` / `6.37` | `0.759` / `6.365` | `0.145%` / `0.110%` | `0.0110%` | **`0.000%`** | **`0.00%`** (`[18.33, 73.30]`) |
| `lnV__hard_clip` | 576,030 | `0.0057` / `0.0507` / `0.328` | `0.085` / `0.760` / `1.664` / `4.92` | `0.760` / `1.500` | `0.144%` / `0.106%` | `0.0054%` | **`0.000%`** | **`0.00%`** (`[18.33, 73.30]`) |
| `V__tanh` | 779,935 | `0.0083` / `0.0266` / `0.225` | `0.125` / `0.399` / `0.834` / `3.37` | `0.390` / `1.467` | `0.007%` / `0.007%` | `0.0003%` | **`0.000%`** | **`0.00%`** (`[19.70, 91.58]`) |
| `V__linear` | 779,935 | `0.0084` / `0.0262` / `0.179` | `0.126` / `0.393` / `0.814` / `2.69` | `0.393` / `2.687` | `0.006%` / `0.006%` | `0.0000%` | **`0.006%`** (lo 14) | **`0.00%`** (`[14.48, 91.58]`) |
| `V__hard_clip` | 779,935 | `0.0084` / `0.0261` / `0.149` | `0.127` / `0.392` / `0.802` / `2.23` | `0.392` / `1.500` | `0.006%` / `0.006%` | `0.0000%` | **`0.004%`** (lo 14) | **`0.00%`** (`[14.05, 91.56]`) |

Key diagnostic details:
- **Rare saturation/clamping:** Across all three `ln V` conditions, **99.85% of active updates** already satisfy `|15g| < 1.5` (`p99(|15g|) = 0.76–0.80`). In `lnV__tanh`, `|tanh(10g)| ≥ 0.95` occurs on only `0.0065%` of active updates and `≥ 0.99` on `0.0003%`. In `lnV__linear`, no update ever reaches `|ΔL| ≥ 10.0` (global max `6.365 ≈ 0.174λ`).
- **Zero physical-bound clipping in `ln V`:** Not a single string out of `780,000` `(step, net, link)` updates ever touches `L = 14.0` or `L = 178.0` in any of the three `ln V` conditions — even with the completely unbounded linear update `ΔL = 15g`. All 1,560 final lengths in every `ln V` run lie strictly inside `[18.33, 73.30]` (`0.5λ` to `2.0λ`).
- **Near-zero bound contact in `V`:** `V__linear` touches `L = 14.0` on `0.0056%` of updates (`44 / 780,000`), `V__hard_clip` on `0.0038%` (`30 / 780,000`), and `V__tanh` on `0.000%`; none of the `V` runs ends with any string pinned at `[14, 178]`.

---

## 4. Time Evolution of Quantization (Item 6)

Mean distance `d_r` to continuum damped $r(L)$ extrema (and fraction within `0.01λ`) across checkpoints (`full 10-step trajectories in g3_step_limiter_results.json`):

| Step | `lnV__tanh` | `lnV__linear` | `lnV__hard_clip` | `V__tanh` | `V__linear` | `V__hard_clip` |
|---:|---|---|---|---|---|---|
| `0` | `0.1193λ` (5.6%) | `0.1193λ` (5.6%) | `0.1193λ` (5.6%) | `0.1193λ` (5.6%) | `0.1193λ` (5.6%) | `0.1193λ` (5.6%) |
| `20` | `0.0855λ` (38.1%) | `0.0786λ` (41.4%) | `0.0807λ` (40.1%) | `0.1347λ` (6.9%) | `0.1347λ` (7.1%) | `0.1347λ` (7.4%) |
| `50` | `0.0483λ` (62.7%) | `0.0433λ` (66.2%) | `0.0413λ` (67.7%) | `0.1438λ` (10.1%) | `0.1438λ` (10.3%) | `0.1436λ` (10.4%) |
| `100` | `0.0222λ` (82.5%) | `0.0223λ` (81.7%) | `0.0178λ` (84.9%) | `0.1457λ` (15.2%) | `0.1464λ` (15.3%) | `0.1462λ` (15.5%) |
| `200` | `0.0075λ` (92.8%) | `0.0091λ` (92.6%) | `0.0056λ` (94.6%) | `0.1370λ` (22.2%) | `0.1384λ` (21.9%) | `0.1379λ` (22.3%) |
| `300` | `0.0030λ` (96.7%) | `0.0046λ` (95.6%) | `0.0028λ` (97.5%) | `0.1291λ` (26.8%) | `0.1304λ` (25.9%) | `0.1311λ` (25.6%) |
| `400` | `0.0013λ` (98.2%) | `0.0025λ` (97.4%) | `0.0017λ` (98.5%) | `0.1244λ` (28.8%) | `0.1252λ` (28.4%) | `0.1264λ` (27.8%) |
| `500` | `0.0010λ` (98.7%) | `0.0016λ` (98.5%) | `0.0011λ` (99.1%) | `0.1212λ` (29.3%) | `0.1220λ` (28.7%) | `0.1227λ` (29.1%) |

- In all three `ln V` conditions, quantization sets in rapidly during the first `50–100` steps (median distance already `< 0.0004λ` by step `50`, and `|15g| ≥ 1.5` drops to `0.00%` by step `100`).
- In all three `V` conditions, `d_r` initially **increases** away from harmonics (`0.119λ → 0.146λ` by step `100`) and settles around `0.121–0.123λ` regardless of the step function.

---

## 5. Exact Equality of Inactive-Teacher Branches (Item 7)

Checked both pre-run (all `24 × 4` examples with `pv = 0`) and on **every** quiet `(step, net, example)` pair during all 500 training steps:

| Condition | Pre-run `pv=0` max `|ta - al|` / `|g|` / `|ΔL|` | Quiet examples checked during training | Max `|ta - al|` during training | Exact bit-for-bit equal all steps | Zero-teach net-steps checked (`max |g|`) |
|---|---:|---:|---:|:---:|---:|
| `lnV__tanh` | `0.0` / `0.0` / `0.0` | 32,226 | **`0.0`** | True | 3,063 (`0.0`) |
| `lnV__linear` | `0.0` / `0.0` / `0.0` | 32,072 | **`0.0`** | True | 2,907 (`0.0`) |
| `lnV__hard_clip` | `0.0` / `0.0` / `0.0` | 32,507 | **`0.0`** | True | 3,138 (`0.0`) |
| `V__tanh` | `0.0` / `0.0` / `0.0` | 4,499 | **`0.0`** | True | 1 (`0.0`) |
| `V__linear` | `0.0` / `0.0` / `0.0` | 4,661 | **`0.0`** | True | 1 (`0.0`) |
| `V__hard_clip` | `0.0` / `0.0` / `0.0` | 4,643 | **`0.0`** | True | 1 (`0.0`) |

---

## 6. Conclusion and Scope Limits

1. **Demonstrated:** Removing `tanh(10g)` entirely (`ΔL = 15g`) or replacing it with `clip(15g, -1.5, +1.5)` does **not** eliminate or weaken the spontaneous harmonic quantization under `ln V` (`98.5–99.1%` within `0.01λ`, median `6.29 × 10⁻⁷ λ`, `0.00%` length-bound hits), nor does it rescue `V` (`0/24`, `28.7–29.3%` within `0.01λ`). The quantization mechanism lives in the contrastive logarithmic observable `ln V`, not in the `tanh` step limiter.
2. **Scope limits:** Evaluated on a single seed (`seed = 42`, `B = 24`) at $\omega = 3.0$ in the validated linear continuum regime without recalibrating step size. These results do not establish that `ΔL = 15g` remains bounded under much larger step gains, random-teacher trajectories, or frequency jumps without separate testing, and do not modify the previously documented physical-realization limitations (small-amplitude linear regime, equal-duration counterfactual branches, live probing).
