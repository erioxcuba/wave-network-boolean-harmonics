# Task G4 — Numerical Audit of Attractors, Derivatives, and Three Adaptation Rules (`003 relax`, Contrastive `V`, Contrastive `ln V`)

**Branch:** `experiment/g4-three-rules-numerical-audit`  
**Script:** `experiments/g4_three_rules_audit.py`  
**Numerical data:** `experiments/g4_three_rules_data.json`  
**Figures:** `experiments/g4_figures/` (`fig1`–`fig4`)  
**Scope boundary:** No full network trainings were executed; no files in `isonet/`, `manuscript/`, or `main` were modified.

---

## 1. Exact Audit of `relax` in Project `003` (`003_plus_elastic_network`)

Direct inspection of `003_plus_elastic_network/oscnet/relax.py`, `cords.py`, and `simulation.py` shows that **`003`'s `relax` (length mode) is mathematically equivalent to NEITHER minimizing $V(L)$ NOR minimizing $\ln V(L)$**:

### A. Length Mode (`relax_mode == "length"`)
1. **Measured observable (`cords.py::piece_stretch`, `simulation.py::string_stretch`, `relax.py::Feeling.excess`):**
   Each cord of horizontal length $L$ has $n$ segments with rest length $r_0 = L / (n \sigma_0)$, where $\sigma_0 = \text{cord\_stretch} = 2.4$ is constant across lengths. Over a `LOOK = 2` oscillation window (after `WAIT = 3` oscillations for transients to decay), the cord computes:
   $$\text{excess}(L) = \frac{\langle \text{mean piece\_stretch} \rangle_{\text{LOOK}}}{\sigma_0} - 1 = \frac{1}{L}\left\langle \sum_{j=1}^n \sqrt{\Delta x_j^2 + \Delta y_j^2} - L \right\rangle_{\text{LOOK}}$$
2. **Small-amplitude continuum limit ($\Delta x_j = L/n$, $|\Delta y_j| \ll \Delta x_j$):**
   $$\text{excess}(L) \approx \frac{1}{L}\left\langle \frac{1}{2}\sum_{j=1}^n \frac{\Delta y_j^2}{\Delta x_j} \right\rangle_t = \frac{1}{T\,L}\,V(L) \;\equiv\; e(L)$$
   Thus `003`'s `relax` minimizes **time-averaged excess fractional arc length** — equivalently **mean elastic energy per unit length (energy density)** $e(L) = V(L)/(TL)$, **not** total elastic energy $V(L)$ and **not** $\ln V(L)$.
3. **Update rule (`relax.py::Feeling.turn`, `relax.py::step`, `simulation.py::_relax_feel`):**
   - Single-state (no free-vs-taught contrast) **binary sign-reversal compass search** with multiplicative length step:
     $$\text{dir}_k = \begin{cases} -\text{dir}_{k-1} & \text{if } \text{excess}_k > \text{excess}_{k-1} \\ +\text{dir}_{k-1} & \text{otherwise} \end{cases}, \qquad L_{k+1} = L_k \exp(\text{dir}_k \cdot s)$$
   - In the continuous-step limit on a fixed state, its direction follows $-\operatorname{sign}\!\big(\partial_L [V(L)/L]\big)$, where:
     $$-\frac{\partial e}{\partial L} = -\frac{1}{T L}\left(\frac{\partial V}{\partial L} - \frac{V(L)}{L}\right)$$
   - **Crucial consequence of dividing by $L$:** Even for a pure single locked pattern ($c = +1$ or $c = -1$), the extra $+V(L)/(T L^2)$ term shifts every harmonic minimum **significantly upward** above $m\lambda/2$: **`+0.0756λ`** at $0.5\lambda$, **`+0.0466λ`** at $1.0\lambda$, **`+0.0333λ`** at $1.5\lambda$, and **`+0.0261λ`** at $2.0\lambda$ (100× larger than the damping shift of $V$, and in the opposite direction!).
   - **Why `003`'s `relax` forms harmonics in `003`:** Because in `003`, the network settles into a **single** phase-locked attractor ($|c| \approx 1$ on locked links, with live-endpoint feedback), where $V(L)$ and $V(L)/L$ both possess deep valleys near the parity-matched half-wavelengths ($1.0\lambda, 2.0\lambda$ for $c=+1$; $1.5\lambda$ for $c=-1$). As shown in Section 4 below, this breaks down immediately whenever $|c| < 1$ or multiple opposing patterns are averaged.

### B. Thickness Mode (`relax_mode == "thickness"`, noted for completeness)
In `relax.py::thicken`, `003` defines `feel = excess / (<y_a^2> + <y_b^2>)` and updates `d ln(thick) = -rate * dt * clip(ln(feel / median(feel)), -1, 1)` — this *thickness* mode does use a logarithm and amplitude normalization $1/S$ across the network, unlike the *length* mode (which uses no logarithm and no amplitude normalization).

---

## 2. Independent Numerical Differentiation of $P'$, $\mathrm{Re}\,R'$, and $r'$ in the Continuum Model

Using independent 8th-order central finite differences directly on the closed-form continuum expressions (step $h = 10^{-3}$ for 1st derivatives, $2\times 10^{-3}$ for 2nd derivatives; cross-checked against $h/2$ to `1.13e-12` on $r'$ and `4.19e-10` on $r''$, with zero lookup-table interpolation):

### Exact Analytical & Numerical Finding
Let $q = \alpha + i\beta$ be the complex continuum wavenumber and define the **damped wavelength** $\lambda_d \equiv 2\pi / \alpha = 36.650008 = 0.999540100\,\lambda_{\text{nom}}$ (where $\lambda_{\text{nom}} = \frac{2\pi}{\omega}\sqrt{T/\rho} = 36.666871$).

1. **At nominal (undamped) harmonics $L = m\lambda_{\text{nom}}/2$:** **None** of $P'$, $\mathrm{Re}\,R'$, or $r'$ vanishes (e.g., at $1.0\lambda_{\text{nom}}$: $P' = -4.471\times 10^{-3}$, $\mathrm{Re}\,R' = +4.476\times 10^{-3}$, $r' = +4.733\times 10^{-4}$).
2. **At the continuum's OWN damped harmonics $L_m^* = m\lambda_d / 2 = m \cdot 0.499770050\,\lambda_{\text{nom}}$:** **ALL THREE derivatives $P'$, $\mathrm{Re}\,R'$, and $r'$ — AND the single-state energy minimum $V'_{c=\pm 1}$ — vanish SIMULTANEOUSLY to machine precision ($\le 4\times 10^{-12}$)!**

**Exact algebraic proof:** In $P(L) = \frac{TA^2|q|^2}{8}\frac{N(L)}{D(L)}$ and $\mathrm{Re}\,R(L) = -\frac{TA^2|q|^2}{8}\frac{J_{\text{num}}(L)}{D(L)}$, the explicit factor of $L$ cancels out of $\mathrm{sinhc}$ and $\mathrm{sinc}$, leaving $D(L) = \sin^2(\alpha L) + \sinh^2(\beta L)$, $N(L) = \frac{\sinh(2\beta L)}{2\beta} + \frac{\sin(2\alpha L)}{2\alpha}$, and $J_{\text{num}}(L) = \frac{\cos(\alpha L)\sinh(\beta L)}{\beta} + \frac{\cosh(\beta L)\sin(\alpha L)}{\alpha}$. At $\alpha L_m^* = m\pi$, both numerators satisfy $N'D - ND' = 2\cosh^2(\beta L_m^*)\sinh^2(\beta L_m^*) - 2\cosh^2(\beta L_m^*)\sinh^2(\beta L_m^*) \equiv 0$ and $J_{\text{num}}'D - J_{\text{num}}D' \equiv 0$ **identically for all $\alpha, \beta, m$**.

| $m$ ($m/2\,\lambda$) | At nominal $m\lambda/2$: $P'$ / $\mathrm{Re}\,R'$ / $r'$ | Own $L_r^* / \lambda$ (shift) | At own $L_r^*$: $P'$ / $\mathrm{Re}\,R'$ | $L_{V_{\min}}^* - L_r^*$ | `003` $e=V/(TL)$ min shift |
|---:|---|---:|---:|---:|---:|
| `1` ($0.5\lambda$) | `-1.79e-2` / `-1.79e-2` / `-2.45e-4` | `0.499770` (`-0.000230λ`) | `-3.27e-12` / `-3.62e-12` | `+5.6e-13λ` | **`+0.075602λ`** |
| `2` ($1.0\lambda$) | `-4.47e-3` / `+4.48e-3` / `+4.73e-4` | `0.999540` (`-0.000460λ`) | `-1.38e-12` / `+1.42e-12` | `+4.6e-12λ` | **`+0.046587λ`** |
| `3` ($1.5\lambda$) | `-1.98e-3` / `-1.99e-3` / `-6.71e-4` | `1.499310` (`-0.000690λ`) | `+1.26e-13` / `+1.33e-13` | `+9.3e-13λ` | **`+0.033285λ`** |
| `4` ($2.0\lambda$) | `-1.11e-3` / `+1.13e-3` / `+8.29e-4` | `1.999080` (`-0.000920λ`) | `+1.47e-13` / `-1.27e-13` | `-1.5e-12λ` | **`+0.026144λ`** |
| `6` ($3.0\lambda$) | `-4.78e-4` / `+5.13e-4` / `+1.02e-3` | `2.998620` (`-0.001380λ`) | `+6.10e-14` / `-7.85e-14` | `+1.8e-12λ` | **`+0.019138λ`** |
| `8` ($4.0\lambda$) | `-2.59e-4` / `+3.08e-4` / `+1.05e-3` | `3.998160` (`-0.001840λ`) | `-1.06e-14` / `-2.12e-14` | `-1.3e-13λ` | **`+0.016187λ`** |

---

## 3. Comparison of 1st & 2nd Derivatives Across Continuum, Discrete `N = 100`, and Discrete `N = 400`

In the **discrete** chain, spatial discretization **breaks** the exact continuum coincidence of $P'=0$, $\mathrm{Re}\,R'=0$, $r'=0$, and $V'=0$, and introduces a downward shift of own harmonics that grows super-linearly with order $m$ and shrinks by **$16\times$ ($O(1/N^2)$)** from $N = 100$ to $N = 400$:

| Harmonic | Model | Own $L_r^* / \lambda$ (shift vs. nom) | $L_{P_{\text{pk}}} - L_r^*$ | $L_{V_{\min}} - L_r^*$ | $P'(L_r^*)$ | $P''(L_r^*)$ | $\mathrm{Re}\,R''(L_r^*)$ | $r''(L_r^*)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **$1.0\lambda$** | Continuum | `0.999540` (`-0.000460λ`) | `-1.5e-13λ` | `+4.6e-12λ` | `-1.38e-12` | `-0.2655` | `+0.2658` | `+0.0281` |
| | Discrete `N=400` | `0.999530` (`-0.000470λ`) | `-7.7e-08λ` | `+3.2e-06λ` | `-7.52e-07` | `-0.2655` | `+0.2658` | `+0.0281` |
| | Discrete `N=100` | `0.999377` (`-0.000623λ`) | `-1.2e-06λ` | `+5.1e-05λ` | `-1.20e-05` | `-0.2654` | `+0.2657` | `+0.0281` |
| **$2.0\lambda$** | Continuum | `1.999080` (`-0.000920λ`) | `+3.6e-14λ` | `-1.5e-12λ` | `+1.47e-13` | `-0.0329` | `+0.0335` | `+0.0246` |
| | Discrete `N=400` | `1.998999` (`-0.001001λ`) | `-6.8e-07λ` | `+6.9e-06λ` | `-8.19e-07` | `-0.0329` | `+0.0335` | `+0.0246` |
| | Discrete `N=100` | `1.997775` (`-0.002225λ`) | `-1.1e-05λ` | `+1.1e-04λ` | `-1.31e-05` | `-0.0329` | `+0.0334` | `+0.0247` |
| **$3.0\lambda$** | Continuum | `2.998620` (`-0.001380λ`) | `-7.3e-14λ` | `+1.8e-12λ` | `+6.10e-14` | `-0.0095` | `+0.0102` | `+0.0201` |
| | Discrete `N=400` | `2.998345` (`-0.001655λ`) | `-2.7e-06λ` | `+1.2e-05λ` | `-9.27e-07` | `-0.0095` | `+0.0102` | `+0.0201` |
| | Discrete `N=100` | `2.994215` (`-0.005785λ`) | `-4.3e-05λ` | `+1.9e-04λ` | `-1.48e-05` | `-0.0094` | `+0.0101` | `+0.0203` |
| **$4.0\lambda$** | Continuum | `3.998160` (`-0.001840λ`) | `+4.5e-13λ` | `-1.3e-13λ` | `-1.06e-14` | `-0.0037` | `+0.0045` | `+0.0158` |
| | Discrete `N=400` | `3.997508` (`-0.002492λ`) | `-7.8e-06λ` | `+1.8e-05λ` | `-1.07e-06` | `-0.0037` | `+0.0045` | `+0.0158` |
| | Discrete `N=100` | `3.987723` (`-0.012277λ`) | `-1.3e-04λ` | `+2.9e-04λ` | `-1.71e-05` | `-0.0037` | `+0.0045` | `+0.0159` |

Notice also the second-derivative structure (`Fig. 1`): $P''(L_m^*) < 0$ at every harmonic (because $P$ has a resonance **peak** at $L_m^*$), while $(-1)^m \mathrm{Re}\,R''(L_m^*) > 0$ with $|\mathrm{Re}\,R''(L_m^*)| \approx |P''(L_m^*)|$ (slightly larger by damping so $V''_{c=\pm 1}(L_m^*) > 0$). Thus any linear combination $P + c\,\mathrm{Re}\,R$ has a **maximum (repeller)** at $L_m^*$ whenever $|c| < 1$ is insufficient to overcome the peak of $P$!

![Fig. 1](g4_figures/fig1_derivatives_continuum_vs_discrete.png)

---

## 4. Attractors, Repellers, and Neutral Points Across the Three Rules and Four Regimes

Complete zero-crossing classification on $L \in [0.76\lambda, 2.24\lambda]$ (`A` = attractor $g=0, g'<0$; `R` = repeller $g=0, g'>0$; `N` = identically neutral $g \equiv 0$; figures `fig2` and `fig3` mark `●` attractors and `○` repellers):

| Regime | `003 relax` ($-\partial_L[V/(TL)]$) | Single-state $-\partial_L V$ | Contrastive $V$ | Contrastive $\ln V$ |
|---|---|---|---|---|
| **A1.** Unequal $S$ ($1.5$ vs $1.0$), $c=0$ | **A:** `0.767, 1.261, 1.759` (QW+shift) **R:** HW | **A:** `1.249, 1.749` (QW) **R:** HW | **A:** `1.249, 1.749` (QW) **R:** HW | **All neutral** ($g \equiv 0$) |
| **A2.** Unequal $S$ ($0.7$ vs $1.0$), $c=0$ | **A:** QW+shift **R:** HW | **A:** QW **R:** HW | **A:** HW (`1.0, 1.5, 2.0`) **R:** QW *(sign flips with $\Delta S$!)* | **All neutral** ($g \equiv 0$) |
| **A3.** Equal $S$, $c: 0 \to +0.6$ | **A:** `0.822, 1.203, 1.822, 2.191` *(off-HW!)* **R:** ALL HW | **A:** `0.805, 1.191, 1.812, 2.181` *(off-HW!)* **R:** ALL HW | **A:** `1.000, 1.999` **R:** `1.499` | **A:** `1.000, 1.999` **R:** `1.499` |
| **A4.** Unequal $S$ ($1.5$ vs $1.0$), $c: 0 \to +0.6$ | **A:** off-HW **R:** ALL HW | **A:** off-HW **R:** ALL HW | **A:** `1.000, 1.999` **R:** `1.499` *(only while $\Delta(Sc)>\Delta S$)* | **A:** `1.000, 1.999` **R:** `1.499` *(invariant to $S$)* |
| **B1/B3.** Fixed $c = -1$ / $+1$, equal $S$ | **A:** `1.533` / `1.047, 2.026` **R:** opposite HW | **A:** `1.499` / `1.000, 1.999` **R:** opposite HW | **All neutral** ($g \equiv 0$) | **All neutral** ($g \equiv 0$) |
| **B4/B5.** Fixed $c = +1$ / $-1$, $S_{\text{ta}}=1.5$ | **A:** `1.047, 2.026` / `1.533` **R:** opposite HW | **A:** `1.000, 1.999` / `1.499` **R:** opposite HW | **A:** `1.000, 1.999` / `1.499` **R:** opposite HW | **All neutral** ($g \equiv 0$) |
| **C1.** Sym. fluct. $c_{\text{ta}}=\pm 0.7$, equal $S$ | **A:** `0.767, 1.261, 1.759` **R:** ALL HW | **A:** `1.249, 1.749` **R:** ALL HW | **All neutral** ($g \equiv 0$) | **A: ALL HW** (`1.000, 1.499, 1.999`) **R:** `0.782, 1.270, 1.765` |
| **C2.** Sym. fluct. $c_{\text{ta}}=\pm 0.7$, $S_{\text{ta}}=1.5$ | **A:** QW+shift **R:** ALL HW | **A:** QW **R:** ALL HW | **A:** `1.249, 1.749` (QW) **R:** ALL HW | **A: ALL HW** (`1.000, 1.499, 1.999`) **R:** `0.782, 1.270, 1.765` |
| **D1.** Opposing 2 vs. 2, equal $S$ | **A:** QW+shift **R:** ALL HW | **A:** QW **R:** ALL HW | **All neutral** ($g \equiv 0$) | **A: ALL HW** (`1.000, 1.499, 1.999`) **R:** `0.782, 1.270, 1.765` |
| **D2.** Opposing 2 vs. 2, $S_{\text{ta}}=1.5$ | **A:** QW+shift **R:** ALL HW | **A:** QW **R:** ALL HW | **A:** `1.249, 1.749` (QW) **R:** ALL HW | **A: ALL HW** (`1.000, 1.499, 1.999`) **R:** `0.782, 1.270, 1.765` |
| **D3.** Imbalanced 3 vs. 1, $S_{\text{ta}}=1.5$ | **A:** `0.806, 1.220, 1.803, 2.210` **R:** ALL HW | **A:** `0.789, 1.208, 1.794, 2.201` **R:** ALL HW | **A:** `1.000, 1.999` (weak) **R:** `1.499` | **A: ALL HW** (wide basin at `1.0, 2.0`, narrow at `1.5`) **R:** `1.350, 1.673` |

*(HW = half-waves `0.9995λ, 1.4993λ, 1.9991λ`; QW = quarter-waves `1.2494λ, 1.7492λ`.)*

### Four Structural Differences Revealed Directly by the Plots
1. **Why `003 relax` makes harmonics ONLY on single locked states ($|c| \approx 1$), and fails on multi-pattern/XOR:** In single-state `relax` (`V/L` or `V`), the peak $P''(L_m^*) < 0$ makes ALL half-waves repellers whenever $|c| < 1$ (Regimes A3/A4, C1/C2, D1/D2, and even imbalanced 3-vs-1 D3!). Only when $|c| \approx 1$ (B1/B3) does $c\,\mathrm{Re}\,R$ cancel the peak of $P$ and create a harmonic valley — and in `003`, dividing by $L$ shifts that valley upward by `+0.026λ` to `+0.076λ`.
2. **Why contrastive `V` fails in real training:** Because $P'(L_m^*) = \mathrm{Re}\,R'(L_m^*) = 0$, the local stability of contrastive $V$ at an even harmonic is governed by $g_V'(L_m^*) \approx |P''(L_m^*)|(\overline{\Delta S} - \overline{\Delta(Sc)})$. Whenever the teacher boosts output amplitude ($\overline{\Delta S} > 0$) across conflicting or fluctuating patterns ($\overline{\Delta(Sc)} < \overline{\Delta S}$, Regimes A1, C2, D2), **all half-waves become repellers and quarter-waves become attractors**. Even with equal amplitudes ($\Delta S = 0$), symmetric fluctuations cancel identically ($g_V \equiv 0$, Regimes C1, D1).
3. **Why ONLY contrastive `ln V` creates harmonic attractors under fluctuations and opposing patterns:** Taking $\ln V$ cancels both $S$ (exact invariance across A1/A2/A3/A4 and B1–B5) and $P'(L)/P(L)$, while rectifying fluctuations in $c$ through $(1 + rc)^{-1}$ so that **all half-waves (`1.0λ, 1.5λ, 2.0λ`) become attractors** and near-quarter-waves become repellers (C1, C2, D1, D2). Under imbalanced opposing patterns (D3), the majority-parity harmonics (`1.0λ, 2.0λ`) gain much wider basins (`R = 1.350, 1.673` instead of `1.270, 1.765`), illustrating supervised parity selection riding on top of harmonic quantization.
4. **Notice the repeller shift in `ln V` (`0.782λ, 1.270λ, 1.765λ` vs. nominal `0.75λ, 1.25λ, 1.75λ`):** Under damping, $r(L) = 0$ itself sits slightly above nominal quarter-waves (because $\mathrm{Re}\,R(L)$ crosses zero slightly past $(m+0.5)\lambda/2$ due to the $\cosh(\beta L)\sin(\alpha L)/\alpha$ vs. $\cos(\alpha L)\sinh(\beta L)/\beta$ balance).

![Fig. 2](g4_figures/fig2_three_rules_amplitudes_and_fixed_c.png)
![Fig. 3](g4_figures/fig3_three_rules_fluctuations_and_multipattern.png)

---

## 5. Numerical Shifts of Stationary Points: Discretization, Table Interpolation, and Finite Differences

Exact zero-crossing shifts of the contrastive $\ln V$ signal (`c_ta = ±0.7, c_al = 0`) across all 9 harmonics ($m = 1 \dots 9$, `0.5λ` to `4.5λ`):

| Source / Configuration | Grid $\Delta L / \lambda$ | Mean $|L^* - L^*_{\text{own,analytic}}|/\lambda$ | Max $|L^* - L^*_{\text{own,analytic}}|/\lambda$ | Mean $|L^* - L^*_{\text{cont,analytic}}|/\lambda$ |
|---|---:|---:|---:|---:|
| Continuum `n_grid = 1000` (`np.gradient` + `np.interp`) | `4.59e-3` | `1.85e-5 λ` | `5.22e-5 λ` | `1.85e-5 λ` |
| Continuum `n_grid = 2000` (`np.gradient` + `np.interp`) | `2.29e-3` | `5.55e-6 λ` | `1.99e-5 λ` | `5.55e-6 λ` |
| **Continuum `n_grid = 6000` (published table)** | `7.64e-4` | **`4.84e-7 λ`** | **`1.45e-6 λ`** | **`4.84e-7 λ`** |
| Continuum `n_grid = 24000` (`np.gradient` + `np.interp`) | `1.91e-4` | `3.34e-8 λ` | `1.26e-7 λ` | `3.34e-8 λ` |
| Continuum `n_grid = 6000` + `dither = 0.05` | `7.64e-4` | `1.28e-5 λ` | `2.55e-5 λ` | `1.28e-5 λ` |
| Continuum `n_grid = 6000` + `dither = 0.10` | `7.64e-4` | `5.61e-6 λ` | `1.38e-5 λ` | `5.61e-6 λ` |
| Continuum `n_grid = 6000` + `dither = 0.20` | `7.64e-4` | `1.76e-5 λ` | `6.14e-5 λ` | `1.76e-5 λ` |
| Continuum `n_grid = 6000` + `dither = 0.50` | `7.64e-4` | `1.08e-4 λ` | `3.68e-4 λ` | `1.08e-4 λ` |
| Discrete `N = 400`, `n_grid = 6000` | `7.64e-4` | `4.92e-7 λ` | `1.46e-6 λ` | **`2.86e-4 λ`** |
| Discrete `N = 100`, `n_grid = 6000` | `7.64e-4` | `4.40e-7 λ` | `1.51e-6 λ` | **`4.59e-3 λ`** |

**Key quantitative takeaways:**
1. **Table interpolation + `np.gradient` (`n_grid = 6000`) is tiny (`4.84 × 10⁻⁷ λ` mean, converging cleanly as $O(1/n_{\text{grid}}^2)$).** Moreover, at $m = 3$ ($1.5\lambda$, the median trained string length), this shift is **`+6.28 × 10⁻⁷ λ`**, matching the **`6.29 × 10⁻⁷ λ`** median distance to damped $r$-extrema measured independently in G3 and CG's `continuum_mechanism_controls`!
2. **Two-point `dither` finite differences** introduce `5.6 × 10⁻⁶ λ` to `1.1 × 10⁻⁴ λ` shift (non-monotonic at `dither = 0.05` because `0.05` is only `1.8` grid spacings $\Delta L = 0.028$ on `L_grid`, amplifying piecewise-linear interpolation error of $P, R$, while $O(\text{dither}^2)$ truncation dominates for `dither ≥ 0.20`).
3. **Spatial discretization (`N = 100`) dominates numerical shift by 4 orders of magnitude (`4.59 × 10⁻³ λ` mean, up to `-1.69 × 10⁻² λ` at `4.5λ`),** while `N = 400` reduces it by $16\times$ to `2.86 × 10⁻⁴ λ`.

![Fig. 4](g4_figures/fig4_numerical_shifts_breakdown.png)
