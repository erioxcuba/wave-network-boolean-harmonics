# Fluctuation-Induced Harmonic Selection and Observable-Dependent Attractors in Adaptive Wave-Coupled Oscillator Networks

**Erasmo Calzadilla**  
*Independent Researcher*  
*Technical Note — December 2026*  
*Repository:* `https://github.com/erioxcuba/wave-network-boolean-harmonics` (release `v1.1.0`)

---

## Abstract

We investigate how the choice of a contrastive observable determines the geometry of an adaptive network of oscillators connected by finite-length damped elastic strings, modeled primarily in the small-amplitude linear-response regime. Each connection adapts its length through the difference between local logarithmic elastic-energy derivatives measured under free and supervised dynamics. An analytical decomposition of the elastic energy reveals two mechanisms: cancellation of a common geometry-dependent contribution and nonlinear rectification of fluctuations. Together, these mechanisms promote the formation of attractors near integer multiples of half the excitation wavelength, without explicitly supplying that wavelength to the learning rule. Numerical simulations distinguish harmonic selection from supervised functional selection: randomized targets promote harmonic organization but do not solve the intended task. Under an equal-duration contrastive protocol, 91 of 120 networks achieve perfect XOR classification under the specified evaluation criterion. Controlled ablations distinguish the respective contributions of geometric cancellation and logarithmic normalization. The proposed mechanism is not an exact implementation of equilibrium propagation; transfer validation of trained configurations on simulated 2D nonlinear elastic strings succeeds at $A = 0.1$ (`8/8` networks) but degrades at $A = 0.5$ (`2/8`), and autonomous physical realization remains unresolved.

---

## 1. Introduction

Physical learning investigates how the internal dynamics of a material or device can support the adaptation of its constituent elements toward a desired function. Unlike conventional numerical optimization, these approaches seek to obtain information for parameter updates from physical responses. Coupled learning has provided a general framework for this purpose in elastic and flow networks [1], including experimental demonstrations based on adjustable spring rest lengths [2].

Equilibrium propagation has also been investigated in networks of coupled phase oscillators [3,4], including systems with frequency dispersion [5]. Recent developments extend physically motivated gradient estimation to dissipative dynamics [6], nonlinear wave systems [7], and nonconservative dynamical networks [8]. Wave scattering itself can provide a substrate for nonlinear computation through adaptable physical parameters [9]. Related studies of transmission-line metamaterials have demonstrated how two physical excitations can provide information for adjoint gradient evaluation [10]. These developments establish physical systems as candidates for implementing learning algorithms.

However, recovering the gradient of a prescribed objective is not the only scientifically relevant question. The choice of a local observable can also modify the dynamical landscape in which learning takes place. Recent experimental investigations of contrastive learning networks illustrate how departures from ideal learning dynamics can generate additional phenomena in parameter space, including drift and limit cycles [11].

Wave-mediated interactions provide a particularly interesting setting for studying this question because their dependence on propagation distance is generally nonmonotonic. For example, optical delay lines have been used to control the coupling sign between optical oscillators [12]. Optical binding produces preferred spatial separations through interference-mediated forces [13,14], while analogous acoustic interactions generate wavelength-dependent particle configurations [15]. Radiation pressure can modify and stabilize the length of an optical cavity [16], and mechanical resonators can passively adapt to changing excitation frequencies [17]. Adaptive temporal delays have likewise been used to stabilize oscillations with initially unknown periods [18] and to regulate collective oscillator dynamics [19], and propagation delays in simulated photonic networks have been optimized directly via backpropagation through time [20].

The constructive role of fluctuations is also well established. Multiplicative noise can induce ordered nonequilibrium states [21], and common fluctuations can synchronize otherwise uncoupled limit-cycle oscillators [22]. Consequently, neither wavelength-dependent self-organization nor fluctuation-induced stabilization constitutes a novel physical principle by itself.

Here, we address a more specific question: **how does the choice of a contrastive elastic-energy observable determine the attractors of continuously adaptable resonant connections?**

We consider networks of isochronous Stuart–Landau oscillators connected by individual damped strings of adjustable length and fixed thickness. Rather than independently controlling signed coupling coefficients, we modify the propagation geometry of each connection.

Two local adaptation rules are compared, based respectively on the elastic energy $V$ and its logarithm $\ln V$. Although both observables contain information about the response of a connection, their contrastive derivatives generate different adaptation dynamics. In particular, the logarithmic transformation removes a common length-dependent contribution and introduces a nonlinear weighting of fluctuations in endpoint correlations.

We derive the resulting harmonic stationary points, examine their local stability, and investigate their formation through numerical experiments with supervised and randomized targets. Controlled changes in the adaptation rule separate the contributions of geometric cancellation and nonlinear fluctuation rectification.

The objective is not to establish a new gradient-based learning algorithm, but to characterize an observable-dependent mechanism through which continuous geometric parameters organize near discrete resonant configurations and can support simple computational functions.

---

## 2. Physical Model and Adaptation Protocol

### 2.1 Network architecture and wave-coupled dynamics

The network consists of $n = 20$ isochronous Stuart–Landau oscillators arranged in a single-hidden-layer topology: 2 forced input oscillators ($x_1, x_2 \in \{-1, +1\}$), 1 forced reference oscillator ($\mathrm{Ref} = +1$), $H = 16$ free hidden oscillators, and 1 free output oscillator. Every input/reference node connects to every hidden node, every hidden node connects to the output, and a direct reference-to-output link is included, giving $K = 65$ bidirectional connections.

Each connection $k = (i, j)$ is a single finite-length damped elastic string of fixed thickness $h_{\mathrm{th}} = 0.020$ and continuously adaptable geometric length $L_k > 0$, discretized into $N = 100$ uniform segments with tension $T$, linear mass density $\rho$, air drag $\gamma_{\mathrm{air}}$, and internal Kelvin–Voigt damping $\eta_{\mathrm{in}}$ (Table I). In the rotating frame at the common driving frequency $\omega$, each oscillator is represented by a complex envelope phasor $u_i(t) \in \mathbb{C}$, evolving according to

$$\frac{du_i}{dt} = \big[\mu(1 - |u_i|^2) - \gamma_{\mathrm{osc}}\big] u_i + \sum_{j=1}^{n} M_{ij}(\mathbf{L})\,u_j + i\,\delta\omega_i\,u_i + \beta_i\,(t_{\mathrm{target}} - u_i),$$

with forced nodes held fixed ($du_i/dt = 0$ for $i \in \{0,1,2\}$) and teacher nudging applied exclusively to the output oscillator ($\beta_i = 0$ for $i \neq n-1$). In `isonet/network.py`, `settle()` executes $\operatorname{round}(T_{\mathrm{nom}} / \Delta t)$ explicit Euler steps with effective increment $0.5\,\Delta t$ (`u += 0.5 * dt * d`), so the nominal durations $T_{\mathrm{nom}} = 140.0, 55.0, 240.0$ correspond to effective envelope integration times $70.0, 27.5, 120.0$ in the time units of the ODE above (equivalently, a factor of $1/2$ on the right-hand side in nominal time). The symmetric complex coupling matrix $M(\mathbf{L})$ is constructed from the exact discrete frequency-domain self-impedance $s(L_k)$ and cross-impedance $x(L_k)$ of each finite string, multiplied by $(-i/\omega)h_{\mathrm{th}}$ (`isonet/theory.py`, `isonet/network.py`). The primary network simulations employ this linear frequency-domain response at a nominal displacement amplitude of $A = 0.1$; geometric nonlinearities associated with finite transverse deformation are neglected here and are evaluated separately against simulated 2D nonlinear elastic strings in Section 5. As illustrated in Fig. 1(a), reversing the synchronizing coupling $\mathrm{Re}(M_{\mathrm{cross}})$ from in-phase ($L \approx 1.0\lambda$) to antiphase ($L \approx 1.5\lambda$) necessarily traverses a strong reactive quadrature component $\mathrm{Im}(M_{\mathrm{cross}})$ around $1.25\lambda$, where reactive coupling exceeds synchronizing coupling by more than an order of magnitude.

![Single-string resonant coupling, fixed-phase elastic energy, and normalized cross-energy r(L)](../figures/fig1_single_string_physics.png)  
**Figure 1.** Physical response of a single damped finite string ($\omega = 3.0$, $N = 100$, Table I). **(a)** Rotating-frame cross-coupling $M_{\mathrm{cross}}$ showing synchronizing ($\mathrm{Re}$) and reactive ($\mathrm{Im}$) components versus $L/\lambda$. **(b)** Normalized time-averaged elastic energy $V(L)$ at fixed endpoint phase differences $\Delta\phi = 0^\circ, 90^\circ, 180^\circ$. **(c)** Normalized cross-energy ratio $r(L) = R(L)/P(L)$ and its dimensionless dispersive slope $\lambda\,r'(L)$, whose zeros mark the harmonic stationary points ($r' = 0$, $r\,r'' < 0$). *(Generated by `make_figures.py`, AI-assisted preparation.)*

### 2.2 Clean adaptation rule and equal-duration counterfactual protocol

To eliminate auxiliary heuristics (such as wavelength-scaled steps, thresholded escape kicks, adaptive thickness bounds, or global update masks), every string updates solely from its local contrastive logarithmic elastic-energy slope:

$$L_k^{(t+1)} = \operatorname{clip}\!\Big(L_k^{(t)} + \eta\,\tanh\!\big(10\,g_k^{(t)}\big),\; L_{\min},\; L_{\max}\Big),$$

$$g_k^{(t)} = -\left\langle \left.\frac{\partial \ln V_k}{\partial L_k}\right|_{\text{taught}} - \left.\frac{\partial \ln V_k}{\partial L_k}\right|_{\text{free}} \right\rangle_{\text{examples}},$$

where the partial derivative with respect to $L_k$ is evaluated while holding the endpoint phasors fixed, by differentiating the precomputed 6000-point discrete string energy tables $P(L)$ and $R(L)$ with finite differences (`np.gradient`) and linearly interpolating (`isonet/network.py`); the wavelength $\lambda$ never enters the update rule, step size, initialization, or bounds.

During code auditing, an earlier sequential protocol (measuring the free state after nominal duration $140.0$ and continuing for $55.0$ additional nominal units to measure the taught state) was found to generate spurious contrast on non-converged limit-cycle trajectories even when the teacher was inactive. All main results in this note therefore use an **equal-duration counterfactual protocol** (`isonet/train.py`):
1. Starting from random initial free-oscillator phases (amplitude $0.9$) and a per-lesson Gaussian frequency perturbation $\delta\omega_i \sim \mathcal{N}(0, 0.05^2)$, the network evolves freely for nominal duration $140.0$ (effective ODE time $70.0$, up to $778$ steps, stopping early if $\max |du/dt| < 10^{-4}$) to a post-transient state $u_{\mathrm{base}}$.
2. At the output oscillator, the teacher activates ($\beta = 2.0$) only on examples whose output phase differs from the target sign ($\pm 1$) by more than $35^\circ$; on already-correct examples, $\beta = 0$.
3. From the identical state $u_{\mathrm{base}}$, two branches evolve for **exactly the same fixed nominal duration ($55.0$, effective ODE time $27.5$, `tol = 0.0`, 306 integration steps)**: a free branch $u_s$ ($\beta = 0$) and a supervised branch $u_m$ ($\beta$ active on wrong examples). On every example with $\beta = 0$, $u_m \equiv u_s$ bit-for-bit (`max |dlnV_ta - dlnV_al| = 0.00e+00`).

Evaluation (`score`) tests the fixed trained lengths with zero frequency perturbation ($\delta\omega = 0$) over nominal duration $240.0$ (effective ODE time $120.0$, `tol = 0.0`, 1333 steps) from $16$ random initial phase starts across all $4$ truth-table cases ($64$ trials per network). A trial is counted as correct when the output phasor lies within $45^\circ$ of the target sign (no minimum output-amplitude threshold is imposed); a network is counted as achieving "100%" when all $64$ trials succeed (`score > 0.99`).

*(Methods disclosure: simulation code, verification scripts, and figure-generation scripts were developed with substantive AI assistance directed and audited across multiple models, as detailed in the AI Use Disclosure.)*

| Parameter | Symbol / Code | Value | Notes |
|---|---|---:|---|
| Driving frequency (base / jumps) | $\omega$ (`omega`) | $3.00$ ($3.75$, $2.25$) | $\lambda = 36.67$ ($29.33$, $48.89$); never read by learning rule |
| Oscillator limit-cycle gain / damping | $\mu$, $\gamma_{\mathrm{osc}}$ | $0.5$, $0.05$ | Isochronous Stuart–Landau envelope |
| String tension / linear density | $T$, $\rho$ | $30.65$, $0.1$ | Wave speed $c_w = \sqrt{T/\rho} \approx 17.507$ |
| String air drag / internal damping | $\gamma_{\mathrm{air}}$, $\eta_{\mathrm{in}}$ | $0.25$, $25/16$ | Kelvin–Voigt internal damping |
| String discretization / fixed thickness | $N$, $h_{\mathrm{th}}$ | $100$, $0.020$ | Fixed thickness (matches interactive real-time GUI) |
| Architecture | $n$, $H$, $K$ | $20$, $16$, $65$ | 2 inputs + 1 ref $\to$ 16 hidden $\to$ 1 output |
| Initial lengths / physical bounds | $L_0$, $[L_{\min}, L_{\max}]$ | $[36, 74]$, $[14, 178]$ | Plain physical units (aligned in `train.py` and `lessons.py`) |
| Integrator step / nominal durations | $\Delta t$, $T_{\mathrm{base}}$, $T_{\mathrm{branch}}$ | $0.18$, $140.0$, $55.0$ | Effective increment $0.5\Delta t$ (ODE times $70.0, 27.5$); `tol=0.0` on branches |
| Per-lesson frequency perturbation | `mistune` | $0.05$ | Applied during training; $0.0$ during test evaluation |
| Teacher push / dead-zone / step | $\beta$, $\theta_{\mathrm{teach}}$, $\eta$ | $2.0$, $35^\circ$, $1.5$ | Update limiter $\eta\tanh(10\,g)$; test threshold $45^\circ$ |

**Table I.** Physical and numerical parameters of the envelope model (`isonet/params.py`, `isonet/network.py`, `isonet/train.py`).

---

## 3. Theory: Contrastive Cancellation, Stability, and Observable Trade-Off

**3.1 Decomposition and exact cancellation.** For a string of length $L$ with end phasors $a,b$, the time-averaged elastic energy is

$$V=P(L)\,S\,[1+r(L)\,c],\qquad S=|a|^2+|b|^2,\quad c=\frac{2\,\mathrm{Re}(ab^*)}{S}\in[-1,1],\quad r=\frac{R}{P}.$$

For a uniform, spatially symmetric string, reversing the spatial coordinate leaves the cross-energy sum invariant under complex conjugation, so $R(L)$ and $r(L)$ are strictly real even with damping (verified to floating-point precision across the discrete grid in `isonet/theory.py`, with $\max|\mathrm{Im}\,R|/P < 10^{-16}$). With the end phasors frozen during the probe, $S$ and $c$ do not depend on $L$, so

$$\partial_L\ln V=\frac{P'}{P}+\frac{r'c}{1+rc}.$$

Both $P'/P$ and the amplitude factor $S$ drop out of the taught-minus-free contrast, leaving

$$g=-r'(L)\,\mathcal{A},\qquad \mathcal{A}=\frac{c_m-c_s}{(1+rc_m)(1+rc_s)},$$

where $m$ and $s$ denote the taught and free states. The non-logarithmic contrast $\partial_L V$ has no such cancellation (§3.4).

**3.2 The function $r(L)$.** Writing $\phi=qL$ with wavenumber $q=\omega\sqrt{\rho/T}$, the lossless limit is

$$r(\phi)=-\frac{2(\phi\cos\phi+\sin\phi)}{2\phi+\sin2\phi}.$$

Equivalently, $r = (E - O)/(E + O)$, where $E$ and $O$ are the time-averaged elastic energies of the symmetric (even) end-driven mode $(a,b) = (1,1)$ and the antisymmetric (odd) mode $(a,b) = (1,-1)$. Positivity of the elastic energy ($P\ge|R|$) gives $|r|\le1$. At $L^*=m\lambda/2$, $r^*=-(-1)^m$ is an extremum, so $r'(L^*)=0$. Expanding gives $r=-(-1)^m[1-x^2/2+O(x^3/m)]$ with $x=q(L-L^*)$, hence

$$r''(L^*)=(-1)^m q^2,\qquad r^*r''(L^*)=-q^2<0\ \text{for every } m.$$

Loss regularizes the resonance: $|r^*|<1$ and decreases with $m$. For the parameters of Table I, $r^*=-0.95,+0.90,-0.83,+0.76$ for $m=2,\dots,5$, with $r''$ reduced by 4.5–24% and the extremum of $r(L)$ shifted by $\le0.004\lambda$ (numerical, discrete string, $N=100$).

**3.3 Stability and second-order rectification.** Let $\epsilon=L-L^*$ and $\Delta c=c_m-c_s$. To first order in $\epsilon$,

$$\dot\epsilon=-r''\mathcal{A}^*\epsilon\quad\Rightarrow\quad L^*\text{ attracts iff } r''\mathcal{A}^*>0.$$

For even $m$ this requires $c_m>c_s$, and for odd $m$ it requires $c_m<c_s$. The discrete update $L\to L+\eta\tanh(10g)$ has linearized multiplier $m_L=1-10\eta\kappa$ with $\kappa=r''\mathcal{A}^*$. At $\omega = 3.0$ ($\eta=1.5$, $q^2=0.0294$), the local approach is monotone for $|\mathcal{A}^*|<2.27$ and oscillatory for $2.27<|\mathcal{A}^*|<4.54$; these $|\mathcal{A}^*|$ thresholds scale as $1/\omega^2$ (e.g., at $\omega = 3.75$, $q^2 \approx 0.0459$ and the monotone threshold lowers to $|\mathcal{A}^*|\approx 1.45$). Beyond $|\mathcal{A}^*|=4.54$ (at $\omega=3.0$), linear stability of the fixed point is lost ($m_L < -1$); numerical iteration exhibits a period-2 oscillation bounded in amplitude by $\eta/2\approx0.02\lambda$ (for example, $\pm 0.016\lambda$ at $\mathcal{A}^*=6$).

When the taught state fluctuates around a given free-state correlation $c_s$ with conditional moments $\mathbb{E}[\Delta c\mid c_s]$ and $\mathbb{E}[(\Delta c)^2\mid c_s]$, expanding $h(c)=r'c/(1+rc)$ to second order (vibrational averaging, i.e., Jensen) gives the local mean drift

$$\frac{\dot\epsilon}{\epsilon}=\frac{r''}{(1+rc_s)^2}\Big[-\mathbb{E}[\Delta c\mid c_s]+\frac{r\,\mathbb{E}[(\Delta c)^2\mid c_s]}{1+rc_s}\Big].$$

Therefore, at fixed $c_s$, the mean restoring coefficient is stabilizing iff

$$(-1)^m\,\mathbb{E}[\Delta c\mid c_s]>-\frac{|r|\,\mathbb{E}[(\Delta c)^2\mid c_s]}{1+rc_s},\qquad\text{valid for } |\Delta c|\ll 1+rc_s.$$

*(Note: distinguishing a zero conditional mean $\mathbb{E}[\Delta c\mid c_s]=0$ from an approximate unconditional mean $\langle \Delta c\rangle\approx0$ matters when $c_s$ itself fluctuates; moreover, a positive mean restoring coefficient indicates local drift stabilization rather than a complete proof of stochastic asymptotic stability.)*

The two moments play different roles under the derived small-fluctuation condition ($|\Delta c| \ll 1 + r c_s$):
- **First moment (parity selection).** A consistent teacher produces a task-dependent bias that favors one parity over the other. This is the mechanism proposed for Group A.
- **Second moment (symmetric stabilization).** Because $r^*r''<0$ at every harmonic, the second-order term favors stabilization at all $m$ under these conditions. Under randomized targets (Group B1) with near-zero mean bias, fluctuations stabilize harmonic clustering without task selection.

The expansion fails near lock-in ($c_s\to\pm1$, $1+rc_s\to0$), where only the loss-regularized exact expression applies. Direct link-level measurements of $c_s$, $\Delta c$, and $r''\mathcal{A}$ test this account in §4.3.

**3.4 Observable trade-off and gradient mismatch.** With $z=(\mathrm{Re}\,u,\mathrm{Im}\,u)$, the steady-state Jacobian splits as $J=S_J+\Omega$ (symmetric dissipative/saturating part $S_J$ plus antisymmetric reactive part $\Omega$). The exact adjoint solves $J^{T}\nu=\partial\mathcal L/\partial z$, while an EP-like estimate would use $J^{-1}$. They coincide only if $\Omega=0$. On small test networks ($H=6$, 4 nets at random lengths, preliminary; `experiments/stability_theory.py`), the cosines were:

| Comparison | cos |
|---|---:|
| exact vs EP-like (effect of $\Omega$) | $+0.44$ |
| EP-like vs $g_{\ln V}$ | $+0.31$ |
| EP-like vs $g_V$ | $+0.74$ |
| exact vs $g_V$ | $+0.52$ |
| exact vs $g_{\ln V}$ | $+0.12$ |

Both $\Omega\neq0$ and the choice of observable reduce alignment. Lack of alignment is not what prevents $\partial_L V$ from working. Its contrast contains

$$\Delta\partial_L V \ni P'(L)\,\Delta S\,(1+rc),$$

where the amplitude change $\Delta S$ is first order in the teaching signal and $P'\ne0$ at $L^*$. Thus $\partial_L V$ does not generally preserve harmonic fixed points and does not attract lengths to them (leaving the distribution near the uniform-random expectation, $d_{\mathrm{harm}}=0.127\lambda$ vs. $0.125\lambda$ uniform, 0/24; active repulsion to quarter-wave anti-resonances occurs instead in non-contrastive Group D, §4.1). Removing $P'$ ($P=\text{const}$) restores harmonic clustering ($d_{\mathrm{harm}}=0.013\lambda$, §4.3).

**3.5 Wave-medium mapping (formal analogy; not simulated).** The string equation at fixed $\omega$, $(T+i\omega\eta_s)y''+(\omega^2\rho-i\omega\gamma)y=0$ with $\eta_s=\rho\cdot\eta_{\mathrm{in}}$ and $\gamma=\rho\cdot\gamma_{\mathrm{air}}$, equals the telegrapher equation $V''=Z'Y'V$. Quantities are defined up to an impedance-level rescaling $\alpha^2$.

| String | RLC line | Acoustic tube (area $S_{\mathrm{tube}}$) |
|---|---|---|
| $\rho$ | shunt $C'$ | $S_{\mathrm{tube}}/(\rho_0 c^2)$ |
| $1/T$ | series $L'$ | $\rho_0/S_{\mathrm{tube}}$ |
| $\rho\cdot\gamma_{\mathrm{air}}$ | shunt $G'$ | wall/thermal loss |
| $\rho\cdot\eta_{\mathrm{in}}$ | conductance $1/R_p$ in parallel with $L'$ | not a series viscous $R'$ |
| $\lambda=2\pi\sqrt{T/\rho}/\omega$ | $2\pi/(\omega\sqrt{L'C'})$ | $2\pi c/\omega$ |

The Kelvin–Voigt branch corresponds to a parallel $R$–$L$ element, not the usual series $R'$ of an RLC line or the viscous series resistance of an acoustic tube; those cases would require an additional model.

**3.6 Relation to known methods.** Three structural analogies apply and should be stated plainly:
1. **Contrastive Hebbian / Coupled Learning:** the update has the form $-[\partial_\theta\Phi_m-\partial_\theta\Phi_s]$ with $\Phi=\ln V$, a non-standard observable not shown to be the gradient of a network objective.
2. **Pound–Drever–Hall (PDH)-type dispersive discriminator:** $r'(L)$ is odd about each resonance with slope $r''$, analogous to a locking error signal; what is specific here is that the teacher selects which parity locks without a prescribed setpoint.
3. **Vibrational / Jensen averaging:** the second-order term is standard noise-induced drift; what is specific is $r^*r''=-q^2<0$ at every harmonic.

The reduced model $P(1+rc)$ with $r\approx-0.92\cos qL$ reproduces the full network behavior (§4.3), so the quantization algebra is generic for such forms. The wave physics supplies the form of $r$, the bound $|r|\le1$, the medium-set wavelength $\lambda$, and the non-gradient reactive structure $\Omega$.

---

## 4. Numerical Results

### 4.1 Multi-seed XOR learning and separation of four dynamical regimes

Across $5$ independent random seeds ($5 \times 24 = 120$ networks, `experiments/final_verification.py`) under the equal-duration contrastive protocol, **91/120 networks (75.8%)** achieve 100% XOR accuracy across all $16$ random initial phase starts (per-seed counts: `19, 19, 15, 18, 20 / 24`, mean `18.2 ± 1.7 / 24`; mean accuracy **`0.962 ± 0.009`**; mean harmonic distance **`0.0019 λ`**).

Table II and Fig. 2 compare this baseline against four decisive controls on the identical architecture ($H = 16$, fixed $h_{\mathrm{th}} = 0.020$, $B = 24$):
- **Null controls (`a`, `b1–b3`):** snapping random initial lengths to the nearest $0.5\lambda$ without learning yields **0/24** (`0.358`); replacing the local $\ln V$ slope with random $\pm 1$ signs under the identical $>35^\circ$ teacher gate and $\tanh$ limiter likewise yields **0/24** (`0.213–0.290`). Neither harmonic quantization alone nor error-gated random search solves XOR.
- **Teacherless descent (`Group D`, XOR patterns):** directly minimizing $\ln V$ or $V$ without a teacher across the four XOR input patterns drives all strings **away** from resonances to quarter-wave anti-resonances (`dist = 0.2295λ` for $\ln V$, `0.2431λ` for $V$; **0.0%** at all harmonics). Endpoint phase measurements show a self-consistent quadrature distribution centered at $|\Delta\phi| = 89.7^\circ$ ($\ln V$, `45.9%` in $[70^\circ, 110^\circ]$) and $90.0^\circ$ ($V$, `66.3%` in $[70^\circ, 110^\circ]$), matching the isolated-string fixed-$\Delta\phi$ minimum at $1.249\lambda, 1.749\lambda$ (Fig. 1(b), Fig. 2(b)). This quarter-wave trapping is specific to the conflicting-pattern regime: in $V = P\,S\,(1 + r\,c)$, resonant minima require $|c| \approx 1$ so that $1 + rc \to 0$ offsets the resonant peak of $P(L)$, whereas across XOR's conflicting patterns $\langle c \rangle \approx 0$ and the minima of $P(L)$ dominate. When only a single fixed pattern is clamped (`experiments/single_pattern_relax.py`, $B=24$), non-contrastive descent does produce harmonic organization (`58.6%` of strings within $0.05\lambda$ of a harmonic for $V$, `86.3%` for $\ln V$) and `100.0%` free recall after releasing the output, whereas the same non-contrastive update across XOR's four conflicting patterns collapses to `0.0%` harmonics (`98.9–100.0%` quarter-wave anti-resonances) and chance-level recall (`47.9–50.0%`).
- **Reference trajectory gradient (`BPTT + Adam`):** exact reverse-mode differentiation through the finite-time ODE integrator (`experiments/bptt_reference.py`, verified against finite differences to median relative error $1.35\times 10^{-3}$; Adam `lr = 0.15`, 250 steps, `mistune = 0`) achieves **`0.940`** mean accuracy (`7/24` at 100% under this unoptimized budget) **without quantizing string lengths** (`dist = 0.1285λ`, uniform random expectation $0.125\lambda$; Fig. 2(d)). This demonstrates that harmonic organization is a property of the $\ln V$ adaptation rule rather than a requirement of XOR. Along actual $\partial_L \ln V$ training trajectories ($B=24$, $H=16$), cosine alignment with the BPTT gradient remains near zero (`+0.090` at step 0 $\to$ `-0.047` at step 499; sign agreement `53.8–55.5%`).

| Experiment (`XOR`, $H=16$, fixed $h_{\mathrm{th}}=0.020$) | 100% (16 starts) | Mean acc. | Dist. to $0.5\lambda$ | Outcome / Regime |
|---|---:|---:|---:|---|
| **Clean $\partial_L \ln V$ (equal duration, 5 seeds)** | **91/120 (75.8%)** *(15–20/24)* | **`0.962 ± 0.009`** | **`0.0019 λ`** | Quantizes & solves XOR |
| Control `a`: Snapped random lengths (no learning) | 0/24 | 0.358 | `0.0000 λ` | Quantization alone fails |
| Control `b1–b3`: Random sign + same $>35^\circ$ gate + $\tanh$ | 0/24 | 0.213–0.290 | `0.121–0.123 λ` | Error-gated noise fails |
| Control `c`: Reference BPTT + Adam (`lr=0.15`, 250 steps) | 7/24 *(reference only)* | **0.940** | **`0.1285 λ`** | Learns **without** quantizing |
| Control `d` (Group D): Teacherless descent ($\ln V$ / $V$) | 0/24 | 0.382–0.455 | **`0.230–0.243 λ`** | Quadrature trap (XOR patterns; $\lvert\Delta\phi\rvert \approx 90^\circ$, 0% at harmonics) |

**Table II.** Multi-seed clean XOR performance and null/reference controls (`experiments/null_controls.py`, `experiments/bptt_reference.py`, `experiments/final_verification.py`).

![Separation of four dynamical regimes in length and phase distributions](../figures/fig2_four_regimes.png)  
**Figure 2.** Separation of four dynamical regimes under equal-duration contrast ($H = 16$, $B = 24$). **(a)** Contrastive $\partial_L \ln V$ with XOR teacher collapses uniform initial lengths $L_0$ onto $1.0\lambda, 1.5\lambda, 2.0\lambda$ (`dist = 0.0022λ`). **(b)** Teacherless descent (`Group D`, XOR patterns) collapses onto quarter-wave anti-resonances ($1.25\lambda, 1.75\lambda$; inset: endpoint $|\Delta\phi|$ centered at $89.7^\circ$). **(c)** Contrastive $\partial_L \ln V$ with randomized targets (`Group B1`) quantizes sharply to new harmonics (`0.0105λ₂`) while scoring `0/24`. **(d)** Reference BPTT + Adam solves XOR (`0.940`) without quantizing (`0.1285λ`). *(Generated by `make_figures.py`, AI-assisted preparation.)*

### 4.2 Frequency-jump controls: separating geometric organization from functional selection

To separate geometric harmonic self-organization from supervised functional selection, we pre-trained $24$ networks at $\omega_1 = 3.00$ ($\lambda_1 = 36.67$), duplicated the trained lengths, shifted the driving frequency to $\omega_2 = 3.75$ ($\lambda_2 = 29.33$) or $\omega_2 = 2.25$ ($\lambda_2 = 48.89$) without notifying the learning rule, and compared four groups across two binary tasks (**XOR** and **NAND**, Table III and Fig. 3):
- **Group A (task teacher, uninformed):** equal-duration $\partial_L \ln V$ with the true task targets.
- **Group B1 (randomized targets, matched intervention rate):** random $\pm 1$ targets per lesson, with teacher intervention probability matched step-by-step to Group A's logged rate.
- **Group C (nearest-harmonic snap, informed):** direct projection of every string to the nearest $0.5\lambda_2$ multiple (which alters parity classes).
- **Group C2 (same-class snap, informed):** direct projection to the nearest $0.5\lambda_2$ multiple preserving each string's original even/odd class.

| Task & frequency jump ($B=24$, equal duration) | Pre-jump | Post-jump | **A (task teacher)** | **B1 (random, matched)** | **C (nearest snap)** | **C2 (same-class snap)** |
|---|---:|---:|---:|---:|---:|---:|
| **XOR $3.00 \to 3.75$** | 18/24 (0.952) | 0/24 (0.405) | **12/24 (0.907)** `d=0.0021λ₂` | 0/24 (0.205) `d=0.0105λ₂` | 0/24 (0.534) | **22/24 (0.991)** |
| **XOR $3.00 \to 2.25$** *(honest limit)* | 18/24 (0.952) | 0/24 (0.490) | **3/24 (0.676)** `d=0.0083λ₂` | 0/24 (0.258) `d=0.0235λ₂` | 0/24 (0.596) | **5/24 (0.783)** |
| **NAND $3.00 \to 3.75$** | 24/24 (1.000) | 0/24 (0.162) | **24/24 (1.000)** `d=0.0181λ₂` | 0/24 (0.174) `d=0.0513λ₂` | 1/24 (0.423) | **24/24 (1.000)** |
| **NAND $3.00 \to 2.25$** | 24/24 (1.000) | 0/24 (0.382) | **24/24 (1.000)** `d=0.0310λ₂` | 0/24 (0.299) `d=0.0702λ₂` | 12/24 (0.858) | **19/24 (0.977)** |

**Table III.** Four frequency-jump control suites under clean equal-duration contrast (`experiments/final_verification.py`).

Three conclusions follow directly:
1. **Experimental separation of organization and task learning:** on XOR $3.00 \to 3.75$, **Group B1** reorganizes tightly around the new harmonics (`dist = 0.0105λ₂`) yet achieves **0/24** (`0.205`), whereas **Group A** achieves **12/24** (`0.907`, `dist = 0.0021λ₂`) and reverses the rounded parity class of `22.9%` of strings relative to Group C (`0/24`, `0.534`).
2. **Role of parity preservation (`C2`):** on the $3.00 \to 3.75$ jump for both tasks, `C2` reaches `22/24` (XOR) and `24/24` (NAND), consistent with integer/half-integer parity classes encoding the solution; `Group A` is less reliable than the wavelength-informed `C2` on XOR $3.00 \to 3.75$, but requires no wavelength knowledge and exceeds `C2` on NAND $3.00 \to 2.25$ (`24/24` vs `19/24`).
3. **Failure of computation despite harmonic organization (`XOR 3.00 → 2.25`):** on the downward XOR jump, `Group A` still clusters tightly around the new harmonics (`0.0083λ₂`) yet recovers only `3/24` (`0.676`), and even `C2` drops to `5/24` (`0.783`), possibly because stronger low-$\omega$ coupling alters network stability.

![Four frequency-jump control experiments across XOR and NAND](../figures/fig3_frequency_jumps.png)  
**Figure 3.** Functional recovery **(a)** and harmonic re-alignment **(b)** across all four frequency-jump suites (`experiments/final_verification.py`, equal-duration contrast). Bar labels show exact 100%-network counts out of 24. *(Generated by `make_figures.py`, AI-assisted preparation.)*

### 4.3 Stability verification and observable ablation ($V$ vs. $\ln V$ vs. $P = \text{const}$)

Direct link-level measurements during XOR $3.00 \to 3.75$ (`experiments/stability_empirical.py`, Fig. 4(b)) confirm the stability mechanism of §3.3 (reporting **sample means** for $r''\cdot\Delta c$ and $r''\cdot\mathcal{A}$, and **sample medians** for the per-link discrete multiplier $m_L = 1 - 10\eta\,r''\mathcal{A}$, because heavy-tailed spikes near $1+rc \to 0$ raise the mean curvature above the median value):
- In **Group B1** (random targets), free endpoint correlations average $c_s \approx +0.36$ (even) and $-0.33$ (odd)—far from lock-in ($\pm 1$)—and the linear numerator has essentially zero mean stabilizing bias (mean $r''\cdot\Delta c = +0.00021$ even, $+0.00004$ odd; `-0.00012` late odd). Yet the nonlinear denominator $1/((1+rc_m)(1+rc_s))$ amplifies fluctuations by more than two orders of magnitude into a net positive mean curvature (mean $r''\cdot\mathcal{A} = +0.0238$ even, $+0.0105$ odd; median discrete multiplier $m_L = +0.93$ to $+0.99$, with $m_L < -1$ in only `1.5–5.3%` of cases).
- In **Group A** (XOR teacher), coherent first-order task bias (mean $r''\cdot\Delta c = +0.00081$ to $+0.00103$) adds on top of the denominator stabilization (mean $r''\cdot\mathcal{A} = +0.0195$ to $+0.0276$; median $m_L = +0.81$ to $+0.91$).

Finally, Table IV and Fig. 4(a,c) summarize the observable ablation (`experiments/observable_ablation.py`), keeping the physical dynamics $M(\mathbf{L})$ identical while modifying only the local update observable:

| Local update rule (identical string physics $M(\mathbf{L})$, $B=24$) | XOR from scratch ($\omega=3.0$) | Jump $3.0 \to 3.75$ (Group A) | Jump $3.0 \to 3.75$ (Group B1) |
|---|---:|---:|---:|
| **1. Full $\partial_L \ln V$** | **19/24 (0.958)** `d=0.0021λ` | **12/24 (0.907)** `d=0.0021λ₂` | 0/24 (0.205) **`d=0.0105λ₂`** |
| **2. Full $\partial_L V$ (no log)** | 0/24 (0.083) `d=0.1266λ` | 0/24 (0.086) `d=0.1097λ₂` | 0/24 (0.008) `d=0.1319λ₂` |
| **3. $P=\text{const}$, keep $S$ (no log)** | 3/24 (0.613) `d=0.0128λ` | **19/24 (0.922)** `d=0.0085λ₂` | 0/24 (0.193) `d=0.0365λ₂` |
| **4. $P=\text{const}, S=1$ ($-r'\Delta c$, no $1/(1+rc)$)** | 5/24 (0.623) `d=0.0218λ` | **15/24 (0.926)** `d=0.0123λ₂` | 0/24 (0.279) `d=0.0671λ₂` |
| **5. Reduced $\ln(1 - 0.92\cos qL)$** *(uses $\lambda$)* | **19/24 (0.957)** `d=0.0003λ` | **11/24 (0.878)** `d=0.0000λ₂` | 0/24 (0.205) **`d=0.0101λ₂`** |

**Table IV.** Observable ablation separating $P'(L)$, amplitude factor $S$, and the nonlinear denominator $1/(1+rc)$ (`experiments/observable_ablation.py`, equal-duration contrast). Note: from-scratch runs draw $L_0$ with `rng(42)` and initialize each rule's training loop with a fresh `rng(42)` (`19/24` for Row 1, compared to `18/24` when $L_0$ and training share a single `rng(42)` stream in Table III / `experiments/final_verification.py`). Rows 1 and 5 independently produce `0.2051` mean B1 accuracy under the shared intervention schedule.

![Observable ablation, Jensen rectification, and gradient-alignment trade-off](../figures/fig4_observable_ablation_and_stability.png)  
**Figure 4.** **(a)** Observable ablation across XOR from scratch and the upward frequency jump (`experiments/observable_ablation.py`). **(b)** Direct link-level comparison of sample-mean $r''\cdot\Delta c$ (numerator) versus $r''\cdot\mathcal{A}$ (full $\ln V$) in Groups A and B1 (`experiments/stability_empirical.py`). **(c)** Contrast between gradient cosine alignment ($H=6$, §3.4) and full-network functional/harmonic performance ($H=16$) for $\partial_L V$ versus $\partial_L \ln V$. *(Generated by `make_figures.py`, AI-assisted preparation.)*

---

## 5. Discussion, Limitations, and Outlook

The central result of this study is that the physical dynamics of a network do not uniquely determine the geometric attractors of its adaptation process. The observable used to construct the local update rule also plays a determining role.

For the resonant connections considered here, the logarithmic transformation removes the common contribution $P'(L)/P(L)$ from the contrastive derivative and normalizes the overall endpoint intensity. The remaining nonlinear dependence on endpoint correlations allows fluctuations to generate a systematic contribution to harmonic stability. This provides an explanation for the observed harmonic organization under randomized teaching targets, in the absence of successful task learning.

The observable ablation supports this interpretation. Removing the geometry-dependent prefactor from the update restores substantial harmonic organization even without logarithmic normalization. Retaining the nonlinear denominator further sharpens the harmonic distribution under randomized targets and improves XOR learning from continuously distributed initial lengths (while slightly increasing trapping on pre-quantized jump states, where rules 3–4 recover `15–19/24` versus `12/24` for full $\ln V$). A reduced cosine-based adaptation rule reproduces several features of the full model, suggesting that the mechanism does not depend on every detail of the string impedance. This reduced control, however, explicitly uses the wavelength and is not an autonomous wavelength-independent learning rule. Because removing $P(L)$ also alters update magnitude prior to the $\tanh$ limiter, these ablations support the proposed roles of geometric cancellation and nonlinear normalization rather than establishing complete orthogonal isolation of every factor.

Importantly, these findings do not establish an exact correspondence with equilibrium propagation. The reactive component of the oscillator coupling contributes to an asymmetric real-state Jacobian, while logarithmic normalization introduces an additional departure from conventional energy-based gradient estimation. The observed weak alignment with reference loss gradients is therefore not unexpected. The simulations establish neither computational superiority over backpropagation through time nor an alternative method for recovering its gradients.

Several limitations distinguish the present numerical mechanism from an autonomous physical implementation.

First, the corrected protocol uses equal-duration counterfactual trajectories initialized from the same post-transient state. This eliminates contamination from unequal evolution times but requires numerical duplication or reproducible preparation of the system. Furthermore, the local elastic-energy derivative is evaluated while holding the endpoint phasors fixed. Exploratory measurements using freely evolving endpoints were unsuccessful: mechanical length probing produced perfect XOR classification in only 9 of 24 networks, while alternative observables based on the instantaneous Lagrangian and radiation pressure failed in all 24 cases. These preliminary tests have not yet been packaged as independently reproducible experiments.

Second, harmonic organization does not guarantee computational functionality. For a downward frequency change from $\omega = 3.0$ to $2.25$, only 3 of 24 supervised networks recover perfect XOR classification despite renewed harmonic clustering. Even an informed control preserving the original integer or half-integer harmonic classes succeeds in only 5 of 24 networks. In addition, 29 of 120 networks trained from scratch fail to achieve perfect XOR classification, corresponding to approximately 24% of the tested population. Inspection of the 6 unsuccessful networks in the `seed=42` multi-seed batch (`18/24` in `experiments/final_verification.py`, where $L_0$ and training share one RNG stream) showed correct output signs on all four XOR cases with tight harmonic clustering (`0.0013–0.0037λ`) but insufficient angular margin on one case; trapping in resonant configurations with insufficient computational margins is therefore a proposed explanation for these failures, rather than an independently established classification of every unsuccessful network.

Third, the training protocol includes finite integration times, frequency perturbations (`mistune = 0.05`), a teacher-intervention threshold ($35^\circ$), bounded length updates, and angular classification ($45^\circ$) without a minimum output-amplitude criterion. Its results are therefore conditional on these modeling choices. Earlier exploratory depth, continuous-task, and three-bit parity tests employed a legacy adaptation protocol and are omitted from this release; they cannot establish the scaling properties of the corrected rule.

Fourth, the envelope formulation (`isonet/theory.py`) assumes linear small-amplitude transverse wave propagation, which limits its regime of validity relative to simulated 2D nonlinear tension-only elastic strings (`MovingIsoNet(..., full=True)`, `N = 100`; `experiments/nonlinear_2d_validation.py`; these remain numerical simulations rather than experimental physical hardware). On a single driven 2D string across $L \in [0.5\lambda, 2.0\lambda]$ at the nominal amplitude $A = 0.1$, median deviations from linear theory are small (`0.42%` in elastic energy, `0.79%` in endpoint force), but $\partial_L \ln V$ already reverses sign at high-$Q$ resonance peaks (overall sign agreement `66.7%`, cosine `+0.923`, max force error `7.8%`). At larger amplitudes ($A = 0.5$ and $A = 1.0$), resonant discrepancies grow substantially (max energy error `43.7%` and `69.5%`, max force error `67.2%` and `84.9%`, $\partial_L \ln V$ cosine `+0.272` and `+0.262`, sign agreement `38.1%` and `28.6%`), consistent with geometric stiffening (increased tension at larger transverse slopes; not independently isolated against a linearized-stiffness 2D control). Consistent with this amplitude boundary, transfer validation of 8 previously trained linear-model XOR networks onto simulated 2D nonlinear elastics (`16` trials each, using a CFL-safe time step in `check_moving`) retains perfect classification at $A = 0.1$ (`8/8` perfect, `128/128 = 100.0%`), whereas at $A = 0.5$ output phases shift by roughly $45^\circ\text{–}55^\circ$ relative to $A = 0.1$ (consistent with faster wave propagation under higher tension) and performance degrades to `2/8` perfect (mean `78.1%`). These results demonstrate limited transferability of previously trained configurations, not successful training from scratch in the nonlinear model. Furthermore, providing reproducible diagnostic support for the exploratory free-endpoint failures noted in the first limitation (`9/24` and `0/24`), a 4-rung single-step update-vector alignment comparison from initial states ($A = 0.1$, 3 seeds; measuring local update alignment rather than long-term training) contrasts Rung 1 (the linear-envelope reference `IsoNet`) against three 2D nonlinear variants: Rung 2 (simulated 2D nonlinear elastics with equal-duration branches and fixed-endpoint 2D energy probes) retains strong alignment (`cos = +0.782` to `+0.926`, sign agreement `84.6–93.8%`, zero quiet-example leak), Rung 3 (removing the counterfactual branch in favor of single-copy sequential evolution with fixed-endpoint 2D probes) degrades alignment (`cos = +0.456` to `+0.761`, sign agreement `72.3–81.5%`, quiet leak `0.13–0.38`), and Rung 4 (sequential 2D evolution with simultaneous live free-endpoint length perturbation $L \pm 0.20$ across all 65 strings) overwhelms the contrastive signal (`cos = +0.007` to `+0.249`, sign agreement `56.9–63.1%`, quiet leak `0.43–2.76`, update norm `4–6×` larger than Rungs 1–2). Note that Rung 4 combines freeing the endpoints with perturbing all 65 strings simultaneously, so it does not isolate single-string perturbation. Consequently, training from scratch on autonomous live 2D nonlinear strings remains an open problem, and all training results in this note apply strictly to the small-amplitude linear-string regime.

Future investigations should distinguish the existence of harmonic stationary points from their stochastic stability and their computational robustness, particularly under changes in damping, frequency, and network architecture. The main experimental challenge is to obtain the required local relative-energy sensitivity without freezing the endpoint dynamics.

The present results identify a mechanism of observable-dependent geometric adaptation in a simulated physical network. They do not yet establish a general-purpose or experimentally realized physical learning architecture.

---

## AI Use Disclosure

This study was conceived and directed by Erasmo Calzadilla, an independent researcher. Generative artificial intelligence tools were used substantively throughout the investigation:

- **Google Gemini (`Gemini Neon`, accessed via Antigravity, December 2026)** assisted with simulation development, implementation of numerical controls, data analysis, figure preparation (`make_figures.py`), and literature searches.
- **OpenAI ChatGPT (`Sol 6.2`, December 2026)** assisted with adversarial literature searches, source verification, independent code auditing, mathematical analysis, numerical diagnostic tests, and manuscript drafting (Abstract, Sections 1 and 5, References).
- **Anthropic Claude (`Sonnet 5.5`, December 2026)** assisted with analytical derivations, adjoint gradient comparisons, stability analysis, design and interpretation of control experiments, and drafting of Section 3.

The human author conceived the physical system, established the research questions and zero-heuristic evaluation criteria, ran interactive tests, and coordinated independent cross-checking of analytical and numerical results across the three AI systems. All computational procedures, verification scripts, and documented limitations are archived in the accompanying repository (`https://github.com/erioxcuba/wave-network-boolean-harmonics`). Cross-checking by multiple AI systems does not constitute independent human scientific peer review.

No AI system is listed as an author. Responsibility for the scientific claims, computational procedures, references, and final manuscript remains solely with the human author.

---

## References

### Physical learning, oscillator networks, and wave-based computing
[1] M. Stern, D. Hexner, J. W. Rocks, and A. J. Liu, *Supervised Learning in Physical Networks: From Machine Learning to Learning Machines*, Physical Review X **11**, 021045 (2021). DOI: `10.1103/PhysRevX.11.021045`.  
[2] L. E. Altman, M. Stern, A. J. Liu, and D. J. Durian, *Experimental demonstration of coupled learning in elastic networks*, Physical Review Applied **22**, 024053 (2024). DOI: `10.1103/PhysRevApplied.22.024053`.  
[3] Q. Wang, C. C. Wanjura, and F. Marquardt, *Training coupled phase oscillators as a neuromorphic platform using equilibrium propagation*, Neuromorphic Computing and Engineering **4**, 034014 (2024). DOI: `10.1088/2634-4386/ad752b`.  
[4] Q. Wang, C. C. Wanjura, and F. Marquardt, *Dependence of Equilibrium Propagation Training Success on Network Architecture*, arXiv:2601.21945 (2026), preprint.  
[5] T. Rageau and J. Grollier, *Training and synchronizing oscillator networks with Equilibrium Propagation*, Neuromorphic Computing and Engineering **5**, 034008 (2025). DOI: `10.1088/2634-4386/adebaa`.  
[6] M. Berneman and D. Hexner, *Equilibrium Propagation for Dissipative Dynamics*, Advanced Intelligent Systems **8**, e202501310 (2026); originally arXiv:2506.20402 (2025). DOI: `10.1002/aisy.202501310`.  
[7] K. Sajnok and M. Matuszewski, *Near-Equilibrium Propagation Training in Nonlinear Wave Systems*, PRX Intelligence **1**, 013022 (2026). DOI: `10.1103/qd75-znrn`.  
[8] A. E. Scurria, D. Vanden Abeele, B. M. Mognetti, and S. Massar, *Equilibrium Propagation for Non-Conservative Systems*, Proceedings of the 43rd International Conference on Machine Learning, PMLR **306**, 108646–108668 (2026).  
[9] C. C. Wanjura and F. Marquardt, *Fully nonlinear neuromorphic computing with linear wave scattering*, Nature Physics **20**, 1434–1440 (2024). DOI: `10.1038/s41567-024-02534-9`.  
[10] S. Thakkar and A. Grbic, *Wave-based Neuromorphic Circuit Networks: Tunable 2D Transmission-Line Metamaterials*, arXiv:2606.00194 (2026).  
[11] S. Dillavou, M. Guzman, A. J. Liu, and D. J. Durian, *Understanding and embracing imperfection in physical learning networks*, PRX Intelligence (accepted November 4, 2026); originally arXiv:2505.22887 (2025). DOI: `10.1103/1gpd-w9sc`.  
[12] K. Takata, A. Marandi, R. Hamerly, Y. Haribara, D. Maruo, S. Tamate, H. Sakaguchi, S. Utsunomiya, and Y. Yamamoto, *A 16-bit Coherent Ising Machine for One-Dimensional Ring and Cubic Graph Problems*, Scientific Reports **6**, 34089 (2016). DOI: `10.1038/srep34089`.

### Wave-mediated self-organization and adaptive resonators
[13] M. M. Burns, J.-M. Fournier, and J. A. Golovchenko, *Optical binding*, Physical Review Letters **63**, 1233 (1989). DOI: `10.1103/PhysRevLett.63.1233`.  
[14] M.-T. Wei, J. Ng, C. T. Chan, and H. D. Ou-Yang, *Lateral optical binding between two colloidal particles*, Scientific Reports **6**, 38883 (2016). DOI: `10.1038/srep38883`.  
[15] N. St. Clair, D. Davenport, A. D. Kim, and D. Kleckner, *Dynamics of acoustically bound particles*, Physical Review Research **5**, 013051 (2023). DOI: `10.1103/PhysRevResearch.5.013051`.  
[16] A. Dorsel, J. D. McCullen, P. Meystre, E. Vignes, and H. Walther, *Optical Bistability and Mirror Confinement Induced by Radiation Pressure*, Physical Review Letters **51**, 1550 (1983). DOI: `10.1103/PhysRevLett.51.1550`.  
[17] M. A. Bukhari and O. R. Barry, *Towards a self tuning sliding mass metastructure*, Scientific Reports **11**, 21630 (2021). DOI: `10.1038/s41598-021-00526-w`.  
[18] V. Pyragas and K. Pyragas, *Adaptive modification of the delayed feedback control algorithm with a continuously varying time delay*, Physics Letters A **375**, 3866–3871 (2011). DOI: `10.1016/j.physleta.2011.08.072`.  
[19] S. Ruschel, E. Hristov, H. G. E. Meijer, S. Coombes, and R. Nicks, *Switching between Collective Network Dynamics driven by Time-Delay Plasticity*, arXiv:2605.23520v2 (2026), preprint.  
[20] M. Hermans, B. Schrauwen, P. Bienstman, and J. Dambre, *Automated Design of Complex Dynamic Systems*, PLOS ONE **9**, e86696 (2014). DOI: `10.1371/journal.pone.0086696`.

### Fluctuation-induced ordering and synchronization
[21] C. Van den Broeck, J. M. R. Parrondo, and R. Toral, *Noise-Induced Nonequilibrium Phase Transition*, Physical Review Letters **73**, 3395 (1994). DOI: `10.1103/PhysRevLett.73.3395`.  
[22] J.-N. Teramae and D. Tanaka, *Robustness of the Noise-Induced Phase Synchronization in a General Class of Limit Cycle Oscillators*, Physical Review Letters **93**, 204103 (2004). DOI: `10.1103/PhysRevLett.93.204103`.
