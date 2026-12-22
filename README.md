# Wave-Network Boolean Harmonics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25539678.svg)](https://doi.org/10.5281/zenodo.25539678)

Companion code, reproducible experiments, figures, and Technical Note for:

> **Fluctuation-Induced Harmonic Selection and Observable-Dependent Attractors in Adaptive Wave-Coupled Oscillator Networks**  
> Erasmo Calzadilla — Independent Researcher (Technical Note, December 2026)  
> DOI: [`10.5281/zenodo.25539678`](https://doi.org/10.5281/zenodo.25539678)

---

## Overview

This repository investigates how the choice of a local contrastive observable shapes parameter attractors in a network of isochronous Stuart–Landau oscillators coupled by finite-length damped elastic strings ($H = 16$ hidden oscillators, $K = 65$ bidirectional connections of fixed thickness and continuously adaptable geometric length $L_k > 0$).

Each string updates its length solely from the difference between its local logarithmic elastic-energy derivatives under supervised and free dynamics:

$$\Delta L_k = \eta\,\tanh\!\big(10\,g_k\big), \qquad g_k = -\left\langle \left.\frac{\partial \ln V_k}{\partial L_k}\right|_{\text{taught}} - \left.\frac{\partial \ln V_k}{\partial L_k}\right|_{\text{free}} \right\rangle_{\text{examples}}.$$

Key findings documented in [`manuscript/TECHNICAL_NOTE.md`](manuscript/TECHNICAL_NOTE.md):
- **Observable-dependent attractors:** Under equal-duration contrastive evolution, $\partial_L \ln V$ cancels the common geometry factor $P'(L)/P(L)$ and normalizes endpoint intensity, producing sharp harmonic clustering near $m\lambda/2$ (`0.0019 λ`) and `91/120` (`75.8%`, mean `0.962`) XOR solutions across 5 random seeds—without ever supplying the wavelength $\lambda$ to the learning rule. Contrastive $\partial_L V$ (no logarithm) fails (`0/24`, `0.127 λ`).
- **Separation of geometric organization from task learning:** Under frequency jumps ($\omega: 3.00 \to 3.75$ and $3.00 \to 2.25$) on XOR and NAND, randomized teaching targets (`Group B1`) still quantize string lengths near the new harmonics via second-order fluctuation rectification while scoring `0/24`, whereas a consistent task teacher (`Group A`) selects task-compatible harmonic parities.
- **Not exact equilibrium propagation:** The rule exhibits weak alignment with reference trajectory gradients (`BPTT + Adam` solves XOR without quantizing, `0.1285 λ`). An autonomous single-copy physical probe without fixed-endpoint evaluation remains an open challenge.

---

## Repository Structure

```text
wave-network-boolean-harmonics/
├── isonet/                          # Core physical model, wave tables, and clean training
│   ├── params.py                    # Physical parameters (Table I)
│   ├── theory.py                    # Discrete damped string impedance and elastic energy
│   ├── network.py                   # Isochronous Stuart–Landau envelope model
│   ├── train.py                     # Clean equal-duration contrastive protocol
│   ├── moving.py                    # Real-time 100-segment moving-string simulator
│   └── lessons.py                   # Live moving-string lesson controller
├── experiments/                     # Verification, control, and ablation scripts
│   ├── final_verification.py        # 5-seed XOR (120 nets), 4 frequency-jump suites, Group D
│   ├── observable_ablation.py       # ln V vs V vs P=const vs reduced cosine ablation (Table IV)
│   ├── stability_empirical.py       # Direct link-level r''*Delta_c vs r''*A measurements
│   ├── stability_theory.py          # Analytical r(L), stability bounds, and H=6 cosine split
│   ├── gradient_check.py            # Adjoint gradient vs finite-difference verification
│   ├── null_controls.py             # Snapped random lengths and random-sign controls
│   ├── bptt_reference.py            # Exact reverse-mode BPTT + Adam reference
│   ├── single_pattern_relax.py      # Non-contrastive descent: 1 pattern vs 4 conflicting XOR patterns
│   ├── nonlinear_2d_validation.py   # Real 2D nonlinear elastic-string validation & 4-rung live-probe bridge
│   └── frequency_jump_controls.py   # Shared helpers for frequency-jump suites
├── figures/                         # Publication figures (300 dpi PNG + PDF) & cached data
├── manuscript/
│   ├── TECHNICAL_NOTE.md            # Full Technical Note (Markdown)
│   ├── TECHNICAL_NOTE.html          # Self-contained printable HTML (for PDF export)
│   ├── Fluctuation-Induced Harmonic Selection — Technical Note.pdf  # Rendered PDF
│   └── build_html.py                # Rebuilds TECHNICAL_NOTE.html from Markdown
├── app.py                           # Interactive real-time PySide6/pyqtgraph GUI
├── make_figures.py                  # Reproduces Figures 1–4
├── requirements.txt
└── LICENSE
```

---

## Quick Start

Install dependencies (Python 3.10+):

```bash
pip install -r requirements.txt
```

### Interactive real-time viewer (`app.py`)

```bash
python app.py
```

The GUI displays all four Boolean truth-table cases on live 100-segment vibrating strings, supports live frequency jumps (`ω = 2.25 / 3.00 / 3.75`) preserving physical string lengths, toggles between `ln V (log)` and `V (no log)`, and lets you click any oscillator to flip inputs or mute hidden nodes.

### Reproducing all results and figures

Run from the repository root:

```bash
# Table II (5-seed XOR), Table III (4 frequency-jump suites), and Group D diagnostics
python -m experiments.final_verification

# Table IV (observable ablation: ln V vs V vs P=const vs reduced cosine)
python -m experiments.observable_ablation

# Direct link-level stability measurements (Section 4.3 & Fig. 4b)
python -m experiments.stability_empirical

# Analytical stability checks and H=6 gradient-alignment decomposition (Section 3)
python -m experiments.stability_theory

# Null controls, single-pattern vs XOR non-contrastive test, exact BPTT + Adam, and 2D nonlinear validation (~40 min on CPU)
python -m experiments.null_controls
python -m experiments.single_pattern_relax
python -m experiments.bptt_reference
python -m experiments.nonlinear_2d_validation

# Re-render Figures 1–4 from cached data (or omit --replot to recompute from scratch)
python make_figures.py --replot

# Rebuild printable HTML manuscript
python manuscript/build_html.py
```

---

## Transparency & Limitations

All modeling approximations and negative results—including the deterministic equal-duration counterfactual branch, fixed-endpoint energy-slope evaluation, downward-jump failure on XOR (`3/24` at $\omega = 2.25$), and ~24% non-convergent XOR runs (`29/120`)—are explicitly documented in Section 5 of [`manuscript/TECHNICAL_NOTE.md`](manuscript/TECHNICAL_NOTE.md). Substantive AI assistance (Google Gemini, OpenAI ChatGPT, Anthropic Claude) is disclosed in full in the manuscript's **AI Use Disclosure** section; cross-checking across AI models does not constitute independent human peer review.

---

## License

Code is released under the **MIT License**; manuscript text and figures are released under **CC BY 4.0** (see [`LICENSE`](LICENSE)).
