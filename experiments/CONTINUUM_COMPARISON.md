# Continuous versus discrete linear string: paired numerical pilot

Base code: `adedb2c9b4578a7d4cb2a3a63aa68a2cf3cb507f`. Only a new experiment is added; the original `isonet` modules, manuscript and release are unchanged.

## Method

The original discrete frequency-domain response is compared with the continuous linear damped wave equation

```
rho y_tt + rho gamma_air y_t = T y_xx + rho eta_in y_xxt.
```

For the convention exp(i omega t), define C = T + i omega rho eta_in and q^2 = rho (omega^2 - i omega gamma_air)/C. The endpoint force coefficients are -C q cot(q L) and C q csc(q L). The harmonic profile is

```
U(x) = [u_a sin(q(L-x)) + u_b sin(q x)] / sin(q L).
```

The time-averaged elastic energy is T A^2/4 times the integral of |U'(x)|^2 over [0,L]. The implementation evaluates this integral in closed form (no spatial discretization) and verifies it independently by 128-node Gauss-Legendre quadrature. The substrate is still a linear small-amplitude, fixed-frequency steady-state approximation. It is not a nonlinear physical string simulation.

The continuum subclass uses the same 6000-point length lookup grid, interpolation, numerical length derivatives, link topology, envelope solver, and unmodified training/evaluation functions as the discrete original. This isolates the spatial discretization difference. Parameters are the original defaults, 16 hidden oscillators, 65 links, length bounds [14,178], 500 lessons, and 16 evaluation starts (four XOR cases per start). For each seed, initial lengths and all training random draws are paired. Ordering is alternated between seeds, and BLAS is limited to one thread. The wavelength is used only for reporting.

Run:
```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m experiments.continuum_comparison --seeds 42 43
```

## Isolated-string validation

6000 lengths in [12,180]; elastic energies for equal-amplitude endpoints with phase differences 0, pi/2, pi. Relative errors are measured with respect to the continuum result. The slope sign comparison excludes points where the absolute continuum log-energy slope is <= 1e-5. Quadrature error in the closed-form coefficients is below 1.6e-13 relative.

The 100-segment model differs from the continuum by 0.750% median (6.003% maximum) in energy, 9.058% median in self-impedance and 1.921% median in cross-impedance. Log-energy slope cosine: 0.999833; sign agreement 98.739%. Errors decrease systematically for 200 and 400 segments.

The continuum energy grid is much faster to construct, but both models use prepared tables throughout training. Substantial end-to-end speedups are therefore not expected. Microbenchmarks use medians of seven repetitions after one warm-up; whole training is timed separately.

## Results (two paired seeds, 24 networks each)

| Backend | Perfect seed 42 | Perfect seed 43 | Mean accuracy | Mean distance to half-wave (lambda) | Training time, both batches |
| --- | ---: | ---: | ---: | ---: | ---: |
| Discrete (100 segments) | 18/24 | 22/24 | 0.971029 | 0.0021704 | 67.26 s |
| Continuous | 22/24 | 24/24 | 0.996094 | 0.0014429 | 68.42 s |

Cross-evaluation without retraining: discrete-trained lengths on continuum, 46/48 perfect (0.99349 mean accuracy); continuum-trained lengths on discrete, 39/48 perfect (0.97135 mean accuracy). Hence the backend change is not exactly neutral for individual solutions.

Median grid benchmarks on Intel Xeon Platinum 8573C, single-threaded BLAS: discrete vs continuum force response 1.0197 vs 0.4380 ms; energy grid 70.3496 vs 0.5486 ms; network initialization 68.8668 vs 1.3726 ms. Actual total training was 1.7% slower with the continuum in this pilot, consistent with comparable runtime and run-to-run variability. No end-to-end speedup demonstrated.

## Interpretation and limitations

This pilot reproduces harmonic concentration and supervised XOR learning without discretizing the string in space. The 6000-point length lookup grid remains and is not a spatial mesh; no claim of removing all numerical discretization is made. The higher success count in two seeds is not sufficient to establish superiority. Frequency-shift, random-teacher and observable ablation controls have not been repeated. The continuous model does not resolve nonlinear large-amplitude mechanics, counterfactual probing, or autonomous live learning. It is a robustness control, not a new learning method. No publication or manuscript revision is made by this experiment.
