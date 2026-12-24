# G10: finite-time task-gradient comparison in the continuous-string model
Provisional, pending independent Claude C12 audit. No networks retrained and no changes to original model or manuscript.

## Replay and validation
Five original G7 seeds, 24 networks each; F, L, S trajectories; pre-update steps 0, 49, 99, 199, 499. 75 batches / 1,800 network-checkpoints (step zero duplicated across trajectory labels and time points repeated). All stored base states, free states, and source-rule gradients replay exactly (max discrepancy 0). Fixed table-interpolated continuum plant and original explicit Euler integration. 778 base + 306 free steps in every batch; actual dt=0.09. The tested objective is at the end of this free trajectory, not the final 64-trial binary score. 
Exact derivative of numerical map: reverse differentiation with actual impedance interpolation slopes. Random-direction finite differences within interpolation cells in seed 60413, three source trajectories and three checkpoints, two perturbation sizes: median of median relative discrepancy 1.48e-9, largest 95th percentile 1.44e-7. Absolute max 5.99e-6. All per-example gradients finite. No stationary-point assumption.

## Main result: F training trajectory, phase loss, all four patterns, same state
Raw signal cosines with negative exact gradient, and phase-loss improvement after equal RMS=0.01 physical-unit movement using actual tanh updates. Positive improvement means loss decreases. Each row has 120 networks, split into five previously selected seeds; zero-norm local updates are excluded only for cosine/sign and are counted as no improvement in the finite-step trial.

| Pre-update | Cos F | Cos L | Cos S | F sign agreement | Valid F cosine n | Median exact improvement | Median F improvement | % BPTT improves | % F improves | % L improves | % S improves |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | -0.013 | 0.012 | -0.017 | 49.8% | 120 | .02231 | -.00050 | 91.7 | 45.8 | 52.5 | 43.3 |
| 49 | .036 | .040 | .034 | 52.6% | 118 | .02674 | .00095 | 97.5 | 66.7 | 66.7 | 62.5 |
| 99 | .037 | .027 | .037 | 53.6% | 109 | .01945 | .00060 | 95.8 | 61.7 | 65.0 | 61.7 |
| 199 | .017 | .019 | .017 | 51.1% | 84 | .01634 | 0 | 100 | 46.7 | 45.8 | 45.8 |
| 499 | .013 | .022 | .011 | 49.4% | 73 | .01526 | 0 | 100 | 38.3 | 33.3 | 39.2 |

Positive dot with negative exact gradient among nonzero F signals: 45.8%, 65.3%, 69.7%, 67.9%, 63.0%. Thus weak but sometimes useful average descent bias, not close gradient tracking. At late steps 36/120 and 47/120 F signals have vanishing norm (including inactive gate and near-harmonic signals); no movement is not counted as a reduction. Using tanh step instead of raw direction, fixed active mask instead of all cases, or historical MSE loss instead of phase loss does not overturn the main result (see aggregate JSON). Other trajectories show modest positive alignment, largest mean cosine 0.138 for a gated MSE comparison on L trajectory; F has no consistent alignment advantage over L. Finite step is not guaranteed to descend even with exact gradient, as the first three BPTT rows illustrate.

## Jacobian
Restricted real Jacobian with free oscillators only, mean norm(J-J^T)/norm(J) on F trajectories decreases from .294 to .181; median RMS residual from .0273 to .000224. Only 0%, 2.3%, 10.2%, 24.2%, 32.3% of cases respectively have RMS residual <1e-4. Complex-symmetric coupling matrix does not imply symmetric real-state Jacobian. This is consistent with a nonconservative reactive component and finite-time protocol, not a causal proof that antisymmetry alone explains low alignment.

## Scope/interpretation
The exact gradient is specific to the initialized finite-time free trajectory with mistuning, the phase loss (or secondary MSE), actual interpolation and fixed gate where used. Cannot equate it to equilibrium adjoint or derivative of discontinuous 64/64 measure. No BPTT training or global performance comparison. The strong result of F in G7 (119/120 versus L 45/120) does not appear to be explained by closer Euclidean task-gradient tracking. This does not exclude useful preconditioned direction, stochastic descent bias, or other objective/time horizon. Geometry and network-level learning remain supported by earlier experiments; the general reason for learning is not fully established. 
