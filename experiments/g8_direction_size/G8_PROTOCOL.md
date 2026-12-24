# G8 — Prespecified sign × magnitude exchange
Purpose: test the direction and per-link magnitude contributions of full logarithmic (F) versus linear correlation contrast (L). This is an artificial analytical intervention, not a proposed autonomous physical learning rule. No original source, plant, main or manuscript changes. Protocol and implementation hashed before training.

## Four cells
For the same current state of each network, compute both g_L and g_F exactly as G7. Let d_L=1.5*tanh(10*g_L), d_F=1.5*tanh(10*g_F). First letter denotes sign donor, second magnitude donor:
- LL = d_L (original linear contrast).
- LF = sign(d_L)*abs(d_F).
- FL = sign(d_F)*abs(d_L).
- FF = d_F (original logarithmic contrast).

If the sign donor is exactly zero, the hybrid update is zero. If the magnitude donor is zero, it is also zero. Clip final length to [14,178] only after forming the step. Record proposed and realized magnitude; exact pre-clip match holds whenever the sign donor is nonzero, and neither hybrid can exceed the original maximum step of 1.5. Both signals are recomputed from the **same current free/taught states within each arm**, not drawn from another arm's evolving trajectory. Thus F-size and L-size are state-dependent, not constant scalar gains. Within a trajectory both components depend on the task. This does not make either component task-independent. Between training arms states may diverge after an update. At identical states with nonzero steps, sign-matched and magnitude-matched comparisons are exact. No wavelength in the update.

## Training and scoring
Same continuum model, integrator, H=16, 65 links, omega=3, fixed thickness .020, motor .5, default Params, L0 uniform [36,74], eta=1.5, tanh(10*g), mistune .05, teacher beta=2 and 35-degree error gate, same base and equal-duration free/teacher branches (140,55,55 nominal), as G7. 500 updates, 24 nets per seed, seeds 73129,73139,73141,73156,73167 fixed before outcomes, 4 conditions = 480 trained trajectories paired on 120 initial networks. G7 seeds not reused. Eval exact G7 strict 16 starts × four cases, seed 99, phase threshold 45 degrees, 64/64 perfect. Zero tuning, no stopping by outcome.

## Primary estimands
Primary endpoint: perfect XOR per network. 2×2 factorial condition contrasts, with fixed size compare FL−LL and FF−LF (F direction effect); with fixed direction compare LF−LL and FF−FL (F magnitude effect). Paired exact McNemar and Holm across all four contrasts. Report paired risk differences and direction consistency per seed; block resampling across five seeds descriptive only, shared batch settling limits independence. Also report descriptive factorial average main effects and difference of differences; avoid treating links or trials as independently randomized. FF−LL baseline for context, LF vs FL secondary. No equivalence/noninferiority claim. 
Secondary: mean accuracy, harmonic distance, within 0.01λ, true basin crossings, saturation and clipping, exact inactive equality. Step-level audit: fraction sign disagreements (both nonzero), sign-zero/size-nonzero exceptions, mean |d_L| and |d_F| on each arm's states, hybrid sign/magnitude errors, conditional sign disagreement per length update. Save snapshots of both proposed steps, all states and initial/final length. 
Interpret:
* If LF approaches FF, while FL remains near LL, F per-link sizes are more consequential in this protocol.
* If FL approaches FF, while LF remains near LL, F aggregate directions more consequential.
* If both improve partly or if FF alone is effective, report both and/or interaction. Unexpected ranking remains valid.
* If no directional or magnitude contrast differs clearly, report uncertainty. Differences in activity or trajectory are downstream, not separate interventions. No proof of task-gradient alignment, general gain equivalence, or unique physical necessity. No extrapolation beyond this XOR protocol.
