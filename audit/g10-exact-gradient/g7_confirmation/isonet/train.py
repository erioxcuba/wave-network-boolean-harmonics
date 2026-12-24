"""Clean zero-trick training for the isochronous single-string network.

Zero tricks:
  - Fixed thickness (only physical string length L > 0 changes).
  - No wavelength `lam` anywhere in the learning rule (plain physical length units only).
  - No stick-slip threshold kicks, no detents, no sigmoid.
  - No global output-error mask: the teacher sits only at the output oscillator and
    pushes ONLY on examples where the output is >35 deg from the target.
  - Equal-duration counterfactual contrast: starting from the same post-transient state
    `base`, both the free branch (`alone`, teacher OFF) and the taught branch (`taught`,
    teacher ON where wrong) evolve for the exact same fixed duration (`55.0`, `tol=0.0`).
    This eliminates temporal-drift contamination on limit cycles so that `pv == 0`
    guarantees `taught == alone` bit-for-bit. (Declared honestly as a deterministic
    numerical counterfactual protocol, not yet an autonomous single-copy physical probe.)
  - Explicit design parameters: per-lesson frequency perturbation `mistune=0.05`,
    smooth step limiter `tanh(10*g)`, length bounds `[L_min+2, L_max-2] = [14, 178]`.

Every string updates solely from its own contrastive log elastic-energy slope:
    dL_k = -eta * tanh(10 * mean( d(ln V_taught)/dL_k - d(ln V_alone)/dL_k ))
"""
from __future__ import annotations

import math
import numpy as np

from .moving import MovingIsoNet
from .network import EXAMPLES, N_FORCED, TASKS, IsoNet, right


def answers(task):
    return TASKS[task] if isinstance(task, str) else np.asarray(task, float)


def init_lengths(net: IsoNet, rng: np.random.Generator, B: int, lo: float = 36.0, hi: float = 74.0):
    """Initialize continuous string lengths in plain physical units (no lambda used)."""
    return rng.uniform(lo, hi, (B, net.K))


def train(
    net: IsoNet,
    task: str,
    L0: np.ndarray,
    steps: int = 500,
    rng: np.random.Generator | None = None,
    push: float = 2.0,
    eta: float = 1.5,
    mistune: float = 0.05,
    dither: float = 0.0,
    settle_tol: float = 1e-4,
    progress=None,
    inputs=EXAMPLES,
    observable: str = "lnV",
):
    """Pure length-only contrastive training with zero tricks (`observable`: 'lnV' or 'V')."""
    rng = rng or np.random.default_rng(1)
    t = answers(task)
    L = np.array(L0, float, copy=True)
    B = len(L)
    curve = []

    for it in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        base = net.settle(M, net.start(B, rng, inputs), 140.0, tol=settle_tol)
        ok = right(base[..., -1], t, degrees=35.0)
        curve.append(float(right(base[..., -1], t).mean()))

        # Equal-duration counterfactual contrast from the exact same `base` state (tol=0.0
        # fixes step count so pv == 0 guarantees taught == alone bit-for-bit even on limit cycles)
        pv = np.where(ok, 0.0, push)
        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t, pv, tol=0.0)

        V_al, dlnV_al = net.energy_and_grad(alone, L, dither=dither)
        V_ta, dlnV_ta = net.energy_and_grad(taught, L, dither=dither)
        if observable == "V":
            g = -(dlnV_ta * V_ta - dlnV_al * V_al).mean(1)
        else:
            g = -(dlnV_ta - dlnV_al).mean(1)

        L = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)

        if progress and progress(it, L, curve) is False:
            break

    return L, np.array(curve)


def score(net: IsoNet, task: str, L: np.ndarray, starts: int = 16, degrees: float = 45.0,
          seed: int = 99, inputs=EXAMPLES):
    """Fraction of correct answers from random initial phases, (B,)."""
    rng = np.random.default_rng(seed)
    t = answers(task)
    M = net.matrix(L)
    hits = [
        right(net.settle(M, net.start(len(L), rng, inputs), 240.0, tol=0.0)[..., -1], t, degrees)
        for _ in range(starts)
    ]
    return np.concatenate(hits, 1).mean(1)


def check_moving(net: IsoNet, task: str, L_one: np.ndarray, repeat: int = 3, seconds: float = 250.0,
                 full: bool = False, seed: int = 5, inputs=EXAMPLES, dt: float | None = None):
    """Verify a single trained length vector L_one (K,) on the real moving elastics."""
    x = np.tile(np.c_[inputs, np.ones(len(inputs))], (repeat, 1))
    if dt is None:
        dt = 0.01
        if full:
            p = net.p
            dx = max(float(np.min(L_one)), 1.0) / p.units
            w_max = 2.0 * math.sqrt((p.tension / (1.0 - 1.0 / p.stretch)) / (p.density * dx * dx))
            damp_max = 4.0 * p.inner / (dx * dx) + p.air
            dt = min(dt, 1.1 / max(math.hypot(w_max, damp_max), 1.0))
    m = MovingIsoNet(net.p, net.links, net.n, N_FORCED, L_one, x, full=full,
                     rng=np.random.default_rng(seed), dt=dt)
    m.run(seconds)
    z = m.phasors()[:, -1]
    t = np.tile(answers(task), repeat)
    return right(z, t), z
