"""Compare non-contrastive energy descent (no free-state subtraction) on:
  - a single fixed input/output pattern (|c| ~ 1), vs.
  - XOR's four conflicting patterns (<c> ~ 0, Group D regime).

Demonstrates that quarter-wave anti-resonance trapping in Group D is specific to
conflicting multi-pattern averaging, whereas non-contrastive descent on a single
clamped pattern produces harmonic organization and pattern retention.

Run from repository root:
    python -m experiments.single_pattern_relax
"""
from __future__ import annotations

import time
import numpy as np

from isonet import IsoNet, Params, init_lengths
from isonet.network import EXAMPLES, TASKS, right


def run_noncontrastive(net: IsoNet, inputs: np.ndarray, targets: np.ndarray,
                       mode: str, B: int = 24, steps: int = 400, seed: int = 42):
    """Non-contrastive descent on V or ln V with the output clamped toward `targets`."""
    rng = np.random.default_rng(seed)
    L = init_lengths(net, rng, B, lo=36.0, hi=74.0)
    for _ in range(steps):
        M = net.matrix(L)
        u = net.start(B, rng, inputs=inputs)
        u = net.settle(M, u, 140.0, answer=targets, push=4.0, tol=1e-4)
        V, dlnV = net.energy_and_grad(u, L)
        if mode == "V":
            g = -(dlnV * V).mean(1)
        elif mode == "lnV":
            g = -dlnV.mean(1)
        else:
            raise ValueError(mode)
        L = np.clip(L + 1.0 * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)

    M = net.matrix(L)
    u_clamped = net.settle(M, net.start(B, np.random.default_rng(99), inputs=inputs),
                           240.0, answer=targets, push=4.0, tol=0.0)
    a, b = u_clamped[..., net.links[:, 0]], u_clamped[..., net.links[:, 1]]
    ang = np.degrees(np.abs(np.angle(a * b.conj())))
    pct_0_180 = float(((ang < 20.0) | (ang > 160.0)).mean() * 100.0)
    pct_90 = float(((ang > 70.0) & (ang < 110.0)).mean() * 100.0)

    w = L / net.lam
    pct_harm = float((np.abs(w - np.round(2.0 * w) / 2.0) < 0.05).mean() * 100.0)
    pct_anti = float((np.abs(w - (np.floor(2.0 * w) / 2.0 + 0.25)) < 0.05).mean() * 100.0)

    u_free = net.settle(M, net.start(B, np.random.default_rng(99), inputs=inputs), 240.0, tol=0.0)
    free_acc = float(right(u_free[..., -1], targets, degrees=45.0).mean() * 100.0)
    return pct_harm, pct_anti, pct_0_180, pct_90, free_acc


def main():
    t0 = time.time()
    net = IsoNet(hidden=16, p=Params())
    one_in = np.array([[1.0, -1.0]])
    one_t = np.array([1.0])

    print("=== NON-CONTRASTIVE ENERGY DESCENT: 1 PATTERN vs 4 CONFLICTING PATTERNS (XOR) ===", flush=True)
    cases = [
        ("1-pattern, relax V", one_in, one_t, "V"),
        ("1-pattern, relax ln V", one_in, one_t, "lnV"),
        ("4-pattern XOR, relax V", EXAMPLES, TASKS["XOR"], "V"),
        ("4-pattern XOR, relax ln V", EXAMPLES, TASKS["XOR"], "lnV"),
    ]
    for label, inp, tgt, mode in cases:
        ph, pa, p0180, p90, acc = run_noncontrastive(net, inp, tgt, mode)
        print(
            f"{label:28s} | harm={ph:5.1f}%  anti={pa:5.1f}% | "
            f"0/180deg={p0180:5.1f}%  90deg={p90:5.1f}% | free_recall={acc:5.1f}%",
            flush=True,
        )
    print(f"\nDone in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
