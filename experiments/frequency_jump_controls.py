"""Frequency-jump control experiment helpers and teacherless descent routines.

Takes the exact same 24 XOR-trained networks at omega1=3.0 (L1), jumps to omega2=3.75,
and compares four groups on the identical starting lengths L1:
  - Group A: Correct XOR teacher + clean d(ln V)/dL rule (logs exact intervention rate p_teach(t))
  - Group B1: Randomized targets (+/-1 per lesson), teacher intervenes with the EXACT same
              per-step intervention rate p_teach(t) and same push=2.0 as Group A
  - Group B2: Randomized targets (+/-1 per lesson) with the same >35 deg error gate
  - Group C: Direct snap of every string in L1 to the nearest 0.5*lam2 harmonic (no learning)
  - Group D: Teacherless pure descent on ln V and on V (no teacher at all)

Measures for every group:
  - XOR 100% count (out of 24) and mean accuracy (strict 16 random starts)
  - Mean distance to nearest 0.5*lam2 harmonic
  - Harmonic distribution (1.0, 1.5, 2.0, 2.5, 3.0 lam2)
  - Fraction of links that ended on a DIFFERENT harmonic / DIFFERENT sign parity than Group C (nearest snap)
"""
from __future__ import annotations

import time
import numpy as np

from isonet import IsoNet, Params, init_lengths, score
from isonet.network import EXAMPLES, TASKS, right


def summarize(L: np.ndarray, lam: float) -> str:
    w = L / lam
    dist = np.abs(w - np.round(2 * w) / 2).mean()
    parts = [f"{0.5*m:.1f}λ:{(np.abs(w - 0.5*m) < 0.08).mean()*100:4.1f}%" for m in range(2, 7)]
    return f"dist={dist:.4f}λ | " + " ".join(parts)


def parity_diff(L: np.ndarray, L_ref: np.ndarray, lam: float) -> tuple[float, float]:
    """Return (fraction on different half-wave index, fraction on different sign parity) vs L_ref."""
    m_cur = np.round(2.0 * L / lam).astype(int)
    m_ref = np.round(2.0 * L_ref / lam).astype(int)
    diff_idx = float((m_cur != m_ref).mean())
    diff_par = float(((m_cur % 2) != (m_ref % 2)).mean())
    return diff_idx, diff_par


def train_logged(net: IsoNet, task: str, L0: np.ndarray, steps: int = 450,
                 rng: np.random.Generator | None = None, push: float = 2.0,
                 eta: float = 1.5, mistune: float = 0.05):
    """Equal-duration counterfactual contrast (same as isonet/train.py), returning intervention rate."""
    rng = rng or np.random.default_rng(1)
    t = TASKS[task]
    L = np.array(L0, float, copy=True)
    B = len(L)
    p_teach = np.zeros(steps)
    for it in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        base = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        ok = right(base[..., -1], t, degrees=35.0)
        pv = np.where(ok, 0.0, push)
        p_teach[it] = float((~ok).mean())
        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t, pv, tol=0.0)
        _, dlnV_al = net.energy_and_grad(alone, L)
        _, dlnV_ta = net.energy_and_grad(taught, L)
        g = -(dlnV_ta - dlnV_al).mean(1)
        L = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)
    return L, p_teach


def train_random_teacher(net: IsoNet, L0: np.ndarray, steps: int = 450,
                         rng: np.random.Generator | None = None, push: float = 2.0,
                         eta: float = 1.5, mistune: float = 0.05,
                         p_schedule: np.ndarray | None = None):
    """Group B: randomized +/-1 targets per lesson, equal-duration counterfactual contrast.
    If p_schedule is provided, probabilistically matches Group A's per-step intervention rate.
    Otherwise uses the same >35 deg error gate against the random targets.
    """
    rng = rng or np.random.default_rng(1)
    L = np.array(L0, float, copy=True)
    B = len(L)
    actual_rates = []
    for it in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        base = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        t_rand = rng.choice([-1.0, 1.0], size=(B, len(EXAMPLES)))
        if p_schedule is not None:
            intervene = rng.random((B, len(EXAMPLES))) < p_schedule[it]
        else:
            intervene = ~right(base[..., -1], t_rand, degrees=35.0)
        pv = np.where(intervene, push, 0.0)
        actual_rates.append(float(intervene.mean()))
        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t_rand, pv, tol=0.0)
        _, dlnV_al = net.energy_and_grad(alone, L)
        _, dlnV_ta = net.energy_and_grad(taught, L)
        g = -(dlnV_ta - dlnV_al).mean(1)
        L = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)
    return L, float(np.mean(actual_rates))


def train_teacherless(net: IsoNet, L0: np.ndarray, mode: str = "lnV", steps: int = 450,
                      rng: np.random.Generator | None = None, eta: float = 1.5,
                      mistune: float = 0.05):
    """Teacherless pure descent on ln V or V."""
    rng = rng or np.random.default_rng(1)
    L = np.array(L0, float, copy=True)
    B = len(L)
    for _ in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        alone = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        V, dlnV = net.energy_and_grad(alone, L)
        g = -dlnV.mean(1) if mode == "lnV" else -(dlnV * (V + 1e-18)).mean(1)
        L = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)
    return L


def main():
    B = 24
    net1 = IsoNet(hidden=16, p=Params(omega=3.0, thickness=0.020, motor=0.5))
    net2 = IsoNet(hidden=16, p=Params(omega=3.75, thickness=0.020, motor=0.5))

    print("=== FREQUENCY-JUMP CONTROLS (ω: 3.0 -> 3.75, B=24, H=16, fixed th=0.020) ===", flush=True)
    t0 = time.time()
    rng = np.random.default_rng(42)
    L0 = init_lengths(net1, rng, B, lo=36.0, hi=74.0)
    L1, p_init = train_logged(net1, "XOR", L0, steps=450, rng=rng)
    sc1 = score(net1, "XOR", L1, starts=16)
    sc_jump = score(net2, "XOR", L1, starts=16)
    print(f"Pre-jump ω1=3.00  | XOR 100%:{int((sc1>0.99).sum()):2d}/{B} mean={sc1.mean():.3f} | {summarize(L1, net1.lam)} | {time.time()-t0:.1f}s", flush=True)
    print(f"Right after jump  | XOR 100%:{int((sc_jump>0.99).sum()):2d}/{B} mean={sc_jump.mean():.3f} | {summarize(L1, net2.lam)}", flush=True)

    # Group C: Direct snap to nearest 0.5*lam2 harmonic
    L_C = np.round(2.0 * L1 / net2.lam) * (net2.lam / 2.0)
    sc_C = score(net2, "XOR", L_C, starts=16)

    # Group A: Correct XOR teacher + original rule
    t0 = time.time()
    L_A, p_A = train_logged(net2, "XOR", L1, steps=450, rng=np.random.default_rng(100))
    sc_A = score(net2, "XOR", L_A, starts=16)
    dA_idx, dA_par = parity_diff(L_A, L_C, net2.lam)
    print(f"\nGroup A (XOR teacher, teach={p_A.mean()*100:4.1f}%) | XOR 100%:{int((sc_A>0.99).sum()):2d}/{B} mean={sc_A.mean():.3f} | {summarize(L_A, net2.lam)} | diff_vs_snap={dA_idx*100:4.1f}% (sign={dA_par*100:4.1f}%) | {time.time()-t0:.1f}s", flush=True)

    # Group B1: Randomized targets, EXACT matched intervention schedule p_A(t)
    t0 = time.time()
    L_B1, r_B1 = train_random_teacher(net2, L1, steps=450, rng=np.random.default_rng(100), p_schedule=p_A)
    sc_B1 = score(net2, "XOR", L_B1, starts=16)
    dB1_idx, dB1_par = parity_diff(L_B1, L_C, net2.lam)
    print(f"Group B1 (Rand tgt, matched={r_B1*100:4.1f}%) | XOR 100%:{int((sc_B1>0.99).sum()):2d}/{B} mean={sc_B1.mean():.3f} | {summarize(L_B1, net2.lam)} | diff_vs_snap={dB1_idx*100:4.1f}% (sign={dB1_par*100:4.1f}%) | {time.time()-t0:.1f}s", flush=True)

    # Group B2: Randomized targets, same >35 deg gate
    t0 = time.time()
    L_B2, r_B2 = train_random_teacher(net2, L1, steps=450, rng=np.random.default_rng(100), p_schedule=None)
    sc_B2 = score(net2, "XOR", L_B2, starts=16)
    dB2_idx, dB2_par = parity_diff(L_B2, L_C, net2.lam)
    print(f"Group B2 (Rand tgt, gated={r_B2*100:4.1f}%)   | XOR 100%:{int((sc_B2>0.99).sum()):2d}/{B} mean={sc_B2.mean():.3f} | {summarize(L_B2, net2.lam)} | diff_vs_snap={dB2_idx*100:4.1f}% (sign={dB2_par*100:4.1f}%) | {time.time()-t0:.1f}s", flush=True)

    # Group C: Direct snap
    print(f"Group C (Direct snap to 0.5*lam2)    | XOR 100%:{int((sc_C>0.99).sum()):2d}/{B} mean={sc_C.mean():.3f} | {summarize(L_C, net2.lam)}", flush=True)

    # Group D: Teacherless pure descent from L1 after jump
    for mode in ("lnV", "V"):
        t0 = time.time()
        L_D = train_teacherless(net2, L1, mode=mode, steps=450, rng=np.random.default_rng(100))
        sc_D = score(net2, "XOR", L_D, starts=16)
        dD_idx, dD_par = parity_diff(L_D, L_C, net2.lam)
        print(f"Group D-{mode:3s} (No teacher, pure desc)  | XOR 100%:{int((sc_D>0.99).sum()):2d}/{B} mean={sc_D.mean():.3f} | {summarize(L_D, net2.lam)} | diff_vs_snap={dD_idx*100:4.1f}% (sign={dD_par*100:4.1f}%) | {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
