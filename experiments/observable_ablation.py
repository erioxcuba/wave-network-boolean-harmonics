"""Observable ablation: P(L) vs P=const vs reduced cosine (clean equal-duration contrast).

Cleanly separates the three algebraic ingredients of d(ln V)/dL while keeping the
EXACT physical string dynamics M(L) identical across all conditions:
  1. Full d(ln V)/dL:    -r'(L) * (c_ta - c_al) / ((1 + r*c_ta)(1 + r*c_al))
                         [cancels P'/P, cancels amplitude S=|a|^2+|b|^2, keeps 1/(1+r*c) Jensen]
  2. Full dV/dL (no log): -[(P' + r'P*c)*S]_ta + [(P' + r'P*c)*S]_al
                         [keeps P'(L)*Delta(S) drag, keeps S, no 1/(1+r*c)]
  3. P=const (no log):   -r'(L) * (S_ta*c_ta - S_al*c_al)
                         [removes P'(L), keeps amplitude S, no 1/(1+r*c)]
  4. P=const, S=const:   -r'(L) * (c_ta - c_al)
                         [removes P'(L) AND amplitude S, pure linear numerator, no 1/(1+r*c)]
  5. Reduced r_cos:      same as (1) but using r(L) = -0.92 * cos(2*pi*L/lam) in the update rule
                         (tests how much is generic periodic algebra vs real damped r(L))

Tests all 5 rules on:
  - XOR from scratch (omega = 3.0, B = 24, seed = 42, 500 steps)
  - Frequency jump omega = 3.0 -> 3.75: Group A (XOR teacher) AND Group B1 (random targets, matched rate)
"""
from __future__ import annotations

import time
import numpy as np

from isonet import IsoNet, Params, init_lengths, score
from isonet.network import EXAMPLES, TASKS, right
from experiments.frequency_jump_controls import summarize, train_logged


def compute_g(net: IsoNet, alone: np.ndarray, taught: np.ndarray, L: np.ndarray, rule: str) -> np.ndarray:
    """Return local contrastive signal g (B, K) for one of the 5 ablation rules."""
    if rule == "lnV":
        _, g_al = net.energy_and_grad(alone, L)
        _, g_ta = net.energy_and_grad(taught, L)
        return -(g_ta - g_al).mean(1)
    if rule == "V":
        V_al, dlnV_al = net.energy_and_grad(alone, L)
        V_ta, dlnV_ta = net.energy_and_grad(taught, L)
        return -(dlnV_ta * V_ta - dlnV_al * V_al).mean(1)

    # Endpoint amplitudes S = |a|^2 + |b|^2 and normalized correlations c
    a_al, b_al = alone[..., net.links[:, 0]], alone[..., net.links[:, 1]]
    S_al = abs(a_al) ** 2 + abs(b_al) ** 2
    c_al = 2.0 * (a_al * b_al.conj()).real / (S_al + 1e-18)

    a_ta, b_ta = taught[..., net.links[:, 0]], taught[..., net.links[:, 1]]
    S_ta = abs(a_ta) ** 2 + abs(b_ta) ** 2
    c_ta = 2.0 * (a_ta * b_ta.conj()).real / (S_ta + 1e-18)

    r_grid = net.R_grid.real / net.P_grid
    dr_grid = np.gradient(r_grid, net.L_grid)
    r = np.interp(L, net.L_grid, r_grid)[:, None, :]
    dr = np.interp(L, net.L_grid, dr_grid)[:, None, :]

    if rule == "Pconst_S":
        # V_tilde = S * (1 + r(L) * c) -> dV_tilde/dL = S * r'(L) * c
        return -(dr * (S_ta * c_ta - S_al * c_al)).mean(1)
    if rule == "Pconst_c":
        # V_hat = 1 + r(L) * c -> dV_hat/dL = r'(L) * c (no P', no amplitude S, no 1/(1+rc))
        return -(dr * (c_ta - c_al)).mean(1)
    if rule == "ln_rcos":
        # Reduced periodic model: r_cos(L) = -0.92 * cos(2*pi*L/lam)
        k = 2.0 * np.pi / net.lam
        rc = (-0.92 * np.cos(k * L))[:, None, :]
        drc = (0.92 * k * np.sin(k * L))[:, None, :]
        A = (c_ta - c_al) / ((1.0 + rc * c_ta) * (1.0 + rc * c_al) + 1e-18)
        return -(drc * A).mean(1)
    raise ValueError(rule)


def run_rule(net: IsoNet, L0: np.ndarray, rule: str, mode: str = "XOR",
             p_schedule: np.ndarray | None = None, steps: int = 450,
             push: float = 2.0, eta: float = 1.5, mistune: float = 0.05, seed: int = 42):
    rng = np.random.default_rng(seed)
    t_xor = TASKS["XOR"]
    L = np.array(L0, float, copy=True)
    B = len(L)
    for it in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        base = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        if mode == "XOR":
            intervene = ~right(base[..., -1], t_xor, degrees=35.0)
            t_use = t_xor
        else:
            t_use = rng.choice([-1.0, 1.0], size=(B, len(EXAMPLES)))
            intervene = rng.random((B, len(EXAMPLES))) < p_schedule[it]
        pv = np.where(intervene, push, 0.0)
        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t_use, pv, tol=0.0)
        g = compute_g(net, alone, taught, L, rule)
        L = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)
    return L


def main():
    t0 = time.time()
    B = 24
    net1 = IsoNet(hidden=16, p=Params(omega=3.0, thickness=0.020, motor=0.5))
    net2 = IsoNet(hidden=16, p=Params(omega=3.75, thickness=0.020, motor=0.5))
    rules = [
        ("lnV",      "1. Full d(ln V)/dL           "),
        ("V",        "2. Full dV/dL (no log)       "),
        ("Pconst_S", "3. P=const, keep S (no log)  "),
        ("Pconst_c", "4. P=const, S=1 (no log/dens)"),
        ("ln_rcos",  "5. Reduced ln(1 - 0.92cos kL)"),
    ]

    L0 = init_lengths(net1, np.random.default_rng(42), B, lo=36.0, hi=74.0)

    print("=== A. XOR FROM SCRATCH (ω = 3.0, B=24, h=16, equal-duration contrast) ===", flush=True)
    for code, label in rules:
        t1 = time.time()
        L = run_rule(net1, L0, code, mode="XOR", steps=500, seed=42)
        sc = score(net1, "XOR", L, starts=16)
        print(f"{label} | 100%:{int((sc>0.99).sum()):2d}/{B} mean={sc.mean():.3f} | {summarize(L, net1.lam)} | {time.time()-t1:.1f}s", flush=True)

    # Pre-train standard L1 and get Group A intervention schedule on omega=3.75
    rng_pre = np.random.default_rng(42)
    L0_pre = init_lengths(net1, rng_pre, B, lo=36.0, hi=74.0)
    L1, _ = train_logged(net1, "XOR", L0_pre, steps=450, rng=rng_pre)
    _, p_A = train_logged(net2, "XOR", L1, steps=450, rng=np.random.default_rng(100))

    print("\n=== B. FREQUENCY JUMP ω: 3.0 -> 3.75 — GROUP A (XOR teacher) ===", flush=True)
    for code, label in rules:
        t1 = time.time()
        L = run_rule(net2, L1, code, mode="XOR", steps=450, seed=100)
        sc = score(net2, "XOR", L, starts=16)
        print(f"{label} | 100%:{int((sc>0.99).sum()):2d}/{B} mean={sc.mean():.3f} | {summarize(L, net2.lam)} | {time.time()-t1:.1f}s", flush=True)

    print("\n=== C. FREQUENCY JUMP ω: 3.0 -> 3.75 — GROUP B1 (Random targets, matched rate) ===", flush=True)
    for code, label in rules:
        t1 = time.time()
        L = run_rule(net2, L1, code, mode="rand", p_schedule=p_A, steps=450, seed=100)
        sc = score(net2, "XOR", L, starts=16)
        print(f"{label} | 100%:{int((sc>0.99).sum()):2d}/{B} mean={sc.mean():.3f} | {summarize(L, net2.lam)} | {time.time()-t1:.1f}s", flush=True)

    print(f"\nTotal runtime: {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
