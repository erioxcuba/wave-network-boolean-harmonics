"""Final verification suite: multi-seed XOR (120 nets), 4 frequency-jump suites, and Group D diagnostics.

Checks:
  1. Group C2 (parity-preserving snap to nearest 0.5*lam2 of the SAME integer/half-integer class)
     on BOTH upward jump (3.0 -> 3.75) and downward jump (3.0 -> 2.25) for XOR.
  2. Group D mechanism diagnostic: measure actual endpoint phase differences |Delta phi|
     (and |cos Delta phi|) AND compare P'(L)/P(L) vs r'(L)*c/(1+r*c) in Group D to test
     the quadrature-trap mechanism vs P'/P drag.
  3. Multi-seed robustness: 5 independent seeds x 24 networks (= 120 networks) on XOR from scratch.
  4. Generality: second binary task (NAND) on both from-scratch learning and frequency jump
     (3.0 -> 3.75 and 3.0 -> 2.25) with Groups A, B1, C, C2.
"""
from __future__ import annotations

import time
import numpy as np

from isonet import IsoNet, Params, init_lengths, score
from isonet.network import EXAMPLES, TASKS, right
from experiments.frequency_jump_controls import (
    parity_diff,
    summarize,
    train_logged,
    train_random_teacher,
    train_teacherless,
)


def snap_nearest(L: np.ndarray, lam: float) -> np.ndarray:
    """Group C: nearest 0.5*lam multiple (does NOT preserve integer vs half-integer parity)."""
    return np.round(2.0 * L / lam) * (lam / 2.0)


def snap_same_parity(L: np.ndarray, lam_old: float, lam_new: float,
                     L_min: float = 14.0, L_max: float = 178.0) -> np.ndarray:
    """Group C2: nearest 0.5*lam_new multiple preserving each string's parity class at lam_old
    (even integer n*lam_old -> nearest even n*lam_new; odd (n+0.5)*lam_old -> nearest odd (n+0.5)*lam_new).
    """
    m_old = np.round(2.0 * L / lam_old).astype(int)
    odd = (m_old % 2) == 1
    # Nearest even integer multiple of lam_new/2: 2 * round(L / lam_new)
    m_even = 2 * np.maximum(1, np.round(L / lam_new).astype(int))
    # Nearest odd integer multiple of lam_new/2: 2 * round(L / lam_new - 0.5) + 1
    m_odd = 2 * np.maximum(0, np.round(L / lam_new - 0.5).astype(int)) + 1
    m_new = np.where(odd, m_odd, m_even)
    L_new = m_new * (lam_new / 2.0)
    # Keep inside valid grid bounds while preserving parity
    while np.any(L_new < L_min):
        L_new = np.where(L_new < L_min, L_new + lam_new, L_new)
    while np.any(L_new > L_max):
        L_new = np.where(L_new > L_max, L_new - lam_new, L_new)
    return L_new


def run_jump_suite(task: str, omega1: float, omega2: float, B: int = 24, steps: int = 450):
    net1 = IsoNet(hidden=16, p=Params(omega=omega1, thickness=0.020, motor=0.5))
    net2 = IsoNet(hidden=16, p=Params(omega=omega2, thickness=0.020, motor=0.5))
    print(f"\n=== JUMP SUITE: {task} | ω: {omega1:.2f} -> {omega2:.2f} (λ: {net1.lam:.2f} -> {net2.lam:.2f}, B={B}) ===", flush=True)

    rng = np.random.default_rng(42)
    L0 = init_lengths(net1, rng, B, lo=36.0, hi=74.0)
    L1, _ = train_logged(net1, task, L0, steps=steps, rng=rng)
    sc1 = score(net1, task, L1, starts=16)
    sc_jump = score(net2, task, L1, starts=16)
    print(f"Pre-jump ω1={omega1:.2f}      | 100%:{int((sc1>0.99).sum()):2d}/{B} mean={sc1.mean():.3f} | {summarize(L1, net1.lam)}", flush=True)
    print(f"Right after jump     | 100%:{int((sc_jump>0.99).sum()):2d}/{B} mean={sc_jump.mean():.3f} | {summarize(L1, net2.lam)}", flush=True)

    L_C = snap_nearest(L1, net2.lam)
    sc_C = score(net2, task, L_C, starts=16)

    L_C2 = snap_same_parity(L1, net1.lam, net2.lam, net2.L_min + 2.0, net2.L_max - 2.0)
    sc_C2 = score(net2, task, L_C2, starts=16)

    L_A, p_A = train_logged(net2, task, L1, steps=steps, rng=np.random.default_rng(100))
    sc_A = score(net2, task, L_A, starts=16)
    dA_i, dA_p = parity_diff(L_A, L_C, net2.lam)
    dA_i2, dA_p2 = parity_diff(L_A, L_C2, net2.lam)

    L_B1, r_B1 = train_random_teacher(net2, L1, steps=steps, rng=np.random.default_rng(100), p_schedule=p_A)
    sc_B1 = score(net2, task, L_B1, starts=16)

    print(f"Group A  (teacher, {p_A.mean()*100:4.1f}%) | 100%:{int((sc_A>0.99).sum()):2d}/{B} mean={sc_A.mean():.3f} | {summarize(L_A, net2.lam)} | sign_diff(C={dA_p*100:4.1f}%, C2={dA_p2*100:4.1f}%)", flush=True)
    print(f"Group B1 (rand,    {r_B1*100:4.1f}%) | 100%:{int((sc_B1>0.99).sum()):2d}/{B} mean={sc_B1.mean():.3f} | {summarize(L_B1, net2.lam)}", flush=True)
    print(f"Group C  (nearest snap)    | 100%:{int((sc_C>0.99).sum()):2d}/{B} mean={sc_C.mean():.3f} | {summarize(L_C, net2.lam)}", flush=True)
    print(f"Group C2 (same-class snap) | 100%:{int((sc_C2>0.99).sum()):2d}/{B} mean={sc_C2.mean():.3f} | {summarize(L_C2, net2.lam)}", flush=True)


def diagnose_group_d():
    """Measure endpoint |Delta phi|, c = 2 Re(a b*)/(|a|^2+|b|^2), and P'/P vs r'c/(1+rc) in Group D."""
    print("\n=== DIAGNOSTIC: WHY DOES TEACHERLESS DESCENT (GROUP D) GO TO ~0.23-0.24λ? ===", flush=True)
    net = IsoNet(hidden=16, p=Params(omega=3.0, thickness=0.020, motor=0.5))
    B = 24
    L0 = init_lengths(net, np.random.default_rng(42), B, lo=36.0, hi=74.0)

    for mode in ("lnV", "V"):
        L_D = train_teacherless(net, L0, mode=mode, steps=450, rng=np.random.default_rng(42))
        M = net.matrix(L_D)
        u = net.settle(M, net.start(B, np.random.default_rng(99), EXAMPLES), 240.0, tol=0.0)
        a, b = u[..., net.links[:, 0]], u[..., net.links[:, 1]]
        # Phase difference |Delta phi| in [0, 180] deg
        dphi_deg = np.abs(np.rad2deg(np.angle(a * b.conj())))
        sh = abs(a) ** 2 + abs(b) ** 2
        c = 2.0 * (a * b.conj()).real / (sh + 1e-18)

        # Decompose d(ln V)/dL = P'/P + r'c/(1+rc) at L_D and at a resonance L = 1.0*lam
        P = np.interp(L_D, net.L_grid, net.P_grid)[:, None, :]
        dP = np.interp(L_D, net.L_grid, net.dP_grid)[:, None, :]
        R = (np.interp(L_D, net.L_grid, net.R_grid.real) + 1j * np.interp(L_D, net.L_grid, net.R_grid.imag))[:, None, :]
        dR = (np.interp(L_D, net.L_grid, net.dR_grid.real) + 1j * np.interp(L_D, net.L_grid, net.dR_grid.imag))[:, None, :]
        r = R.real / (P + 1e-18)
        dr = (dR.real * P - R.real * dP) / (P ** 2 + 1e-18)
        term_P = dP / (P + 1e-18)
        term_r = (dr * c) / (1.0 + r * c + 1e-18)

        w = L_D / net.lam
        frac = w - np.floor(2.0 * w) / 2.0  # position in [0, 0.5) half-wave window
        q_dist = np.abs(w - (np.floor(2.0 * w) / 2.0 + 0.25)).mean()
        near_90 = float(((dphi_deg > 70.0) & (dphi_deg < 110.0)).mean())
        near_0_180 = float(((dphi_deg < 20.0) | (dphi_deg > 160.0)).mean())

        print(
            f"Group D ({mode:3s}): dist_to_0.5λ={np.abs(w - np.round(2*w)/2).mean():.4f}λ, "
            f"dist_to_(n/2+0.25)λ={q_dist:.4f}λ | mean frac in [0,0.5)={frac.mean():.4f}",
            flush=True,
        )
        print(
            f"   Endpoint |Δφ|: mean={dphi_deg.mean():.1f}°, median={np.median(dphi_deg):.1f}°, "
            f"near 90° (70-110°)={near_90*100:.1f}%, near 0°/180° (<20°/>160°)={near_0_180*100:.1f}% | "
            f"mean |c|={np.abs(c).mean():.3f}",
            flush=True,
        )
        print(
            f"   At L_D: mean |P'/P|={np.abs(term_P).mean():.4f}, mean |r'c/(1+rc)|={np.abs(term_r).mean():.4f}, "
            f"mean |total dlnV/dL|={np.abs(term_P + term_r).mean():.4f}",
            flush=True,
        )

    # Also test: what does pure descent on V / ln V do on a SINGLE string with FIXED Δφ = 0° or 180°?
    print("   Single-string pure descent check (fixed Δφ, no reactive coupling at all):", flush=True)
    for dphi_deg_fix in (0.0, 90.0, 180.0):
        c_fix = np.cos(np.deg2rad(dphi_deg_fix))
        P = net.P_grid
        R = net.R_grid.real
        V_curve = 2.0 * P * (1.0 + (R / P) * c_fix)
        # Find local minima in [1.0*lam, 2.0*lam]
        mask = (net.L_grid >= 0.9 * net.lam) & (net.L_grid <= 2.1 * net.lam)
        Lg = net.L_grid[mask]
        Vg = V_curve[mask]
        idx_min = np.where((Vg[1:-1] < Vg[:-2]) & (Vg[1:-1] < Vg[2:]))[0] + 1
        pos = [f"{Lg[i]/net.lam:.3f}λ" for i in idx_min]
        print(f"     Fixed Δφ={dphi_deg_fix:5.1f}° (c={c_fix:+.1f}): local minima of V (and ln V) at {pos}", flush=True)


def multiseed_xor():
    """5 independent seeds x 24 networks = 120 networks on clean XOR."""
    print("\n=== MULTI-SEED ROBUSTNESS: CLEAN XOR (5 seeds x 24 nets = 120 nets, h=16, th=0.020) ===", flush=True)
    net = IsoNet(hidden=16, p=Params(omega=3.0, thickness=0.020, motor=0.5))
    B = 24
    counts, means, dists = [], [], []
    for seed in (10, 20, 30, 42, 99):
        t0 = time.time()
        rng = np.random.default_rng(seed)
        L0 = init_lengths(net, rng, B, lo=36.0, hi=74.0)
        L, _ = train_logged(net, "XOR", L0, steps=500, rng=rng)
        sc = score(net, "XOR", L, starts=16)
        n100 = int((sc > 0.99).sum())
        w = L / net.lam
        dist = float(np.abs(w - np.round(2 * w) / 2).mean())
        counts.append(n100); means.append(float(sc.mean())); dists.append(dist)
        print(f"  seed={seed:2d} | 100%:{n100:2d}/{B} ({n100/B*100:5.1f}%) | mean={sc.mean():.3f} | dist={dist:.4f}λ | {time.time()-t0:.1f}s", flush=True)
    total_100 = sum(counts)
    print(
        f"  AGGREGATE (120 nets): {total_100}/120 ({total_100/120*100:.1f}%) | "
        f"per-seed 100%: {np.mean(counts):.1f} ± {np.std(counts):.1f} / 24 (range {min(counts)}–{max(counts)}) | "
        f"mean acc={np.mean(means):.3f} ± {np.std(means):.3f} | dist={np.mean(dists):.4f}λ",
        flush=True,
    )


def verify_zero_teacher_exact():
    """Verify equal-duration counterfactual contrast: when pv == 0, taught === alone bit-for-bit even on limit cycles."""
    net = IsoNet(hidden=16, p=Params(omega=3.0, thickness=0.020, motor=0.5))
    rng = np.random.default_rng(42)
    L0 = init_lengths(net, rng, 24, lo=36.0, hi=74.0)
    M = net.matrix(L0, 0.05 * rng.normal(size=(24, net.n)))
    base = net.settle(M, net.start(24, rng, EXAMPLES), 140.0, tol=1e-4)
    alone = net.settle(M, base, 55.0, tol=0.0)
    taught_off = net.settle(M, base, 55.0, TASKS["XOR"], np.zeros((24, 4)), tol=0.0)
    _, d_al = net.energy_and_grad(alone, L0)
    _, d_ta = net.energy_and_grad(taught_off, L0)
    max_diff = float(np.max(np.abs(d_ta - d_al)))
    print(f"[Sanity] Equal-duration teacher-OFF max |dlnV_ta - dlnV_al| = {max_diff:.2e} (must be 0.00e+00)", flush=True)
    assert max_diff == 0.0, f"Temporal drift contamination detected: {max_diff}"


def main():
    t_all = time.time()
    verify_zero_teacher_exact()
    diagnose_group_d()
    run_jump_suite("XOR", 3.0, 3.75, B=24, steps=450)
    run_jump_suite("XOR", 3.0, 2.25, B=24, steps=450)
    run_jump_suite("NAND", 3.0, 3.75, B=24, steps=450)
    run_jump_suite("NAND", 3.0, 2.25, B=24, steps=450)
    multiseed_xor()
    print(f"\nTotal runtime: {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
