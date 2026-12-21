"""Empirical companion to experiments/stability_theory.py:
Direct link-level stability measurements on the full H=16 network in Group A vs Group B1
(omega: 3.0 -> 3.75) + falsifiable test of contrastive dV/dL (without logarithm).

Reproduces:
  - Group B1 (random targets): c_alone ~ +0.36 / -0.32 (far from +/-1), E[dc] ~ 0 (49-51% > 0),
    yet r''*A = +0.011 to +0.024 (med discrete mult +0.93 to +0.99), confirming
    second-order Jensen variance rectification.
  - Group A (XOR teacher): adds coherent first-order bias r''*dc (>0 in 58-59%) on top of
    the Jensen term (r''*A > 0 in 71-75%, med mult +0.80 to +0.89).
  - Falsifiable no-log test (dV/dL): Group B1 -> 0/24, dist=0.1269 lam2;
    Group A -> 0/24, mean=0.094, dist=0.1150 lam2 (zero quantization, zero learning).
"""
from __future__ import annotations

import time
import numpy as np

from isonet import IsoNet, Params, init_lengths, score
from isonet.network import EXAMPLES, TASKS, right
from experiments.frequency_jump_controls import summarize, train_logged


def r_tables(net: IsoNet):
    r = net.R_grid.real / net.P_grid
    dr = np.gradient(r, net.L_grid)
    d2r = np.gradient(dr, net.L_grid)
    return r, dr, d2r


def find_r_extrema(net: IsoNet):
    r, dr, d2r = r_tables(net)
    idx = np.where(dr[:-1] * dr[1:] <= 0)[0]
    extrema = []
    for i in idx:
        t = dr[i] / (dr[i] - dr[i + 1] + 1e-30)
        Ls = net.L_grid[i] + t * (net.L_grid[i + 1] - net.L_grid[i])
        extrema.append((Ls, Ls / net.lam, float(np.interp(Ls, net.L_grid, r)), float(np.interp(Ls, net.L_grid, d2r))))
    return extrema


def measure_group_stability(net: IsoNet, L_init: np.ndarray, mode: str,
                            p_schedule: np.ndarray | None = None,
                            steps: int = 450, push: float = 2.0, eta: float = 1.5,
                            mistune: float = 0.05, seed: int = 100):
    rng = np.random.default_rng(seed)
    t_xor = TASKS["XOR"]
    L = np.array(L_init, float, copy=True)
    B = len(L)
    r_grid, _, _ = r_tables(net)
    extrema = find_r_extrema(net)
    L_stars = np.array([e[0] for e in extrema])
    d2r_stars = np.array([e[3] for e in extrema])

    p_log = np.zeros(steps)
    stats = {"early": {"even": [], "odd": []}, "late": {"even": [], "odd": []}}
    step_sizes_late = []

    for it in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        base = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)

        if mode == "XOR":
            ok = right(base[..., -1], t_xor, degrees=35.0)
            intervene = ~ok
            t_use = t_xor
        elif mode == "rand":
            t_use = rng.choice([-1.0, 1.0], size=(B, len(EXAMPLES)))
            intervene = rng.random((B, len(EXAMPLES))) < p_schedule[it]
        else:
            raise ValueError(mode)

        pv = np.where(intervene, push, 0.0)
        p_log[it] = float(intervene.mean())
        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t_use, pv, tol=0.0)

        _, dlnV_al = net.energy_and_grad(alone, L)
        _, dlnV_ta = net.energy_and_grad(taught, L)
        g = -(dlnV_ta - dlnV_al).mean(1)

        win = "early" if 20 <= it < 120 else ("late" if 300 <= it < 450 else None)
        if win is not None and it % 5 == 0:
            a_al, b_al = alone[..., net.links[:, 0]], alone[..., net.links[:, 1]]
            c_al = 2.0 * (a_al * b_al.conj()).real / (abs(a_al) ** 2 + abs(b_al) ** 2 + 1e-18)
            a_ta, b_ta = taught[..., net.links[:, 0]], taught[..., net.links[:, 1]]
            c_ta = 2.0 * (a_ta * b_ta.conj()).real / (abs(a_ta) ** 2 + abs(b_ta) ** 2 + 1e-18)

            r_val = np.interp(L, net.L_grid, r_grid)[:, None, :]
            dc = c_ta - c_al
            A_per_ex = dc / ((1.0 + r_val * c_ta) * (1.0 + r_val * c_al) + 1e-18)

            idx_near = np.argmin(np.abs(L[..., None] - L_stars[None, None, :]), axis=-1)
            d2r_near = d2r_stars[idx_near]
            is_even = d2r_near > 0
            near_harm = np.abs(L - L_stars[idx_near]) < 0.08 * net.lam

            A_mean = A_per_ex.mean(1)
            dc_mean = dc.mean(1)
            stab_full = d2r_near * A_mean
            stab_num = d2r_near * dc_mean
            mult = 1.0 - 10.0 * eta * stab_full

            for cls_name, cls_mask in (("even", is_even & near_harm), ("odd", (~is_even) & near_harm)):
                if np.any(cls_mask):
                    stats[win][cls_name].append((
                        float(c_al.mean(1)[cls_mask].mean()),
                        float(c_ta.mean(1)[cls_mask].mean()),
                        float(dc_mean[cls_mask].mean()),
                        float(A_mean[cls_mask].mean()),
                        float(stab_num[cls_mask].mean()),
                        float(stab_full[cls_mask].mean()),
                        float((stab_full[cls_mask] > 0).mean()),
                        float((stab_num[cls_mask] > 0).mean()),
                        float(np.median(mult[cls_mask])),
                        float(np.mean(mult[cls_mask] < -1.0)),
                    ))

        L_next = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)
        if it >= 350:
            step_sizes_late.append(float(np.mean(np.abs(L_next - L))))
        L = L_next

    return L, p_log, stats, float(np.mean(step_sizes_late))


def run_no_log(net: IsoNet, L_init: np.ndarray, mode: str, p_schedule: np.ndarray | None = None,
               steps: int = 450, push: float = 2.0, eta: float = 1.5, mistune: float = 0.05, seed: int = 100):
    rng = np.random.default_rng(seed)
    t_xor = TASKS["XOR"]
    L = np.array(L_init, float, copy=True)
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
        V_al, dlnV_al = net.energy_and_grad(alone, L)
        V_ta, dlnV_ta = net.energy_and_grad(taught, L)
        g = -(dlnV_ta * V_ta - dlnV_al * V_al).mean(1)
        L = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)
    return L


def print_stats(label: str, stats: dict, step_late: float):
    print(f"\n--- {label} (mean late |ΔL| = {step_late:.4f}) ---", flush=True)
    for win in ("early", "late"):
        for cls in ("even", "odd"):
            rows = stats[win][cls]
            if not rows:
                continue
            arr = np.mean(rows, axis=0)
            print(
                f"  {win:5s} {cls:4s} | c_al={arr[0]:+.3f} c_ta={arr[1]:+.3f} | "
                f"E[Δc]={arr[2]:+.4f} E[A]={arr[3]:+.4f} | "
                f"r''·Δc={arr[4]:+.5f} (>0:{arr[7]*100:4.1f}%) | "
                f"r''·A={arr[5]:+.5f} (>0:{arr[6]*100:4.1f}%) | "
                f"med_mult={arr[8]:+.2f} (<-1:{arr[9]*100:4.1f}%)",
                flush=True,
            )


def main():
    t0 = time.time()
    net1 = IsoNet(hidden=16, p=Params(omega=3.0, thickness=0.020, motor=0.5))
    net2 = IsoNet(hidden=16, p=Params(omega=3.75, thickness=0.020, motor=0.5))

    print("=== 1. EXACT EXTREMA OF r(L) = Re(R)/P ===", flush=True)
    for name, net in (("ω1=3.00", net1), ("ω2=3.75", net2)):
        print(f"  {name} (λ = {net.lam:.4f}):", flush=True)
        for Ls, w, rs, d2rs in find_r_extrema(net):
            if 0.8 <= w <= 3.2:
                kind = "EVEN (in-phase min)" if d2rs > 0 else "ODD  (anti-phase max)"
                print(f"    L*={Ls:6.2f} ({w:.4f}λ) | {kind} | r={rs:+.4f} | r''={d2rs:+.5f} | -r*r''={-rs*d2rs:+.5f}", flush=True)

    B = 24
    rng = np.random.default_rng(42)
    L0 = init_lengths(net1, rng, B, lo=36.0, hi=74.0)
    L1, _ = train_logged(net1, "XOR", L0, steps=450, rng=rng)

    print("\n=== 2. DIRECT STABILITY MEASUREMENT IN GROUP A vs GROUP B1 (ω: 3.0 -> 3.75) ===", flush=True)
    L_A, p_A, st_A, dl_A = measure_group_stability(net2, L1, mode="XOR", steps=450, seed=100)
    sc_A = score(net2, "XOR", L_A, starts=16)
    print(f"Group A  (XOR)  | 100%:{int((sc_A>0.99).sum()):2d}/{B} mean={sc_A.mean():.3f} | {summarize(L_A, net2.lam)}", flush=True)
    print_stats("Group A (XOR teacher)", st_A, dl_A)

    L_B1, _, st_B1, dl_B1 = measure_group_stability(net2, L1, mode="rand", p_schedule=p_A, steps=450, seed=100)
    sc_B1 = score(net2, "XOR", L_B1, starts=16)
    print(f"\nGroup B1 (Rand) | 100%:{int((sc_B1>0.99).sum()):2d}/{B} mean={sc_B1.mean():.3f} | {summarize(L_B1, net2.lam)}", flush=True)
    print_stats("Group B1 (Random targets, matched rate)", st_B1, dl_B1)

    print("\n=== 3. FALSIFIABLE TEST: CONTRASTIVE dV/dL (NO LOG DENOMINATOR) ===", flush=True)
    L_B1_nl = run_no_log(net2, L1, mode="rand", p_schedule=p_A, steps=450, seed=100)
    sc_B1_nl = score(net2, "XOR", L_B1_nl, starts=16)
    print(f"Group B1 (dV/dL, NO log) | 100%:{int((sc_B1_nl>0.99).sum()):2d}/{B} mean={sc_B1_nl.mean():.3f} | {summarize(L_B1_nl, net2.lam)}", flush=True)

    L_A_nl = run_no_log(net2, L1, mode="XOR", steps=450, seed=100)
    sc_A_nl = score(net2, "XOR", L_A_nl, starts=16)
    print(f"Group A  (dV/dL, NO log) | 100%:{int((sc_A_nl>0.99).sum()):2d}/{B} mean={sc_A_nl.mean():.3f} | {summarize(L_A_nl, net2.lam)}", flush=True)
    print(f"\nTotal runtime: {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
