"""Task G1 — Physical validation and boundary-term diagnosis of continuum vs. discrete strings.

Compares 5 matched string formulations under identical initial lengths L0, paired RNG streams,
hyperparameters, equal-duration counterfactual contrast, and strict 16-start evaluation:

  1. discrete_100            : Original discrete IsoNet (N = 100)
  2. discrete_100_minus_end  : Discrete N = 100 minus ONLY the O(1/N) half-segment self-impedance term
  3. discrete_400            : Discrete IsoNet (N = 400)
  4. continuum               : Exact analytical continuum string (closed-form impedances & energy)
  5. continuum_plus_end100   : Continuum PLUS ONLY the N = 100 half-segment self-impedance term

Experiments:
  Part A — 5-seed paired XOR from scratch (published seeds 10, 20, 30, 42, 99; B = 24 -> 120 nets/model):
    - Exact accuracy, per-network scores, distance to m*lam/2 AND distance to each model's own energy minima
    - Output-node effective self-detuning diagnostic Im(M_oo) & output angular margins
    - Cross-evaluation of every model's 120 trained networks on discrete_100 and on continuum
  Part B — Exact published downward frequency jump XOR 3.0 -> 2.25 (B = 24, steps = 450 pre / 450 post,
    seed = 42 pre-jump, seed = 100 post-jump; Groups A, B1, C, C2) across all 5 models, plus explicit
    verification of discrete_100 = 3/24 (published) vs. the earlier ad-hoc 500-step/seed-42 run (1/24).

No original modules in isonet/ or manuscript/ are modified.
Run from repository root:
  python -m experiments.g1_boundary_validation
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import json
import os
import platform
from pathlib import Path
import time
import numpy as np

from isonet.network import EXAMPLES, N_FORCED, TASKS, IsoNet, right
from isonet.params import Params
from isonet.theory import wavelength
from isonet.train import init_lengths, score
from experiments.final_verification import snap_nearest, snap_same_parity
from experiments.frequency_jump_controls import (
    parity_diff,
    train_logged,
    train_random_teacher,
)

SEEDS_5 = (10, 20, 30, 42, 99)
MODEL_ORDER = (
    "discrete_100",
    "discrete_100_minus_end",
    "discrete_400",
    "continuum",
    "continuum_plus_end100",
)


def wave_number(p: Params):
    C = p.tension + 1j * p.omega * p.density * p.inner
    q = np.sqrt(p.density * (p.omega ** 2 - 1j * p.omega * p.air) / C)
    return q, C


def continuum_response(p: Params, length: np.ndarray):
    L = np.atleast_1d(np.asarray(length, float))
    q, C = wave_number(p)
    z = q * L
    return -C * q / np.tan(z), C * q / np.sin(z)


def sinhc(x: np.ndarray) -> np.ndarray:
    return np.divide(np.sinh(x), x, out=np.ones_like(x), where=x != 0)


def continuum_energy_terms(p: Params, length: np.ndarray):
    L = np.atleast_1d(np.asarray(length, float))
    q, _ = wave_number(p)
    a, b = q.real * L, q.imag * L
    I = L / 2.0 * (sinhc(2.0 * b) + np.sinc(2.0 * a / np.pi))
    J = L / 2.0 * (np.cos(a) * sinhc(b) + np.cosh(b) * np.sinc(a / np.pi))
    pref = p.tension * p.amplitude ** 2 / 4.0 * np.abs(q / np.sin(q * L)) ** 2
    return pref * I, (-pref * J).astype(complex)


def half_segment_term(p: Params, length: np.ndarray, N_ref: int = 100) -> np.ndarray:
    """Exact O(1/N) boundary self-impedance term of the discrete N-segment chain:
       s_disc(L) = -kappa*sin(z)*cot(N*z) + half_seg,  half_seg = -0.5*rho*(w^2 - i*w*air)*(L/N).
    """
    dx = np.asarray(length, float) / float(N_ref)
    return -0.5 * p.density * (p.omega ** 2 - 1j * p.omega * p.air) * dx


class ContinuumIsoNet(IsoNet):
    """Exact continuum string backend; inherits all oscillator dynamics & integration unchanged."""

    def __init__(self, hidden: int = 16, p: Params | None = None,
                 L_min: float = 12.0, L_max: float = 180.0, n_grid: int = 6000):
        self.p = p or Params()
        self.hidden = hidden
        o = N_FORCED + hidden
        self.links = np.array(
            [(i, N_FORCED + k) for i in range(N_FORCED) for k in range(hidden)]
            + [(N_FORCED + k, o) for k in range(hidden)]
            + [(2, o)],
            dtype=int,
        )
        self.n, self.K = o + 1, len(self.links)
        self.lam = wavelength(self.p)
        self.L_min, self.L_max = float(L_min), float(L_max)
        self.L_grid = np.linspace(self.L_min, self.L_max, n_grid)
        s, x = continuum_response(self.p, self.L_grid)
        self.self_grid = s * self.p.thickness
        self.cross_grid = x * self.p.thickness
        P, R = continuum_energy_terms(self.p, self.L_grid)
        self.P_grid, self.R_grid = P, R
        self.dP_grid = np.gradient(P, self.L_grid)
        self.dR_grid = np.gradient(R.real, self.L_grid) + 1j * np.gradient(R.imag, self.L_grid)


def build_model(model_name: str, omega: float = 3.0) -> IsoNet:
    base_p = Params(omega=omega, thickness=0.020, motor=0.5)
    if model_name == "discrete_100":
        return IsoNet(hidden=16, p=replace(base_p, units=100))
    if model_name == "discrete_100_minus_end":
        net = IsoNet(hidden=16, p=replace(base_p, units=100))
        net.self_grid = net.self_grid - half_segment_term(net.p, net.L_grid, N_ref=100) * net.p.thickness
        return net
    if model_name == "discrete_400":
        return IsoNet(hidden=16, p=replace(base_p, units=400))
    if model_name == "continuum":
        return ContinuumIsoNet(hidden=16, p=base_p)
    if model_name == "continuum_plus_end100":
        net = ContinuumIsoNet(hidden=16, p=base_p)
        net.self_grid = net.self_grid + half_segment_term(net.p, net.L_grid, N_ref=100) * net.p.thickness
        return net
    raise ValueError(f"Unknown model: {model_name}")


def own_energy_minima(net: IsoNet) -> np.ndarray:
    """All local minima of V(L) for c = +1 (even) and c = -1 (odd) on this model's own grid."""
    P = net.P_grid
    R = net.R_grid.real
    mins = []
    for c_val in (1.0, -1.0):
        V = 2.0 * (P + R * c_val)
        idx = np.where((V[1:-1] < V[:-2]) & (V[1:-1] < V[2:]))[0] + 1
        mins.append(net.L_grid[idx])
    return np.sort(np.concatenate(mins))


def dist_to_own_minima_lam(L: np.ndarray, own_mins: np.ndarray, lam: float) -> float:
    d = np.min(np.abs(L[..., None] - own_mins[None, None, :]), axis=-1) / lam
    return float(d.mean())


def network_diagnostics(net: IsoNet, L: np.ndarray, task: str = "XOR") -> dict:
    """Measure output-node effective self-detuning Im(M_oo) and output angular margins."""
    M = net.matrix(L)
    im_out = M[:, -1, -1].imag                  # effective detuning on output oscillator (rad/s)
    re_out = M[:, -1, -1].real                  # effective damping on output oscillator
    im_hid = M[:, N_FORCED:-1, N_FORCED:-1].diagonal(axis1=1, axis2=2).imag
    u = net.settle(M, net.start(len(L), np.random.default_rng(99), EXAMPLES), 240.0, tol=0.0)
    z_out = u[..., -1]
    t = TASKS[task]
    ang_err = np.abs(np.rad2deg(np.angle(z_out * t[None, :])))  # (B, 4)
    worst_err_per_net = ang_err.max(axis=1)
    amp_out = np.abs(z_out)
    return {
        "im_M_out_mean": float(im_out.mean()),
        "im_M_out_std": float(im_out.std()),
        "re_M_out_mean": float(re_out.mean()),
        "im_M_hid_mean": float(im_hid.mean()),
        "worst_ang_err_median_deg": float(np.median(worst_err_per_net)),
        "worst_ang_err_mean_deg": float(worst_err_per_net.mean()),
        "min_out_amp": float(amp_out.min()),
        "mean_out_amp": float(amp_out.mean()),
    }


def verify_model_sanity():
    """Verify quadrature accuracy (<1e-12) and exact 0.00e+00 zero-teacher contrast on all 5 models."""
    p = Params()
    L = np.linspace(12.0, 180.0, 6000)
    Pc, Rc = continuum_energy_terms(p, L)
    z, w = np.polynomial.legendre.leggauss(128)
    l = L[::61, None]; x = l * (z + 1.0) / 2.0
    q, _ = wave_number(p)
    A = -q * np.cos(q * (l - x)) / np.sin(q * l)
    B = q * np.cos(q * x) / np.sin(q * l)
    Pq = p.tension * p.amplitude ** 2 / 4.0 * np.sum(np.abs(A) ** 2 * w * l / 2.0, axis=1)
    Rq = p.tension * p.amplitude ** 2 / 4.0 * np.sum(A * B.conj() * w * l / 2.0, axis=1)
    p_err = float(np.max(np.abs(Pc[::61] - Pq) / np.maximum(np.abs(Pq), 1e-15)))
    r_err = float(np.max(np.abs(Rc[::61].real - Rq.real) / np.maximum(np.abs(Rq.real), 1e-15)))
    assert p_err < 1e-11 and r_err < 1e-11, (p_err, r_err)

    zero_leaks = {}
    for name in MODEL_ORDER:
        net = build_model(name, omega=3.0)
        rng = np.random.default_rng(42)
        L0 = init_lengths(net, rng, 8)
        M = net.matrix(L0, 0.05 * rng.normal(size=(8, net.n)))
        base = net.settle(M, net.start(8, rng, EXAMPLES), 140.0, tol=1e-4)
        al = net.settle(M, base, 55.0, tol=0.0)
        ta = net.settle(M, base, 55.0, TASKS["XOR"], np.zeros((8, 4)), tol=0.0)
        _, dal = net.energy_and_grad(al, L0)
        _, dta = net.energy_and_grad(ta, L0)
        leak = float(np.max(np.abs(dta - dal)))
        assert leak == 0.0, (name, leak)
        zero_leaks[name] = leak
    return {"quad_P_max_rel_err": p_err, "quad_R_max_rel_err": r_err, "zero_teacher_max_leak": zero_leaks}


def run_jump_for_model(net3: IsoNet, net_new: IsoNet, mins3: np.ndarray, mins_new: np.ndarray,
                       B: int = 24, steps_jump: int = 450) -> dict:
    """Exact published frequency-jump protocol from final_verification.py (seed=42 pre, seed=100 post)."""
    rng_j = np.random.default_rng(42)
    L0_j = init_lengths(net3, rng_j, B, lo=36.0, hi=74.0)
    L1, _ = train_logged(net3, "XOR", L0_j, steps=steps_jump, rng=rng_j)
    sc_pre = score(net3, "XOR", L1, starts=16, seed=99)
    sc_post0 = score(net_new, "XOR", L1, starts=16, seed=99)

    L_C = snap_nearest(L1, net_new.lam)
    sc_C = score(net_new, "XOR", L_C, starts=16, seed=99)

    L_C2 = snap_same_parity(L1, net3.lam, net_new.lam, net_new.L_min + 2.0, net_new.L_max - 2.0)
    sc_C2 = score(net_new, "XOR", L_C2, starts=16, seed=99)

    L_A, p_A = train_logged(net_new, "XOR", L1, steps=steps_jump, rng=np.random.default_rng(100))
    sc_A = score(net_new, "XOR", L_A, starts=16, seed=99)
    _, dA_p = parity_diff(L_A, L_C, net_new.lam)
    _, dA_p2 = parity_diff(L_A, L_C2, net_new.lam)

    L_B1, r_B1 = train_random_teacher(net_new, L1, steps=steps_jump, rng=np.random.default_rng(100), p_schedule=p_A)
    sc_B1 = score(net_new, "XOR", L_B1, starts=16, seed=99)

    def _jstats(L_cur, sc_cur, lam_cur, mins_cur):
        w = L_cur / lam_cur
        return {
            "perfect": int((sc_cur > 0.99).sum()),
            "mean_acc": float(sc_cur.mean()),
            "scores": [round(float(x), 4) for x in sc_cur],
            "dist_half_lam": float(np.abs(w - np.round(2.0 * w) / 2.0).mean()),
            "dist_own_min_lam": dist_to_own_minima_lam(L_cur, mins_cur, lam_cur),
            "frac_within_0_01_lam": float((np.abs(w - np.round(2.0 * w) / 2.0) < 0.01).mean()),
        }

    return {
        "pre_jump": _jstats(L1, sc_pre, net3.lam, mins3),
        "post_jump_unadapted": _jstats(L1, sc_post0, net_new.lam, mins_new),
        "group_A": {
            **_jstats(L_A, sc_A, net_new.lam, mins_new),
            "teach_rate": float(p_A.mean()),
            "sign_diff_vs_C": dA_p,
            "sign_diff_vs_C2": dA_p2,
            "diagnostics": network_diagnostics(net_new, L_A, task="XOR"),
        },
        "group_B1": {
            **_jstats(L_B1, sc_B1, net_new.lam, mins_new),
            "actual_rate": float(r_B1),
        },
        "group_C": _jstats(L_C, sc_C, net_new.lam, mins_new),
        "group_C2": _jstats(L_C2, sc_C2, net_new.lam, mins_new),
    }


def run_model_full(model_name: str, B: int = 24, steps_xor: int = 500, steps_jump: int = 450) -> dict:
    """Execute Part A (5-seed XOR + cross-eval), Part B (3.0 -> 2.25), and Part C (3.0 -> 3.75)."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    t_start = time.perf_counter()

    net3 = build_model(model_name, omega=3.0)
    net225 = build_model(model_name, omega=2.25)
    net375 = build_model(model_name, omega=3.75)
    net_ref_d100 = build_model("discrete_100", omega=3.0)
    net_ref_cont = build_model("continuum", omega=3.0)
    mins3 = own_energy_minima(net3)
    mins225 = own_energy_minima(net225)
    mins375 = own_energy_minima(net375)

    # --- PART A: 5 published seeds (10, 20, 30, 42, 99), paired L0 and paired RNG stream ---
    part_a_seeds = []
    for seed in SEEDS_5:
        t0 = time.perf_counter()
        rng = np.random.default_rng(seed)
        L0 = init_lengths(net3, rng, B, lo=36.0, hi=74.0)
        L, p_teach = train_logged(net3, "XOR", L0, steps=steps_xor, rng=rng)
        sc = score(net3, "XOR", L, starts=16, seed=99)
        sc_on_d100 = score(net_ref_d100, "XOR", L, starts=16, seed=99)
        sc_on_cont = score(net_ref_cont, "XOR", L, starts=16, seed=99)
        w = L / net3.lam
        dist_hl = float(np.abs(w - np.round(2.0 * w) / 2.0).mean())
        dist_own = dist_to_own_minima_lam(L, mins3, net3.lam)
        diag = network_diagnostics(net3, L, task="XOR")
        def _transfer_flips(sc_src: np.ndarray, sc_dst: np.ndarray) -> dict:
            a, b = sc_src > 0.99, sc_dst > 0.99
            return {
                "both_pass": int((a & b).sum()),
                "only_native": [
                    {"net_idx": int(i), "native": round(float(sc_src[i]), 4), "transfer": round(float(sc_dst[i]), 4)}
                    for i in np.where(a & ~b)[0]
                ],
                "only_transfer": [
                    {"net_idx": int(i), "native": round(float(sc_src[i]), 4), "transfer": round(float(sc_dst[i]), 4)}
                    for i in np.where(~a & b)[0]
                ],
                "neither_pass": int((~a & ~b).sum()),
            }

        row = {
            "seed": seed,
            "perfect": int((sc > 0.99).sum()),
            "mean_acc": float(sc.mean()),
            "scores": [round(float(x), 4) for x in sc],
            "dist_half_lam": dist_hl,
            "dist_own_min_lam": dist_own,
            "frac_within_0_01_lam": float((np.abs(w - np.round(2.0 * w) / 2.0) < 0.01).mean()),
            "mean_teach_rate": float(p_teach.mean()),
            "transfer_on_d100_perfect": int((sc_on_d100 > 0.99).sum()),
            "transfer_on_d100_mean": float(sc_on_d100.mean()),
            "transfer_on_d100_scores": [round(float(x), 4) for x in sc_on_d100],
            "transfer_on_d100_discordances": _transfer_flips(sc, sc_on_d100),
            "transfer_on_cont_perfect": int((sc_on_cont > 0.99).sum()),
            "transfer_on_cont_mean": float(sc_on_cont.mean()),
            "transfer_on_cont_scores": [round(float(x), 4) for x in sc_on_cont],
            "transfer_on_cont_discordances": _transfer_flips(sc, sc_on_cont),
            "diagnostics": diag,
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }
        part_a_seeds.append(row)
        print(
            f"[{model_name:23s}] seed={seed:2d} | {row['perfect']:2d}/24 ({row['mean_acc']:.4f}) | "
            f"d_hl={dist_hl:.4f}λ d_own={dist_own:.4f}λ | ->d100:{row['transfer_on_d100_perfect']:2d}/24 "
            f"->cont:{row['transfer_on_cont_perfect']:2d}/24 | Im(M_out)={diag['im_M_out_mean']:+.4f}",
            flush=True,
        )

    # Aggregate Part A
    tot_perf = sum(r["perfect"] for r in part_a_seeds)
    part_a_agg = {
        "total_perfect": tot_perf,
        "total_nets": B * len(SEEDS_5),
        "perfect_pct": round(100.0 * tot_perf / (B * len(SEEDS_5)), 2),
        "per_seed_perfect": [r["perfect"] for r in part_a_seeds],
        "mean_acc": float(np.mean([r["mean_acc"] for r in part_a_seeds])),
        "std_seed_acc": float(np.std([r["mean_acc"] for r in part_a_seeds])),
        "mean_dist_half_lam": float(np.mean([r["dist_half_lam"] for r in part_a_seeds])),
        "mean_dist_own_min_lam": float(np.mean([r["dist_own_min_lam"] for r in part_a_seeds])),
        "transfer_on_d100_total_perfect": sum(r["transfer_on_d100_perfect"] for r in part_a_seeds),
        "transfer_on_d100_mean": float(np.mean([r["transfer_on_d100_mean"] for r in part_a_seeds])),
        "transfer_on_cont_total_perfect": sum(r["transfer_on_cont_perfect"] for r in part_a_seeds),
        "transfer_on_cont_mean": float(np.mean([r["transfer_on_cont_mean"] for r in part_a_seeds])),
        "mean_im_M_out": float(np.mean([r["diagnostics"]["im_M_out_mean"] for r in part_a_seeds])),
        "mean_worst_ang_err_deg": float(np.mean([r["diagnostics"]["worst_ang_err_mean_deg"] for r in part_a_seeds])),
    }

    # --- PART B & PART C: Exact published frequency jumps (3.0 -> 2.25 and 3.0 -> 3.75) ---
    part_b = run_jump_for_model(net3, net225, mins3, mins225, B=B, steps_jump=steps_jump)
    part_c = run_jump_for_model(net3, net375, mins3, mins375, B=B, steps_jump=steps_jump)

    # Explicit forensic check for discrete_100: why ad-hoc (500 pre + seed=42 post) gave 1/24 vs published 3/24
    adhoc_check = None
    if model_name == "discrete_100":
        rng_ah = np.random.default_rng(42)
        L0_ah = init_lengths(net3, rng_ah, B, lo=36.0, hi=74.0)
        L1_ah, _ = train_logged(net3, "XOR", L0_ah, steps=500, rng=rng_ah)
        L_dn_ah, _ = train_logged(net225, "XOR", L1_ah, steps=450, rng=np.random.default_rng(42))
        sc_dn_ah = score(net225, "XOR", L_dn_ah, starts=16, seed=99)
        adhoc_check = {
            "protocol": "500 pre-jump steps (seed=42) + 450 post-jump steps (seed=42)",
            "perfect": int((sc_dn_ah > 0.99).sum()),
            "mean_acc": float(sc_dn_ah.mean()),
            "published_protocol": "450 pre-jump steps (seed=42) + 450 post-jump steps (seed=100)",
            "published_perfect": part_b["group_A"]["perfect"],
            "published_mean_acc": part_b["group_A"]["mean_acc"],
        }

    print(
        f"[{model_name:23s}] JUMP 3.0->2.25 | pre={part_b['pre_jump']['perfect']:2d}/24 | "
        f"A={part_b['group_A']['perfect']:2d}/24 ({part_b['group_A']['mean_acc']:.3f}) | "
        f"B1={part_b['group_B1']['perfect']:2d}/24 d={part_b['group_B1']['dist_half_lam']:.4f}λ₂ | "
        f"C={part_b['group_C']['perfect']:2d}/24 | C2={part_b['group_C2']['perfect']:2d}/24 ({part_b['group_C2']['mean_acc']:.3f})",
        flush=True,
    )
    print(
        f"[{model_name:23s}] JUMP 3.0->3.75 | pre={part_c['pre_jump']['perfect']:2d}/24 | "
        f"A={part_c['group_A']['perfect']:2d}/24 ({part_c['group_A']['mean_acc']:.3f}) | "
        f"B1={part_c['group_B1']['perfect']:2d}/24 d={part_c['group_B1']['dist_half_lam']:.4f}λ₂ | "
        f"C={part_c['group_C']['perfect']:2d}/24 | C2={part_c['group_C2']['perfect']:2d}/24 ({part_c['group_C2']['mean_acc']:.3f}) | "
        f"total={time.perf_counter()-t_start:.1f}s",
        flush=True,
    )
    return {
        "model": model_name,
        "part_a_seeds": part_a_seeds,
        "part_a_aggregate": part_a_agg,
        "part_b_downward_jump": part_b,
        "part_c_upward_jump": part_c,
        "adhoc_1_vs_3_check": adhoc_check,
        "total_elapsed_s": round(time.perf_counter() - t_start, 2),
    }


def run_inertial_vs_dissipative_split(B: int = 24) -> dict:
    """Separate inertial (-0.5*rho*w^2*dx) vs dissipative (+0.5j*rho*w*air*dx) parts of half_seg
    injected into ContinuumIsoNet (seed=42, XOR from scratch + upward jump 3.0 -> 3.75).
    """
    out = {}
    for variant, mode in [("continuum_plus_inertial_only", "real"), ("continuum_plus_dissipative_only", "imag")]:
        def _build(omega):
            net = ContinuumIsoNet(hidden=16, p=Params(omega=omega, thickness=0.020, motor=0.5))
            hs = half_segment_term(net.p, net.L_grid, N_ref=100)
            term = hs.real.astype(complex) if mode == "real" else (1j * hs.imag)
            net.self_grid = net.self_grid + term * net.p.thickness
            return net
        net3 = _build(3.0)
        net375 = _build(3.75)
        rng = np.random.default_rng(42)
        L0 = init_lengths(net3, rng, B, lo=36.0, hi=74.0)
        L, _ = train_logged(net3, "XOR", L0, steps=500, rng=rng)
        sc = score(net3, "XOR", L, starts=16, seed=99)
        j375 = run_jump_for_model(net3, net375, own_energy_minima(net3), own_energy_minima(net375), B=B, steps_jump=450)
        out[variant] = {
            "xor_seed42_perfect": int((sc > 0.99).sum()),
            "xor_seed42_mean_acc": float(sc.mean()),
            "xor_seed42_scores": [round(float(x), 4) for x in sc],
            "jump_3_to_375_A_perfect": j375["group_A"]["perfect"],
            "jump_3_to_375_A_mean_acc": j375["group_A"]["mean_acc"],
            "jump_3_to_375_C2_perfect": j375["group_C2"]["perfect"],
        }
        print(
            f"[Split {variant:32s}] XOR seed42={out[variant]['xor_seed42_perfect']:2d}/24 ({out[variant]['xor_seed42_mean_acc']:.4f}) | "
            f"jump 3.0->3.75 A={out[variant]['jump_3_to_375_A_perfect']:2d}/24 ({out[variant]['jump_3_to_375_A_mean_acc']:.3f})",
            flush=True,
        )
    return out


def mcnemar_exact(rows_a: list[dict], rows_b: list[dict]) -> dict:
    """Paired comparison of binary 100% outcomes (score > 0.99) between two models on identical networks,
    preserving exact individual discordant network identifiers (seed, net_idx, score_a, score_b).
    """
    from math import comb
    both = 0
    only_a_nets, only_b_nets, neither_nets = [], [], []
    for ra, rb in zip(rows_a, rows_b):
        seed = int(ra["seed"])
        for i, (sa, sb) in enumerate(zip(ra["scores"], rb["scores"])):
            pa, pb = sa > 0.99, sb > 0.99
            rec = {"seed": seed, "net_idx": i, "score_a": float(sa), "score_b": float(sb)}
            if pa and pb:
                both += 1
            elif pa and not pb:
                only_a_nets.append(rec)
            elif pb and not pa:
                only_b_nets.append(rec)
            else:
                neither_nets.append(rec)
    only_a, only_b, neither = len(only_a_nets), len(only_b_nets), len(neither_nets)
    n_disc = only_a + only_b
    if n_disc == 0:
        p_val = 1.0
    else:
        k = min(only_a, only_b)
        p_val = min(1.0, 2.0 * sum(comb(n_disc, i) for i in range(k + 1)) / (2 ** n_disc))
    return {
        "both": both,
        "only_a": only_a,
        "only_b": only_b,
        "neither": neither,
        "concordance_pct": round(100.0 * (both + neither) / (both + only_a + only_b + neither), 2),
        "discordance_pct": round(100.0 * n_disc / (both + only_a + only_b + neither), 2),
        "exact_mcnemar_p": p_val,
        "only_a_nets": only_a_nets,
        "only_b_nets": only_b_nets,
        "neither_nets": neither_nets,
    }


def main():
    t_all = time.perf_counter()
    print("=== TASK G1: 5-MODEL BOUNDARY-TERM CROSSOVER + DOWNWARD JUMP 3.0 -> 2.25 ===", flush=True)
    sanity = verify_model_sanity()
    print(f"[Sanity] Quadrature max rel err: P={sanity['quad_P_max_rel_err']:.2e}, R={sanity['quad_R_max_rel_err']:.2e}; "
          f"zero-teacher leak all 5 models = 0.00e+00", flush=True)

    results_by_model = {}
    with ProcessPoolExecutor(max_workers=len(MODEL_ORDER) + 1) as ex:
        futs = {ex.submit(run_model_full, m): m for m in MODEL_ORDER}
        split_fut = ex.submit(run_inertial_vs_dissipative_split, 24)
        for f in as_completed(futs):
            res = f.result()
            results_by_model[res["model"]] = res
        split_res = split_fut.result()

    ordered = [results_by_model[m] for m in MODEL_ORDER]

    # Paired McNemar tests across the 120 identical networks (with individual discordant network IDs)
    paired_tests = {
        "discrete_100_vs_continuum": mcnemar_exact(results_by_model["discrete_100"]["part_a_seeds"], results_by_model["continuum"]["part_a_seeds"]),
        "discrete_100_vs_discrete_100_minus_end": mcnemar_exact(results_by_model["discrete_100"]["part_a_seeds"], results_by_model["discrete_100_minus_end"]["part_a_seeds"]),
        "continuum_vs_continuum_plus_end100": mcnemar_exact(results_by_model["continuum"]["part_a_seeds"], results_by_model["continuum_plus_end100"]["part_a_seeds"]),
        "discrete_100_vs_continuum_plus_end100": mcnemar_exact(results_by_model["discrete_100"]["part_a_seeds"], results_by_model["continuum_plus_end100"]["part_a_seeds"]),
        "discrete_100_minus_end_vs_continuum": mcnemar_exact(results_by_model["discrete_100_minus_end"]["part_a_seeds"], results_by_model["continuum"]["part_a_seeds"]),
        "discrete_400_vs_continuum": mcnemar_exact(results_by_model["discrete_400"]["part_a_seeds"], results_by_model["continuum"]["part_a_seeds"]),
    }

    payload = {
        "protocol": {
            "seeds_part_a": list(SEEDS_5),
            "batch": 24,
            "steps_xor": 500,
            "steps_jump": 450,
            "jump_seed_pre": 42,
            "jump_seed_post": 100,
            "eval_starts": 16,
            "eval_seed": 99,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "sanity": sanity,
        "models": ordered,
        "paired_mcnemar_120": paired_tests,
        "inertial_vs_dissipative_split": split_res,
        "wall_s": round(time.perf_counter() - t_all, 2),
    }

    out_path = Path("experiments/g1_boundary_results.json")
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("\n=== SUMMARY: PART A (5 SEEDS x 24 = 120 NETWORKS) ===", flush=True)
    for m in MODEL_ORDER:
        a = results_by_model[m]["part_a_aggregate"]
        print(
            f"{m:24s} | {a['total_perfect']:3d}/120 ({a['perfect_pct']:5.1f}%) | acc={a['mean_acc']:.4f} | "
            f"d_hl={a['mean_dist_half_lam']:.5f}λ d_own={a['mean_dist_own_min_lam']:.5f}λ | "
            f"->d100:{a['transfer_on_d100_total_perfect']:3d}/120 ->cont:{a['transfer_on_cont_total_perfect']:3d}/120 | "
            f"Im(M_out)={a['mean_im_M_out']:+.4f}",
            flush=True,
        )

    print("\n=== PAIRED McNEMAR TESTS (120 PAIRED NETWORKS) ===", flush=True)
    for k, v in paired_tests.items():
        print(f"  {k:40s}: both={v['both']:3d}, onlyA={v['only_a']:2d}, onlyB={v['only_b']:2d}, neither={v['neither']:2d}, p={v['exact_mcnemar_p']:.3e}", flush=True)

    print("\n=== SUMMARY: PART B (EXACT PUBLISHED JUMP XOR 3.0 -> 2.25, B=24) ===", flush=True)
    for m in MODEL_ORDER:
        b = results_by_model[m]["part_b_downward_jump"]
        print(
            f"{m:24s} | pre={b['pre_jump']['perfect']:2d}/24 | "
            f"A={b['group_A']['perfect']:2d}/24 ({b['group_A']['mean_acc']:.3f}) d={b['group_A']['dist_half_lam']:.4f}λ₂ | "
            f"B1={b['group_B1']['perfect']:2d}/24 d={b['group_B1']['dist_half_lam']:.4f}λ₂ | "
            f"C={b['group_C']['perfect']:2d}/24 ({b['group_C']['mean_acc']:.3f}) | "
            f"C2={b['group_C2']['perfect']:2d}/24 ({b['group_C2']['mean_acc']:.3f})",
            flush=True,
        )
    print("\n=== SUMMARY: PART C (EXACT PUBLISHED JUMP XOR 3.0 -> 3.75, B=24) ===", flush=True)
    for m in MODEL_ORDER:
        c = results_by_model[m]["part_c_upward_jump"]
        print(
            f"{m:24s} | pre={c['pre_jump']['perfect']:2d}/24 | "
            f"A={c['group_A']['perfect']:2d}/24 ({c['group_A']['mean_acc']:.3f}) d={c['group_A']['dist_half_lam']:.4f}λ₂ | "
            f"B1={c['group_B1']['perfect']:2d}/24 d={c['group_B1']['dist_half_lam']:.4f}λ₂ | "
            f"C={c['group_C']['perfect']:2d}/24 ({c['group_C']['mean_acc']:.3f}) | "
            f"C2={c['group_C2']['perfect']:2d}/24 ({c['group_C2']['mean_acc']:.3f})",
            flush=True,
        )
    print("\n=== SUMMARY: PART D (INERTIAL vs DISSIPATIVE SPLIT OF BOUNDARY TERM, seed=42) ===", flush=True)
    for k, v in split_res.items():
        print(f"  {k:34s}: XOR={v['xor_seed42_perfect']:2d}/24 ({v['xor_seed42_mean_acc']:.4f}) | jump 3.0->3.75 A={v['jump_3_to_375_A_perfect']:2d}/24 ({v['jump_3_to_375_A_mean_acc']:.3f})", flush=True)
    ah = results_by_model["discrete_100"]["adhoc_1_vs_3_check"]
    print(f"\n[Forensic 1/24 vs 3/24 check] {ah}", flush=True)
    print(f"\nSaved {out_path.resolve()} in {payload['wall_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
