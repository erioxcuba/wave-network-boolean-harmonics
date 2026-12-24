"""Task G6 — Exact separation of first-order weighting (A1) vs. nonlinear rectification (A2)
in the logarithmic contrastive rule on ContinuumIsoNet.

Exact algebraic decomposition (no Taylor approximation):
  delta = c_taught - c_alone
  D     = 1 + r * c_alone
  A1    = delta / D^2                          (first-order state-weighted contribution)
  A2    = -r * delta^2 / [D^2 * (D + r*delta)] (exact nonlinear rectification contribution)
  A     = A1 + A2 = delta / [D * (D + r*delta)]

Four compared rules:
  - G6-L : g = -r' * mean(delta)          (linear correlation contrast)
  - G6-P : g = -r' * mean(A1)             (first-order weighted contrast only)
  - G6-R : g = -r' * mean(A2)             (nonlinear rectification only)
  - G6-F : g = -r' * mean(A1 + A2)        (full logarithmic contrast = ln V)

Phases:
  --phase A   : Verification without training on G5 saved intermediate states (steps 0, 50, 100, 200, 500
                of lnV and V trajectories), exact A1+A2 == F == lnV check, zero-teacher check,
                decomposition of V's geometric term into intensity (dS) vs correlation (dc) parts,
                and step-0 magnitudes / pre-registered Phase B calibrated gains.
  --phase all : Phase A + Phase B (XOR with 35 deg gate: natural & step-0 calibrated constant gains)
                + Phase C (untrained L0 with fixed independent intervention schedule p=0.35:
                  random targets vs. correct XOR targets across all 4 rules, measuring conditional
                  E[delta | c_alone] directly) + intermediate states + comparative figures.

No files in isonet/, manuscript/, or main are modified.
Run from repository root:
  python -m experiments.g6_ponderation_rectification_experiment --phase A
  python -m experiments.g6_ponderation_rectification_experiment --phase all
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import io
import json
import os
from pathlib import Path
import platform
import subprocess
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from isonet.network import EXAMPLES, N_FORCED, TASKS, IsoNet, right
from isonet.params import Params
from isonet.theory import wavelength
from isonet.train import init_lengths, score


RULES = ("G6-L", "G6-P", "G6-R", "G6-F")
DIAG_STEPS = (0, 50, 100, 200, 500)
CAL_BINS = (-1.01, -0.6, -0.2, 0.2, 0.6, 1.01)
CAL_BIN_LABELS = ("[-1.0,-0.6)", "[-0.6,-0.2)", "[-0.2,+0.2]", "(+0.2,+0.6]", "(+0.6,+1.0]")


# ---------------------------------------------------------------------------
# Validated ContinuumIsoNet (bit-for-bit identical tables to G1/G3/G5/CG)
# ---------------------------------------------------------------------------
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


def damped_wavelength(p: Params) -> float:
    q, _ = wave_number(p)
    return float(2.0 * np.pi / q.real)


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
        self.lam_damped = damped_wavelength(self.p)
        self.L_min, self.L_max = float(L_min), float(L_max)
        self.L_grid = np.linspace(self.L_min, self.L_max, n_grid)
        s, x = continuum_response(self.p, self.L_grid)
        self.self_grid = s * self.p.thickness
        self.cross_grid = x * self.p.thickness
        P, R = continuum_energy_terms(self.p, self.L_grid)
        self.P_grid, self.R_grid = P, R
        self.dP_grid = np.gradient(P, self.L_grid)
        self.dR_grid = np.gradient(R.real, self.L_grid) + 1j * np.gradient(R.imag, self.L_grid)


def compute_g6_components(net: ContinuumIsoNet, u_al: np.ndarray, u_ta: np.ndarray, L: np.ndarray) -> dict:
    """Compute exact link observables and all four G6 update signals (B, K) plus A1, A2, delta, D."""
    P = np.interp(L, net.L_grid, net.P_grid)[:, None, :]
    dP = np.interp(L, net.L_grid, net.dP_grid)[:, None, :]
    Rr = np.interp(L, net.L_grid, net.R_grid.real)[:, None, :]
    dRr = np.interp(L, net.L_grid, net.dR_grid.real)[:, None, :]

    r = Rr / P
    dr = (dRr * P - Rr * dP) / (P ** 2)

    i0, i1 = net.links[:, 0], net.links[:, 1]
    a_al, b_al = u_al[..., i0], u_al[..., i1]
    S_al = abs(a_al) ** 2 + abs(b_al) ** 2
    c_al = 2.0 * (a_al * b_al.conj()).real / (S_al + 1e-30)

    a_ta, b_ta = u_ta[..., i0], u_ta[..., i1]
    S_ta = abs(a_ta) ** 2 + abs(b_ta) ** 2
    c_ta = 2.0 * (a_ta * b_ta.conj()).real / (S_ta + 1e-30)

    delta = c_ta - c_al
    D = 1.0 + r * c_al
    D_ta = D + r * delta  # = 1 + r * c_ta

    A1 = delta / (D ** 2 + 1e-30)
    A2 = -(r * (delta ** 2)) / ((D ** 2) * D_ta + 1e-30)
    A_full = A1 + A2

    dr_2d = dr[:, 0, :]
    g_L = -dr_2d * delta.mean(axis=1)
    g_P = -dr_2d * A1.mean(axis=1)
    g_R = -dr_2d * A2.mean(axis=1)
    g_F = -dr_2d * A_full.mean(axis=1)

    return {
        "P": P, "dP": dP, "r": r, "dr": dr,
        "S_al": S_al, "S_ta": S_ta, "c_al": c_al, "c_ta": c_ta,
        "delta": delta, "D": D, "D_ta": D_ta,
        "A1": A1, "A2": A2, "A_full": A_full,
        "G6-L": g_L, "G6-P": g_P, "G6-R": g_R, "G6-F": g_F,
    }


def dist_summary(x: np.ndarray) -> dict:
    a = np.asarray(x, float).ravel()
    if a.size == 0:
        return {"count": 0}
    return {
        "count": int(a.size),
        "mean": float(np.mean(a)),
        "std": float(np.std(a)),
        "median": float(np.median(a)),
        "p90": float(np.percentile(a, 90)),
        "p99": float(np.percentile(a, 99)),
        "max": float(np.max(a)),
        "rms": float(np.sqrt(np.mean(a ** 2))),
    }


def delta_conditional_diagnostics(c_al: np.ndarray, delta: np.ndarray,
                                  A1: np.ndarray, A2: np.ndarray,
                                  intervene: np.ndarray) -> dict:
    """Measure distribution of delta and c_al, plus conditional E[delta | c_al] and regression slope."""
    ex_mask = np.broadcast_to(intervene[:, :, None], delta.shape)
    ca = c_al[ex_mask].ravel()
    dl = delta[ex_mask].ravel()
    a1 = A1[ex_mask].ravel()
    a2 = A2[ex_mask].ravel()
    if ca.size == 0:
        return {"count": 0}

    ca_c = ca - ca.mean()
    dl_c = dl - dl.mean()
    var_ca = float(np.mean(ca_c ** 2))
    slope = float(np.mean(ca_c * dl_c) / var_ca) if var_ca > 1e-18 else 0.0
    intercept = float(dl.mean() - slope * ca.mean())
    corr = float(np.mean(ca_c * dl_c) / (np.std(ca) * np.std(dl) + 1e-30))

    bins = []
    for i in range(len(CAL_BIN_LABELS)):
        lo, hi = CAL_BINS[i], CAL_BINS[i + 1]
        m = (ca >= lo) & (ca < hi)
        if np.any(m):
            bins.append({
                "bin": CAL_BIN_LABELS[i],
                "count": int(m.sum()),
                "mean_c_al": float(ca[m].mean()),
                "mean_delta": float(dl[m].mean()),
                "std_delta": float(dl[m].std()),
                "mean_A1": float(a1[m].mean()),
                "mean_A2": float(a2[m].mean()),
            })
        else:
            bins.append({"bin": CAL_BIN_LABELS[i], "count": 0})

    return {
        "count": int(ca.size),
        "c_al": dist_summary(ca),
        "delta": dist_summary(dl),
        "abs_delta_mean": float(np.mean(np.abs(dl))),
        "abs_A1": dist_summary(np.abs(a1)),
        "abs_A2": dist_summary(np.abs(a2)),
        "regression_delta_on_c_al": {
            "slope": slope,
            "intercept": intercept,
            "pearson_corr": corr,
        },
        "binned_by_c_al": bins,
    }


def restoring_diagnostics(L: np.ndarray, lam_d: float, lam_nom: float,
                          intervene: np.ndarray, comp: dict) -> dict:
    """Restoring fraction & mean restoring force near damped harmonics (within 0.15*lam_nom)."""
    any_t = intervene.any(axis=1)
    net_mask = np.broadcast_to(any_t[:, None], L.shape)
    m_round = np.round(2.0 * L / lam_d).astype(int)
    eps = L - 0.5 * m_round * lam_d
    near = net_mask & (np.abs(eps) < 0.15 * lam_nom) & (np.abs(eps) > 1e-4)
    if not np.any(near):
        return {"count": 0}
    sgn = np.sign(eps[near])
    out = {"count": int(near.sum())}
    for rname in RULES:
        gn = comp[rname][near]
        out[rname] = {
            "frac_restoring": float(((-gn * sgn) > 0).mean()),
            "mean_restoring_force": float(np.mean(-gn * sgn)),
            "median_restoring_force": float(np.median(-gn * sgn)),
        }
    return out


def harmonic_geometry(L: np.ndarray, L0: np.ndarray, lam_d: float, lam_nom: float) -> dict:
    w_d = L / lam_d
    m_round = np.round(2.0 * w_d).astype(int)
    d_r = np.abs(L - 0.5 * m_round * lam_d) / lam_nom
    d_hl = np.abs(L / lam_nom - np.round(2.0 * L / lam_nom) / 2.0)
    m0_round = np.round(2.0 * L0 / lam_d).astype(int)
    return {
        "dist_r_ext_mean_lam": float(d_r.mean()),
        "dist_r_ext_median_lam": float(np.median(d_r)),
        "dist_hl_mean_lam": float(d_hl.mean()),
        "frac_within_0_01_r_ext": float((d_r < 0.01).mean()),
        "frac_within_0_05_r_ext": float((d_r < 0.05).mean()),
        "frac_even_parity": float(((m_round % 2) == 0).mean()),
        "frac_parity_changed_vs_L0": float(((m_round % 2) != (m0_round % 2)).mean()),
    }


def load_g5_intermediate_states() -> dict:
    """Load saved G5 intermediate states from git branch experiment/g5-factorial-mechanism."""
    raw = subprocess.check_output(
        ["git", "show", "experiment/g5-factorial-mechanism:experiments/g5_intermediate_states.npz"]
    )
    npz = np.load(io.BytesIO(raw))
    return {k: npz[k] for k in npz.files}


def decompose_V_geometric_term(comp: dict, L: np.ndarray, lam_d: float, lam_nom: float,
                               intervene: np.ndarray) -> dict:
    """Decompose V's geometric term g_V_geom = -P' * C[S*(1 + r*c)] in two exact ways:
      1) Additive: -P'*C[S] (pure intensity dS) + -P'*r*C[S*c] (intensity-correlation d(Sc))
      2) Centered exact identity: S_ta*(1+r*c_ta) - S_al*(1+r*c_al) = (1 + r*S_c_bar)*dS + r*S_bar*dc
         where c_bar = 0.5*(c_ta+c_al), S_bar = 0.5*(S_ta+S_al).
    """
    dP = comp["dP"]
    r = comp["r"]
    S_al, S_ta = comp["S_al"], comp["S_ta"]
    c_al, c_ta = comp["c_al"], comp["c_ta"]
    dS = S_ta - S_al
    dc = c_ta - c_al
    S_bar = 0.5 * (S_ta + S_al)
    c_bar = 0.5 * (c_ta + c_al)

    g_geom_tot = (-dP * (S_ta * (1.0 + r * c_ta) - S_al * (1.0 + r * c_al))).mean(axis=1)
    # Additive split
    g_add_dS = (-dP * dS).mean(axis=1)
    g_add_dSc = (-dP * r * (S_ta * c_ta - S_al * c_al)).mean(axis=1)
    # Centered exact split
    g_cen_dS = (-dP * (1.0 + r * c_bar) * dS).mean(axis=1)
    g_cen_dc = (-dP * r * S_bar * dc).mean(axis=1)

    ident_err_add = float(np.max(np.abs((g_add_dS + g_add_dSc) - g_geom_tot)))
    ident_err_cen = float(np.max(np.abs((g_cen_dS + g_cen_dc) - g_geom_tot)))

    any_t = intervene.any(axis=1)
    net_mask = np.broadcast_to(any_t[:, None], L.shape)
    m_round = np.round(2.0 * L / lam_d).astype(int)
    eps = L - 0.5 * m_round * lam_d
    near = net_mask & (np.abs(eps) < 0.15 * lam_nom) & (np.abs(eps) > 1e-4)
    sgn = np.sign(eps[near]) if np.any(near) else np.array([])

    def _stats(arr):
        a = arr[net_mask]
        d = {
            "abs_mean": float(np.mean(np.abs(a))) if a.size else 0.0,
            "abs_median": float(np.median(np.abs(a))) if a.size else 0.0,
        }
        if np.any(near):
            an = arr[near]
            d["mean_restoring_force"] = float(np.mean(-an * sgn))
            d["frac_restoring"] = float(((-an * sgn) > 0).mean())
        return d

    return {
        "identity_err_additive": ident_err_add,
        "identity_err_centered": ident_err_cen,
        "total_V_geom": _stats(g_geom_tot),
        "additive_pure_dS_part": _stats(g_add_dS),
        "additive_dSc_part": _stats(g_add_dSc),
        "centered_intensity_dS_part": _stats(g_cen_dS),
        "centered_correlation_dc_part": _stats(g_cen_dc),
    }


# ---------------------------------------------------------------------------
# Phase A — Verification without training on G5 saved states
# ---------------------------------------------------------------------------
def run_phase_a() -> dict:
    p = Params(omega=3.0, thickness=0.020, motor=0.5)
    net = ContinuumIsoNet(hidden=16, p=p)
    lam_d = net.lam_damped
    g5 = load_g5_intermediate_states()

    # Zero-teacher check on step-0 states of G5
    L0 = g5["a1_b0_f1_e0_step0_L"]
    u_base0 = g5["a1_b0_f1_e0_step0_u_base"]
    M0 = net.matrix(L0)
    al_z = net.settle(M0, u_base0, 55.0, tol=0.0)
    ta_z = net.settle(M0, u_base0, 55.0, TASKS["XOR"], np.zeros((len(L0), len(EXAMPLES))), tol=0.0)
    comp_z = compute_g6_components(net, al_z, ta_z, L0)
    zero_check = {
        "max_abs_state_diff": float(np.max(np.abs(ta_z - al_z))),
        "exact_state_equal": bool(np.array_equal(ta_z, al_z)),
        "max_abs_g": {r: float(np.max(np.abs(comp_z[r]))) for r in RULES},
    }

    state_evals = {}
    max_decomp_err = 0.0
    max_lnv_err = 0.0

    for traj_key, traj_name in [("a1_b0_f1_e0", "g5_lnV_traj"), ("a1_b1_f0_e1", "g5_V_traj")]:
        rows = {}
        for step in DIAG_STEPS:
            L = g5[f"{traj_key}_step{step}_L"]
            u_al = g5[f"{traj_key}_step{step}_u_alone"]
            u_ta = g5[f"{traj_key}_step{step}_u_taught"]
            intervene = g5[f"{traj_key}_step{step}_intervene"]

            comp = compute_g6_components(net, u_al, u_ta, L)
            _, dlnV_al = net.energy_and_grad(u_al, L)
            _, dlnV_ta = net.energy_and_grad(u_ta, L)
            g_lnV_orig = -(dlnV_ta - dlnV_al).mean(1)

            err_decomp = float(np.max(np.abs((comp["G6-P"] + comp["G6-R"]) - comp["G6-F"])))
            err_lnv = float(np.max(np.abs(comp["G6-F"] - g_lnV_orig)))
            max_decomp_err = max(max_decomp_err, err_decomp)
            max_lnv_err = max(max_lnv_err, err_lnv)

            any_t = intervene.any(axis=1)
            act = np.broadcast_to(any_t[:, None], L.shape)

            mags = {r: dist_summary(np.abs(comp[r][act])) for r in RULES}
            cos_mat = {}
            sgn_mat = {}
            for r1 in RULES:
                for r2 in RULES:
                    if r1 >= r2:
                        continue
                    v1, v2 = comp[r1][act].ravel(), comp[r2][act].ravel()
                    cos_mat[f"{r1}_vs_{r2}"] = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-30))
                    nz = (np.abs(v1) > 1e-15) & (np.abs(v2) > 1e-15)
                    sgn_mat[f"{r1}_vs_{r2}"] = float((np.sign(v1[nz]) == np.sign(v2[nz])).mean()) if np.any(nz) else 0.0

            rows[f"step_{step}"] = {
                "decomp_err_P_plus_R_vs_F": err_decomp,
                "err_F_vs_isonet_lnV": err_lnv,
                "active_net_frac": float(any_t.mean()),
                "active_example_frac": float(intervene.mean()),
                "magnitudes_active": mags,
                "ratio_med_A2_to_A1": float(mags["G6-R"]["median"] / max(mags["G6-P"]["median"], 1e-30)),
                "ratio_rms_A2_to_A1": float(mags["G6-R"]["rms"] / max(mags["G6-P"]["rms"], 1e-30)),
                "cosines_active": cos_mat,
                "sign_agreement_active": sgn_mat,
                "restoring_near_harmonics": restoring_diagnostics(L, lam_d, net.lam, intervene, comp),
                "delta_conditional": delta_conditional_diagnostics(comp["c_al"], comp["delta"], comp["A1"], comp["A2"], intervene),
                "V_geometric_decomposition": decompose_V_geometric_term(comp, L, lam_d, net.lam, intervene),
            }
        state_evals[traj_name] = rows

    # Pre-registered Phase B constant gains from identical step-0 states (g5_lnV_traj step 0 == g5_V_traj step 0)
    s0 = state_evals["g5_lnV_traj"]["step_0"]["magnitudes_active"]
    ref_med = s0["G6-F"]["median"]
    ref_rms = s0["G6-F"]["rms"]
    prereg_gains = {}
    for r in RULES:
        prereg_gains[r] = {
            "step0_median": s0[r]["median"],
            "step0_rms": s0[r]["rms"],
            "gamma_median_match_F": float(ref_med / max(s0[r]["median"], 1e-30)),
            "gamma_rms_match_F": float(ref_rms / max(s0[r]["rms"], 1e-30)),
        }

    return {
        "max_decomp_err_all_g5_states": max_decomp_err,
        "max_F_vs_isonet_lnV_err_all_g5_states": max_lnv_err,
        "zero_teacher_check": zero_check,
        "g5_state_evaluations": state_evals,
        "preregistered_step0_gains": prereg_gains,
    }


# ---------------------------------------------------------------------------
# Phase B & C — Single run worker (supports gated XOR, fixed-mask XOR, fixed-mask random)
# ---------------------------------------------------------------------------
def generate_fixed_phase_c_schedules(steps: int = 500, B: int = 24, p_intervene: float = 0.35):
    """Independent pre-fixed intervention mask (seed=777) and random targets (seed=888),
    completely independent of errors, targets, and every rule's trajectory.
    """
    rng_mask = np.random.default_rng(777)
    rng_targ = np.random.default_rng(888)
    fixed_mask = rng_mask.random((steps, B, len(EXAMPLES))) < p_intervene
    rand_targets = rng_targ.choice([-1.0, 1.0], size=(steps, B, len(EXAMPLES)))
    return fixed_mask, rand_targets


def run_g6_training(rule: str, mode: str, gain: float = 1.0,
                    seed: int = 42, B: int = 24, steps: int = 500,
                    save_states: bool = False) -> tuple[dict, dict]:
    """mode in ('xor_gate', 'xor_fixed_mask', 'rand_fixed_mask')."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"

    t0 = time.perf_counter()
    p = Params(omega=3.0, thickness=0.020, motor=0.5)
    net = ContinuumIsoNet(hidden=16, p=p)
    lam_d = net.lam_damped
    t_xor = TASKS["XOR"]
    L_lo, L_hi = net.L_min + 2.0, net.L_max - 2.0

    fixed_mask, rand_targets = generate_fixed_phase_c_schedules(steps=steps, B=B, p_intervene=0.35)

    rng = np.random.default_rng(seed)
    L0 = init_lengths(net, rng, B, lo=36.0, hi=74.0)
    L = np.array(L0, float, copy=True)
    prev_par = (np.round(2.0 * L / lam_d).astype(int) % 2)
    cum_par_flips = np.zeros_like(L, dtype=int)

    teach_rates = np.empty(steps, dtype=float)
    train_accs = np.empty(steps, dtype=float)
    max_quiet_diff = 0.0
    quiet_checked = 0
    nonfinite = False
    sat_95_count = 0
    sat_99_count = 0
    hit_bounds_count = 0
    total_updates = steps * B * net.K

    # Accumulate overall delta vs c_al statistics across ALL 500 steps (active examples)
    sum_n = 0
    sum_ca = sum_dl = sum_ca2 = sum_dl2 = sum_cadl = sum_abs_dl = 0.0
    sum_abs_A1 = sum_abs_A2 = 0.0
    bin_counts = np.zeros(len(CAL_BIN_LABELS), dtype=np.int64)
    bin_sum_dl = np.zeros(len(CAL_BIN_LABELS), dtype=np.float64)
    bin_sum_A1 = np.zeros(len(CAL_BIN_LABELS), dtype=np.float64)
    bin_sum_A2 = np.zeros(len(CAL_BIN_LABELS), dtype=np.float64)

    checkpoints = []
    saved_snapshots = {}
    evo_steps = set(DIAG_STEPS) | set(range(0, steps + 1, 25))

    for it in range(steps):
        mist = 0.05 * rng.normal(size=(B, net.n))
        M = net.matrix(L, mist)
        base = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        train_accs[it] = float(right(base[..., -1], t_xor, degrees=45.0).mean())

        if mode == "xor_gate":
            ok = right(base[..., -1], t_xor, degrees=35.0)
            intervene = ~ok
            t_use = t_xor
        elif mode == "xor_fixed_mask":
            intervene = fixed_mask[it]
            ok = ~intervene
            t_use = t_xor
        elif mode == "rand_fixed_mask":
            intervene = fixed_mask[it]
            ok = ~intervene
            t_use = rand_targets[it]
        else:
            raise ValueError(mode)

        teach_rates[it] = float(intervene.mean())
        pv = np.where(intervene, 2.0, 0.0)
        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t_use, pv, tol=0.0)

        if np.any(ok):
            dq = float(np.max(np.abs(taught[ok] - alone[ok])))
            if dq > max_quiet_diff:
                max_quiet_diff = dq
            quiet_checked += int(ok.sum())

        comp = compute_g6_components(net, alone, taught, L)
        g = gain * comp[rule]

        # Accumulate global active delta & c_al stats across all 500 steps
        if np.any(intervene):
            ex_m = np.broadcast_to(intervene[:, :, None], comp["delta"].shape)
            ca = comp["c_al"][ex_m]
            dl = comp["delta"][ex_m]
            a1 = comp["A1"][ex_m]
            a2 = comp["A2"][ex_m]
            sum_n += int(ca.size)
            sum_ca += float(ca.sum())
            sum_dl += float(dl.sum())
            sum_ca2 += float((ca * ca).sum())
            sum_dl2 += float((dl * dl).sum())
            sum_cadl += float((ca * dl).sum())
            sum_abs_dl += float(np.abs(dl).sum())
            sum_abs_A1 += float(np.abs(a1).sum())
            sum_abs_A2 += float(np.abs(a2).sum())
            for bi in range(len(CAL_BIN_LABELS)):
                bm = (ca >= CAL_BINS[bi]) & (ca < CAL_BINS[bi + 1])
                if np.any(bm):
                    bin_counts[bi] += int(bm.sum())
                    bin_sum_dl[bi] += float(dl[bm].sum())
                    bin_sum_A1[bi] += float(a1[bm].sum())
                    bin_sum_A2[bi] += float(a2[bm].sum())

        step_label = 0 if it == 0 else (it + 1)
        if it == 0 or (it + 1) in evo_steps:
            geom_m = harmonic_geometry(L, L0, lam_d, net.lam)
            rec = {
                "step": step_label,
                "teach_rate": float(teach_rates[it]),
                "train_acc_45deg": float(train_accs[it]),
                "geometry": geom_m,
            }
            if it == 0 or (it + 1) in DIAG_STEPS:
                rec["restoring"] = restoring_diagnostics(L, lam_d, net.lam, intervene, comp)
                rec["delta_conditional"] = delta_conditional_diagnostics(
                    comp["c_al"], comp["delta"], comp["A1"], comp["A2"], intervene
                )
            checkpoints.append(rec)

        if save_states and (it in (0, 49, 99, 199, 499)):
            s_lbl = 0 if it == 0 else (it + 1)
            saved_snapshots[s_lbl] = {
                "L": L.copy(),
                "u_base": base.copy(),
                "u_alone": alone.copy(),
                "u_taught": taught.copy(),
                "intervene": intervene.copy(),
            }

        step = 1.5 * np.tanh(10.0 * g)
        sat_95_count += int((np.abs(step) >= 1.5 * 0.95).sum())
        sat_99_count += int((np.abs(step) >= 1.5 * 0.99).sum())
        L_un = L + step
        hit_bounds_count += int(((L_un <= L_lo) | (L_un >= L_hi)).sum())
        L = np.clip(L_un, L_lo, L_hi)
        if not (np.isfinite(g).all() and np.isfinite(L).all()):
            nonfinite = True

        cur_par = (np.round(2.0 * L / lam_d).astype(int) % 2)
        cum_par_flips += (cur_par != prev_par).astype(int)
        prev_par = cur_par

    # Final strict evaluation on XOR (16 starts, seed 99, 45 deg)
    sc = score(net, "XOR", L, starts=16, degrees=45.0, seed=99)
    M_ev = net.matrix(L)
    u_ev = net.settle(M_ev, net.start(B, np.random.default_rng(99), EXAMPLES), 240.0, tol=0.0)
    z_out = u_ev[..., -1]
    ang_err = np.abs(np.rad2deg(np.angle(z_out * t_xor[None, :])))
    worst_ang = ang_err.max(axis=1)
    amp_out = np.abs(z_out)
    final_geom = harmonic_geometry(L, L0, lam_d, net.lam)
    final_geom["mean_cumulative_parity_flips_per_link"] = float(cum_par_flips.mean())
    final_geom["frac_pinned_bounds"] = float(((L <= L_lo + 1e-9) | (L >= L_hi - 1e-9)).mean())

    # Global 500-step delta vs c_al statistics
    mean_ca = sum_ca / max(sum_n, 1)
    mean_dl = sum_dl / max(sum_n, 1)
    var_ca = max(sum_ca2 / max(sum_n, 1) - mean_ca ** 2, 0.0)
    var_dl = max(sum_dl2 / max(sum_n, 1) - mean_dl ** 2, 0.0)
    cov = sum_cadl / max(sum_n, 1) - mean_ca * mean_dl
    slope_all = cov / var_ca if var_ca > 1e-18 else 0.0
    corr_all = cov / (np.sqrt(var_ca * var_dl) + 1e-30)
    global_binned = [
        {
            "bin": CAL_BIN_LABELS[i],
            "count": int(bin_counts[i]),
            "mean_delta": float(bin_sum_dl[i] / bin_counts[i]) if bin_counts[i] else None,
            "mean_A1": float(bin_sum_A1[i] / bin_counts[i]) if bin_counts[i] else None,
            "mean_A2": float(bin_sum_A2[i] / bin_counts[i]) if bin_counts[i] else None,
        }
        for i in range(len(CAL_BIN_LABELS))
    ]

    elapsed = round(time.perf_counter() - t0, 2)
    perf = int((sc > 0.99).sum())
    print(
        f"[{mode:15s} {rule} g={gain:5.2f}] perf={perf:2d}/24 acc={sc.mean():.4f} | "
        f"d_r={final_geom['dist_r_ext_mean_lam']:.5f}λ (<0.01λ={final_geom['frac_within_0_01_r_ext']*100:5.1f}%) | "
        f"ang={np.median(worst_ang):5.1f}° tr={teach_rates.mean():.3f} | "
        f"E[δ]={mean_dl:+.4f} slope(δ|c)={slope_all:+.3f} sat95={sat_95_count/total_updates*100:4.2f}% | {elapsed:5.1f}s",
        flush=True,
    )

    out = {
        "rule": rule,
        "mode": mode,
        "constant_gain": float(gain),
        "functional": {
            "perfect": perf,
            "total_nets": B,
            "mean_acc": float(sc.mean()),
            "scores": [round(float(x), 4) for x in sc],
            "worst_ang_err_median_deg": float(np.median(worst_ang)),
            "worst_ang_err_mean_deg": float(np.mean(worst_ang)),
            "margin_to_45_median_deg": float(45.0 - np.median(worst_ang)),
            "mean_out_amp": float(amp_out.mean()),
            "min_out_amp": float(amp_out.min()),
            "mean_teach_rate": float(teach_rates.mean()),
        },
        "final_geometry": final_geom,
        "global_500step_active_delta_stats": {
            "count": sum_n,
            "mean_c_al": float(mean_ca),
            "std_c_al": float(np.sqrt(var_ca)),
            "mean_delta": float(mean_dl),
            "std_delta": float(np.sqrt(var_dl)),
            "mean_abs_delta": float(sum_abs_dl / max(sum_n, 1)),
            "mean_abs_A1": float(sum_abs_A1 / max(sum_n, 1)),
            "mean_abs_A2": float(sum_abs_A2 / max(sum_n, 1)),
            "ratio_mean_abs_A2_to_A1": float(sum_abs_A2 / max(sum_abs_A1, 1e-30)),
            "slope_delta_on_c_al": float(slope_all),
            "pearson_corr_delta_c_al": float(corr_all),
            "binned_by_c_al": global_binned,
        },
        "diagnostics_summary": {
            "frac_step_tanh_ge_0_95": float(sat_95_count / total_updates),
            "frac_step_tanh_ge_0_99": float(sat_99_count / total_updates),
            "frac_hit_length_bounds": float(hit_bounds_count / total_updates),
            "max_quiet_branch_diff": max_quiet_diff,
            "quiet_examples_checked": quiet_checked,
            "nonfinite_detected": nonfinite,
        },
        "checkpoints": checkpoints,
        "elapsed_s": elapsed,
    }
    return out, saved_snapshots


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def generate_figures(results: dict, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.2,
        "legend.fontsize": 8.0,
        "figure.dpi": 160,
    })

    colors = {"G6-L": "#2ca02c", "G6-P": "#ff7f0e", "G6-R": "#9467bd", "G6-F": "#1f77b4"}
    labels = {
        "G6-L": "G6-L: linear (−r'⟨δ⟩)",
        "G6-P": "G6-P: 1st-order (−r'⟨A₁⟩)",
        "G6-R": "G6-R: rectification (−r'⟨A₂⟩)",
        "G6-F": "G6-F: full ln V (−r'⟨A₁+A₂⟩)",
    }

    # --- Fig 1: Bar summary across all regimes (Phase B nat, Phase B cal, Phase C fixed-mask XOR, Phase C fixed-mask random) ---
    regimes = [
        ("phase_b_natural", "Phase B: XOR\n(35° gate, natural)"),
        ("phase_b_calibrated", "Phase B: XOR\n(35° gate, step-0 cal)"),
        ("phase_c_xor_fixed_mask", "Phase C: XOR\n(fixed mask p=0.35)"),
        ("phase_c_rand_fixed_mask", "Phase C: Random\n(fixed mask p=0.35)"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9))
    x = np.arange(len(regimes))
    w = 0.19

    for idx, r in enumerate(RULES):
        offset = (idx - 1.5) * w
        perfs = [results[rk][r]["functional"]["perfect"] for rk, _ in regimes]
        dists = [results[rk][r]["final_geometry"]["dist_r_ext_mean_lam"] for rk, _ in regimes]
        axes[0].bar(x + offset, perfs, width=w, color=colors[r], edgecolor="black", lw=0.6, label=labels[r])
        axes[1].bar(x + offset, dists, width=w, color=colors[r], edgecolor="black", lw=0.6, label=labels[r])
        for xi, vp in zip(x, perfs):
            axes[0].text(xi + offset, vp + 0.4, str(vp), ha="center", va="bottom", fontsize=7.6)

    axes[0].set_ylim(0, 27.5)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels([lbl for _, lbl in regimes], fontsize=8.4)
    axes[0].set_ylabel("Perfect XOR networks (/ 24)")
    axes[0].set_title("(a) Functional XOR learning across rules and regimes")
    axes[0].grid(axis="y", alpha=0.3)
    axes[0].legend(loc="upper right", fontsize=7.6)

    axes[1].set_yscale("log")
    axes[1].set_ylim(3e-5, 0.85)
    axes[1].axhline(0.01, color="#444444", ls="--", lw=0.9, label="0.01λ threshold")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels([lbl for _, lbl in regimes], fontsize=8.4)
    axes[1].set_ylabel("Mean distance to damped r-extrema (λ)")
    axes[1].set_title("(b) Final harmonic quantization across rules and regimes")
    axes[1].grid(axis="y", which="both", alpha=0.3)
    axes[1].legend(loc="upper left", fontsize=7.5)

    fig.suptitle("G6 Fig. 1 — Functional Learning vs. Geometric Organization: G6-L, G6-P (A₁), G6-R (A₂), and G6-F (A₁+A₂)", fontsize=11.0)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "fig1_g6_summary_bars.png")
    plt.close(fig)

    # --- Fig 2: Time evolution (Phase B natural XOR vs Phase C random fixed-mask) ---
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.8))
    for r in RULES:
        rb = results["phase_b_natural"][r]
        rr = results["phase_c_rand_fixed_mask"][r]
        rx = results["phase_c_xor_fixed_mask"][r]
        ts = [cp["step"] for cp in rb["checkpoints"]]
        axes[0, 0].plot(ts, [cp["geometry"]["dist_r_ext_mean_lam"] for cp in rb["checkpoints"]], color=colors[r], lw=1.9, label=labels[r])
        axes[0, 1].plot(ts, [cp["train_acc_45deg"] * 100.0 for cp in rb["checkpoints"]], color=colors[r], lw=1.9, label=labels[r])
        axes[1, 0].plot(ts, [cp["geometry"]["dist_r_ext_mean_lam"] for cp in rr["checkpoints"]], color=colors[r], lw=1.9, label=labels[r])
        axes[1, 1].plot(ts, [cp["geometry"]["dist_r_ext_mean_lam"] for cp in rx["checkpoints"]], color=colors[r], lw=1.9, label=labels[r])

    axes[0, 0].set_yscale("log"); axes[0, 0].set_title("(a) Phase B XOR (35° gate): harmonic distance"); axes[0, 0].set_ylabel("Distance (λ)")
    axes[0, 1].set_title("(b) Phase B XOR (35° gate): training accuracy (<45°)"); axes[0, 1].set_ylabel("Accuracy (%)")
    axes[1, 0].set_yscale("log"); axes[1, 0].set_title("(c) Phase C Random targets (fixed mask p=0.35): harmonic distance"); axes[1, 0].set_ylabel("Distance (λ)")
    axes[1, 1].set_yscale("log"); axes[1, 1].set_title("(d) Phase C XOR targets (same fixed mask p=0.35): harmonic distance"); axes[1, 1].set_ylabel("Distance (λ)")
    for ax in axes.ravel():
        ax.set_xlabel("Training step")
        ax.grid(True, which="both", alpha=0.3)
    axes[0, 0].legend(loc="lower left", fontsize=7.6)
    axes[1, 0].legend(loc="lower left", fontsize=7.6)

    fig.suptitle("G6 Fig. 2 — Time Evolution: XOR (Gated & Fixed-Mask) vs. Random Targets (Fixed-Mask)", fontsize=11.0)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_dir / "fig2_g6_time_evolution.png")
    plt.close(fig)

    # --- Fig 3: Conditional E[delta | c_alone] in Phase C random vs XOR (regression to the mean!) ---
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.7))
    bin_centers = [-0.8, -0.4, 0.0, 0.4, 0.8]
    for r in RULES:
        b_rand = results["phase_c_rand_fixed_mask"][r]["global_500step_active_delta_stats"]["binned_by_c_al"]
        b_xor = results["phase_c_xor_fixed_mask"][r]["global_500step_active_delta_stats"]["binned_by_c_al"]
        axes[0].plot(bin_centers, [b["mean_delta"] for b in b_rand], "o-", color=colors[r], lw=1.8, ms=5.5, label=r)
        axes[1].plot(bin_centers, [b["mean_delta"] for b in b_xor], "s-", color=colors[r], lw=1.8, ms=5.5, label=r)

    for ax, ttl in [(axes[0], "(a) Random targets (fixed mask p=0.35): E[δ | c_alone]"),
                    (axes[1], "(b) XOR targets (fixed mask p=0.35): E[δ | c_alone]")]:
        ax.axhline(0.0, color="#222222", lw=0.8)
        ax.axvline(0.0, color="#222222", lw=0.8)
        ax.set_xlabel("Free-state correlation bin center $c_{\\mathrm{alone}}$")
        ax.set_ylabel("Conditional mean $\\mathbb{E}[\\delta \\mid c_{\\mathrm{alone}}]$")
        ax.set_title(ttl)
        ax.grid(True, alpha=0.3)
        ax.legend(loc="upper right")

    fig.suptitle("G6 Fig. 3 — Conditional Shift $\\mathbb{E}[c_{\\mathrm{taught}} - c_{\\mathrm{alone}} \\mid c_{\\mathrm{alone}}]$ Across 500 Steps (Phase C)", fontsize=11.0)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "fig3_g6_conditional_delta.png")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("A", "all"), default="all")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()

    t_all = time.perf_counter()
    p = Params(omega=3.0, thickness=0.020, motor=0.5)

    print("=== TASK G6 PHASE A: EXACT DECOMPOSITION & G5-STATE AUDIT (NO TRAINING) ===", flush=True)
    phase_a = run_phase_a()
    print(f"[Exactness] max |(G6-P + G6-R) - G6-F| across all G5 states = {phase_a['max_decomp_err_all_g5_states']:.2e}")
    print(f"[Exactness] max |G6-F - isonet lnV|    across all G5 states = {phase_a['max_F_vs_isonet_lnV_err_all_g5_states']:.2e}")
    print(f"[Zero-teacher] state diff = {phase_a['zero_teacher_check']['max_abs_state_diff']:.1e}; max |g| = {phase_a['zero_teacher_check']['max_abs_g']}")

    print("\n--- Pre-registered Step-0 Magnitudes & Constant Calibration Gains ---")
    for r in RULES:
        pg = phase_a["preregistered_step0_gains"][r]
        print(f"  {r}: step0 med={pg['step0_median']:.4e}, rms={pg['step0_rms']:.4e} | gamma_med={pg['gamma_median_match_F']:.3f}, gamma_rms={pg['gamma_rms_match_F']:.3f}")

    print("\n--- G5 lnV Trajectory Audit (steps 0, 50, 100, 200, 500): A1 vs A2 & V_geom Split ---")
    for step in DIAG_STEPS:
        row = phase_a["g5_state_evaluations"]["g5_lnV_traj"][f"step_{step}"]
        m = row["magnitudes_active"]
        rh = row["restoring_near_harmonics"]
        vg = row["V_geometric_decomposition"]
        print(
            f"  step={step:3d} | med P={m['G6-P']['median']:.3e} R={m['G6-R']['median']:.3e} (R/P={row['ratio_med_A2_to_A1']:.2f}, rms R/P={row['ratio_rms_A2_to_A1']:.2f}) | "
            f"cos(P,R)={row['cosines_active']['G6-P_vs_G6-R']:+.3f} | "
            f"rest F: P={rh['G6-P']['mean_restoring_force']:+.3e}({rh['G6-P']['frac_restoring']*100:4.1f}%) "
            f"R={rh['G6-R']['mean_restoring_force']:+.3e}({rh['G6-R']['frac_restoring']*100:4.1f}%) | "
            f"V_geom F_cen: dS={vg['centered_intensity_dS_part']['mean_restoring_force']:+.3e} dc={vg['centered_correlation_dc_part']['mean_restoring_force']:+.3e}"
        )

    print("\n--- G5 V Trajectory Audit (steps 0, 50, 100, 200, 500): V_geom Split (dS vs dc) ---")
    for step in DIAG_STEPS:
        row = phase_a["g5_state_evaluations"]["g5_V_traj"][f"step_{step}"]
        vg = row["V_geometric_decomposition"]
        print(
            f"  step={step:3d} | V_geom tot={vg['total_V_geom']['mean_restoring_force']:+.3e} | "
            f"add: dS={vg['additive_pure_dS_part']['mean_restoring_force']:+.3e}, dSc={vg['additive_dSc_part']['mean_restoring_force']:+.3e} | "
            f"cen: dS={vg['centered_intensity_dS_part']['mean_restoring_force']:+.3e} (|mean|={vg['centered_intensity_dS_part']['abs_mean']:.3e}), "
            f"dc={vg['centered_correlation_dc_part']['mean_restoring_force']:+.3e} (|mean|={vg['centered_correlation_dc_part']['abs_mean']:.3e})"
        )

    if args.phase == "A":
        print(f"\nPhase A finished cleanly in {time.perf_counter()-t_all:.2f}s", flush=True)
        return

    # Check if any rule has near-zero initial magnitude before running calibrated Phase B
    prereg = phase_a["preregistered_step0_gains"]
    for r in RULES:
        if prereg[r]["gamma_median_match_F"] > 100.0:
            raise RuntimeError(f"Near-zero initial magnitude for {r}: gamma={prereg[r]['gamma_median_match_F']:.1f}")

    print("\n=== TASK G6 PHASE B (XOR GATED: NATURAL + CALIBRATED) & PHASE C (FIXED MASK p=0.35: RANDOM + XOR) ===", flush=True)
    jobs = []
    # Phase B natural (4) — save intermediate states for all 4 rules!
    for r in RULES:
        jobs.append(("phase_b_natural", r, "xor_gate", 1.0, True))
    # Phase B calibrated (3 non-F rules; G6-F is gain=1.0)
    for r in RULES:
        if r != "G6-F":
            jobs.append(("phase_b_calibrated", r, "xor_gate", prereg[r]["gamma_median_match_F"], False))
    # Phase C random targets + fixed independent mask (4 natural; save states)
    for r in RULES:
        jobs.append(("phase_c_rand_fixed_mask", r, "rand_fixed_mask", 1.0, True))
    # Phase C XOR targets + same fixed independent mask (4 natural)
    for r in RULES:
        jobs.append(("phase_c_xor_fixed_mask", r, "xor_fixed_mask", 1.0, False))

    results = {
        "phase_b_natural": {},
        "phase_b_calibrated": {},
        "phase_c_rand_fixed_mask": {},
        "phase_c_xor_fixed_mask": {},
    }
    saved_npz = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {
            pool.submit(run_g6_training, r, mode, g, 42, 24, 500, save_st): (grp, r)
            for (grp, r, mode, g, save_st) in jobs
        }
        for fut in as_completed(futs):
            grp, r = futs[fut]
            out, snaps = fut.result()
            results[grp][r] = out
            if snaps:
                for s_lbl, d_arr in snaps.items():
                    for k_arr, arr in d_arr.items():
                        saved_npz[f"{grp}_{r}_step{s_lbl}_{k_arr}"] = arr

    # Reference G6-F entry in phase_b_calibrated (gain = 1.0, identical to natural)
    results["phase_b_calibrated"]["G6-F"] = dict(results["phase_b_natural"]["G6-F"])

    # Also save the exact fixed Phase C mask & random targets for full auditability
    fmask, rtarg = generate_fixed_phase_c_schedules(500, 24, 0.35)
    saved_npz["phase_c_fixed_intervention_mask"] = fmask
    saved_npz["phase_c_random_targets"] = rtarg

    npz_path = Path("experiments/g6_intermediate_states.npz")
    np.savez_compressed(npz_path, **saved_npz)

    fig_dir = Path("experiments/g6_figures")
    generate_figures(results, fig_dir)

    payload = {
        "protocol": {
            "model": "ContinuumIsoNet",
            "omega": p.omega,
            "wavelength_nominal": wavelength(p),
            "wavelength_damped": damped_wavelength(p),
            "thickness": p.thickness,
            "motor": p.motor,
            "batch": 24,
            "seed": 42,
            "hidden": 16,
            "steps": 500,
            "teacher_beta": 2.0,
            "teacher_gate_deg": 35.0,
            "phase_c_fixed_intervention_prob": 0.35,
            "phase_c_mask_seed": 777,
            "phase_c_rand_target_seed": 888,
            "eval_starts": 16,
            "eval_seed": 99,
            "eval_threshold_deg": 45.0,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
            "platform": platform.platform(),
        },
        "phase_a_verification": phase_a,
        "experiments": results,
        "wall_s": round(time.perf_counter() - t_all, 2),
    }

    out_json = Path("experiments/g6_results.json")
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("\n=== G6 FINAL SUMMARY ===", flush=True)
    for grp in ("phase_b_natural", "phase_b_calibrated", "phase_c_xor_fixed_mask", "phase_c_rand_fixed_mask"):
        print(f"\n[{grp}]")
        for r in RULES:
            d = results[grp][r]
            fg = d["final_geometry"]
            fn = d["functional"]
            ds = d["global_500step_active_delta_stats"]
            print(
                f"  {r} (g={d['constant_gain']:5.2f}) | perf={fn['perfect']:2d}/24 ({fn['mean_acc']:.4f}) ang={fn['worst_ang_err_median_deg']:5.1f}° | "
                f"d_r={fg['dist_r_ext_mean_lam']:.5f}λ (<0.01λ={fg['frac_within_0_01_r_ext']*100:5.1f}%) flips={fg['mean_cumulative_parity_flips_per_link']:.2f} | "
                f"E[δ]={ds['mean_delta']:+.4f} slope(δ|c)={ds['slope_delta_on_c_al']:+.3f} |A2|/|A1|={ds['ratio_mean_abs_A2_to_A1']:.2f}"
            )
    print(f"\nSaved {out_json.resolve()}, {npz_path.resolve()}, and 3 figures in {fig_dir.resolve()} in {payload['wall_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
