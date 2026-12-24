"""Task G5 — Experimental dissection of the logarithmic contrastive learning rule on ContinuumIsoNet.

4-switch factorial family on V(L) = P(L) * S * (1 + r(L) * c):
  p = P'/P,  d = 1 + r*c,  w = r'*c,  C[F] = mean_examples(F_taught - F_alone)
  g(a, b, f, e) = - P^e * C[ S^b * d^(1 - f) * (a * p + w / d) ]

Note on sign convention: the leading minus sign matches isonet/train.py
(L_{t+1} = clip(L_t + 1.5 * tanh(10 * g), 14, 178)) so that:
  - (a=1, b=1, f=0, e=1) reproduces exact V contrast:    g_V   = -C[dV/dL]
  - (a=1, b=0, f=1, e=0) reproduces exact ln V contrast: g_lnV = -C[d(ln V)/dL]
  - (a=0, b=0, f=0, e=0) produces linear correlation contrast:   -r' * C[c]

Two redundant pairs (where b=0, f=1 => S^0 d^0 = 1, so a*p cancels identically in C[.])
reduce the 16 combinations to 14 distinct conditions.

Phases:
  --phase A : Verification without training (exact match, redundancies, FD check,
              harmonic zeros & stability slopes, step-0 distributions & pre-registered Phase C gains)
  --phase BC: Phase B (14 uncalibrated conditions) + Phase C (pre-registered constant-gain
              scale control calibrated strictly on step-0 states) + intermediate states + figures
  --phase all: Run A, B, C, and figures end-to-end.

No files in isonet/, manuscript/, or main are modified.
Run from repository root:
  python -m experiments.g5_factorial_mechanism_experiment --phase A
  python -m experiments.g5_factorial_mechanism_experiment --phase all
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import platform
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from isonet.network import EXAMPLES, N_FORCED, TASKS, IsoNet, right
from isonet.params import Params
from isonet.theory import wavelength
from isonet.train import init_lengths, score


# All 14 algebraically distinct (a, b, f, e) conditions (canonical representatives for the 2 redundant pairs)
DISTINCT_14 = (
    # Reference endpoints first
    (1, 0, 1, 0),  # exact ln V  (redundant with (0,0,1,0))
    (1, 1, 0, 1),  # exact V
    # Remaining 12 distinct combinations in clean binary order
    (0, 0, 0, 0),  # linear correlation contrast: -r' * C[c]
    (0, 0, 0, 1),  # -P * r' * C[c]
    (1, 0, 0, 0),  # -(R'/P) * C[c]
    (1, 0, 0, 1),  # -R' * C[c]
    (1, 0, 1, 1),  # P * g_lnV   (redundant with (0,0,1,1))
    (0, 1, 0, 0),  # -r' * C[S*c]  (Pconst_S)
    (0, 1, 0, 1),  # -P * r' * C[S*c]
    (1, 1, 0, 0),  # -C[dV/dL] / P
    (0, 1, 1, 0),  # -C[S * w / d]
    (0, 1, 1, 1),  # -P * C[S * w / d]
    (1, 1, 1, 0),  # -C[S * (p + w / d)]
    (1, 1, 1, 1),  # -P * C[S * (p + w / d)]
)

REDUNDANT_PAIRS = (
    ((1, 0, 1, 0), (0, 0, 1, 0)),
    ((1, 0, 1, 1), (0, 0, 1, 1)),
)

DIAG_STEPS = (0, 50, 100, 200, 500)


def cond_id(a: int, b: int, f: int, e: int) -> str:
    return f"a{a}_b{b}_f{f}_e{e}"


def cond_formula(a: int, b: int, f: int, e: int) -> str:
    if (a, b, f, e) == (1, 0, 1, 0):
        return "lnV: -C[w/d]"
    if (a, b, f, e) == (1, 1, 0, 1):
        return "V: -C[dV/dL]"
    if (a, b, f, e) == (0, 0, 0, 0):
        return "-r' C[c]"
    if (a, b, f, e) == (0, 0, 0, 1):
        return "-P r' C[c]"
    if (a, b, f, e) == (1, 0, 0, 0):
        return "-(R'/P) C[c]"
    if (a, b, f, e) == (1, 0, 0, 1):
        return "-R' C[c]"
    if (a, b, f, e) == (1, 0, 1, 1):
        return "P * g_lnV"
    if (a, b, f, e) == (0, 1, 0, 0):
        return "-r' C[Sc]"
    if (a, b, f, e) == (0, 1, 0, 1):
        return "-P r' C[Sc]"
    if (a, b, f, e) == (1, 1, 0, 0):
        return "-C[dV/dL] / P"
    if (a, b, f, e) == (0, 1, 1, 0):
        return "-C[S w/d]"
    if (a, b, f, e) == (0, 1, 1, 1):
        return "-P C[S w/d]"
    if (a, b, f, e) == (1, 1, 1, 0):
        return "-C[S(p + w/d)]"
    if (a, b, f, e) == (1, 1, 1, 1):
        return "-P C[S(p + w/d)]"
    return cond_id(a, b, f, e)


# ---------------------------------------------------------------------------
# Validated ContinuumIsoNet (bit-for-bit identical tables to G1/G3/CG)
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
    """Exact continuum string backend; precomputes P, R, p=P'/P, r=Re(R)/P, r' cleanly."""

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
        # Note: p = dP/P and r' = (dR*P - R*dP)/P^2 match d(P*(1+r*c))/dL identically!
        self.r_grid = R.real / P
        self.p_ratio_grid = self.dP_grid / P
        self.dr_exact_from_PR_grid = (self.dR_grid.real * P - R.real * self.dP_grid) / (P ** 2)


def extract_link_observables(net: ContinuumIsoNet, u_al: np.ndarray, u_ta: np.ndarray, L: np.ndarray) -> dict:
    """Compute P, p=P'/P, r, r', S_al, c_al, d_al, S_ta, c_ta, d_ta from exact network states.
    Uses identical interpolated P, dP, R, dR as net.energy_and_grad so (1,1,0,1) and (1,0,1,0)
    match isonet's V and lnV rules to floating-point precision (< 1e-14).
    """
    P = np.interp(L, net.L_grid, net.P_grid)[:, None, :]
    dP = np.interp(L, net.L_grid, net.dP_grid)[:, None, :]
    Rr = np.interp(L, net.L_grid, net.R_grid.real)[:, None, :]
    dRr = np.interp(L, net.L_grid, net.dR_grid.real)[:, None, :]

    p_rat = dP / P
    r = Rr / P
    dr = (dRr * P - Rr * dP) / (P ** 2)

    i0, i1 = net.links[:, 0], net.links[:, 1]
    a_al, b_al = u_al[..., i0], u_al[..., i1]
    S_al = abs(a_al) ** 2 + abs(b_al) ** 2
    c_al = 2.0 * (a_al * b_al.conj()).real / (S_al + 1e-30)

    a_ta, b_ta = u_ta[..., i0], u_ta[..., i1]
    S_ta = abs(a_ta) ** 2 + abs(b_ta) ** 2
    c_ta = 2.0 * (a_ta * b_ta.conj()).real / (S_ta + 1e-30)

    d_al = 1.0 + r * c_al
    d_ta = 1.0 + r * c_ta
    w_al = dr * c_al
    w_ta = dr * c_ta

    return {
        "P": P, "p": p_rat, "r": r, "dr": dr,
        "S_al": S_al, "c_al": c_al, "d_al": d_al, "w_al": w_al,
        "S_ta": S_ta, "c_ta": c_ta, "d_ta": d_ta, "w_ta": w_ta,
    }


def eval_factorial_signal(obs: dict, a: int, b: int, f: int, e: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (g_total, g_geom, g_corr) of shape (B, K) for switches (a, b, f, e)."""
    P, p_rat = obs["P"], obs["p"]
    S_al, d_al, w_al = obs["S_al"], obs["d_al"], obs["w_al"]
    S_ta, d_ta, w_ta = obs["S_ta"], obs["d_ta"], obs["w_ta"]

    Sb_al = S_al if b else 1.0
    Sb_ta = S_ta if b else 1.0
    Pe = P[:, 0, :] if e else 1.0

    if f == 0:
        geom_al = Sb_al * d_al * (a * p_rat)
        geom_ta = Sb_ta * d_ta * (a * p_rat)
        corr_al = Sb_al * w_al
        corr_ta = Sb_ta * w_ta
    else:
        geom_al = Sb_al * (a * p_rat)
        geom_ta = Sb_ta * (a * p_rat)
        corr_al = Sb_al * (w_al / (d_al + 1e-18))
        corr_ta = Sb_ta * (w_ta / (d_ta + 1e-18))

    g_geom = -Pe * (geom_ta - geom_al).mean(axis=1)
    g_corr = -Pe * (corr_ta - corr_al).mean(axis=1)
    return g_geom + g_corr, g_geom, g_corr


def fd_deriv1_8th(fn, L: np.ndarray, h: float = 1e-3) -> np.ndarray:
    L = np.atleast_1d(np.asarray(L, float))
    c1, c2, c3, c4 = 4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0
    return (
        c1 * (fn(L + h) - fn(L - h))
        + c2 * (fn(L + 2 * h) - fn(L - 2 * h))
        + c3 * (fn(L + 3 * h) - fn(L - 3 * h))
        + c4 * (fn(L + 4 * h) - fn(L - 4 * h))
    ) / h


def dist_summary(x: np.ndarray) -> dict:
    a = np.asarray(x, float).ravel()
    if a.size == 0:
        return {"count": 0}
    return {
        "count": int(a.size),
        "mean": float(np.mean(a)),
        "median": float(np.median(a)),
        "p75": float(np.percentile(a, 75)),
        "p90": float(np.percentile(a, 90)),
        "p99": float(np.percentile(a, 99)),
        "max": float(np.max(a)),
        "rms": float(np.sqrt(np.mean(a ** 2))),
    }


def harmonic_geometry(L: np.ndarray, L0: np.ndarray, lam_d: float, lam_nom: float) -> dict:
    """Geometric organization metrics relative to exact continuum damped harmonics m * lam_d / 2."""
    w_d = L / lam_d
    m_round = np.round(2.0 * w_d).astype(int)
    L_nearest = 0.5 * m_round * lam_d
    d_r = np.abs(L - L_nearest) / lam_nom
    d_hl = np.abs(L / lam_nom - np.round(2.0 * L / lam_nom) / 2.0)

    m0_round = np.round(2.0 * L0 / lam_d).astype(int)
    par_even = (m_round % 2) == 0
    par_flip_vs_L0 = (m_round % 2) != (m0_round % 2)

    return {
        "dist_r_ext_mean_lam": float(d_r.mean()),
        "dist_r_ext_median_lam": float(np.median(d_r)),
        "dist_hl_mean_lam": float(d_hl.mean()),
        "frac_within_0_01_r_ext": float((d_r < 0.01).mean()),
        "frac_within_0_05_r_ext": float((d_r < 0.05).mean()),
        "frac_even_parity": float(par_even.mean()),
        "frac_odd_parity": float((~par_even).mean()),
        "frac_parity_changed_vs_L0": float(par_flip_vs_L0.mean()),
    }


def mechanism_diagnostics(L: np.ndarray, lam_d: float, lam_nom: float,
                          obs: dict, intervene: np.ndarray,
                          g: np.ndarray, g_geom: np.ndarray, g_corr: np.ndarray) -> dict:
    """Mechanism diagnostics: ΔS, Δc, geom vs corr split, and restoring/repulsive sign near harmonics."""
    any_t = intervene.any(axis=1)  # (B,)
    # Active example-link mask: (B, E, K) where teacher intervened on that (b, example)
    ex_mask = np.broadcast_to(intervene[:, :, None], obs["S_al"].shape)
    net_mask = np.broadcast_to(any_t[:, None], L.shape)

    dS = obs["S_ta"] - obs["S_al"]
    dc = obs["c_ta"] - obs["c_al"]
    dSc = obs["S_ta"] * obs["c_ta"] - obs["S_al"] * obs["c_al"]

    dS_act = dS[ex_mask]
    dc_act = dc[ex_mask]
    dSc_act = dSc[ex_mask]
    c_al_act = obs["c_al"][ex_mask]
    c_ta_act = obs["c_ta"][ex_mask]
    d_min = float(min(obs["d_al"].min(), obs["d_ta"].min()))

    # Restoring vs repulsive near damped harmonics (within 0.15 * lam_nom, excluding exact zero |eps| < 1e-4)
    m_round = np.round(2.0 * L / lam_d).astype(int)
    eps = L - 0.5 * m_round * lam_d  # signed offset from nearest damped harmonic
    near_mask = net_mask & (np.abs(eps) < 0.15 * lam_nom) & (np.abs(eps) > 1e-4)
    if np.any(near_mask):
        sgn = np.sign(eps[near_mask])
        g_n = g[near_mask]
        gg_n = g_geom[near_mask]
        gc_n = g_corr[near_mask]
        restoring = {
            "count": int(near_mask.sum()),
            "frac_restoring_total": float(((-g_n * sgn) > 0).mean()),
            "mean_restoring_force_total": float(np.mean(-g_n * sgn)),
            "mean_restoring_force_geom": float(np.mean(-gg_n * sgn)),
            "mean_restoring_force_corr": float(np.mean(-gc_n * sgn)),
            "frac_restoring_geom": float(((-gg_n * sgn) > 0).mean()) if np.any(gg_n != 0) else None,
            "frac_restoring_corr": float(((-gc_n * sgn) > 0).mean()),
        }
    else:
        restoring = {"count": 0}

    g_act = g[net_mask]
    gg_act = g_geom[net_mask]
    gc_act = g_corr[net_mask]
    return {
        "min_d_1_plus_rc": d_min,
        "abs_g_active_mean": float(np.mean(np.abs(g_act))) if g_act.size else 0.0,
        "abs_g_active_median": float(np.median(np.abs(g_act))) if g_act.size else 0.0,
        "abs_g_geom_active_mean": float(np.mean(np.abs(gg_act))) if gg_act.size else 0.0,
        "abs_g_corr_active_mean": float(np.mean(np.abs(gc_act))) if gc_act.size else 0.0,
        "geom_to_corr_ratio": float(np.mean(np.abs(gg_act)) / max(np.mean(np.abs(gc_act)), 1e-30)) if gc_act.size else 0.0,
        "dS_active_mean": float(np.mean(dS_act)) if dS_act.size else 0.0,
        "dS_active_median": float(np.median(dS_act)) if dS_act.size else 0.0,
        "dS_active_frac_pos": float((dS_act > 0).mean()) if dS_act.size else 0.0,
        "dc_active_mean": float(np.mean(dc_act)) if dc_act.size else 0.0,
        "dc_active_std": float(np.std(dc_act)) if dc_act.size else 0.0,
        "abs_dc_active_mean": float(np.mean(np.abs(dc_act))) if dc_act.size else 0.0,
        "dSc_active_mean": float(np.mean(dSc_act)) if dSc_act.size else 0.0,
        "c_al_active_mean": float(np.mean(c_al_act)) if c_al_act.size else 0.0,
        "c_ta_active_mean": float(np.mean(c_ta_act)) if c_ta_act.size else 0.0,
        "restoring_near_harmonics": restoring,
    }


# ---------------------------------------------------------------------------
# Phase A — Verification without training (exactness, FD, harmonics, step-0 scale)
# ---------------------------------------------------------------------------
def run_phase_a(seed: int = 42, B: int = 24) -> dict:
    p = Params(omega=3.0, thickness=0.020, motor=0.5)
    net = ContinuumIsoNet(hidden=16, p=p)
    lam_d = net.lam_damped
    t_xor = TASKS["XOR"]

    # Generate identical step-0 states (L0, base0, alone0, taught0, intervene0)
    rng = np.random.default_rng(seed)
    L0 = init_lengths(net, rng, B, lo=36.0, hi=74.0)
    mist0 = 0.05 * rng.normal(size=(B, net.n))
    M0 = net.matrix(L0, mist0)
    base0 = net.settle(M0, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
    ok0 = right(base0[..., -1], t_xor, degrees=35.0)
    intervene0 = ~ok0
    pv0 = np.where(intervene0, 2.0, 0.0)
    alone0 = net.settle(M0, base0, 55.0, tol=0.0)
    taught0 = net.settle(M0, base0, 55.0, t_xor, pv0, tol=0.0)
    obs0 = extract_link_observables(net, alone0, taught0, L0)

    # 1. Exact reproduction of original V and ln V rules on step-0 states
    V_al, dlnV_al = net.energy_and_grad(alone0, L0)
    V_ta, dlnV_ta = net.energy_and_grad(taught0, L0)
    g_V_orig = -(dlnV_ta * V_ta - dlnV_al * V_al).mean(1)
    g_lnV_orig = -(dlnV_ta - dlnV_al).mean(1)

    g_1101, _, _ = eval_factorial_signal(obs0, 1, 1, 0, 1)
    g_1010, _, _ = eval_factorial_signal(obs0, 1, 0, 1, 0)
    err_V = float(np.max(np.abs(g_1101 - g_V_orig)))
    err_lnV = float(np.max(np.abs(g_1010 - g_lnV_orig)))

    # 2. Check the 2 redundant pairs
    redundancy_errs = {}
    for c1, c2 in REDUNDANT_PAIRS:
        g1, _, _ = eval_factorial_signal(obs0, *c1)
        g2, _, _ = eval_factorial_signal(obs0, *c2)
        redundancy_errs[f"{cond_id(*c1)}_vs_{cond_id(*c2)}"] = float(np.max(np.abs(g1 - g2)))

    # 3. Independent 8th-order FD check of p = P'/P and r' against lookup-table gradients
    L_test = np.linspace(18.0, 170.0, 400)
    p_fd = fd_deriv1_8th(lambda x: continuum_energy_terms(p, x)[0], L_test) / continuum_energy_terms(p, L_test)[0]
    r_fd = fd_deriv1_8th(lambda x: continuum_energy_terms(p, x)[1].real / continuum_energy_terms(p, x)[0], L_test)
    p_tab = np.interp(L_test, net.L_grid, net.p_ratio_grid)
    r_tab = np.interp(L_test, net.L_grid, net.dr_exact_from_PR_grid)
    fd_check = {
        "p_ratio_median_rel_err": float(np.median(np.abs(p_tab - p_fd) / np.maximum(np.abs(p_fd), 1e-12))),
        "p_ratio_max_abs_err": float(np.max(np.abs(p_tab - p_fd))),
        "dr_median_rel_err": float(np.median(np.abs(r_tab - r_fd) / np.maximum(np.abs(r_fd), 1e-12))),
        "dr_max_abs_err": float(np.max(np.abs(r_tab - r_fd))),
    }

    # 4. Zero-teacher branch equality across all 14 conditions
    ta_zero = net.settle(M0, base0, 55.0, t_xor, np.zeros((B, len(EXAMPLES))), tol=0.0)
    obs_zero = extract_link_observables(net, alone0, ta_zero, L0)
    zero_state_diff = float(np.max(np.abs(ta_zero - alone0)))
    zero_g_max = {cond_id(*c): float(np.max(np.abs(eval_factorial_signal(obs_zero, *c)[0]))) for c in DISTINCT_14}

    # 5. Behavior at damped continuum harmonics L_m* = m * lam_d / 2 (m = 2, 3 -> 1.0*lam_d, 1.5*lam_d)
    # Test under symmetric fluctuations (c_ta = +-0.7, c_al = 0) with S_ta = 1.5, S_al = 1.0
    harmonic_behavior = {}
    for m in (2, 3):
        L_star = 0.5 * m * lam_d
        eps = 1e-3
        L_pts = np.array([L_star - eps, L_star, L_star + eps])
        P_h, R_h = continuum_energy_terms(p, L_pts)
        dP_h = fd_deriv1_8th(lambda x: continuum_energy_terms(p, x)[0], L_pts)
        dR_h = fd_deriv1_8th(lambda x: continuum_energy_terms(p, x)[1].real, L_pts)
        r_h = R_h.real / P_h
        dr_h = (dR_h * P_h - R_h.real * dP_h) / (P_h ** 2)
        p_h = dP_h / P_h
        # Synthetic 2-example symmetric fluctuation state (B=3, E=2, K=1)
        obs_h = {
            "P": P_h[:, None, None], "p": p_h[:, None, None],
            "r": r_h[:, None, None], "dr": dr_h[:, None, None],
            "S_al": np.full((3, 2, 1), 1.0), "c_al": np.full((3, 2, 1), 0.0),
            "S_ta": np.full((3, 2, 1), 1.5),
            "c_ta": np.broadcast_to(np.array([0.7, -0.7])[None, :, None], (3, 2, 1)),
        }
        obs_h["d_al"] = 1.0 + obs_h["r"] * obs_h["c_al"]
        obs_h["d_ta"] = 1.0 + obs_h["r"] * obs_h["c_ta"]
        obs_h["w_al"] = obs_h["dr"] * obs_h["c_al"]
        obs_h["w_ta"] = obs_h["dr"] * obs_h["c_ta"]

        rows_m = {}
        for c in DISTINCT_14:
            gh, _, _ = eval_factorial_signal(obs_h, *c)
            g_at = float(gh[1, 0])
            slope = float((gh[2, 0] - gh[0, 0]) / (2.0 * eps))
            status = "neutral" if abs(slope) < 1e-10 else ("attractor" if slope < 0 else "repeller")
            rows_m[cond_id(*c)] = {"g_at_Lstar": g_at, "slope_gprime": slope, "stability_sym_uneqS": status}
        harmonic_behavior[f"m{m}"] = rows_m

    # 6. Step-0 signal distributions across all 14 variants on IDENTICAL states + pre-registered Phase C gains
    # Calibration rule (fixed BEFORE training): gamma_c = median(|g_lnV|) / median(|g_c|) on active step-0 updates
    any_t0 = intervene0.any(axis=1)
    act_mask0 = np.broadcast_to(any_t0[:, None], L0.shape)
    step0_dists = {}
    for c in DISTINCT_14:
        gc, gg, gco = eval_factorial_signal(obs0, *c)
        step0_dists[cond_id(*c)] = {
            "formula": cond_formula(*c),
            "switches": {"a": c[0], "b": c[1], "f": c[2], "e": c[3]},
            "abs_g_active": dist_summary(np.abs(gc[act_mask0])),
            "abs_g_geom_active_mean": float(np.mean(np.abs(gg[act_mask0]))),
            "abs_g_corr_active_mean": float(np.mean(np.abs(gco[act_mask0]))),
            "cos_with_lnV_step0": float(np.dot(gc.ravel(), g_lnV_orig.ravel()) / (np.linalg.norm(gc) * np.linalg.norm(g_lnV_orig) + 1e-30)),
            "cos_with_V_step0": float(np.dot(gc.ravel(), g_V_orig.ravel()) / (np.linalg.norm(gc) * np.linalg.norm(g_V_orig) + 1e-30)),
        }

    ref_med = step0_dists["a1_b0_f1_e0"]["abs_g_active"]["median"]
    ref_rms = step0_dists["a1_b0_f1_e0"]["abs_g_active"]["rms"]
    prereg_gains = {}
    for c in DISTINCT_14:
        cid = cond_id(*c)
        med_c = step0_dists[cid]["abs_g_active"]["median"]
        rms_c = step0_dists[cid]["abs_g_active"]["rms"]
        prereg_gains[cid] = {
            "gamma_median_match_lnV": float(ref_med / med_c),
            "gamma_rms_match_lnV": float(ref_rms / rms_c),
        }

    return {
        "exact_reproduction": {
            "max_abs_diff_1101_vs_isonet_V": err_V,
            "max_abs_diff_1010_vs_isonet_lnV": err_lnV,
            "redundant_pairs_max_abs_diff": redundancy_errs,
        },
        "fd_derivative_verification": fd_check,
        "zero_teacher_branch_equality": {
            "max_abs_state_diff": zero_state_diff,
            "exact_state_equal": bool(np.array_equal(ta_zero, alone0)),
            "max_abs_g_by_condition": zero_g_max,
        },
        "harmonic_sym_uneqS_stability": harmonic_behavior,
        "step0_distributions_and_alignment": step0_dists,
        "preregistered_phase_c_gains": prereg_gains,
    }


# ---------------------------------------------------------------------------
# Phase B & C — Single condition runner (500 steps, full diagnostics)
# ---------------------------------------------------------------------------
def run_single_training(switches: tuple[int, int, int, int], gain: float = 1.0,
                        tag: str = "phase_b", seed: int = 42, B: int = 24,
                        steps: int = 500, save_states: bool = False) -> dict:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"

    t0 = time.perf_counter()
    a, b, f, e = switches
    cid = cond_id(a, b, f, e)
    p = Params(omega=3.0, thickness=0.020, motor=0.5)
    net = ContinuumIsoNet(hidden=16, p=p)
    lam_d = net.lam_damped
    t_xor = TASKS["XOR"]
    L_lo, L_hi = net.L_min + 2.0, net.L_max - 2.0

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
    hit_bounds_count = 0
    sat_95_count = 0
    total_updates = steps * B * net.K

    checkpoints = []
    saved_snapshots = {}
    evo_steps = set(DIAG_STEPS) | set(range(0, steps + 1, 25))

    for it in range(steps):
        mist = 0.05 * rng.normal(size=(B, net.n))
        M = net.matrix(L, mist)
        base = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        ok = right(base[..., -1], t_xor, degrees=35.0)
        intervene = ~ok
        teach_rates[it] = float(intervene.mean())
        train_accs[it] = float(right(base[..., -1], t_xor, degrees=45.0).mean())
        pv = np.where(intervene, 2.0, 0.0)

        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t_xor, pv, tol=0.0)

        if np.any(ok):
            dq = float(np.max(np.abs(taught[ok] - alone[ok])))
            if dq > max_quiet_diff:
                max_quiet_diff = dq
            quiet_checked += int(ok.sum())

        obs = extract_link_observables(net, alone, taught, L)
        g_raw, g_geom_raw, g_corr_raw = eval_factorial_signal(obs, a, b, f, e)
        g = gain * g_raw
        g_geom = gain * g_geom_raw
        g_corr = gain * g_corr_raw

        # Record step 0 BEFORE first update, and steps 50, 100, 200, 500 at it = 0, 49, 99, 199, 499
        step_label = 0 if it == 0 else (it + 1)
        if it == 0 or (it + 1) in evo_steps:
            geom_m = harmonic_geometry(L, L0, lam_d, net.lam)
            mech_m = mechanism_diagnostics(L, lam_d, net.lam, obs, intervene, g, g_geom, g_corr) if (it == 0 or (it + 1) in DIAG_STEPS) else None
            rec = {
                "step": step_label,
                "teach_rate": float(teach_rates[it]),
                "train_acc_45deg": float(train_accs[it]),
                "geometry": geom_m,
            }
            if mech_m is not None:
                rec["mechanism"] = mech_m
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
        L_un = L + step
        hit_bounds_count += int(((L_un <= L_lo) | (L_un >= L_hi)).sum())
        L = np.clip(L_un, L_lo, L_hi)
        if not (np.isfinite(g).all() and np.isfinite(L).all()):
            nonfinite = True

        cur_par = (np.round(2.0 * L / lam_d).astype(int) % 2)
        cum_par_flips += (cur_par != prev_par).astype(int)
        prev_par = cur_par

    # Final evaluation (strict 16 starts, seed 99, 45 deg) + angular margin diagnostics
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

    elapsed = round(time.perf_counter() - t0, 2)
    perf = int((sc > 0.99).sum())
    print(
        f"[{tag:7s} {cid} g={gain:6.2f}] perf={perf:2d}/24 acc={sc.mean():.4f} | "
        f"d_r={final_geom['dist_r_ext_mean_lam']:.5f}λ (<0.01λ={final_geom['frac_within_0_01_r_ext']*100:5.1f}%) | "
        f"ang_med={np.median(worst_ang):5.1f}° teach={teach_rates.mean():.3f} | "
        f"sat95={sat_95_count/total_updates*100:4.2f}% bnd={hit_bounds_count/total_updates*100:4.2f}% | {elapsed:5.1f}s",
        flush=True,
    )

    out = {
        "tag": tag,
        "condition": cid,
        "formula": cond_formula(a, b, f, e),
        "switches": {"a": a, "b": b, "f": f, "e": e},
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
            "final_teach_rate": float(teach_rates[-1]),
        },
        "final_geometry": final_geom,
        "diagnostics_summary": {
            "frac_step_tanh_ge_0_95": float(sat_95_count / total_updates),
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
# Figures (evolution + factorial dissection + scale control comparison)
# ---------------------------------------------------------------------------
def generate_figures(phase_b: list[dict], phase_c: list[dict], out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.2,
        "legend.fontsize": 7.8,
        "figure.dpi": 160,
    })

    by_b = {r["condition"]: r for r in phase_b}
    by_c = {r["condition"]: r for r in phase_c}

    # --- Figure 1: Factorial bar chart (Phase B uncalibrated vs Phase C scale-calibrated) ---
    order = [cond_id(*c) for c in DISTINCT_14]
    x = np.arange(len(order))
    w = 0.38

    fig, axes = plt.subplots(2, 1, figsize=(13.0, 7.6), sharex=True)

    ax = axes[0]
    yb_perf = [by_b[k]["functional"]["perfect"] for k in order]
    yc_perf = [by_c[k]["functional"]["perfect"] for k in order]
    ax.bar(x - w / 2, yb_perf, width=w, color="#1f77b4", edgecolor="black", lw=0.6, label="Phase B: Uncalibrated (gain = 1.0)")
    ax.bar(x + w / 2, yc_perf, width=w, color="#ff7f0e", edgecolor="black", lw=0.6, label="Phase C: Step-0 calibrated constant gain")
    for xi, vb, vc in zip(x, yb_perf, yc_perf):
        ax.text(xi - w / 2, vb + 0.4, str(vb), ha="center", va="bottom", fontsize=7.5)
        ax.text(xi + w / 2, vc + 0.4, str(vc), ha="center", va="bottom", fontsize=7.5)
    ax.set_ylim(0, 27.5)
    ax.set_ylabel("Perfect XOR networks (/ 24)")
    ax.set_title("(a) Functional XOR learning across all 14 factorial conditions (Phase B vs. Phase C)")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(loc="upper right")

    ax = axes[1]
    yb_d = [by_b[k]["final_geometry"]["dist_r_ext_mean_lam"] for k in order]
    yc_d = [by_c[k]["final_geometry"]["dist_r_ext_mean_lam"] for k in order]
    ax.bar(x - w / 2, yb_d, width=w, color="#2ca02c", edgecolor="black", lw=0.6, label="Phase B: Uncalibrated")
    ax.bar(x + w / 2, yc_d, width=w, color="#9467bd", edgecolor="black", lw=0.6, label="Phase C: Step-0 calibrated")
    ax.axhline(0.01, color="#555555", ls="--", lw=0.9, label="0.01λ harmonic threshold")
    ax.set_yscale("log")
    ax.set_ylim(4e-4, 0.35)
    ax.set_ylabel("Mean distance to damped r-extrema (λ)")
    ax.set_title("(b) Final harmonic distance across all 14 factorial conditions (log scale)")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{k}\n({by_b[k]['formula']})" for k in order], rotation=35, ha="right", fontsize=7.6)
    ax.grid(axis="y", which="both", alpha=0.3)
    ax.legend(loc="upper right")

    fig.suptitle("G5 Fig. 1 — 14-Condition Factorial Dissection (a=p, b=S, f=1/(1+rc), e=P): Phase B vs. Phase C Scale Control", fontsize=11.0)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_dir / "fig1_factorial_phaseB_vs_phaseC.png")
    plt.close(fig)

    # --- Figure 2: Time evolution of key factorial conditions (quantization, accuracy, restoring sign) ---
    key_conds = [
        ("a1_b0_f1_e0", "#1f77b4", "-", "lnV (1,0,1,0)"),
        ("a1_b1_f0_e1", "#d62728", "-", "V (1,1,0,1)"),
        ("a0_b0_f0_e0", "#2ca02c", "--", "-r' C[c] (0,0,0,0)"),
        ("a0_b1_f0_e0", "#ff7f0e", "-.", "-r' C[Sc] (0,1,0,0)"),
        ("a0_b1_f1_e0", "#9467bd", "-", "-C[Sw/d] (0,1,1,0)"),
        ("a1_b1_f1_e0", "#8c564b", ":", "-C[S(p+w/d)] (1,1,1,0)"),
        ("a1_b0_f1_e1", "#17becf", "--", "P*g_lnV (1,0,1,1)"),
        ("a1_b1_f0_e0", "#e377c2", "-.", "-C[dV/dL]/P (1,1,0,0)"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.0))
    for cid, col, ls, lbl in key_conds:
        r = by_b[cid]
        ts = [cp["step"] for cp in r["checkpoints"]]
        dr = [cp["geometry"]["dist_r_ext_mean_lam"] for cp in r["checkpoints"]]
        f01 = [cp["geometry"]["frac_within_0_01_r_ext"] * 100.0 for cp in r["checkpoints"]]
        tr = [cp["teach_rate"] * 100.0 for cp in r["checkpoints"]]
        acc = [cp["train_acc_45deg"] * 100.0 for cp in r["checkpoints"]]
        axes[0, 0].plot(ts, dr, color=col, ls=ls, lw=1.7, label=lbl)
        axes[0, 1].plot(ts, f01, color=col, ls=ls, lw=1.7, label=lbl)
        axes[1, 0].plot(ts, acc, color=col, ls=ls, lw=1.7, label=lbl)
        axes[1, 1].plot(ts, tr, color=col, ls=ls, lw=1.7, label=lbl)

    axes[0, 0].set_yscale("log")
    axes[0, 0].set_title("(a) Mean distance to damped r-extrema vs. step")
    axes[0, 0].set_ylabel("Distance (λ)")
    axes[0, 0].set_xlabel("Training step")
    axes[0, 0].grid(True, which="both", alpha=0.3)

    axes[0, 1].set_title("(b) Strings within 0.01λ of damped r-extrema")
    axes[0, 1].set_ylabel("Percent of strings (%)")
    axes[0, 1].set_xlabel("Training step")
    axes[0, 1].grid(True, alpha=0.3)
    axes[0, 1].legend(loc="center right", fontsize=7.4)

    axes[1, 0].set_title("(c) Training-step accuracy (<45°, with mistune=0.05)")
    axes[1, 0].set_ylabel("Accuracy (%)")
    axes[1, 0].set_xlabel("Training step")
    axes[1, 0].grid(True, alpha=0.3)

    axes[1, 1].set_title("(d) Teacher intervention rate (>35° gate)")
    axes[1, 1].set_ylabel("Intervention rate (%)")
    axes[1, 1].set_xlabel("Training step")
    axes[1, 1].grid(True, alpha=0.3)

    fig.suptitle("G5 Fig. 2 — Time Evolution of Geometric Quantization and Training Dynamics (Phase B, Uncalibrated)", fontsize=11.0)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_dir / "fig2_time_evolution_phaseB.png")
    plt.close(fig)

    # --- Figure 3: Mechanism diagnostics at steps 0, 50, 100, 200, 500 (restoring fraction & ΔS) ---
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))
    diag_conds = [
        ("a1_b0_f1_e0", "#1f77b4", "o-", "lnV (1,0,1,0)"),
        ("a1_b1_f0_e1", "#d62728", "s-", "V (1,1,0,1)"),
        ("a0_b0_f0_e0", "#2ca02c", "^--", "-r' C[c] (0,0,0,0)"),
        ("a0_b1_f1_e0", "#9467bd", "D-", "-C[Sw/d] (0,1,1,0)"),
        ("a1_b1_f1_e0", "#8c564b", "v:", "-C[S(p+w/d)] (1,1,1,0)"),
        ("a1_b1_f0_e0", "#e377c2", "x-.", "-C[dV/dL]/P (1,1,0,0)"),
    ]
    for cid, col, fmt, lbl in diag_conds:
        r = by_b[cid]
        d_cps = [cp for cp in r["checkpoints"] if "mechanism" in cp]
        ts = [cp["step"] for cp in d_cps]
        f_rest = [cp["mechanism"]["restoring_near_harmonics"].get("frac_restoring_total", np.nan) * 100.0 for cp in d_cps]
        dS_m = [cp["mechanism"]["dS_active_mean"] for cp in d_cps]
        axes[0].plot(ts, f_rest, fmt, color=col, lw=1.7, ms=5.0, label=lbl)
        axes[1].plot(ts, dS_m, fmt, color=col, lw=1.7, ms=5.0, label=lbl)

    axes[0].axhline(50.0, color="#333333", ls="--", lw=0.9)
    axes[0].set_title("(a) Fraction of updates pulling TOWARD nearest harmonic")
    axes[0].set_xlabel("Step")
    axes[0].set_ylabel("Restoring fraction (%)  [>50% = net attraction]")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="lower right", fontsize=7.6)

    axes[1].axhline(0.0, color="#333333", ls="--", lw=0.9)
    axes[1].set_title("(b) Mean endpoint intensity change ΔS = S_taught − S_alone (active)")
    axes[1].set_xlabel("Step")
    axes[1].set_ylabel("Mean ΔS")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="upper right", fontsize=7.6)

    fig.suptitle("G5 Fig. 3 — Mechanism Diagnostics at Steps 0, 50, 100, 200, 500 (Phase B)", fontsize=11.0)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "fig3_mechanism_diagnostics.png")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("A", "BC", "all"), default="all")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()

    t_all = time.perf_counter()
    p = Params(omega=3.0, thickness=0.020, motor=0.5)

    print("=== TASK G5 PHASE A: ALGEBRAIC & STEP-0 VERIFICATION (NO TRAINING) ===", flush=True)
    phase_a = run_phase_a(seed=42, B=24)
    ex = phase_a["exact_reproduction"]
    print(f"[Exact match] (1,1,0,1) vs isonet V max err   = {ex['max_abs_diff_1101_vs_isonet_V']:.2e}")
    print(f"[Exact match] (1,0,1,0) vs isonet lnV max err = {ex['max_abs_diff_1010_vs_isonet_lnV']:.2e}")
    print(f"[Redundancies] {ex['redundant_pairs_max_abs_diff']}")
    print(f"[8th-order FD] {phase_a['fd_derivative_verification']}")
    print(f"[Zero-teacher] state diff = {phase_a['zero_teacher_branch_equality']['max_abs_state_diff']:.1e}; "
          f"max |g| across all 14 = {max(phase_a['zero_teacher_branch_equality']['max_abs_g_by_condition'].values()):.1e}")

    print("\n--- Step-0 Active |g| Distributions & Pre-Registered Phase C Constant Gains ---")
    for c in DISTINCT_14:
        cid = cond_id(*c)
        sd = phase_a["step0_distributions_and_alignment"][cid]
        pg = phase_a["preregistered_phase_c_gains"][cid]
        st = phase_a["harmonic_sym_uneqS_stability"]["m2"][cid]["stability_sym_uneqS"]
        print(
            f"  {cid} ({sd['formula']:15s}) | med={sd['abs_g_active']['median']:.3e} rms={sd['abs_g_active']['rms']:.3e} | "
            f"gamma_med={pg['gamma_median_match_lnV']:7.3f} | cos_lnV={sd['cos_with_lnV_step0']:+.3f} cos_V={sd['cos_with_V_step0']:+.3f} | "
            f"sym_uneqS@1λ={st}"
        )

    if args.phase == "A":
        Path("experiments/g5_phase_a.json").write_text(json.dumps(phase_a, indent=2), encoding="utf-8")
        print(f"\nPhase A done in {time.perf_counter()-t_all:.2f}s", flush=True)
        return

    print("\n=== TASK G5 PHASE B (14 UNCALIBRATED) & PHASE C (13 STEP-0 SCALE-CALIBRATED) ===", flush=True)
    prereg = phase_a["preregistered_phase_c_gains"]

    jobs = []
    for c in DISTINCT_14:
        save_st = c in ((1, 0, 1, 0), (1, 1, 0, 1))
        jobs.append((c, 1.0, "phase_b", save_st))
    for c in DISTINCT_14:
        cid = cond_id(*c)
        if c == (1, 0, 1, 0):
            continue  # lnV already has gain = 1.0 identically
        gamma = prereg[cid]["gamma_median_match_lnV"]
        jobs.append((c, gamma, "phase_c", False))

    res_b_map, res_c_map = {}, {}
    saved_npz = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {
            pool.submit(run_single_training, c, g, tag, 42, 24, 500, save_st): (c, tag)
            for (c, g, tag, save_st) in jobs
        }
        for fut in as_completed(futs):
            c, tag = futs[fut]
            out, snaps = fut.result()
            if tag == "phase_b":
                res_b_map[c] = out
                if snaps:
                    for s_lbl, d_arr in snaps.items():
                        for k_arr, arr in d_arr.items():
                            saved_npz[f"{cond_id(*c)}_step{s_lbl}_{k_arr}"] = arr
            else:
                res_c_map[c] = out

    # Add lnV reference entry into phase_c (gain = 1.0, identical to phase_b)
    lnv_c = dict(res_b_map[(1, 0, 1, 0)])
    lnv_c["tag"] = "phase_c_ref"
    res_c_map[(1, 0, 1, 0)] = lnv_c

    ordered_b = [res_b_map[c] for c in DISTINCT_14]
    ordered_c = [res_c_map[c] for c in DISTINCT_14]

    # Save intermediate states for CG
    npz_path = Path("experiments/g5_intermediate_states.npz")
    np.savez_compressed(npz_path, **saved_npz)

    # Generate figures
    fig_dir = Path("experiments/g5_figures")
    generate_figures(ordered_b, ordered_c, fig_dir)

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
            "mistune": 0.05,
            "length_bounds": [14.0, 178.0],
            "eval_starts": 16,
            "eval_seed": 99,
            "eval_threshold_deg": 45.0,
            "phase_c_calibration_rule": "Pre-registered constant scalar gamma_c = median(|g_lnV|) / median(|g_c|) computed strictly on step-0 active updates before training; zero adaptive normalization.",
            "python": platform.python_version(),
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
            "platform": platform.platform(),
        },
        "phase_a_verification": phase_a,
        "phase_b_uncalibrated": ordered_b,
        "phase_c_scale_calibrated": ordered_c,
        "wall_s": round(time.perf_counter() - t_all, 2),
    }

    out_json = Path("experiments/g5_factorial_results.json")
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("\n=== SUMMARY: PHASE B (UNCALIBRATED) vs PHASE C (STEP-0 SCALE-CALIBRATED) ===", flush=True)
    for rb, rc in zip(ordered_b, ordered_c):
        print(
            f"{rb['condition']} ({rb['formula']:15s}) | "
            f"B: {rb['functional']['perfect']:2d}/24 ({rb['functional']['mean_acc']:.4f}) d={rb['final_geometry']['dist_r_ext_mean_lam']:.5f}λ | "
            f"C(x{rc['constant_gain']:6.2f}): {rc['functional']['perfect']:2d}/24 ({rc['functional']['mean_acc']:.4f}) d={rc['final_geometry']['dist_r_ext_mean_lam']:.5f}λ",
            flush=True,
        )
    print(f"\nSaved {out_json.resolve()}, {npz_path.resolve()}, and 3 figures in {fig_dir.resolve()} in {payload['wall_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
