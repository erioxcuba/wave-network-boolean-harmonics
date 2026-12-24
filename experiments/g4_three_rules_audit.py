"""Task G4 — Independent numerical audit of attractors, derivatives, and three adaptation rules:
  1. 003 `relax` (length mode: excess fractional arc length ~= V(L) / (T * L), single-state)
     alongside single-state energy descent (-dV/dL)
  2. Contrastive V   : g_V(L)   = -(dV_ta/dL - dV_al/dL)
  3. Contrastive lnV : g_lnV(L) = -(d(ln V_ta)/dL - d(ln V_al)/dL)

No full network trainings are executed. No files in isonet/, manuscript/, or main are modified.
Run from repository root:
  python -m experiments.g4_three_rules_audit
"""
from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path
import platform
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from isonet.network import IsoNet, N_FORCED
from isonet.params import Params
from isonet.theory import elastic_energy_terms, wavelength


# ---------------------------------------------------------------------------
# Exact analytical continuum backend (verified bit-for-bit identical to G1/G3)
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


class ContinuumIsoNet(IsoNet):
    """Analytical continuum string backend; inherits energy_and_grad & interpolation unchanged."""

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


# ---------------------------------------------------------------------------
# Independent high-precision numerical differentiation (8th-order central FD)
# ---------------------------------------------------------------------------
def eval_PRr(p: Params, L: np.ndarray, backend: str):
    L_arr = np.atleast_1d(np.asarray(L, float))
    if backend == "continuum":
        P, R = continuum_energy_terms(p, L_arr)
    elif backend == "discrete_100":
        P, R = elastic_energy_terms(replace(p, units=100), L_arr)
    elif backend == "discrete_400":
        P, R = elastic_energy_terms(replace(p, units=400), L_arr)
    else:
        raise ValueError(backend)
    Rr = R.real
    r = Rr / P
    return P, Rr, r


def fd_deriv1_8th(fn, L: np.ndarray, h: float = 1e-3) -> np.ndarray:
    """8th-order central finite difference for f'(L), independent of np.gradient."""
    L = np.atleast_1d(np.asarray(L, float))
    c1, c2, c3, c4 = 4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0
    return (
        c1 * (fn(L + h) - fn(L - h))
        + c2 * (fn(L + 2 * h) - fn(L - 2 * h))
        + c3 * (fn(L + 3 * h) - fn(L - 3 * h))
        + c4 * (fn(L + 4 * h) - fn(L - 4 * h))
    ) / h


def fd_deriv2_8th(fn, L: np.ndarray, h: float = 2e-3) -> np.ndarray:
    """8th-order central finite difference for f''(L), independent of np.gradient."""
    L = np.atleast_1d(np.asarray(L, float))
    c0 = -205.0 / 72.0
    c1, c2, c3, c4 = 8.0 / 5.0, -1.0 / 5.0, 8.0 / 315.0, -1.0 / 560.0
    return (
        c0 * fn(L)
        + c1 * (fn(L + h) + fn(L - h))
        + c2 * (fn(L + 2 * h) + fn(L - 2 * h))
        + c3 * (fn(L + 3 * h) + fn(L - 3 * h))
        + c4 * (fn(L + 4 * h) + fn(L - 4 * h))
    ) / (h ** 2)


def bisect_root(fn, a: float, b: float, tol: float = 1e-12, max_iter: int = 80) -> float:
    fa, fb = float(fn(a)), float(fn(b))
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    if fa * fb > 0:
        raise ValueError(f"Root not bracketed on [{a}, {b}]: f(a)={fa}, f(b)={fb}")
    lo, hi = a, b
    flo = fa
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        fmid = float(fn(mid))
        if abs(hi - lo) < tol or fmid == 0.0:
            return mid
        if flo * fmid <= 0:
            hi = mid
        else:
            lo, flo = mid, fmid
    return 0.5 * (lo + hi)


def find_all_zeros_and_stability(L_grid: np.ndarray, g_vals: np.ndarray,
                                 g_fn=None, neutral_tol: float = 1e-12) -> dict:
    """Classify zeros of g(L) on L_grid:
       - attractor: g(L*) = 0 and g'(L*) < 0
       - repeller : g(L*) = 0 and g'(L*) > 0
       - neutral  : |g| < neutral_tol everywhere (all_neutral=True) or g'(L*) == 0
    """
    if float(np.max(np.abs(g_vals))) < neutral_tol:
        return {"all_neutral": True, "attractors": [], "repellers": [], "neutral_points": []}

    attractors, repellers, neutrals = [], [], []
    for i in range(len(L_grid) - 1):
        g0, g1 = float(g_vals[i]), float(g_vals[i + 1])
        if g0 == 0.0:
            x_star = float(L_grid[i])
        elif g0 * g1 < 0.0:
            if g_fn is not None:
                x_star = bisect_root(lambda x: float(g_fn(np.array([x]))[0]),
                                     float(L_grid[i]), float(L_grid[i + 1]), tol=1e-11)
            else:
                x_star = float(L_grid[i] - g0 * (L_grid[i + 1] - L_grid[i]) / (g1 - g0))
        else:
            continue

        # Local slope g'(x_star)
        if g_fn is not None:
            h = 1e-4
            slope = float((g_fn(np.array([x_star + h]))[0] - g_fn(np.array([x_star - h]))[0]) / (2.0 * h))
        else:
            slope = float((g1 - g0) / (L_grid[i + 1] - L_grid[i]))

        rec = {"L": x_star, "slope": slope}
        if abs(slope) < 1e-10:
            neutrals.append(rec)
        elif slope < 0:
            attractors.append(rec)
        else:
            repellers.append(rec)
    return {
        "all_neutral": False,
        "attractors": attractors,
        "repellers": repellers,
        "neutral_points": neutrals,
    }


# ---------------------------------------------------------------------------
# Exact analytical correction signals g(L) for the three rules
# ---------------------------------------------------------------------------
def exact_PR_and_derivs(p: Params, L: np.ndarray, backend: str = "continuum"):
    P, Rr, r = eval_PRr(p, L, backend)
    dP = fd_deriv1_8th(lambda x: eval_PRr(p, x, backend)[0], L)
    dR = fd_deriv1_8th(lambda x: eval_PRr(p, x, backend)[1], L)
    dr = fd_deriv1_8th(lambda x: eval_PRr(p, x, backend)[2], L)
    return P, Rr, r, dP, dR, dr


def rules_from_patterns(p: Params, L: np.ndarray, patterns: list[dict], backend: str = "continuum") -> dict:
    """Evaluate exact update signals averaged over a list of patterns.
    Each pattern dict specifies: S_al, c_al, S_ta, c_ta (plus optional weight w, default 1).
    Rules:
      - relax_003_density : g = -d/dL [ V_ta / (T * L) ]  (continuous slope of 003's excess(L))
      - relax_V           : g = -dV_ta/dL                 (single-state energy descent)
      - contrast_V        : g = -(dV_ta/dL - dV_al/dL)
      - contrast_lnV      : g = -(d(ln V_ta)/dL - d(ln V_al)/dL)
    """
    L = np.atleast_1d(np.asarray(L, float))
    P, Rr, r, dP, dR, dr = exact_PR_and_derivs(p, L, backend)
    g_rel003 = np.zeros_like(L)
    g_relV = np.zeros_like(L)
    g_cV = np.zeros_like(L)
    g_clnV = np.zeros_like(L)
    w_tot = 0.0
    for pat in patterns:
        w = float(pat.get("w", 1.0))
        S_al, c_al = float(pat["S_al"]), float(pat["c_al"])
        S_ta, c_ta = float(pat["S_ta"]), float(pat["c_ta"])

        V_al = S_al * (P + Rr * c_al)
        dV_al = S_al * (dP + dR * c_al)
        V_ta = S_ta * (P + Rr * c_ta)
        dV_ta = S_ta * (dP + dR * c_ta)

        # 003 relax minimizes excess(L) = V_ta / (T * L) -> -d(excess)/dL = -(dV_ta/L - V_ta/L^2) / T
        d_excess = (dV_ta * L - V_ta) / (p.tension * L ** 2)
        g_rel003 += w * (-d_excess)
        g_relV += w * (-dV_ta)
        g_cV += w * (-(dV_ta - dV_al))
        g_clnV += w * (-(dV_ta / V_ta - dV_al / V_al))
        w_tot += w
    return {
        "relax_003_density": g_rel003 / w_tot,
        "relax_V": g_relV / w_tot,
        "contrast_V": g_cV / w_tot,
        "contrast_lnV": g_clnV / w_tot,
    }


# ---------------------------------------------------------------------------
# Task 2 & 3: Derivatives and stationary points across continuum, N=100, N=400
# ---------------------------------------------------------------------------
def audit_derivatives_and_models(p: Params) -> dict:
    lam = wavelength(p)
    ms = list(range(1, 10))  # 0.5*lam .. 4.5*lam (18.33 .. 165.00 inside [14, 178])
    backends = ("continuum", "discrete_100", "discrete_400")

    # Cross-check 8th-order FD step independence on continuum at m=2,3
    check_L = np.array([1.0 * lam, 1.5 * lam, 2.0 * lam])
    d1_h1 = fd_deriv1_8th(lambda x: eval_PRr(p, x, "continuum")[2], check_L, h=1e-3)
    d1_h2 = fd_deriv1_8th(lambda x: eval_PRr(p, x, "continuum")[2], check_L, h=5e-4)
    d2_h1 = fd_deriv2_8th(lambda x: eval_PRr(p, x, "continuum")[2], check_L, h=2e-3)
    d2_h2 = fd_deriv2_8th(lambda x: eval_PRr(p, x, "continuum")[2], check_L, h=1e-3)
    fd_check = {
        "max_abs_diff_r1_h1e3_vs_5e4": float(np.max(np.abs(d1_h1 - d1_h2))),
        "max_abs_diff_r2_h2e3_vs_1e3": float(np.max(np.abs(d2_h1 - d2_h2))),
    }

    out = {"wavelength": lam, "fd_convergence_check": fd_check, "models": {}}

    for b in backends:
        rows = []
        for m in ms:
            L_nom = 0.5 * m * lam
            c_match = 1.0 if (m % 2 == 0) else -1.0  # parity for which V = 2*(P + c*Re(R)) has a MINIMUM

            # 1st and 2nd derivatives at NOMINAL harmonic m*lam/2
            P0, R0, r0 = eval_PRr(p, np.array([L_nom]), b)
            P1 = fd_deriv1_8th(lambda x: eval_PRr(p, x, b)[0], np.array([L_nom]))[0]
            R1 = fd_deriv1_8th(lambda x: eval_PRr(p, x, b)[1], np.array([L_nom]))[0]
            r1 = fd_deriv1_8th(lambda x: eval_PRr(p, x, b)[2], np.array([L_nom]))[0]
            P2 = fd_deriv2_8th(lambda x: eval_PRr(p, x, b)[0], np.array([L_nom]))[0]
            R2 = fd_deriv2_8th(lambda x: eval_PRr(p, x, b)[1], np.array([L_nom]))[0]
            r2 = fd_deriv2_8th(lambda x: eval_PRr(p, x, b)[2], np.array([L_nom]))[0]

            # Exact stationary points near L_nom (bracket +/- 0.08*lam)
            br_lo, br_hi = L_nom - 0.08 * lam, L_nom + 0.08 * lam
            L_r_star = bisect_root(lambda x: fd_deriv1_8th(lambda z: eval_PRr(p, z, b)[2], np.array([x]))[0], br_lo, br_hi)
            L_P_peak = bisect_root(lambda x: fd_deriv1_8th(lambda z: eval_PRr(p, z, b)[0], np.array([x]))[0], br_lo, br_hi)

            def V_match(z):
                Pv, Rv, _ = eval_PRr(p, z, b)
                return 2.0 * (Pv + c_match * Rv)

            def e_match(z):
                return V_match(z) / (p.tension * z)

            L_V_min = bisect_root(lambda x: fd_deriv1_8th(V_match, np.array([x]))[0], br_lo, br_hi)
            L_e_min = bisect_root(lambda x: fd_deriv1_8th(e_match, np.array([x]))[0], br_lo, br_hi)

            # Evaluate P', R', r'' at OWN r'(L)=0 stationary point
            P1_at_r = fd_deriv1_8th(lambda x: eval_PRr(p, x, b)[0], np.array([L_r_star]))[0]
            R1_at_r = fd_deriv1_8th(lambda x: eval_PRr(p, x, b)[1], np.array([L_r_star]))[0]
            P2_at_r = fd_deriv2_8th(lambda x: eval_PRr(p, x, b)[0], np.array([L_r_star]))[0]
            R2_at_r = fd_deriv2_8th(lambda x: eval_PRr(p, x, b)[1], np.array([L_r_star]))[0]
            r2_at_r = fd_deriv2_8th(lambda x: eval_PRr(p, x, b)[2], np.array([L_r_star]))[0]
            r_val_star = float(eval_PRr(p, np.array([L_r_star]), b)[2][0])
            V2_at_Vmin = float(fd_deriv2_8th(V_match, np.array([L_V_min]))[0])
            e2_at_emin = float(fd_deriv2_8th(e_match, np.array([L_e_min]))[0])

            # Also locate P'(L) = 0 trough (quarter-wave anti-harmonic) near (m + 0.5)*lam/2 if inside [14, 178]
            L_q_nom = (0.5 * m + 0.25) * lam
            q_info = None
            if L_q_nom + 0.08 * lam < 178.0:
                L_P_trough = bisect_root(
                    lambda x: fd_deriv1_8th(lambda z: eval_PRr(p, z, b)[0], np.array([x]))[0],
                    L_q_nom - 0.08 * lam, L_q_nom + 0.08 * lam,
                )
                L_r_zero = bisect_root(
                    lambda x: eval_PRr(p, np.array([x]), b)[2][0],
                    L_q_nom - 0.08 * lam, L_q_nom + 0.08 * lam,
                )
                q_info = {
                    "nominal_over_lam": 0.5 * m + 0.25,
                    "P_trough_over_lam": L_P_trough / lam,
                    "P_trough_shift_lam": (L_P_trough - L_q_nom) / lam,
                    "r_zero_over_lam": L_r_zero / lam,
                    "r_zero_shift_lam": (L_r_zero - L_q_nom) / lam,
                }

            rows.append({
                "m": m,
                "nominal_over_lam": 0.5 * m,
                "c_min_parity": c_match,
                "at_nominal": {
                    "P": float(P0[0]), "ReR": float(R0[0]), "r": float(r0[0]),
                    "P1": float(P1), "ReR1": float(R1), "r1": float(r1),
                    "P2": float(P2), "ReR2": float(R2), "r2": float(r2),
                },
                "own_stationary": {
                    "L_r_star_over_lam": L_r_star / lam,
                    "shift_r_star_lam": (L_r_star - L_nom) / lam,
                    "r_at_r_star": r_val_star,
                    "P1_at_r_star": float(P1_at_r),
                    "ReR1_at_r_star": float(R1_at_r),
                    "P2_at_r_star": float(P2_at_r),
                    "ReR2_at_r_star": float(R2_at_r),
                    "r2_at_r_star": float(r2_at_r),
                    "L_P_peak_over_lam": L_P_peak / lam,
                    "shift_P_peak_lam": (L_P_peak - L_nom) / lam,
                    "L_V_min_over_lam": L_V_min / lam,
                    "shift_V_min_lam": (L_V_min - L_nom) / lam,
                    "V2_at_V_min": V2_at_Vmin,
                    "L_e003_min_over_lam": L_e_min / lam,
                    "shift_e003_min_lam": (L_e_min - L_nom) / lam,
                    "shift_e003_minus_V_min_lam": (L_e_min - L_V_min) / lam,
                    "e2_at_e003_min": e2_at_emin,
                },
                "quarter_wave": q_info,
            })
        out["models"][b] = rows
    return out


# ---------------------------------------------------------------------------
# Task 6: Shifts from discretization, table interpolation, np.gradient, dither
# ---------------------------------------------------------------------------
def audit_numerical_shifts(p: Params, deriv_audit: dict) -> dict:
    """Measure exact shift of stationary points of contrastive ln V (symmetric c_ta = +-0.7, c_al = 0)
    caused by:
      - spatial discretization (N=100, N=400 vs continuum analytic)
      - lookup-table interpolation + np.gradient (n_grid = 1000, 2000, 6000, 24000)
      - two-point finite-difference probe dither (0.05, 0.10, 0.20, 0.50)
    """
    lam = wavelength(p)
    ms = list(range(1, 10))

    def eval_net_lnV_sym(net: IsoNet, L_val: float, delta: float = 0.7, dither: float = 0.0) -> float:
        """Exact contrastive ln V signal from IsoNet.energy_and_grad under symmetric c_ta = +-delta, c_al = 0."""
        # Construct 2 examples: a=1, b=exp(i*phi) so S=2 and c=cos(phi)
        # c_al = 0 -> phi = pi/2; c_ta = +delta -> cos(phi) = +delta; c_ta = -delta -> cos(phi) = -delta
        L_arr = np.full((1, net.K), float(L_val))
        u_al = np.zeros((1, 2, net.n), complex)
        u_ta = np.zeros((1, 2, net.n), complex)
        # Set link 0 endpoints (0, 3) cleanly
        i0, j0 = int(net.links[0, 0]), int(net.links[0, 1])
        u_al[0, :, i0] = 1.0
        u_al[0, :, j0] = 1j  # c = 0
        u_ta[0, :, i0] = 1.0
        u_ta[0, 0, j0] = delta + 1j * np.sqrt(1.0 - delta ** 2)   # c = +delta
        u_ta[0, 1, j0] = -delta + 1j * np.sqrt(1.0 - delta ** 2)  # c = -delta
        _, d_al = net.energy_and_grad(u_al, L_arr, dither=dither)
        _, d_ta = net.energy_and_grad(u_ta, L_arr, dither=dither)
        return float(-(d_ta[0, :, 0] - d_al[0, :, 0]).mean())

    cont_exact = {row["m"]: row["own_stationary"]["L_r_star_over_lam"] * lam for row in deriv_audit["models"]["continuum"]}
    d100_exact = {row["m"]: row["own_stationary"]["L_r_star_over_lam"] * lam for row in deriv_audit["models"]["discrete_100"]}
    d400_exact = {row["m"]: row["own_stationary"]["L_r_star_over_lam"] * lam for row in deriv_audit["models"]["discrete_400"]}

    configs = [
        ("cont_grid_1000", ContinuumIsoNet(p=p, n_grid=1000), 0.0, cont_exact),
        ("cont_grid_2000", ContinuumIsoNet(p=p, n_grid=2000), 0.0, cont_exact),
        ("cont_grid_6000", ContinuumIsoNet(p=p, n_grid=6000), 0.0, cont_exact),
        ("cont_grid_24000", ContinuumIsoNet(p=p, n_grid=24000), 0.0, cont_exact),
        ("cont_grid_6000_dither_0.05", ContinuumIsoNet(p=p, n_grid=6000), 0.05, cont_exact),
        ("cont_grid_6000_dither_0.10", ContinuumIsoNet(p=p, n_grid=6000), 0.10, cont_exact),
        ("cont_grid_6000_dither_0.20", ContinuumIsoNet(p=p, n_grid=6000), 0.20, cont_exact),
        ("cont_grid_6000_dither_0.50", ContinuumIsoNet(p=p, n_grid=6000), 0.50, cont_exact),
        ("disc100_grid_6000", IsoNet(p=replace(p, units=100), n_grid=6000), 0.0, d100_exact),
        ("disc400_grid_6000", IsoNet(p=replace(p, units=400), n_grid=6000), 0.0, d400_exact),
    ]

    results = {}
    for label, net, dith, own_exact in configs:
        shifts_vs_own = []
        shifts_vs_cont = []
        shifts_vs_nom = []
        per_m = []
        for m in ms:
            L_ref = own_exact[m]
            br_lo, br_hi = L_ref - 0.03 * lam, L_ref + 0.03 * lam
            L_star = bisect_root(lambda x: eval_net_lnV_sym(net, x, dither=dith), br_lo, br_hi, tol=1e-11)
            s_own = (L_star - own_exact[m]) / lam
            s_cont = (L_star - cont_exact[m]) / lam
            s_nom = (L_star - 0.5 * m * lam) / lam
            shifts_vs_own.append(abs(s_own))
            shifts_vs_cont.append(abs(s_cont))
            shifts_vs_nom.append(abs(s_nom))
            per_m.append({
                "m": m,
                "L_star_over_lam": L_star / lam,
                "shift_vs_own_analytic_lam": s_own,
                "shift_vs_cont_analytic_lam": s_cont,
                "shift_vs_nominal_lam": s_nom,
            })
        results[label] = {
            "dL_grid": float(net.L_grid[1] - net.L_grid[0]),
            "dL_grid_over_lam": float((net.L_grid[1] - net.L_grid[0]) / lam),
            "dither": dith,
            "mean_abs_shift_vs_own_analytic_lam": float(np.mean(shifts_vs_own)),
            "max_abs_shift_vs_own_analytic_lam": float(np.max(shifts_vs_own)),
            "mean_abs_shift_vs_cont_analytic_lam": float(np.mean(shifts_vs_cont)),
            "max_abs_shift_vs_cont_analytic_lam": float(np.max(shifts_vs_cont)),
            "mean_abs_shift_vs_nominal_lam": float(np.mean(shifts_vs_nom)),
            "per_harmonic": per_m,
        }
    return results


# ---------------------------------------------------------------------------
# Task 4 & 5: Four regimes + explicit attractor/repeller/neutral inventory
# ---------------------------------------------------------------------------
def build_regimes() -> dict:
    """Define the 4 concrete regimes requested by CG (evaluated on L in [0.75*lam, 2.25*lam])."""
    return {
        # Regime A: Equal vs unequal amplitudes
        "A1_pure_amp_increase_c0": {
            "title": "A1. Unequal amplitudes (S_ta=1.5, S_al=1.0), fixed c=0",
            "patterns": [{"S_al": 1.0, "c_al": 0.0, "S_ta": 1.5, "c_ta": 0.0}],
        },
        "A2_pure_amp_decrease_c0": {
            "title": "A2. Unequal amplitudes (S_ta=0.7, S_al=1.0), fixed c=0",
            "patterns": [{"S_al": 1.0, "c_al": 0.0, "S_ta": 0.7, "c_ta": 0.0}],
        },
        "A3_equal_amp_shift_c": {
            "title": "A3. Equal amplitudes (S_ta=S_al=1.0), c: 0 -> +0.6",
            "patterns": [{"S_al": 1.0, "c_al": 0.0, "S_ta": 1.0, "c_ta": 0.6}],
        },
        "A4_unequal_amp_shift_c": {
            "title": "A4. Unequal amplitudes (S_ta=1.5, S_al=1.0), c: 0 -> +0.6",
            "patterns": [{"S_al": 1.0, "c_al": 0.0, "S_ta": 1.5, "c_ta": 0.6}],
        },
        # Regime B: Fixed correlations c = -1, 0, +1 (with S_ta=1.5, S_al=1.0 so contrast_V is nonzero too)
        "B1_fixed_c_minus1_eqS": {
            "title": "B1. Fixed c = -1 (equal S=1.0)",
            "patterns": [{"S_al": 1.0, "c_al": -1.0, "S_ta": 1.0, "c_ta": -1.0}],
        },
        "B2_fixed_c_zero_eqS": {
            "title": "B2. Fixed c = 0 (equal S=1.0)",
            "patterns": [{"S_al": 1.0, "c_al": 0.0, "S_ta": 1.0, "c_ta": 0.0}],
        },
        "B3_fixed_c_plus1_eqS": {
            "title": "B3. Fixed c = +1 (equal S=1.0)",
            "patterns": [{"S_al": 1.0, "c_al": 1.0, "S_ta": 1.0, "c_ta": 1.0}],
        },
        "B4_fixed_c_plus1_uneqS": {
            "title": "B4. Fixed c = +1 (unequal S_ta=1.5, S_al=1.0)",
            "patterns": [{"S_al": 1.0, "c_al": 1.0, "S_ta": 1.5, "c_ta": 1.0}],
        },
        "B5_fixed_c_minus1_uneqS": {
            "title": "B5. Fixed c = -1 (unequal S_ta=1.5, S_al=1.0)",
            "patterns": [{"S_al": 1.0, "c_al": -1.0, "S_ta": 1.5, "c_ta": -1.0}],
        },
        # Regime C: Symmetric correlation fluctuations
        "C1_sym_fluct_eqS": {
            "title": "C1. Symmetric fluctuations c_ta = +-0.7 around c_al=0 (equal S=1.0)",
            "patterns": [
                {"S_al": 1.0, "c_al": 0.0, "S_ta": 1.0, "c_ta": +0.7},
                {"S_al": 1.0, "c_al": 0.0, "S_ta": 1.0, "c_ta": -0.7},
            ],
        },
        "C2_sym_fluct_uneqS": {
            "title": "C2. Symmetric fluctuations c_ta = +-0.7 around c_al=0 (unequal S_ta=1.5, S_al=1.0)",
            "patterns": [
                {"S_al": 1.0, "c_al": 0.0, "S_ta": 1.5, "c_ta": +0.7},
                {"S_al": 1.0, "c_al": 0.0, "S_ta": 1.5, "c_ta": -0.7},
            ],
        },
        # Regime D: Multiple patterns with opposing correlations (XOR-like)
        "D1_opposing_2vs2_eqS": {
            "title": "D1. Opposing 4 patterns: 2x(0.3->0.9) + 2x(-0.3->-0.9), equal S",
            "patterns": [
                {"S_al": 1.0, "c_al": +0.3, "S_ta": 1.0, "c_ta": +0.9, "w": 2.0},
                {"S_al": 1.0, "c_al": -0.3, "S_ta": 1.0, "c_ta": -0.9, "w": 2.0},
            ],
        },
        "D2_opposing_2vs2_uneqS": {
            "title": "D2. Opposing 4 patterns: 2x(0.3->0.9) + 2x(-0.3->-0.9), S_ta=1.5, S_al=1.0",
            "patterns": [
                {"S_al": 1.0, "c_al": +0.3, "S_ta": 1.5, "c_ta": +0.9, "w": 2.0},
                {"S_al": 1.0, "c_al": -0.3, "S_ta": 1.5, "c_ta": -0.9, "w": 2.0},
            ],
        },
        "D3_opposing_3vs1_uneqS": {
            "title": "D3. Imbalanced 4 patterns: 3x(0.2->0.9) + 1x(-0.2->-0.9), S_ta=1.5, S_al=1.0",
            "patterns": [
                {"S_al": 1.0, "c_al": +0.2, "S_ta": 1.5, "c_ta": +0.9, "w": 3.0},
                {"S_al": 1.0, "c_al": -0.2, "S_ta": 1.5, "c_ta": -0.9, "w": 1.0},
            ],
        },
    }


def audit_regimes(p: Params) -> tuple[dict, np.ndarray, dict]:
    lam = wavelength(p)
    L_scan = np.linspace(0.76 * lam, 2.24 * lam, 1200)
    regimes = build_regimes()
    summary = {}
    curves = {}
    for key, spec in regimes.items():
        pats = spec["patterns"]
        res = rules_from_patterns(p, L_scan, pats, backend="continuum")
        curves[key] = res
        cls_by_rule = {}
        for rname, g_vals in res.items():
            g_fn = lambda x, _pats=pats, _rname=rname: rules_from_patterns(p, x, _pats, backend="continuum")[_rname]
            z = find_all_zeros_and_stability(L_scan, g_vals, g_fn=g_fn)
            cls_by_rule[rname] = {
                "all_neutral": z["all_neutral"],
                "attractors_over_lam": [round(pt["L"] / lam, 5) for pt in z["attractors"]],
                "repellers_over_lam": [round(pt["L"] / lam, 5) for pt in z["repellers"]],
                "neutral_over_lam": [round(pt["L"] / lam, 5) for pt in z["neutral_points"]],
                "max_abs_g": float(np.max(np.abs(g_vals))),
            }
        summary[key] = {"title": spec["title"], "rules": cls_by_rule}
    return summary, L_scan, curves


# ---------------------------------------------------------------------------
# Plotting (4 clean multi-panel figures with explicit attractor/repeller markers)
# ---------------------------------------------------------------------------
def _mark_harmonics(ax, w_lo=0.76, w_hi=2.24):
    for h in (1.0, 1.5, 2.0):
        if w_lo <= h <= w_hi:
            ax.axvline(h, color="#888888", ls="--", lw=0.8, alpha=0.65, zorder=0)
    for q in (0.75, 1.25, 1.75, 2.25):
        if w_lo <= q <= w_hi:
            ax.axvline(q, color="#cccccc", ls=":", lw=0.8, alpha=0.8, zorder=0)
    ax.axhline(0.0, color="#222222", lw=0.8, alpha=0.8, zorder=1)


def _plot_curve_with_markers(ax, w_scan, g_vals, cls_info, color, label, scale=1.0, lw=1.8, ls="-"):
    y = g_vals * scale
    if cls_info["all_neutral"]:
        ax.plot(w_scan, np.zeros_like(w_scan), color=color, lw=lw, ls="--", label=f"{label} (all neutral: g=0)")
        return
    ax.plot(w_scan, y, color=color, lw=lw, ls=ls, label=label)
    if cls_info["attractors_over_lam"]:
        ax.scatter(cls_info["attractors_over_lam"], [0.0] * len(cls_info["attractors_over_lam"]),
                   color=color, edgecolor="black", s=48, zorder=6, marker="o")
    if cls_info["repellers_over_lam"]:
        ax.scatter(cls_info["repellers_over_lam"], [0.0] * len(cls_info["repellers_over_lam"]),
                   facecolor="white", edgecolor=color, linewidth=1.6, s=48, zorder=6, marker="o")


def generate_figures(p: Params, deriv_audit: dict, shift_audit: dict,
                     regime_summary: dict, L_scan: np.ndarray, curves: dict, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    lam = wavelength(p)
    w_scan = L_scan / lam

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.2,
        "figure.dpi": 160,
    })

    # --- Figure 1: P, Re(R), r and 1st/2nd derivatives + discrete vs continuum shift ---
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.8))
    P_c, R_c, r_c, dP_c, dR_c, dr_c = exact_PR_and_derivs(p, L_scan, "continuum")
    r2_c = fd_deriv2_8th(lambda x: eval_PRr(p, x, "continuum")[2], L_scan)

    ax = axes[0, 0]
    _mark_harmonics(ax)
    ax.plot(w_scan, P_c, color="#1f77b4", lw=1.8, label=r"$P(L)$")
    ax.plot(w_scan, R_c, color="#d62728", lw=1.6, label=r"$\mathrm{Re}\,R(L)$")
    ax.set_ylim(-0.08, 0.08)
    ax.set_title(r"(a) Continuum $P(L)$ and $\mathrm{Re}\,R(L)$")
    ax.set_xlabel(r"$L / \lambda$")
    ax.set_ylabel("Elastic energy coefficient")
    ax.legend(loc="upper right")

    ax = axes[0, 1]
    _mark_harmonics(ax)
    ax.plot(w_scan, r_c, color="#2ca02c", lw=1.8, label=r"$r(L) = \mathrm{Re}\,R / P$")
    ax.plot(w_scan, dr_c * 6.0, color="#9467bd", lw=1.4, ls="-.", label=r"$6\,r'(L)$")
    ax.set_ylim(-1.25, 1.25)
    ax.set_title(r"(b) Normalized ratio $r(L)$ and $r'(L)$")
    ax.set_xlabel(r"$L / \lambda$")
    ax.set_ylabel("Value")
    ax.legend(loc="upper right")

    ax = axes[1, 0]
    _mark_harmonics(ax)
    ax.plot(w_scan, dP_c, color="#1f77b4", lw=1.6, label=r"$P'(L)$ (continuum)")
    ax.plot(w_scan, dR_c, color="#d62728", lw=1.4, ls="--", label=r"$\mathrm{Re}\,R'(L)$ (continuum)")
    ax.set_ylim(-0.05, 0.05)
    ax.set_title(r"(c) First derivatives $P'(L)$ and $\mathrm{Re}\,R'(L)$")
    ax.set_xlabel(r"$L / \lambda$")
    ax.set_ylabel("Derivative")
    ax.legend(loc="upper right")

    ax = axes[1, 1]
    ms = [row["m"] * 0.5 for row in deriv_audit["models"]["continuum"]]
    for b, col, mk, lbl in [
        ("continuum", "#2ca02c", "o", "Continuum (exact $r'=0$)"),
        ("discrete_400", "#1f77b4", "s", "Discrete $N=400$ ($r'=0$)"),
        ("discrete_100", "#d62728", "^", "Discrete $N=100$ ($r'=0$)"),
    ]:
        sh = [row["own_stationary"]["shift_r_star_lam"] * 1e3 for row in deriv_audit["models"][b]]
        ax.plot(ms, sh, color=col, marker=mk, lw=1.7, ms=5.5, label=lbl)
    sh_e = [row["own_stationary"]["shift_e003_min_lam"] * 1e3 for row in deriv_audit["models"]["continuum"]]
    ax.plot(ms, sh_e, color="#ff7f0e", marker="D", ls="--", lw=1.4, ms=4.5, label="Continuum 003 $e=V/(TL)$ min")
    ax.axhline(0.0, color="#222222", lw=0.8)
    ax.set_title(r"(d) Stationary-point shift from nominal $m\lambda/2$")
    ax.set_xlabel(r"Nominal harmonic $m/2$ (in $\lambda$)")
    ax.set_ylabel(r"$(L^* - m\lambda/2)/\lambda \; (\times 10^{-3})$")
    ax.legend(loc="center right")

    fig.suptitle("G4 Fig. 1 — Continuum vs. Discrete Energy Terms, Derivatives, and Stationary-Point Shifts", fontsize=11.5)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_dir / "fig1_derivatives_continuum_vs_discrete.png")
    plt.close(fig)

    # --- Figure 2: Regimes A (amplitudes) & B (fixed correlations c = -1, 0, +1) ---
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.2))
    panels_f2 = [
        (axes[0, 0], "A1_pure_amp_increase_c0", "(a) Unequal amplitudes ($S_{\\mathrm{ta}}=1.5, S_{\\mathrm{al}}=1.0$), $c=0$", (-0.06, 0.06)),
        (axes[0, 1], "A4_unequal_amp_shift_c", "(b) Unequal amplitudes ($S_{\\mathrm{ta}}=1.5, S_{\\mathrm{al}}=1.0$), $c: 0 \\to +0.6$", (-0.18, 0.18)),
        (axes[1, 0], "B3_fixed_c_plus1_eqS", "(c) Fixed $c=+1$ (in-phase), equal $S=1.0$ (single-state relax vs contrast)", (-0.06, 0.06)),
        (axes[1, 1], "B5_fixed_c_minus1_uneqS", "(d) Fixed $c=-1$ (anti-phase), unequal $S_{\\mathrm{ta}}=1.5, S_{\\mathrm{al}}=1.0$", (-0.06, 0.06)),
    ]
    for ax, key, title, ylim in panels_f2:
        _mark_harmonics(ax)
        c_dict = curves[key]
        s_dict = regime_summary[key]["rules"]
        # Scale relax_003 (which divides by T*L ~ 30.65*55 ~ 1686) by 1000 so all rules are readable on the same axis
        _plot_curve_with_markers(ax, w_scan, c_dict["relax_003_density"], s_dict["relax_003_density"],
                                 "#ff7f0e", r"003 relax $-\partial_L(V/TL)\times 10^3$", scale=1000.0, lw=1.6, ls="-.")
        _plot_curve_with_markers(ax, w_scan, c_dict["relax_V"], s_dict["relax_V"],
                                 "#8c564b", r"Single-state $-\partial_L V$", scale=1.0, lw=1.3, ls=":")
        _plot_curve_with_markers(ax, w_scan, c_dict["contrast_V"], s_dict["contrast_V"],
                                 "#d62728", r"Contrastive $V$", scale=1.0, lw=1.7)
        _plot_curve_with_markers(ax, w_scan, c_dict["contrast_lnV"], s_dict["contrast_lnV"],
                                 "#1f77b4", r"Contrastive $\ln V$", scale=0.25, lw=2.0)
        ax.set_ylim(*ylim)
        ax.set_title(title)
        ax.set_xlabel(r"$L / \lambda$   (filled $\bullet$ = attractor, hollow $\circ$ = repeller)")
        ax.set_ylabel("Scaled update signal $g(L)$")
        ax.legend(loc="upper right", fontsize=7.6)

    fig.suptitle("G4 Fig. 2 — Three Rules Under Amplitude Mismatch (Regime A) and Fixed Correlations (Regime B)\n"
                 "(Contrastive $\\ln V$ scaled $\\times 0.25$ and 003 relax scaled $\\times 10^3$ for shared-axis readability; zeros & signs exact)",
                 fontsize=10.5)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(out_dir / "fig2_three_rules_amplitudes_and_fixed_c.png")
    plt.close(fig)

    # --- Figure 3: Regimes C (symmetric fluctuations) & D (opposing multi-pattern mixtures) ---
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.2))
    panels_f3 = [
        (axes[0, 0], "C1_sym_fluct_eqS", "(a) Symmetric fluctuations $c_{\\mathrm{ta}}=\\pm 0.7$, equal $S=1.0$", (-0.08, 0.08)),
        (axes[0, 1], "C2_sym_fluct_uneqS", "(b) Symmetric fluctuations $c_{\\mathrm{ta}}=\\pm 0.7$, unequal $S_{\\mathrm{ta}}=1.5$", (-0.08, 0.08)),
        (axes[1, 0], "D2_opposing_2vs2_uneqS", "(c) Balanced opposing 2 vs. 2 patterns, unequal $S_{\\mathrm{ta}}=1.5$", (-0.25, 0.25)),
        (axes[1, 1], "D3_opposing_3vs1_uneqS", "(d) Imbalanced opposing 3 vs. 1 patterns, unequal $S_{\\mathrm{ta}}=1.5$", (-0.25, 0.25)),
    ]
    for ax, key, title, ylim in panels_f3:
        _mark_harmonics(ax)
        c_dict = curves[key]
        s_dict = regime_summary[key]["rules"]
        _plot_curve_with_markers(ax, w_scan, c_dict["relax_003_density"], s_dict["relax_003_density"],
                                 "#ff7f0e", r"003 relax $-\partial_L(V/TL)\times 10^3$", scale=1000.0, lw=1.6, ls="-.")
        _plot_curve_with_markers(ax, w_scan, c_dict["contrast_V"], s_dict["contrast_V"],
                                 "#d62728", r"Contrastive $V$", scale=1.0, lw=1.7)
        _plot_curve_with_markers(ax, w_scan, c_dict["contrast_lnV"], s_dict["contrast_lnV"],
                                 "#1f77b4", r"Contrastive $\ln V$ ($\times 0.25$)", scale=0.25, lw=2.1)
        ax.set_ylim(*ylim)
        ax.set_title(title)
        ax.set_xlabel(r"$L / \lambda$   (filled $\bullet$ = attractor, hollow $\circ$ = repeller)")
        ax.set_ylabel("Scaled update signal $g(L)$")
        ax.legend(loc="upper right", fontsize=7.8)

    fig.suptitle("G4 Fig. 3 — Three Rules Under Symmetric Fluctuations (Regime C) and Opposing Patterns (Regime D)\n"
                 "(Only contrastive $\\ln V$ converts half-waves $1.0\\lambda, 1.5\\lambda, 2.0\\lambda$ into attractors; 003 relax & $V$ trap at quarter-waves)",
                 fontsize=10.5)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(out_dir / "fig3_three_rules_fluctuations_and_multipattern.png")
    plt.close(fig)

    # --- Figure 4: Numerical shift breakdown (grid interpolation, dither, discretization) ---
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

    ax = axes[0]
    grid_keys = ["cont_grid_1000", "cont_grid_2000", "cont_grid_6000", "cont_grid_24000"]
    grid_ns = [1000, 2000, 6000, 24000]
    mean_sh = [shift_audit[k]["mean_abs_shift_vs_own_analytic_lam"] for k in grid_keys]
    max_sh = [shift_audit[k]["max_abs_shift_vs_own_analytic_lam"] for k in grid_keys]
    ax.loglog(grid_ns, mean_sh, "o-", color="#1f77b4", lw=1.8, label="Mean $|\\Delta L^*|/\\lambda$ vs. exact continuum")
    ax.loglog(grid_ns, max_sh, "s--", color="#d62728", lw=1.5, label="Max $|\\Delta L^*|/\\lambda$ across $m=1..9$")
    ax.set_title("(a) Lookup-table + np.gradient shift vs. grid size")
    ax.set_xlabel("Grid points $n_{\\mathrm{grid}}$ on $[12, 180]$")
    ax.set_ylabel(r"$|L^*_{\mathrm{num}} - L^*_{\mathrm{analytic}}| / \lambda$")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    ax = axes[1]
    labels = [
        "Grid 6000\n(analytic dlnV)",
        "Dither\n0.05",
        "Dither\n0.10",
        "Dither\n0.20",
        "Dither\n0.50",
        "Discrete\nN=400",
        "Discrete\nN=100",
    ]
    keys = [
        "cont_grid_6000",
        "cont_grid_6000_dither_0.05",
        "cont_grid_6000_dither_0.10",
        "cont_grid_6000_dither_0.20",
        "cont_grid_6000_dither_0.50",
        "disc400_grid_6000",
        "disc100_grid_6000",
    ]
    vals = [shift_audit[k]["mean_abs_shift_vs_cont_analytic_lam"] for k in keys]
    colors = ["#2ca02c", "#1f77b4", "#1f77b4", "#1f77b4", "#1f77b4", "#ff7f0e", "#d62728"]
    bars = ax.bar(range(len(labels)), vals, color=colors, edgecolor="black", linewidth=0.6)
    ax.set_yscale("log")
    ax.set_ylim(bottom=min(vals) * 0.4, top=max(vals) * 3.5)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel(r"Mean $|L^* - L^*_{\mathrm{cont,exact}}| / \lambda$ ($m=1..9$)")
    ax.set_title("(b) Magnitude of numerical shifts relative to exact continuum")
    ax.grid(True, axis="y", which="both", alpha=0.3)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2.0, v * 1.25, f"{v:.1e}", ha="center", va="bottom", fontsize=7.5)

    fig.suptitle("G4 Fig. 4 — Stationary-Point Shifts: Table Interpolation, Two-Point Dither, and Spatial Discretization", fontsize=11.0)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "fig4_numerical_shifts_breakdown.png")
    plt.close(fig)


def main():
    t0 = time.perf_counter()
    p = Params(omega=3.0, thickness=0.020, motor=0.5)
    lam = wavelength(p)
    print(f"=== TASK G4: NUMERICAL AUDIT OF THREE RULES & DERIVATIVES (omega={p.omega}, lam={lam:.6f}) ===", flush=True)

    deriv_audit = audit_derivatives_and_models(p)
    shift_audit = audit_numerical_shifts(p, deriv_audit)
    regime_summary, L_scan, curves = audit_regimes(p)

    fig_dir = Path("experiments/g4_figures")
    generate_figures(p, deriv_audit, shift_audit, regime_summary, L_scan, curves, fig_dir)

    payload = {
        "protocol": {
            "omega": p.omega,
            "wavelength_nominal": lam,
            "tension": p.tension,
            "density": p.density,
            "air": p.air,
            "inner": p.inner,
            "amplitude": p.amplitude,
            "thickness": p.thickness,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
            "platform": platform.platform(),
        },
        "derivatives_and_models": deriv_audit,
        "numerical_shifts": shift_audit,
        "regimes_attractors_repellers": regime_summary,
        "wall_s": round(time.perf_counter() - t0, 2),
    }

    out_json = Path("experiments/g4_three_rules_data.json")
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    # Compact console summary
    print(f"\n[FD Check] r' max diff (h=1e-3 vs 5e-4) = {deriv_audit['fd_convergence_check']['max_abs_diff_r1_h1e3_vs_5e4']:.2e}; "
          f"r'' max diff = {deriv_audit['fd_convergence_check']['max_abs_diff_r2_h2e3_vs_1e3']:.2e}")

    print("\n=== CONTINUUM DERIVATIVES AT NOMINAL m*lam/2 vs OWN r'=0 ===")
    for row in deriv_audit["models"]["continuum"][:6]:
        an, os_ = row["at_nominal"], row["own_stationary"]
        print(
            f"m={row['m']} ({row['nominal_over_lam']:.1f}λ): "
            f"at nom: P'={an['P1']:+.3e}, R'={an['ReR1']:+.3e}, r'={an['r1']:+.3e} | "
            f"own r'=0: shift={os_['shift_r_star_lam']:+.6f}λ (P'={os_['P1_at_r_star']:+.3e}, R'={os_['ReR1_at_r_star']:+.3e}) | "
            f"V_min shift={os_['shift_V_min_lam']:+.6f}λ | 003 e_min shift={os_['shift_e003_min_lam']:+.6f}λ"
        )

    print("\n=== MODEL COMPARISON (m = 2, 4, 6, 8 -> 1λ, 2λ, 3λ, 4λ) ===")
    for m_idx in (1, 3, 5, 7):
        parts = []
        for b in ("continuum", "discrete_400", "discrete_100"):
            row = deriv_audit["models"][b][m_idx]
            os_ = row["own_stationary"]
            parts.append(f"{b}: shift_r={os_['shift_r_star_lam']:+.6f}λ r''={os_['r2_at_r_star']:+.4f}")
        print(f"  {0.5*(m_idx+1):.1f}λ | " + " | ".join(parts))

    print("\n=== NUMERICAL SHIFT BREAKDOWN (MEAN ABS SHIFT OVER m=1..9) ===")
    for k, v in shift_audit.items():
        print(f"  {k:28s}: vs_own={v['mean_abs_shift_vs_own_analytic_lam']:.2e}λ (max={v['max_abs_shift_vs_own_analytic_lam']:.2e}λ) | vs_cont={v['mean_abs_shift_vs_cont_analytic_lam']:.2e}λ")

    print("\n=== REGIMES: ATTRACTORS (A) / REPELLERS (R) IN [0.76λ, 2.24λ] ===")
    for key, val in regime_summary.items():
        print(f"\n  [{key}] {val['title']}")
        for rname, ri in val["rules"].items():
            if ri["all_neutral"]:
                print(f"    {rname:18s}: ALL NEUTRAL (g == 0)")
            else:
                print(f"    {rname:18s}: A={ri['attractors_over_lam']} | R={ri['repellers_over_lam']}")

    print(f"\nSaved {out_json.resolve()} and 4 figures in {fig_dir.resolve()} in {payload['wall_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
