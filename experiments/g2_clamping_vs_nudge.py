"""Task G2 & G2b — Direct Output Clamping vs. Nudge (beta) in Both Discrete (N=100) and Continuum String Models.

Run from repository root:
    python -m experiments.g2_clamping_vs_nudge

Scientific question:
    Does harmonic length selection persist when modifying both the strength (beta = 0.5, 2.0, 5.0)
    and the form (hard output clamping u_out = +-1) of teacher intervention, independently of
    spatial string discretization (discrete N=100 vs. exact continuum PDE)?

Strict protocol (no original modules in isonet/, manuscript/, or main modified):
  - 24 paired networks, seed = 42, L0 ~ Uniform(36, 74), 500 training steps.
  - Identical RNG stream (same L0, same mistune=0.05 perturbations, same initial phases u0 per step)
    across both models and all 4 conditions.
  - Fixed thickness (0.020), equal-duration counterfactual contrast (base=140 s tol=1e-4;
    alone & taught branches = 55.0 s, 306 steps, tol=0.0, dt=0.18), 35 deg angular gate.
  - Hard clamping implemented as an exact fixed boundary condition u_out = +-1 + 0j with du_out = 0
    during the supervised branch wherever the teacher is active (NOT a large beta).
  - Strict evaluation: 16 random starts x 4 XOR patterns (64 trials/network, seed=99, 240 s, 45 deg).
  - Measures both nominal (lossless m*lam/2) and exact model-specific lossy harmonics (zeros of r'(L)),
    fraction within 0.01*lam and 0.05*lam, teacher intervention rate, exact two-sided McNemar tests,
    and bit-for-bit equality of free and supervised branches whenever the teacher is inactive.
"""
from __future__ import annotations

import csv
import json
import math
import platform
import time
from pathlib import Path

import numpy as np

from isonet.network import EXAMPLES, N_FORCED, TASKS, IsoNet, right
from isonet.params import Params
from isonet.theory import elastic_energy_terms, response, wavelength
from isonet.train import init_lengths, score

HERE = Path(__file__).resolve().parent

CONDITIONS = [
    ("beta_0.5", "nudge", 0.5, "Weak nudge (beta = 0.5)"),
    ("beta_2.0", "nudge", 2.0, "Reference nudge (beta = 2.0)"),
    ("beta_5.0", "nudge", 5.0, "Strong nudge (beta = 5.0)"),
    ("clamp",    "clamp", None, "Direct clamping (u_out = +-1)"),
]

SEED = 42
B = 24
STEPS = 500
ETA = 1.5
MISTUNE = 0.05
GATE_DEG = 35.0
BASE_SECONDS = 140.0
BRANCH_SECONDS = 55.0
DT = 0.18
SETTLE_TOL = 1e-4
EVAL_STARTS = 16
EVAL_DEG = 45.0
EVAL_SEED = 99


# ---------------------------------------------------------------------------
# Validated Continuum String Model (verbatim from origin/experiment/continuous-string-comparison)
# ---------------------------------------------------------------------------
def wave_number(p: Params):
    C = p.tension + 1j * p.omega * p.density * p.inner
    q = np.sqrt(p.density * (p.omega ** 2 - 1j * p.omega * p.air) / C)
    return q, C


def continuum_response(p: Params, length):
    L = np.atleast_1d(np.asarray(length, float))
    q, C = wave_number(p)
    z = q * L
    return -C * q / np.tan(z), C * q / np.sin(z)


def sinhc(x):
    return np.divide(np.sinh(x), x, out=np.ones_like(x), where=x != 0)


def continuum_energy_terms(p: Params, length):
    L = np.atleast_1d(np.asarray(length, float))
    q, _ = wave_number(p)
    a, b = q.real * L, q.imag * L
    I = L / 2 * (sinhc(2 * b) + np.sinc(2 * a / np.pi))
    J = L / 2 * (np.cos(a) * sinhc(b) + np.cosh(b) * np.sinc(a / np.pi))
    C = p.tension * p.amplitude ** 2 / 4 * abs(q / np.sin(q * L)) ** 2
    return C * I, -C * J


class ContinuumIsoNet(IsoNet):
    """Exact continuum string backend. Only lookup table construction differs from IsoNet."""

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
        self.self_grid, self.cross_grid = s * self.p.thickness, x * self.p.thickness
        P, R = continuum_energy_terms(self.p, self.L_grid)
        self.P_grid, self.R_grid = P, R.astype(complex)
        self.dP_grid = np.gradient(P, self.L_grid)
        self.dR_grid = np.gradient(R.real, self.L_grid) + 1j * np.gradient(R.imag, self.L_grid)


def verify_continuum_quadrature(p: Params) -> dict:
    """Verify closed-form continuum P, R against 128-point Gauss-Legendre quadrature."""
    L = np.linspace(12.0, 180.0, 6000)[::61]
    Pc, Rc = continuum_energy_terms(p, L)
    z, w = np.polynomial.legendre.leggauss(128)
    l = L[:, None]
    x = l * (z + 1.0) / 2.0
    q, _ = wave_number(p)
    A = -q * np.cos(q * (l - x)) / np.sin(q * l)
    B = q * np.cos(q * x) / np.sin(q * l)
    Pq = p.tension * p.amplitude ** 2 / 4.0 * np.sum(np.abs(A) ** 2 * w * l / 2.0, axis=1)
    Rq = p.tension * p.amplitude ** 2 / 4.0 * np.sum(A * B.conj() * w * l / 2.0, axis=1)
    err_P = float(np.max(np.abs(Pc - Pq) / np.maximum(np.abs(Pq), 1e-15)))
    err_R = float(np.max(np.abs(Rc - Rq.real) / np.maximum(np.abs(Pq), 1e-15)))
    err_ImR = float(np.max(np.abs(Rq.imag) / np.maximum(np.abs(Pq), 1e-15)))
    assert err_P < 1e-10 and err_R < 1e-10 and err_ImR < 1e-10
    return {"max_rel_err_P": err_P, "max_rel_err_R": err_R, "max_rel_ImR": err_ImR}


# ---------------------------------------------------------------------------
# Exact Model-Specific Lossy Harmonics (zeros of r'(L) where r = Re(R)/P)
# ---------------------------------------------------------------------------
def _bisect(fn, a: float, b: float, tol: float = 1e-12, max_iter: int = 100) -> float:
    fa, fb = fn(a), fn(b)
    assert fa * fb <= 0.0, f"Root not bracketed: f({a})={fa}, f({b})={fb}"
    for _ in range(max_iter):
        mid = 0.5 * (a + b)
        if b - a < tol:
            return mid
        fm = fn(mid)
        if fa * fm <= 0.0:
            b, fb = mid, fm
        else:
            a, fa = mid, fm
    return 0.5 * (a + b)


def compute_lossy_harmonics(p: Params, model_name: str, m_max: int = 11) -> np.ndarray:
    """Compute exact lossy harmonic positions (zeros of r'(L) = d/dL [Re(R)/P]) for m=1..m_max.
    - Continuum: analytical exact L_m = m * pi / Re(q) (verified against numerical r'(L)=0).
    - Discrete (N=100): high-precision root finding of numerical r_d'(L) = 0 around each m * lam_eff / 2.
    """
    q, _ = wave_number(p)
    kr = float(abs(q.real))
    lam_eff = 2.0 * math.pi / kr

    def r_fn(L_val: float) -> float:
        if model_name == "continuous":
            P, R = continuum_energy_terms(p, L_val)
            return float(R[0] / P[0])
        P, R = elastic_energy_terms(p, L_val)
        return float(R[0].real / P[0])

    def dr_fn(L_val: float, h: float = 1e-5) -> float:
        return (r_fn(L_val + h) - r_fn(L_val - h)) / (2.0 * h)

    roots = []
    for m in range(1, m_max + 1):
        c0 = m * lam_eff / 2.0
        if model_name == "continuous":
            assert abs(dr_fn(c0)) < 1e-9, f"Continuum r'({c0})={dr_fn(c0)}"
            roots.append(c0)
        else:
            # Scan a fine bracket around c0 to capture the discrete -pi^2 m^3 / (48 N^2) shift
            grid = np.linspace(max(1.0, c0 - 0.15 * lam_eff), c0 + 0.08 * lam_eff, 801)
            vals = np.array([dr_fn(float(x)) for x in grid])
            idx = np.where(vals[:-1] * vals[1:] <= 0.0)[0]
            assert len(idx) >= 1, f"No discrete r' zero near m={m}"
            # Pick the crossing closest to c0
            best_i = idx[int(np.argmin(np.abs(grid[idx] - c0)))]
            roots.append(_bisect(dr_fn, float(grid[best_i]), float(grid[best_i + 1])))
    return np.array(roots, float)


# ---------------------------------------------------------------------------
# Hard Clamping Integrator (exact fixed boundary condition on active entries)
# ---------------------------------------------------------------------------
def settle_clamped(
    net: IsoNet,
    M: np.ndarray,
    u: np.ndarray,
    seconds: float,
    answer: np.ndarray,
    active_mask: np.ndarray,
    dt: float = DT,
) -> np.ndarray:
    """Integrate envelope equations with fixed boundary condition u[..., -1] = +-1 + 0j
    wherever active_mask is True. Where active_mask is False, executes the exact same
    floating-point operations as net.settle(M, u, seconds, tol=0.0)."""
    p = net.p
    u = np.array(u, complex, copy=True)
    target = np.broadcast_to(np.asarray(answer, complex), u[..., -1].shape)
    u[..., -1] = np.where(active_mask, target, u[..., -1])
    steps = int(round(seconds / dt))
    for _ in range(steps):
        r = abs(u) ** 2
        d = u @ M + (p.motor * (1.0 - r) - p.friction) * u
        d[..., :N_FORCED] = 0.0
        d[..., -1] = np.where(active_mask, 0.0, d[..., -1])
        u = u + 0.5 * dt * d
    return u


# ---------------------------------------------------------------------------
# Metrics & Exact McNemar Test
# ---------------------------------------------------------------------------
def harmonic_metrics(L: np.ndarray, lam: float, lossy_roots: np.ndarray,
                     L_lo: float = 14.0, L_hi: float = 178.0) -> dict:
    L_arr = np.asarray(L, float)
    # 1) Distance to nominal lossless harmonics m * lam / 2
    w = L_arr / lam
    d_nom = np.abs(w - np.round(2.0 * w) / 2.0)
    # 2) Distance to exact model-specific lossy harmonics (zeros of r'(L)), expressed in units of nominal lam
    d_lossy = np.min(np.abs(L_arr[..., None] - lossy_roots), axis=-1) / lam
    at_bounds = (L_arr <= L_lo + 0.5) | (L_arr >= L_hi - 0.5)
    by_m_nom = {f"{0.5 * m:.1f}lam": float((np.abs(w - 0.5 * m) < 0.08).mean()) for m in range(1, 10)}
    return {
        "dist_nominal_mean_lam": float(d_nom.mean()),
        "dist_nominal_median_lam": float(np.median(d_nom)),
        "dist_lossy_mean_lam": float(d_lossy.mean()),
        "dist_lossy_median_lam": float(np.median(d_lossy)),
        "within_001_nominal_frac": float((d_nom < 0.01).mean()),
        "within_001_lossy_frac": float((d_lossy < 0.01).mean()),
        "within_005_nominal_frac": float((d_nom < 0.05).mean()),
        "within_005_lossy_frac": float((d_lossy < 0.05).mean()),
        "at_bounds_frac": float(at_bounds.mean()),
        "by_harmonic_008": by_m_nom,
    }


def exact_mcnemar(a_ok: list[bool], b_ok: list[bool]) -> dict:
    """Exact two-sided McNemar test on paired binary outcomes (using exact binomial sum)."""
    assert len(a_ok) == len(b_ok)
    both_ok = [i for i, (a, b) in enumerate(zip(a_ok, b_ok)) if a and b]
    a_only = [i for i, (a, b) in enumerate(zip(a_ok, b_ok)) if a and not b]
    b_only = [i for i, (a, b) in enumerate(zip(a_ok, b_ok)) if not a and b]
    both_fail = [i for i, (a, b) in enumerate(zip(a_ok, b_ok)) if not a and not b]
    n_disc = len(a_only) + len(b_only)
    if n_disc == 0:
        pval = 1.0
    else:
        k = min(len(a_only), len(b_only))
        tail = sum(math.comb(n_disc, j) for j in range(0, k + 1)) * (0.5 ** n_disc)
        pval = min(1.0, 2.0 * tail)
    return {
        "n_paired": len(a_ok),
        "both_ok": len(both_ok),
        "a_only_count": len(a_only),
        "b_only_count": len(b_only),
        "both_fail": len(both_fail),
        "a_only_nets": a_only,
        "b_only_nets": b_only,
        "exact_two_sided_p": float(pval),
    }


def run_one_condition(
    model_name: str,
    net: IsoNet,
    lossy_roots: np.ndarray,
    L0: np.ndarray,
    post_L0_state: dict,
    cond_id: str,
    mode: str,
    beta: float | None,
    label: str,
) -> dict:
    t0 = time.perf_counter()
    rng = np.random.default_rng()
    rng.bit_generator.state = post_L0_state

    t_xor = TASKS["XOR"]
    L = np.array(L0, float, copy=True)
    L_lo, L_hi = net.L_min + 2.0, net.L_max - 2.0

    train_acc_curve = np.zeros(STEPS)
    teach_rate_curve = np.zeros(STEPS)
    per_net_interventions = np.zeros(B, dtype=int)
    total_ex_per_net = STEPS * len(EXAMPLES)

    max_u_diff_off = 0.0
    max_dlnV_diff_off = 0.0
    n_off_checked = 0
    max_clamp_err_on = 0.0
    n_nonfinite = 0

    for it in range(STEPS):
        mist = MISTUNE * rng.normal(size=(B, net.n)) if MISTUNE else None
        M = net.matrix(L, mist)
        u0 = net.start(B, rng, EXAMPLES)
        base = net.settle(M, u0, BASE_SECONDS, dt=DT, tol=SETTLE_TOL)

        ok = right(base[..., -1], t_xor, degrees=GATE_DEG)
        active = ~ok
        train_acc_curve[it] = float(right(base[..., -1], t_xor, degrees=EVAL_DEG).mean())
        teach_rate_curve[it] = float(active.mean())
        per_net_interventions += active.sum(axis=1)

        alone = net.settle(M, base, BRANCH_SECONDS, dt=DT, tol=0.0)
        if mode == "nudge":
            pv = np.where(ok, 0.0, float(beta))
            taught = net.settle(M, base, BRANCH_SECONDS, t_xor, pv, dt=DT, tol=0.0)
        elif mode == "clamp":
            taught = settle_clamped(net, M, base, BRANCH_SECONDS, t_xor, active, dt=DT)
            if np.any(active):
                tgt = np.broadcast_to(t_xor.astype(complex), taught[..., -1].shape)
                max_clamp_err_on = max(max_clamp_err_on, float(np.max(np.abs(taught[..., -1][active] - tgt[active]))))
        else:
            raise ValueError(mode)

        if not (np.all(np.isfinite(alone)) and np.all(np.isfinite(taught))):
            n_nonfinite += 1

        _, dlnV_al = net.energy_and_grad(alone, L)
        _, dlnV_ta = net.energy_and_grad(taught, L)

        if np.any(ok):
            n_off_checked += int(ok.sum())
            max_u_diff_off = max(max_u_diff_off, float(np.max(np.abs(taught[ok] - alone[ok]))))
            max_dlnV_diff_off = max(max_dlnV_diff_off, float(np.max(np.abs(dlnV_ta[ok] - dlnV_al[ok]))))

        g = -(dlnV_ta - dlnV_al).mean(1)
        L = np.clip(L + ETA * np.tanh(g * 10.0), L_lo, L_hi)

    train_s = time.perf_counter() - t0

    # Strict final evaluation (exact same RNG as isonet.train.score(seed=99))
    t_ev = time.perf_counter()
    sc = score(net, "XOR", L, starts=EVAL_STARTS, degrees=EVAL_DEG, seed=EVAL_SEED)
    rng_eval = np.random.default_rng(EVAL_SEED)
    M_eval = net.matrix(L)
    hits_all = np.stack([
        right(net.settle(M_eval, net.start(B, rng_eval, EXAMPLES), 240.0, dt=DT, tol=0.0)[..., -1], t_xor, EVAL_DEG)
        for _ in range(EVAL_STARTS)
    ], axis=0)
    assert np.allclose(sc, hits_all.mean(axis=(0, 2)))
    per_case_acc = hits_all.mean(axis=0)
    eval_s = time.perf_counter() - t_ev

    hm_all = harmonic_metrics(L, net.lam, lossy_roots, L_lo, L_hi)
    solved_mask = sc == 1.0
    n_perfect = int(solved_mask.sum())
    hm_solved = harmonic_metrics(L[solved_mask], net.lam, lossy_roots, L_lo, L_hi) if np.any(solved_mask) else None
    hm_failed = harmonic_metrics(L[~solved_mask], net.lam, lossy_roots, L_lo, L_hi) if np.any(~solved_mask) else None

    per_net = []
    for b in range(B):
        hm_b = harmonic_metrics(L[b], net.lam, lossy_roots, L_lo, L_hi)
        per_net.append({
            "model": model_name,
            "condition": cond_id,
            "net_idx": b,
            "perfect_xor": bool(solved_mask[b]),
            "accuracy": round(float(sc[b]), 6),
            "acc_11": round(float(per_case_acc[b, 0]), 4),
            "acc_1m1": round(float(per_case_acc[b, 1]), 4),
            "acc_m11": round(float(per_case_acc[b, 2]), 4),
            "acc_m1m1": round(float(per_case_acc[b, 3]), 4),
            "dist_nominal_lam": round(hm_b["dist_nominal_mean_lam"], 6),
            "dist_lossy_lam": round(hm_b["dist_lossy_mean_lam"], 6),
            "within_001_nominal_frac": round(hm_b["within_001_nominal_frac"], 6),
            "within_001_lossy_frac": round(hm_b["within_001_lossy_frac"], 6),
            "within_005_nominal_frac": round(hm_b["within_005_nominal_frac"], 6),
            "at_bounds_frac": round(hm_b["at_bounds_frac"], 6),
            "teach_rate": round(float(per_net_interventions[b] / total_ex_per_net), 6),
            "L_mean": round(float(L[b].mean()), 3),
        })

    print(
        f"[{model_name:10s} | {cond_id:8s}] perfect={n_perfect:2d}/{B} ({n_perfect/B*100:5.1f}%) | "
        f"acc={sc.mean():.4f}±{sc.std():.4f} | d_nom={hm_all['dist_nominal_mean_lam']:.5f}λ "
        f"d_lossy={hm_all['dist_lossy_mean_lam']:.5f}λ | "
        f"<0.01λ(nom/own)={hm_all['within_001_nominal_frac']*100:5.2f}%/{hm_all['within_001_lossy_frac']*100:5.2f}% | "
        f"teach={teach_rate_curve.mean()*100:5.1f}% (last100={teach_rate_curve[-100:].mean()*100:5.1f}%) | "
        f"off_diff(u={max_u_diff_off:.1e}, g={max_dlnV_diff_off:.1e}) | {train_s:.1f}s",
        flush=True,
    )

    return {
        "model": model_name,
        "condition": cond_id,
        "label": label,
        "mode": mode,
        "beta": beta,
        "train_s": round(train_s, 2),
        "eval_s": round(eval_s, 2),
        "n_nets": B,
        "n_perfect": n_perfect,
        "perfect_frac": round(n_perfect / B, 4),
        "mean_accuracy": float(sc.mean()),
        "std_accuracy": float(sc.std()),
        "median_accuracy": float(np.median(sc)),
        "min_accuracy": float(sc.min()),
        "hits": [float(x) for x in sc],
        "harmonics_all": hm_all,
        "harmonics_solved": hm_solved,
        "harmonics_failed": hm_failed,
        "teach_rate_mean": float(teach_rate_curve.mean()),
        "teach_rate_first100": float(teach_rate_curve[:100].mean()),
        "teach_rate_last100": float(teach_rate_curve[-100:].mean()),
        "teach_rate_final": float(teach_rate_curve[-1]),
        "teacher_off_n_checked": n_off_checked,
        "teacher_off_max_u_diff": max_u_diff_off,
        "teacher_off_max_dlnV_diff": max_dlnV_diff_off,
        "clamp_on_max_target_err": max_clamp_err_on if mode == "clamp" else None,
        "n_nonfinite_steps": n_nonfinite,
        "per_network": per_net,
        "final_lengths": np.round(L, 4).tolist(),
    }


def main():
    t_all = time.perf_counter()
    p = Params()
    quad = verify_continuum_quadrature(p)

    nets = {
        "discrete": IsoNet(hidden=16, p=p),
        "continuous": ContinuumIsoNet(hidden=16, p=p),
    }
    lossy_roots = {
        "discrete": compute_lossy_harmonics(p, "discrete", m_max=11),
        "continuous": compute_lossy_harmonics(p, "continuous", m_max=11),
    }

    rng0 = np.random.default_rng(SEED)
    L0 = init_lengths(nets["discrete"], rng0, B, lo=36.0, hi=74.0)
    post_L0_state = rng0.bit_generator.state

    lam = nets["discrete"].lam
    q, _ = wave_number(p)
    lam_eff = 2.0 * math.pi / float(abs(q.real))

    print("=" * 125, flush=True)
    print(f"TASK G2 & G2b — DIRECT CLAMPING VS NUDGE: DISCRETE (N={p.units}) VS CONTINUUM (seed={SEED}, B={B}, steps={STEPS})", flush=True)
    print(f"lam_nominal = {lam:.6f} | lam_eff(cont) = {lam_eff:.6f} | quadrature max rel err: P={quad['max_rel_err_P']:.2e}, R={quad['max_rel_err_R']:.2e}", flush=True)
    print("Lossy harmonic shifts vs nominal m*lam/2 (m=1..5, units lam):", flush=True)
    for m_name in ("discrete", "continuous"):
        shifts = [(lossy_roots[m_name][m - 1] - m * lam / 2.0) / lam for m in range(1, 6)]
        print(f"  {m_name:10s}: " + "  ".join(f"m={m}:{s:+.5f}λ" for m, s in enumerate(shifts, 1)), flush=True)
    print("=" * 125, flush=True)

    # Pre-run bit-for-bit sanity check of settle_clamped on BOTH models
    for m_name, net in nets.items():
        M_t = net.matrix(L0)
        u_t = net.start(B, np.random.default_rng(123), EXAMPLES)
        al = net.settle(M_t, u_t, BRANCH_SECONDS, dt=DT, tol=0.0)
        cl_off = settle_clamped(net, M_t, u_t, BRANCH_SECONDS, TASKS["XOR"], np.zeros((B, 4), dtype=bool), dt=DT)
        cl_on = settle_clamped(net, M_t, u_t, BRANCH_SECONDS, TASKS["XOR"], np.ones((B, 4), dtype=bool), dt=DT)
        tgt = np.broadcast_to(TASKS["XOR"].astype(complex), cl_on[..., -1].shape)
        assert float(np.max(np.abs(cl_off - al))) == 0.0
        assert float(np.max(np.abs(cl_on[..., -1] - tgt))) == 0.0
    print("[Sanity OK] settle_clamped bit-for-bit identical when OFF, exact +-1 when ON (both models).\n", flush=True)

    results = {"discrete": {}, "continuous": {}}
    all_rows = []
    for m_name in ("continuous", "discrete"):
        hm0 = harmonic_metrics(L0, lam, lossy_roots[m_name], nets[m_name].L_min + 2.0, nets[m_name].L_max - 2.0)
        print(f"--- Model: {m_name} (L0 baseline: d_nom={hm0['dist_nominal_mean_lam']:.5f}λ, d_lossy={hm0['dist_lossy_mean_lam']:.5f}λ, <0.01λ={hm0['within_001_nominal_frac']*100:.2f}%) ---", flush=True)
        for cond_id, mode, beta, label in CONDITIONS:
            rec = run_one_condition(m_name, nets[m_name], lossy_roots[m_name], L0, post_L0_state, cond_id, mode, beta, label)
            results[m_name][cond_id] = rec
            all_rows.extend(rec["per_network"])
        print("", flush=True)

    # Reproducibility check against CG's continuum_summary.json (seed=42)
    c_ref = results["continuous"]["beta_2.0"]["n_perfect"]
    d_ref = results["discrete"]["beta_2.0"]["n_perfect"]
    print(f"[Reproducibility check] seed=42, beta=2.0: continuous = {c_ref}/24 (expected 22/24), discrete = {d_ref}/24 (expected 18/24)", flush=True)

    # Exact McNemar tests
    mcnemar = {
        "discrete_beta2_vs_clamp": exact_mcnemar(
            [r["perfect_xor"] for r in results["discrete"]["beta_2.0"]["per_network"]],
            [r["perfect_xor"] for r in results["discrete"]["clamp"]["per_network"]],
        ),
        "continuous_beta2_vs_clamp": exact_mcnemar(
            [r["perfect_xor"] for r in results["continuous"]["beta_2.0"]["per_network"]],
            [r["perfect_xor"] for r in results["continuous"]["clamp"]["per_network"]],
        ),
        "discrete_vs_continuous_by_condition": {
            cid: exact_mcnemar(
                [r["perfect_xor"] for r in results["discrete"][cid]["per_network"]],
                [r["perfect_xor"] for r in results["continuous"][cid]["per_network"]],
            )
            for cid, _, _, _ in CONDITIONS
        },
    }
    print("\n=== EXACT TWO-SIDED McNEMAR TESTS ===", flush=True)
    for k in ("discrete_beta2_vs_clamp", "continuous_beta2_vs_clamp"):
        m = mcnemar[k]
        print(f"  {k:28s}: both_ok={m['both_ok']}, beta2_only={m['a_only_count']} {m['a_only_nets']}, "
              f"clamp_only={m['b_only_count']} {m['b_only_nets']}, both_fail={m['both_fail']} | p={m['exact_two_sided_p']:.4f}", flush=True)
    for cid, _, _, _ in CONDITIONS:
        m = mcnemar["discrete_vs_continuous_by_condition"][cid]
        print(f"  disc vs cont [{cid:8s}]    : both_ok={m['both_ok']}, disc_only={m['a_only_count']} {m['a_only_nets']}, "
              f"cont_only={m['b_only_count']} {m['b_only_nets']}, both_fail={m['both_fail']} | p={m['exact_two_sided_p']:.4f}", flush=True)

    payload = {
        "protocol": {
            "task": "G2_and_G2b_clamping_vs_nudge_discrete_and_continuum",
            "seed": SEED,
            "B": B,
            "K": nets["discrete"].K,
            "hidden": 16,
            "steps": STEPS,
            "eta": ETA,
            "mistune": MISTUNE,
            "gate_deg": GATE_DEG,
            "base_seconds": BASE_SECONDS,
            "branch_seconds": BRANCH_SECONDS,
            "dt": DT,
            "settle_tol": SETTLE_TOL,
            "L_bounds": [nets["discrete"].L_min + 2.0, nets["discrete"].L_max - 2.0],
            "eval_starts": EVAL_STARTS,
            "eval_deg": EVAL_DEG,
            "eval_seed": EVAL_SEED,
            "params": {k: getattr(p, k) for k in p.__dataclass_fields__},
            "lam_nominal": lam,
            "lam_eff_continuum": lam_eff,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
            "total_elapsed_s": round(time.perf_counter() - t_all, 2),
        },
        "quadrature_check": quad,
        "lossy_harmonics": {
            "nominal_m1_to_11": [float(m * lam / 2.0) for m in range(1, 12)],
            "discrete_m1_to_11": [float(x) for x in lossy_roots["discrete"]],
            "continuous_m1_to_11": [float(x) for x in lossy_roots["continuous"]],
        },
        "baseline_L0": {
            m_name: harmonic_metrics(L0, lam, lossy_roots[m_name], 14.0, 178.0)
            for m_name in ("discrete", "continuous")
        },
        "results": results,
        "mcnemar": mcnemar,
    }

    json_path = HERE / "g2_clamping_vs_nudge_results.json"
    json_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    csv_path = HERE / "g2_clamping_vs_nudge_per_network.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    print(f"\nSaved {json_path.name} and {csv_path.name} in {time.perf_counter() - t_all:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
