"""Task G3 — Step-limiter (length-update function) ablation on the validated continuum string model.

Compares 3 length-update functions x 2 local contrastive observables (6 conditions total) on the
exact same ContinuumIsoNet, paired initial lengths L0, and paired per-step RNG stream:

  Step functions (identical linear slope 15.0 at g = 0; no hyperparameters recalibrated):
    1. tanh      : dL = 1.5 * tanh(10 * g)          [published baseline]
    2. linear    : dL = 15.0 * g                    [no step limiter]
    3. hard_clip : dL = clip(15.0 * g, -1.5, +1.5)  [hard step clamp]

  Observables:
    - lnV : g = -(d(ln V_taught)/dL - d(ln V_alone)/dL).mean(examples)
    - V   : g = -(dV_taught/dL - dV_alone/dL).mean(examples)

Protocol (exact published baseline):
  - B = 24 paired networks, seed = 42, 500 training steps
  - Teacher push beta = 2.0, intervention gate > 35 deg, mistune = 0.05, fixed thickness = 0.020
  - Equal-duration counterfactual branches (base: 140s tol=1e-4; alone/taught: 55s tol=0.0)
  - Physical length bounds [14.0, 178.0] preserved in all 6 conditions
  - Strict evaluation: 16 random initial phase starts (seed = 99), 45 deg threshold across 4 XOR patterns

No files in isonet/, manuscript/, or main are modified.
Run from repository root:
  python -m experiments.g3_step_limiter_ablation
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import platform
import time
import numpy as np

from isonet.network import EXAMPLES, N_FORCED, TASKS, IsoNet, right
from isonet.params import Params
from isonet.theory import wavelength
from isonet.train import init_lengths, score


CONDITIONS = (
    ("lnV", "tanh"),
    ("lnV", "linear"),
    ("lnV", "hard_clip"),
    ("V", "tanh"),
    ("V", "linear"),
    ("V", "hard_clip"),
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


def continuum_damped_r_extrema(p: Params, L_max: float = 180.0) -> np.ndarray:
    """Exact continuous extrema of r(L) = Re(R(L)) / P(L) around each m * lambda / 2 (golden-section to 1e-12)."""
    lam = wavelength(p)
    max_m = int(2.0 * L_max / lam) + 2
    phi = (np.sqrt(5.0) - 1.0) / 2.0
    extrema_w = []
    for m in range(1, max_m + 1):
        sign = (-1.0) ** m  # minimize (-1)^m * Re(R)/P to locate each damped extremum
        a, b = m / 2.0 - 0.12, m / 2.0 + 0.12
        c = b - phi * (b - a)
        d = a + phi * (b - a)

        def f(z: float) -> float:
            P, R = continuum_energy_terms(p, np.array([z * lam]))
            return float(sign * R[0].real / P[0])

        fc, fd = f(c), f(d)
        for _ in range(70):  # (0.618)^70 * 0.24 < 1e-15
            if fc < fd:
                b, d, fd = d, c, fc
                c = b - phi * (b - a)
                fc = f(c)
            else:
                a, c, fc = c, d, fd
                d = a + phi * (b - a)
                fd = f(d)
        extrema_w.append(0.5 * (a + b))
    return np.array(extrema_w, dtype=float)


def harmonic_metrics(L: np.ndarray, lam: float, r_ext_w: np.ndarray) -> dict:
    """Distance to exact continuum damped r(L) extrema and to nominal m * lam / 2."""
    w = L / lam
    d_r = np.min(np.abs(w[..., None] - r_ext_w[None, None, :]), axis=-1)
    d_hl = np.abs(w - np.round(2.0 * w) / 2.0)
    return {
        "dist_r_ext_mean_lam": float(d_r.mean()),
        "dist_r_ext_median_lam": float(np.median(d_r)),
        "frac_within_0_01_r_ext": float((d_r < 0.01).mean()),
        "dist_hl_mean_lam": float(d_hl.mean()),
        "dist_hl_median_lam": float(np.median(d_hl)),
        "frac_within_0_01_hl": float((d_hl < 0.01).mean()),
    }


def apply_step_fn(g: np.ndarray, step_fn: str) -> np.ndarray:
    if step_fn == "tanh":
        return 1.5 * np.tanh(10.0 * g)
    if step_fn == "linear":
        return 15.0 * g
    if step_fn == "hard_clip":
        return np.clip(15.0 * g, -1.5, 1.5)
    raise ValueError(f"Unknown step_fn: {step_fn}")


def distribution_summary(arr: np.ndarray) -> dict:
    x = np.asarray(arr, dtype=float).ravel()
    if x.size == 0:
        return {"count": 0}
    return {
        "count": int(x.size),
        "mean": float(np.mean(x)),
        "std": float(np.std(x)),
        "median": float(np.median(x)),
        "p75": float(np.percentile(x, 75)),
        "p90": float(np.percentile(x, 90)),
        "p95": float(np.percentile(x, 95)),
        "p99": float(np.percentile(x, 99)),
        "p99_9": float(np.percentile(x, 99.9)),
        "max": float(np.max(x)),
    }


def run_condition(observable: str, step_fn: str, seed: int = 42, B: int = 24, steps: int = 500) -> dict:
    """Run one of the 6 (observable, step_fn) conditions with full instrumentation."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"

    t0 = time.perf_counter()
    p = Params(omega=3.0, thickness=0.020, motor=0.5)
    net = ContinuumIsoNet(hidden=16, p=p)
    r_ext_w = continuum_damped_r_extrema(p, L_max=net.L_max)

    # Identical L0 and identical subsequent RNG stream across all 6 conditions
    rng = np.random.default_rng(seed)
    L0 = init_lengths(net, rng, B, lo=36.0, hi=74.0)
    L = np.array(L0, float, copy=True)

    # Explicit zero-teacher branch equality check before training
    M_chk = net.matrix(L0)
    base_chk = net.settle(M_chk, net.start(B, np.random.default_rng(1234), EXAMPLES), 140.0, tol=1e-4)
    al_chk = net.settle(M_chk, base_chk, 55.0, tol=0.0)
    ta_chk = net.settle(M_chk, base_chk, 55.0, TASKS["XOR"], np.zeros((B, len(EXAMPLES))), tol=0.0)
    V_al_c, dlnV_al_c = net.energy_and_grad(al_chk, L0)
    V_ta_c, dlnV_ta_c = net.energy_and_grad(ta_chk, L0)
    if observable == "V":
        g_chk = -(dlnV_ta_c * V_ta_c - dlnV_al_c * V_al_c).mean(1)
    else:
        g_chk = -(dlnV_ta_c - dlnV_al_c).mean(1)
    dL_chk = apply_step_fn(g_chk, step_fn)
    pre_zero_teacher = {
        "max_abs_state_diff": float(np.max(np.abs(ta_chk - al_chk))),
        "exact_state_equal": bool(np.array_equal(ta_chk, al_chk)),
        "max_abs_g": float(np.max(np.abs(g_chk))),
        "max_abs_dL": float(np.max(np.abs(dL_chk))),
    }

    t_xor = TASKS["XOR"]
    L_lo, L_hi = net.L_min + 2.0, net.L_max - 2.0  # [14.0, 178.0]

    # Preallocate full per-step arrays for exact distributions (500 x 24 x 65 = 780,000 entries)
    abs_g_all = np.empty((steps, B, net.K), dtype=np.float64)
    abs_raw_step_all = np.empty((steps, B, net.K), dtype=np.float64)
    abs_step_all = np.empty((steps, B, net.K), dtype=np.float64)
    abs_actual_dL_all = np.empty((steps, B, net.K), dtype=np.float64)
    active_net_mask = np.empty((steps, B), dtype=bool)
    hit_lo_all = np.empty((steps, B, net.K), dtype=bool)
    hit_hi_all = np.empty((steps, B, net.K), dtype=bool)

    max_quiet_branch_diff = 0.0
    quiet_exact_equal_all_steps = True
    quiet_examples_checked = 0
    zero_teach_net_max_abs_g = 0.0
    zero_teach_nets_checked = 0
    nonfinite_detected = False

    # Time evolution checkpoints (step 0 + every 10 steps up to 500)
    evolution = []
    hm0 = harmonic_metrics(L, net.lam, r_ext_w)
    evolution.append({
        "step": 0,
        **hm0,
        "teach_rate": None,
        "train_acc_45deg": None,
        "frac_raw_step_ge_1_5": 0.0,
        "frac_hit_len_bounds": 0.0,
        "frac_at_len_bounds": float(((L <= L_lo + 1e-9) | (L >= L_hi - 1e-9)).mean()),
        "median_abs_g_active": None,
        "p99_abs_g_active": None,
        "max_abs_step": 0.0,
    })

    teach_rates = np.empty(steps, dtype=float)
    train_accs = np.empty(steps, dtype=float)

    for it in range(steps):
        mist = 0.05 * rng.normal(size=(B, net.n))
        M = net.matrix(L, mist)
        base = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        ok = right(base[..., -1], t_xor, degrees=35.0)
        train_accs[it] = float(right(base[..., -1], t_xor, degrees=45.0).mean())
        intervene = ~ok
        teach_rates[it] = float(intervene.mean())
        pv = np.where(intervene, 2.0, 0.0)

        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t_xor, pv, tol=0.0)

        # Item 7: verify exact equality of both branches whenever teacher is inactive
        if np.any(ok):
            diff_q = float(np.max(np.abs(taught[ok] - alone[ok])))
            if diff_q > max_quiet_branch_diff:
                max_quiet_branch_diff = diff_q
            if not np.array_equal(taught[ok], alone[ok]):
                quiet_exact_equal_all_steps = False
            quiet_examples_checked += int(ok.sum())

        V_al, dlnV_al = net.energy_and_grad(alone, L)
        V_ta, dlnV_ta = net.energy_and_grad(taught, L)
        if observable == "V":
            g = -(dlnV_ta * V_ta - dlnV_al * V_al).mean(1)
        else:
            g = -(dlnV_ta - dlnV_al).mean(1)

        any_t = intervene.any(axis=1)
        active_net_mask[it] = any_t
        if np.any(~any_t):
            zg = float(np.max(np.abs(g[~any_t])))
            if zg > zero_teach_net_max_abs_g:
                zero_teach_net_max_abs_g = zg
            zero_teach_nets_checked += int((~any_t).sum())

        raw_step = 15.0 * g
        step = apply_step_fn(g, step_fn)
        L_unclipped = L + step
        hit_lo = L_unclipped <= L_lo
        hit_hi = L_unclipped >= L_hi
        L_next = np.clip(L_unclipped, L_lo, L_hi)
        actual_dL = L_next - L

        if not (np.isfinite(g).all() and np.isfinite(L_next).all()):
            nonfinite_detected = True

        abs_g_all[it] = np.abs(g)
        abs_raw_step_all[it] = np.abs(raw_step)
        abs_step_all[it] = np.abs(step)
        abs_actual_dL_all[it] = np.abs(actual_dL)
        hit_lo_all[it] = hit_lo
        hit_hi_all[it] = hit_hi
        L = L_next

        step_num = it + 1
        if step_num % 10 == 0:
            hm = harmonic_metrics(L, net.lam, r_ext_w)
            g_act = np.abs(g[any_t]).ravel() if np.any(any_t) else np.array([])
            evolution.append({
                "step": step_num,
                **hm,
                "teach_rate": float(teach_rates[it]),
                "train_acc_45deg": float(train_accs[it]),
                "frac_raw_step_ge_1_5": float((np.abs(raw_step) >= 1.5).mean()),
                "frac_hit_len_bounds": float((hit_lo | hit_hi).mean()),
                "frac_at_len_bounds": float(((L <= L_lo + 1e-9) | (L >= L_hi - 1e-9)).mean()),
                "median_abs_g_active": float(np.median(g_act)) if g_act.size else 0.0,
                "p99_abs_g_active": float(np.percentile(g_act, 99)) if g_act.size else 0.0,
                "max_abs_step": float(np.max(np.abs(step))),
            })

    # Strict 16-start evaluation (seed = 99, 45 deg)
    sc = score(net, "XOR", L, starts=16, degrees=45.0, seed=99)
    final_hm = harmonic_metrics(L, net.lam, r_ext_w)

    # Mask for active network-steps (where teacher intervened on >= 1 of 4 patterns)
    act_mask_3d = np.broadcast_to(active_net_mask[:, :, None], abs_g_all.shape)
    hit_any_all = hit_lo_all | hit_hi_all

    # Step-limit and length-bound hit frequencies
    def _limit_rates(raw_arr: np.ndarray, step_arr: np.ndarray, lo_arr: np.ndarray, hi_arr: np.ndarray) -> dict:
        n = raw_arr.size
        if n == 0:
            return {"count": 0}
        out = {
            "count": int(n),
            "frac_raw_step_ge_1_5": float((raw_arr >= 1.5).mean()),
            "frac_raw_step_ge_3_0": float((raw_arr >= 3.0).mean()),
            "frac_raw_step_ge_10_0": float((raw_arr >= 10.0).mean()),
            "frac_raw_step_ge_50_0": float((raw_arr >= 50.0).mean()),
            "frac_hit_len_lower_14": float(lo_arr.mean()),
            "frac_hit_len_upper_178": float(hi_arr.mean()),
            "frac_hit_len_either_bound": float((lo_arr | hi_arr).mean()),
        }
        if step_fn == "tanh":
            out["frac_tanh_ge_0_95"] = float((step_arr >= 1.5 * 0.95).mean())
            out["frac_tanh_ge_0_99"] = float((step_arr >= 1.5 * 0.99).mean())
        elif step_fn == "hard_clip":
            out["frac_exact_step_clamped_1_5"] = float((raw_arr >= 1.5).mean())
        return out

    final_at_lo = L <= L_lo + 1e-9
    final_at_hi = L >= L_hi - 1e-9
    per_net_d_r = np.min(np.abs((L / net.lam)[..., None] - r_ext_w[None, None, :]), axis=-1).mean(axis=1)
    per_net_d_hl = np.abs(L / net.lam - np.round(2.0 * L / net.lam) / 2.0).mean(axis=1)
    per_net_f01_r = (np.min(np.abs((L / net.lam)[..., None] - r_ext_w[None, None, :]), axis=-1) < 0.01).mean(axis=1)
    per_net_at_bounds = (final_at_lo | final_at_hi).mean(axis=1)

    elapsed = round(time.perf_counter() - t0, 2)
    label = f"{observable}__{step_fn}"
    print(
        f"[{label:16s}] perf={int((sc > 0.99).sum()):2d}/24 acc={sc.mean():.4f} | "
        f"d_r={final_hm['dist_r_ext_mean_lam']:.5f}λ (<0.01λ={final_hm['frac_within_0_01_r_ext']*100:5.1f}%) | "
        f"d_hl={final_hm['dist_hl_mean_lam']:.5f}λ | "
        f"raw>=1.5(act)={float((abs_raw_step_all[act_mask_3d]>=1.5).mean())*100:5.2f}% | "
        f"lenBnd(all)={float(hit_any_all.mean())*100:5.2f}% finalBnd={float((final_at_lo|final_at_hi).mean())*100:5.2f}% | "
        f"quietDiff={max_quiet_branch_diff:.1e} | {elapsed:.1f}s",
        flush=True,
    )

    return {
        "condition": label,
        "observable": observable,
        "step_fn": step_fn,
        "perfect": int((sc > 0.99).sum()),
        "total_nets": B,
        "mean_acc": float(sc.mean()),
        "scores": [round(float(x), 4) for x in sc],
        "per_net_dist_r_ext_lam": [round(float(x), 6) for x in per_net_d_r],
        "per_net_dist_hl_lam": [round(float(x), 6) for x in per_net_d_hl],
        "per_net_frac_within_0_01_r_ext": [round(float(x), 4) for x in per_net_f01_r],
        "per_net_frac_at_len_bounds": [round(float(x), 4) for x in per_net_at_bounds],
        "final_harmonics": final_hm,
        "final_lengths_summary": {
            "min": float(L.min()),
            "p05": float(np.percentile(L, 5)),
            "median": float(np.median(L)),
            "p95": float(np.percentile(L, 95)),
            "max": float(L.max()),
            "frac_pinned_lower_14": float(final_at_lo.mean()),
            "frac_pinned_upper_178": float(final_at_hi.mean()),
            "frac_pinned_either_bound": float((final_at_lo | final_at_hi).mean()),
            "count_pinned_lower_14": int(final_at_lo.sum()),
            "count_pinned_upper_178": int(final_at_hi.sum()),
        },
        "mean_teach_rate": float(teach_rates.mean()),
        "final_teach_rate": float(teach_rates[-1]),
        "frac_active_net_steps": float(active_net_mask.mean()),
        "distributions_all_steps": {
            "abs_g": distribution_summary(abs_g_all),
            "abs_raw_15g": distribution_summary(abs_raw_step_all),
            "abs_step_post_limiter": distribution_summary(abs_step_all),
            "abs_actual_dL_post_len_clip": distribution_summary(abs_actual_dL_all),
        },
        "distributions_active_steps": {
            "abs_g": distribution_summary(abs_g_all[act_mask_3d]),
            "abs_raw_15g": distribution_summary(abs_raw_step_all[act_mask_3d]),
            "abs_step_post_limiter": distribution_summary(abs_step_all[act_mask_3d]),
            "abs_actual_dL_post_len_clip": distribution_summary(abs_actual_dL_all[act_mask_3d]),
        },
        "limit_frequencies_all_steps": _limit_rates(abs_raw_step_all, abs_step_all, hit_lo_all, hit_hi_all),
        "limit_frequencies_active_steps": _limit_rates(
            abs_raw_step_all[act_mask_3d],
            abs_step_all[act_mask_3d],
            hit_lo_all[act_mask_3d],
            hit_hi_all[act_mask_3d],
        ),
        "inactive_teacher_branch_equality": {
            "pre_run_zero_teacher": pre_zero_teacher,
            "during_training_quiet_examples_checked": quiet_examples_checked,
            "during_training_max_abs_branch_diff": max_quiet_branch_diff,
            "during_training_exact_equal_all_steps": quiet_exact_equal_all_steps,
            "during_training_zero_teach_nets_checked": zero_teach_nets_checked,
            "during_training_zero_teach_net_max_abs_g": zero_teach_net_max_abs_g,
        },
        "nonfinite_detected": nonfinite_detected,
        "quantization_evolution": evolution,
        "elapsed_s": elapsed,
    }


def main():
    t_all = time.perf_counter()
    p = Params(omega=3.0, thickness=0.020, motor=0.5)
    r_ext_w = continuum_damped_r_extrema(p, L_max=180.0)
    print("=== TASK G3: STEP-LIMITER ABLATION ON VALIDATED CONTINUUM MODEL (6 CONDITIONS) ===", flush=True)
    print(f"omega={p.omega}, lam={wavelength(p):.6f}, first 6 damped r-extrema / lam = {[round(float(x), 6) for x in r_ext_w[:6]]}", flush=True)

    results_map = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(run_condition, obs, fn): (obs, fn) for obs, fn in CONDITIONS}
        for f in as_completed(futs):
            res = f.result()
            results_map[(res["observable"], res["step_fn"])] = res

    ordered = [results_map[c] for c in CONDITIONS]
    payload = {
        "protocol": {
            "model": "ContinuumIsoNet",
            "omega": p.omega,
            "wavelength_nominal": wavelength(p),
            "thickness": p.thickness,
            "motor": p.motor,
            "batch": 24,
            "seed": 42,
            "steps": 500,
            "teacher_beta": 2.0,
            "teacher_gate_deg": 35.0,
            "mistune": 0.05,
            "length_bounds": [14.0, 178.0],
            "eval_starts": 16,
            "eval_seed": 99,
            "eval_threshold_deg": 45.0,
            "damped_r_extrema_over_lam": [round(float(x), 9) for x in r_ext_w],
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "conditions": ordered,
        "wall_s": round(time.perf_counter() - t_all, 2),
    }

    out_path = Path("experiments/g3_step_limiter_results.json")
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("\n=== SUMMARY TABLE (6 CONDITIONS, SEED=42, B=24, 500 STEPS) ===", flush=True)
    for r in ordered:
        hm = r["final_harmonics"]
        lf_act = r["limit_frequencies_active_steps"]
        fl = r["final_lengths_summary"]
        eq = r["inactive_teacher_branch_equality"]
        print(
            f"{r['condition']:16s} | perf={r['perfect']:2d}/24 acc={r['mean_acc']:.4f} | "
            f"d_r={hm['dist_r_ext_mean_lam']:.5f}λ (<0.01λ={hm['frac_within_0_01_r_ext']*100:5.1f}%) | "
            f"d_hl={hm['dist_hl_mean_lam']:.5f}λ (<0.01λ={hm['frac_within_0_01_hl']*100:5.1f}%) | "
            f"|15g|>=1.5(act)={lf_act['frac_raw_step_ge_1_5']*100:5.2f}% | "
            f"hitBnd(all)={r['limit_frequencies_all_steps']['frac_hit_len_either_bound']*100:5.2f}% "
            f"pinBnd={fl['frac_pinned_either_bound']*100:5.2f}% | "
            f"quietDiff={eq['during_training_max_abs_branch_diff']:.1e}",
            flush=True,
        )
    print(f"\nSaved {out_path.resolve()} in {payload['wall_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
