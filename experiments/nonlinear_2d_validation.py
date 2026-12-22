"""Reproducible 2D nonlinear elastic-string validation and live-probe bridge (Section 5).

Tests the envelope / linear-string model (`IsoNet`, `isonet/theory.py`) directly against
the full 2D nonlinear tension-only elastic-string simulator (`MovingIsoNet(..., full=True)`):

  1. Single-string sweep (L = 0.50λ..2.00λ, Δφ = 0°/90°/180°, A = 0.1 / 0.5 / 1.0):
     Quantifies geometric stiffening (Duffing resonance shift) in V, endpoint force F,
     and logarithmic slope ∂(ln V)/∂L.
  2. Multi-network validation of trained XOR networks on real 2D elastics (`full=True`,
     N = 100 elastics per string, CFL-safe dt) at nominal amplitude A = 0.1 vs A = 0.5.
  3. Full-network 4-rung update bridge (H = 16, K = 65, A = 0.1, 3 seeds) separating:
     (i) linear envelope -> 2D real elastics (equal duration, fixed-end 2D probe),
     (ii) equal-duration counterfactual -> single-copy sequential, and
     (iii) fixed-endpoint probe -> simultaneous live free-endpoint length wiggle.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import copy
import math
import time
import numpy as np

from isonet.moving import MovingIsoNet
from isonet.network import EXAMPLES, N_FORCED, TASKS, IsoNet, right
from isonet.params import Params
from isonet.theory import elastic_energy_terms, response, wavelength
from isonet.train import check_moving, init_lengths, score, train

CASES = np.c_[EXAMPLES, np.ones(len(EXAMPLES))]


def safe_dt(p: Params, L_min: float, base_dt: float = 0.008) -> float:
    dx = max(float(L_min), 1.0) / p.units
    k_over_m = (p.tension / (1.0 - 1.0 / p.stretch)) / (p.density * dx * dx)
    w_max = 2.0 * math.sqrt(k_over_m)
    damp_max = 4.0 * p.inner / (dx * dx) + p.air
    return min(base_dt, 1.1 / max(math.hypot(w_max, damp_max), 1.0))


def single_string_2d_measure(p: Params, L: float, phi_b_rad: float, settle_s: float = 30.0,
                             read_cycles: int = 6) -> tuple[float, complex]:
    dt = safe_dt(p, L, base_dt=0.005)
    n = p.units
    dx = L / n
    rest = dx / p.stretch
    k_el = p.tension / (dx - rest)
    m_el = p.density * dx
    c_el = p.density * p.inner / dx
    straight_ext2 = (dx - rest) ** 2

    Y = np.zeros(n + 1); V = np.zeros(n + 1)
    H = np.zeros(n + 1); W = np.zeros(n + 1)

    n_settle = int(round(settle_s / dt))
    n_read = int(round(read_cycles * 2.0 * math.pi / p.omega / dt))
    t = 0.0
    e_acc = 0.0
    fa_acc = 0j
    for st in range(n_settle + n_read):
        wt = p.omega * t
        Y[0] = p.amplitude * math.cos(wt)
        V[0] = -p.omega * p.amplitude * math.sin(wt)
        Y[-1] = p.amplitude * math.cos(wt + phi_b_rad)
        V[-1] = -p.omega * p.amplitude * math.sin(wt + phi_b_rad)

        d = Y[1:] - Y[:-1]
        h = H[1:] - H[:-1] + dx
        seg = np.sqrt(d * d + h * h)
        ext = np.maximum(seg - rest, 0.0)
        g_el = k_el * ext / seg
        fh = g_el * h + c_el * (W[1:] - W[:-1])
        f = g_el * d + c_el * (V[1:] - V[:-1])

        W[1:-1] += dt * ((fh[1:] - fh[:-1]) / m_el - p.air * W[1:-1])
        H[1:-1] += dt * W[1:-1]
        V[1:-1] += dt * ((f[1:] - f[:-1]) / m_el - p.air * V[1:-1])
        Y[1:-1] += dt * V[1:-1]
        t += dt
        if st >= n_settle:
            e_acc += 0.5 * k_el * float(np.sum(ext * ext - straight_ext2))
            fa_acc += f[0] * np.exp(-1j * p.omega * (t - dt))

    return e_acc / n_read, 2.0 * fa_acc / n_read


def part1_single_string():
    print("=" * 88, flush=True)
    print("PART 1: SINGLE REAL 2D ELASTIC STRING (N=100, full=True) vs theory.py (linear)", flush=True)
    print("=" * 88, flush=True)
    p0 = Params(units=100, thickness=0.020, motor=0.5)
    lam = wavelength(p0)
    L_list = [0.50 * lam, 0.75 * lam, 1.00 * lam, 1.25 * lam, 1.50 * lam, 1.75 * lam, 2.00 * lam]
    dither = 0.20

    for amp in (0.1, 0.5, 1.0):
        p = Params(units=100, thickness=0.020, motor=0.5, amplitude=amp)
        v_errs, f_errs, s_2d, s_lin = [], [], [], []
        for L in L_list:
            s_th, x_th = response(p, L)
            P_th, R_th = elastic_energy_terms(p, L)
            Pp, Rp = elastic_energy_terms(p, L + dither)
            Pm, Rm = elastic_energy_terms(p, L - dither)
            for deg in (0, 90, 180):
                phi = math.radians(deg)
                u_a, u_b = 1.0 + 0j, np.exp(1j * phi)
                V_lin = float(P_th[0] * 2.0 + 2.0 * (R_th[0] * u_a * np.conj(u_b)).real)
                Vp_lin = float(Pp[0] * 2.0 + 2.0 * (Rp[0] * u_a * np.conj(u_b)).real)
                Vm_lin = float(Pm[0] * 2.0 + 2.0 * (Rm[0] * u_a * np.conj(u_b)).real)
                dlnV_lin = (math.log(max(Vp_lin, 1e-18)) - math.log(max(Vm_lin, 1e-18))) / (2.0 * dither)
                F_lin = complex((s_th[0] * u_a + x_th[0] * u_b) * amp)

                V_2d, F_2d = single_string_2d_measure(p, L, phi)
                Vp_2d, _ = single_string_2d_measure(p, L + dither, phi)
                Vm_2d, _ = single_string_2d_measure(p, L - dither, phi)
                dlnV_2d = (math.log(max(Vp_2d, 1e-18)) - math.log(max(Vm_2d, 1e-18))) / (2.0 * dither)

                v_errs.append(100.0 * abs(V_2d - V_lin) / max(abs(V_lin), 1e-18))
                f_errs.append(100.0 * abs(F_2d - F_lin) / max(abs(F_lin), 1e-18))
                s_2d.append(dlnV_2d); s_lin.append(dlnV_lin)

        s_2d_a, s_lin_a = np.array(s_2d), np.array(s_lin)
        cos_s = float(np.dot(s_2d_a, s_lin_a) / (np.linalg.norm(s_2d_a) * np.linalg.norm(s_lin_a) + 1e-18))
        sign_s = float((np.sign(s_2d_a) == np.sign(s_lin_a)).mean() * 100.0)
        print(
            f"A={amp:.1f} | median V_err={np.median(v_errs):5.2f}% (max {np.max(v_errs):5.2f}%) | "
            f"median F_err={np.median(f_errs):5.2f}% (max {np.max(f_errs):5.2f}%) | "
            f"∂lnV/∂L cos={cos_s:+.4f}, sign={sign_s:5.1f}%",
            flush=True,
        )


def _eval_one_trained(idx: int, L_one: np.ndarray, amp: float, repeat: int = 4, seconds: float = 200.0):
    p = Params(units=100, thickness=0.020, motor=0.5, amplitude=amp)
    net = IsoNet(hidden=16, p=p)
    ok, z = check_moving(net, "XOR", L_one, repeat=repeat, seconds=seconds, full=True, seed=5)
    return idx, amp, float(ok.mean()), int(ok.sum()), len(ok), np.round(np.rad2deg(np.angle(z[:4])), 1).tolist(), float(L_one.min()), float(L_one.max())


def part2_trained_xor_2d(n_nets: int = 8):
    print("\n" + "=" * 88, flush=True)
    print(f"PART 2: MULTI-NETWORK VALIDATION OF TRAINED XOR ON REAL 2D ELASTICS (N=100, full=True)", flush=True)
    print("=" * 88, flush=True)
    p = Params(units=100, thickness=0.020, motor=0.5, amplitude=0.1)
    net = IsoNet(hidden=16, p=p)
    rng = np.random.default_rng(42)
    L0 = init_lengths(net, rng, 12, lo=36.0, hi=74.0)
    L, _ = train(net, "XOR", L0, steps=450, rng=rng)
    sc = score(net, "XOR", L, starts=16)
    solved_idx = np.flatnonzero(sc > 0.99)[:n_nets]
    print(f"Envelope IsoNet solved {int((sc > 0.99).sum())}/12; validating first {len(solved_idx)} solved nets in 2D (16 trials each):", flush=True)

    for amp in (0.1, 0.5):
        t0 = time.time()
        rows = []
        with ProcessPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(_eval_one_trained, int(idx), L[idx], amp, 4, 200.0) for idx in solved_idx]
            for f in as_completed(futs):
                rows.append(f.result())
        rows.sort(key=lambda r: r[0])
        perfect = 0
        for idx, _, mean_ok, hits, total, phases, lmin, lmax in rows:
            if hits == total:
                perfect += 1
            print(
                f"  A={amp:.1f} net #{idx:2d} (L=[{lmin:4.1f},{lmax:4.1f}]): {hits:2d}/{total} ({mean_ok*100:5.1f}%) | phases={phases}",
                flush=True,
            )
        mean_all = float(np.mean([r[2] for r in rows]))
        print(
            f"==> A={amp:.1f} summary: {perfect}/{len(rows)} perfect (100%), mean={mean_all*100:5.1f}% ({time.time()-t0:.1f}s)",
            flush=True,
        )


def run_2d_and_measure(m: MovingIsoNet, settle_s: float, read_cycles: int = 4):
    n_settle = int(round(settle_s / m.dt))
    n_read = int(round(read_cycles * 2.0 * math.pi / m.p.omega / m.dt))
    if n_settle > 0:
        m.step(n_settle)
    acc = np.zeros(m.y.shape, complex)
    e_acc = np.zeros((len(m.y), len(m.edges)), float)
    straight_ext2 = (m.dx - m.rest) ** 2
    for _ in range(n_read):
        m.step(1, acc=acc)
        d = m.Y[..., 1:] - m.Y[..., :-1]
        h = m.H[..., 1:] - m.H[..., :-1] + m.dx
        seg = np.sqrt(d * d + h * h)
        ext = np.maximum(seg - m.rest, 0.0)
        e_acc += 0.5 * (m.k * (ext * ext - straight_ext2)).sum(-1)
    return 2.0 * acc / (n_read * m.p.amplitude), e_acc / n_read


def probe_fixed_2d(p: Params, links: np.ndarray, L: np.ndarray, u: np.ndarray,
                   dither: float = 0.20, settle_s: float = 15.0, read_cycles: int = 4) -> np.ndarray:
    dt = safe_dt(p, float(L.min()) - dither, base_dt=0.008)
    K = len(links)
    a_u = u[:, links[:, 0]] * p.amplitude
    b_u = u[:, links[:, 1]] * p.amplitude
    L_stack = np.concatenate([np.tile(L + dither, (4, 1)), np.tile(L - dither, (4, 1))], axis=0)
    a_stack = np.concatenate([a_u, a_u], axis=0)
    b_stack = np.concatenate([b_u, b_u], axis=0)
    dx = L_stack[..., None] / p.units
    rest = dx / p.stretch
    k_el = p.tension / (dx - rest)
    m_el = p.density * dx
    c_el = p.density * p.inner / dx
    straight_ext2 = (dx - rest) ** 2
    Y = np.zeros((8, K, p.units + 1)); V = np.zeros_like(Y)
    H = np.zeros_like(Y); W = np.zeros_like(Y)
    n_settle = int(round(settle_s / dt))
    n_read = int(round(read_cycles * 2.0 * math.pi / p.omega / dt))
    e_acc = np.zeros((8, K))
    t = 0.0
    for st in range(n_settle + n_read):
        rot = np.exp(1j * p.omega * t)
        Y[..., 0] = (a_stack * rot).real; Y[..., -1] = (b_stack * rot).real
        V[..., 0] = (1j * p.omega * a_stack * rot).real; V[..., -1] = (1j * p.omega * b_stack * rot).real
        d = Y[..., 1:] - Y[..., :-1]
        h = H[..., 1:] - H[..., :-1] + dx
        seg = np.sqrt(d * d + h * h)
        ext = np.maximum(seg - rest, 0.0)
        g_el = k_el * ext / seg
        fh = g_el * h + c_el * (W[..., 1:] - W[..., :-1])
        f = g_el * d + c_el * (V[..., 1:] - V[..., :-1])
        W[..., 1:-1] += dt * ((fh[..., 1:] - fh[..., :-1]) / m_el - p.air * W[..., 1:-1])
        H[..., 1:-1] += dt * W[..., 1:-1]
        V[..., 1:-1] += dt * ((f[..., 1:] - f[..., :-1]) / m_el - p.air * V[..., 1:-1])
        Y[..., 1:-1] += dt * V[..., 1:-1]
        t += dt
        if st >= n_settle:
            e_acc += 0.5 * (k_el * (ext * ext - straight_ext2)).sum(-1)
    E = e_acc / n_read
    return (np.log(np.maximum(E[:4], 1e-18)) - np.log(np.maximum(E[4:8], 1e-18))) / (2.0 * dither)


def probe_live_free_2d(m: MovingIsoNet, L: np.ndarray, dither: float = 0.20,
                       wait_s: float = 10.0, read_cycles: int = 4) -> np.ndarray:
    m.dt = safe_dt(m.p, float(L.min()) - dither)
    m.set_lengths(L + dither)
    _, Vp = run_2d_and_measure(m, wait_s, read_cycles=read_cycles)
    m.set_lengths(L - dither)
    _, Vm = run_2d_and_measure(m, wait_s, read_cycles=read_cycles)
    m.dt = safe_dt(m.p, float(L.min()))
    m.set_lengths(L)
    return (np.log(np.maximum(Vp, 1e-18)) - np.log(np.maximum(Vm, 1e-18))) / (2.0 * dither)


def cos_and_sign(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    c = float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-18))
    return c, float((np.sign(a) == np.sign(b)).mean() * 100.0)


def part3_update_bridge():
    print("\n" + "=" * 88, flush=True)
    print("PART 3: FULL-NETWORK 4-RUNG UPDATE BRIDGE (H=16, K=65, A=0.1, XOR)", flush=True)
    print("=" * 88, flush=True)
    p = Params(units=100, thickness=0.020, motor=0.5)
    net = IsoNet(hidden=16, p=p)
    answer = TASKS["XOR"].copy()

    for seed in (1, 2, 3):
        rng = np.random.default_rng(seed)
        L = rng.uniform(36.0, 74.0, net.K)
        L_b = L[None, :]
        m_base = MovingIsoNet(p, net.links, net.n, N_FORCED, L, CASES.copy(), full=True,
                              rng=np.random.default_rng(100 + seed), dt=safe_dt(p, float(L.min())))
        u_2d_base, _ = run_2d_and_measure(m_base, settle_s=100.0, read_cycles=4)
        pv = np.where(right(u_2d_base[:, -1], answer, degrees=35.0), 0.0, 2.0)
        quiet_idx = np.flatnonzero(pv == 0.0)

        M = net.matrix(L_b)
        u_env_al = net.settle(M, u_2d_base[None, :, :].copy(), seconds=110.0, tol=0.0)
        u_env_ta = net.settle(M, u_2d_base[None, :, :].copy(), seconds=110.0, answer=answer, push=pv[None, :], tol=0.0)
        _, dlnV_env_al = net.energy_and_grad(u_env_al, L_b, dither=0.20)
        _, dlnV_env_ta = net.energy_and_grad(u_env_ta, L_b, dither=0.20)
        g_env = -(dlnV_env_ta[0] - dlnV_env_al[0]).mean(0)

        m_al = copy.deepcopy(m_base); m_ta = copy.deepcopy(m_base)
        m_al.teacher = None; m_al.push = 0.0
        m_ta.teacher = answer; m_ta.push = pv
        u_2d_al, _ = run_2d_and_measure(m_al, settle_s=55.0, read_cycles=4)
        u_2d_ta, _ = run_2d_and_measure(m_ta, settle_s=55.0, read_cycles=4)
        diff_eq = probe_fixed_2d(p, net.links, L, u_2d_ta) - probe_fixed_2d(p, net.links, L, u_2d_al)
        g_eq = -diff_eq.mean(0)
        q_eq = float(np.abs(diff_eq[quiet_idx]).max()) if len(quiet_idx) else 0.0

        m_seq = copy.deepcopy(m_base); m_seq.teacher = answer; m_seq.push = pv
        u_2d_seq, _ = run_2d_and_measure(m_seq, settle_s=55.0, read_cycles=4)
        diff_seq = probe_fixed_2d(p, net.links, L, u_2d_seq) - probe_fixed_2d(p, net.links, L, u_2d_base)
        g_seq = -diff_seq.mean(0)
        q_seq = float(np.abs(diff_seq[quiet_idx]).max()) if len(quiet_idx) else 0.0

        m_live = copy.deepcopy(m_base); m_live.teacher = None; m_live.push = 0.0
        dlnV_l_al = probe_live_free_2d(m_live, L)
        m_live.teacher = answer; m_live.push = pv
        m_live.step(int(round(55.0 / m_live.dt)))
        dlnV_l_ta = probe_live_free_2d(m_live, L)
        diff_live = dlnV_l_ta - dlnV_l_al
        g_live = -diff_live.mean(0)
        q_live = float(np.abs(diff_live[quiet_idx]).max()) if len(quiet_idx) else 0.0

        c12, s12 = cos_and_sign(g_env, g_eq)
        c13, s13 = cos_and_sign(g_env, g_seq)
        c14, s14 = cos_and_sign(g_env, g_live)
        print(
            f"[Seed {seed}] 2D equal+fixed: cos={c12:+.3f} sign={s12:4.1f}% leak={q_eq:.1e} | "
            f"2D seq+fixed: cos={c13:+.3f} sign={s13:4.1f}% leak={q_seq:.2f} | "
            f"2D live+free: cos={c14:+.3f} sign={s14:4.1f}% leak={q_live:.2f} "
            f"(||g|| env={np.linalg.norm(g_env):.2f} vs live={np.linalg.norm(g_live):.2f})",
            flush=True,
        )


def main():
    t0 = time.time()
    part1_single_string()
    part2_trained_xor_2d(n_nets=8)
    part3_update_bridge()
    print(f"\nCompleted in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
