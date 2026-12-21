"""Control (c) done right: Exact reverse-mode gradient (BPTT through IsoNet.settle).

Why BPTT instead of steady-state adjoint J^T lam = gx?
With h=16 random off-resonance strings, ~80% of initial states do not converge to a
fixed point (du/dt = 0) within 400 s due to reactive self-loading limit cycles, so
steady-state adjoint is mathematically inapplicable there. Reverse-mode differentiation
through the exact ODE integrator is 100% exact on BOTH fixed points and limit cycles.

Also measures cosine & sign agreement between clean d(ln V)/dL and exact BPTT gradient
along actual training (steps 0, 50, 200, 499).
"""
from __future__ import annotations

import time
import numpy as np

from isonet import IsoNet, Params, init_lengths, score
from isonet.network import EXAMPLES, N_FORCED, TASKS, right


def summarize(L: np.ndarray, lam: float) -> str:
    w = L / lam
    dist = np.abs(w - np.round(2 * w) / 2).mean()
    parts = [f"{0.5*m:.1f}λ:{(np.abs(w - 0.5*m) < 0.08).mean()*100:4.1f}%" for m in range(2, 7)]
    return f"dist={dist:.4f}λ | " + " ".join(parts)


def exact_bptt_grad(net: IsoNet, L: np.ndarray, u0: np.ndarray, target: np.ndarray,
                    seconds: float = 140.0, dt: float = 0.18, mist: np.ndarray | None = None):
    """Exact -dLoss/dL_k for Loss = 0.5 * |u(T)_out - target|^2 via reverse-mode through settle().
    Returns (u_T, grad_neg_dLoss_dL) with grad shape (B, E, K).
    """
    p = net.p
    M = net.matrix(L, mist)
    steps = int(round(seconds / dt))
    h = 0.5 * dt
    B, E, n = u0.shape

    # Forward pass saving trajectory
    traj = np.empty((steps + 1, B, E, n), dtype=complex)
    u = u0.copy()
    traj[0] = u
    for s in range(steps):
        r = u.real ** 2 + u.imag ** 2
        d = u @ M + (p.motor * (1.0 - r) - p.friction) * u
        d[..., :N_FORCED] = 0.0
        u = u + h * d
        traj[s + 1] = u

    # Reverse pass: g = dLoss/du (real-inner-product convention)
    g = np.zeros_like(u)
    g[..., -1] = u[..., -1] - target[None, :]  # d/du [0.5 |u_out - t|^2] = u_out - t

    gM = np.zeros((B, E, n, n), dtype=complex)
    M_conj_T = np.swapaxes(M.conj(), -1, -2)  # (B, n, n)

    for s in range(steps - 1, -1, -1):
        us = traj[s]
        gd = h * g
        gd[..., :N_FORCED] = 0.0

        # d = us @ M + (mu*(1-|us|^2) - gam)*us
        gM += us.conj()[..., :, None] * gd[..., None, :]
        g_u_M = gd @ M_conj_T
        r = us.real ** 2 + us.imag ** 2
        coeff = p.motor * (1.0 - r) - p.friction
        dot_gd_u = gd.real * us.real + gd.imag * us.imag
        g_u_nl = coeff * gd - 2.0 * p.motor * dot_gd_u * us
        g = g + g_u_M + g_u_nl

    # Map gM -> dLoss/dL_k
    ds_grid = np.gradient(net.self_grid.real, net.L_grid) + 1j * np.gradient(net.self_grid.imag, net.L_grid)
    dx_grid = np.gradient(net.cross_grid.real, net.L_grid) + 1j * np.gradient(net.cross_grid.imag, net.L_grid)
    ds = (np.interp(L, net.L_grid, ds_grid.real) + 1j * np.interp(L, net.L_grid, ds_grid.imag))[:, None, :]
    dx = (np.interp(L, net.L_grid, dx_grid.real) + 1j * np.interp(L, net.L_grid, dx_grid.imag))[:, None, :]
    ds_M = (-1j / p.omega) * ds
    dx_M = (-1j / p.omega) * dx

    a_idx = net.links[:, 0]
    b_idx = net.links[:, 1]
    gM_self = gM[..., a_idx, a_idx] + gM[..., b_idx, b_idx]
    gM_cross = gM[..., a_idx, b_idx] + gM[..., b_idx, a_idx]
    dLoss_dL = (
        gM_self.real * ds_M.real + gM_self.imag * ds_M.imag
        + gM_cross.real * dx_M.real + gM_cross.imag * dx_M.imag
    )
    return u, -dLoss_dL


def verify_bptt_fd(net: IsoNet):
    rng = np.random.default_rng(7)
    L = init_lengths(net, rng, 1, lo=36.0, hi=74.0)
    u0 = net.start(1, rng, EXAMPLES)
    t = TASKS["XOR"]
    _, g_bptt = exact_bptt_grad(net, L, u0, t, seconds=140.0)
    eps = 1e-3
    errs = []
    for k in range(0, net.K, 8):
        Lp = L.copy(); Lp[0, k] += eps
        Lm = L.copy(); Lm[0, k] -= eps
        up = net.settle(net.matrix(Lp), u0, 140.0, tol=0.0)
        um = net.settle(net.matrix(Lm), u0, 140.0, tol=0.0)
        lp = 0.5 * abs(up[0, :, -1] - t) ** 2
        lm = 0.5 * abs(um[0, :, -1] - t) ** 2
        fd = -(lp - lm) / (2 * eps)
        for e in range(4):
            if abs(fd[e]) > 1e-6:
                errs.append(abs(g_bptt[0, e, k] - fd[e]) / abs(fd[e]))
    print(f"[Sanity] Exact BPTT vs FD: median rel err = {np.median(errs):.2e}, max = {np.max(errs):.2e} (n={len(errs)})", flush=True)


def train_bptt(net: IsoNet, task: str, L0: np.ndarray, steps: int = 300,
               rng: np.random.Generator | None = None, eta: float = 1.5,
               mistune: float = 0.05, gated: bool = False, gain: float = 10.0,
               adam_lr: float | None = None):
    rng = rng or np.random.default_rng(42)
    t = TASKS[task]
    L = np.array(L0, float, copy=True)
    B = len(L)
    m = np.zeros_like(L)
    v = np.zeros_like(L)
    for it in range(1, steps + 1):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        u0 = net.start(B, rng, EXAMPLES)
        u_T, grad = exact_bptt_grad(net, L, u0, t, seconds=140.0, mist=mist)
        if gated:
            ok = right(u_T[..., -1], t, degrees=35.0)
            grad = np.where(ok[..., None], 0.0, grad)
        g = grad.mean(1)
        if adam_lr is not None:
            g = np.clip(g, -5.0, 5.0)
            m = 0.9 * m + 0.1 * g
            v = 0.999 * v + 0.001 * (g * g)
            step = adam_lr * (m / (1.0 - 0.9 ** it)) / (np.sqrt(v / (1.0 - 0.999 ** it)) + 1e-8)
        else:
            step = eta * np.tanh(g * gain)
        L = np.clip(L + step, net.L_min + 2.0, net.L_max - 2.0)
    return L


def check_alignment_along_training(net: IsoNet, L0: np.ndarray, task: str = "XOR"):
    """Compare clean d(ln V)/dL vs exact BPTT gradient at steps 0, 50, 200, 499."""
    rng = np.random.default_rng(42)
    t = TASKS[task]
    L = np.array(L0, float, copy=True)
    B = len(L)
    check_steps = {0, 50, 200, 499}
    print("\n=== ALIGNMENT: d(ln V)/dL vs EXACT BPTT ALONG ACTUAL TRAINING (B=24, h=16) ===", flush=True)
    for it in range(500):
        mist = 0.05 * rng.normal(size=(B, net.n))
        M = net.matrix(L, mist)
        u0 = net.start(B, rng, EXAMPLES)
        base = net.settle(M, u0, 140.0, tol=0.0 if it in check_steps else 1e-4)
        ok = right(base[..., -1], t, degrees=35.0)
        pv = np.where(ok, 0.0, 2.0)
        alone = net.settle(M, base, 55.0, tol=0.0)
        taught = net.settle(M, base, 55.0, t, pv, tol=0.0)
        _, dlnV_al = net.energy_and_grad(alone, L)
        _, dlnV_ta = net.energy_and_grad(taught, L)
        g_loc = -(dlnV_ta - dlnV_al).mean(1)  # (B, K)

        if it in check_steps:
            _, g_ex_all = exact_bptt_grad(net, L, u0, t, seconds=140.0, mist=mist)
            # Compare against BOTH ungated exact gradient and gated exact gradient
            g_ex_un = g_ex_all.mean(1)
            g_ex_gt = np.where(ok[..., None], 0.0, g_ex_all).mean(1)
            cos_un, sgn_un, cos_gt, sgn_gt = [], [], [], []
            for b in range(B):
                if np.linalg.norm(g_loc[b]) > 1e-12 and np.linalg.norm(g_ex_un[b]) > 1e-12:
                    cos_un.append(float(g_loc[b] @ g_ex_un[b] / (np.linalg.norm(g_loc[b]) * np.linalg.norm(g_ex_un[b]))))
                    sgn_un.append(float(np.mean(np.sign(g_loc[b]) == np.sign(g_ex_un[b])) * 100))
                if np.linalg.norm(g_loc[b]) > 1e-12 and np.linalg.norm(g_ex_gt[b]) > 1e-12:
                    cos_gt.append(float(g_loc[b] @ g_ex_gt[b] / (np.linalg.norm(g_loc[b]) * np.linalg.norm(g_ex_gt[b]))))
                    sgn_gt.append(float(np.mean(np.sign(g_loc[b]) == np.sign(g_ex_gt[b])) * 100))
            acc = float(right(alone[..., -1], t).mean())
            w = L / net.lam
            dist = float(np.abs(w - np.round(2 * w) / 2).mean())
            print(
                f"step {it:3d} | acc={acc:.3f} dist={dist:.4f}λ | "
                f"vs exact(ungated): cos={np.mean(cos_un):+.3f} sign={np.mean(sgn_un):4.1f}% | "
                f"vs exact(gated): cos={np.mean(cos_gt):+.3f} sign={np.mean(sgn_gt):4.1f}% (n_active={len(cos_gt)})",
                flush=True,
            )

        L = np.clip(L + 1.5 * np.tanh(g_loc * 10.0), net.L_min + 2.0, net.L_max - 2.0)


def main():
    p = Params(thickness=0.020, motor=0.5)
    net = IsoNet(hidden=16, p=p)
    B = 24
    verify_bptt_fd(net)

    L0 = init_lengths(net, np.random.default_rng(42), B, lo=36.0, hi=74.0)

    print("\n=== CONTROL (c): EXACT BPTT GRADIENT CEILING (XOR, h=16, fixed th=0.020, B=24) ===", flush=True)
    for label, gated, gain, mistune, steps, adam_lr in [
        ("c1. Exact BPTT (ungated, tanh)", False, 10.0, 0.05, 300, None),
        ("c2. Exact BPTT (gated>35, tanh)", True, 10.0, 0.05, 300, None),
        ("c3. Exact BPTT (Adam lr=0.15, mist=0)", False, 10.0, 0.0, 250, 0.15),
    ]:
        t0 = time.time()
        L_c = train_bptt(
            net, "XOR", L0, steps=steps, rng=np.random.default_rng(42),
            gated=gated, gain=gain, mistune=mistune, adam_lr=adam_lr,
        )
        sc_c = score(net, "XOR", L_c, starts=16)
        print(f"{label:40s} | 100%:{int((sc_c>0.99).sum()):2d}/{B} mean={sc_c.mean():.3f} | {summarize(L_c, net.lam)} | {time.time()-t0:.1f}s", flush=True)

    check_alignment_along_training(net, L0, "XOR")


if __name__ == "__main__":
    main()
