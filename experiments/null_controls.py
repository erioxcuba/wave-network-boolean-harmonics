"""Decisive null-control battery on XOR (H=16, fixed thickness, equal-duration contrast).

Same architecture (h=16, fixed thickness=0.020, B=24 networks, seed=42, strict 16-start score):
  0. Baseline: clean contrastive d(ln V)/dL with error-gated teacher (>35 deg) + tanh(10*g)
  a. Snapped random lengths to nearest 0.5*lam, NO learning (measures quantization alone)
  b. Random-sign rule with the EXACT same error gate (>35 deg) and same tanh
     (tests whether the error-gated trigger + random walk is doing the work)
  c. Exact adjoint gradient (ceiling), both ungated and error-gated
  d. Teacherless (unsupervised) pure descent on V and pure descent on ln V,
     both from random L0 and after the frequency jump (omega = 3.0 -> 3.75)
"""
from __future__ import annotations

import time
import numpy as np

from isonet import IsoNet, Params, init_lengths, score, train
from isonet.network import EXAMPLES, N_FORCED, TASKS, right


def summarize(L: np.ndarray, lam: float) -> str:
    w = L / lam
    dist = np.abs(w - np.round(2 * w) / 2).mean()
    parts = [f"{0.5*m:.1f}λ:{(np.abs(w - 0.5*m) < 0.08).mean()*100:4.1f}%" for m in range(2, 7)]
    return f"dist={dist:.4f}λ | " + " ".join(parts)


def batched_exact_grad(net: IsoNet, M: np.ndarray, u: np.ndarray, L: np.ndarray, target: np.ndarray):
    """Exact steady-state adjoint gradient -dLoss/dL_k, shape (B, E, K).
    Also returns boolean mask `stable` (B, E) for states near a stable fixed point.
    """
    B, E, n = u.shape
    m = n - N_FORCED
    uf = u[..., N_FORCED:]  # (B, E, m)
    p = net.p

    # Check residual norm to flag limit cycles / non-converged states
    res = (u @ M + (p.motor * (1.0 - abs(u) ** 2) - p.friction) * u)[..., N_FORCED:]
    res_norm = np.linalg.norm(res, axis=-1)

    M_ff = M[:, None, N_FORCED:, N_FORCED:]  # (B, 1, m, m)
    eye = np.eye(m)[None, None, :, :]
    diag_a = (p.motor - p.friction - 2.0 * p.motor * (abs(uf) ** 2))[..., :, None] * eye
    A = M_ff + diag_a
    B_mat = (-p.motor * (uf ** 2))[..., :, None] * eye
    Ap = A + B_mat
    Am = A - B_mat

    J = np.zeros((B, E, 2 * m, 2 * m), float)
    J[..., :m, :m] = Ap.real
    J[..., :m, m:] = -Am.imag
    J[..., m:, :m] = Ap.imag
    J[..., m:, m:] = Am.real

    gx = np.zeros((B, E, 2 * m), float)
    err = uf[..., -1] - target[None, :]
    gx[..., m - 1] = err.real
    gx[..., 2 * m - 1] = err.imag

    # Solve J^T lam = gx; regularize tiny singular cases gently for stability, track residual
    JT = np.swapaxes(J, -1, -2)
    try:
        lam = np.linalg.solve(JT, gx[..., None])[..., 0]
    except np.linalg.LinAlgError:
        lam = np.linalg.solve(JT + 1e-8 * np.eye(2 * m), gx[..., None])[..., 0]

    # Derivatives of self and cross coupling w.r.t. L (finite difference via precomputed grid)
    ds_grid = np.gradient(net.self_grid.real, net.L_grid) + 1j * np.gradient(net.self_grid.imag, net.L_grid)
    dx_grid = np.gradient(net.cross_grid.real, net.L_grid) + 1j * np.gradient(net.cross_grid.imag, net.L_grid)
    ds = (np.interp(L, net.L_grid, ds_grid.real) + 1j * np.interp(L, net.L_grid, ds_grid.imag))[:, None, :]
    dx = (np.interp(L, net.L_grid, dx_grid.real) + 1j * np.interp(L, net.L_grid, dx_grid.imag))[:, None, :]

    f = -1j / p.omega
    a_idx = net.links[:, 0]
    b_idx = net.links[:, 1]
    ua = u[..., a_idx]
    ub = u[..., b_idx]

    lam_re = lam[..., :m]
    lam_im = lam[..., m:]
    grad = np.zeros((B, E, net.K), float)
    for k in range(net.K):
        ai, bi = int(a_idx[k]), int(b_idx[k])
        if ai >= N_FORCED:
            c = f * (ds[..., k] * ua[..., k] + dx[..., k] * ub[..., k])
            grad[..., k] += lam_re[..., ai - N_FORCED] * c.real + lam_im[..., ai - N_FORCED] * c.imag
        if bi >= N_FORCED:
            c = f * (ds[..., k] * ub[..., k] + dx[..., k] * ua[..., k])
            grad[..., k] += lam_re[..., bi - N_FORCED] * c.real + lam_im[..., bi - N_FORCED] * c.imag

    # Zero out non-converged states so NaNs/blowups don't corrupt
    stable = (res_norm < 1e-3) & np.all(np.isfinite(grad), axis=-1)
    grad = np.where(stable[..., None], grad, 0.0)
    return grad, stable


def train_random_sign(net: IsoNet, task: str, L0: np.ndarray, steps: int = 500,
                      rng: np.random.Generator | None = None, eta: float = 1.5,
                      mistune: float = 0.05, scale: float = 1.0, per_example: bool = True):
    """Control (b): random sign with the EXACT same error gate (>35 deg) and tanh(10*g)."""
    rng = rng or np.random.default_rng(1)
    t = TASKS[task]
    L = np.array(L0, float, copy=True)
    B = len(L)
    for _ in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        alone = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        ok = right(alone[..., -1], t, degrees=35.0)  # (B, E)
        if per_example:
            # Drop-in replacement: random +/- scale on wrong examples, 0 on right examples
            r = rng.choice([-scale, scale], size=(B, len(t), net.K))
            r = np.where(ok[..., None], 0.0, r)
            g = r.mean(1)
        else:
            # Random +/- scale per link whenever ANY example is wrong, 0 when ALL 4 are right
            any_wrong = (~ok).any(axis=1)  # (B,)
            r = rng.choice([-scale, scale], size=(B, net.K))
            g = np.where(any_wrong[:, None], r, 0.0)
        L = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)
    return L


def train_exact_adjoint(net: IsoNet, task: str, L0: np.ndarray, steps: int = 500,
                        rng: np.random.Generator | None = None, eta: float = 1.5,
                        mistune: float = 0.05, gated: bool = False, gain: float = 10.0):
    """Control (c): exact adjoint gradient on the same architecture & lengths."""
    rng = rng or np.random.default_rng(1)
    t = TASKS[task]
    L = np.array(L0, float, copy=True)
    B = len(L)
    stable_fracs = []
    for _ in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        alone = net.settle(M, net.start(B, rng, EXAMPLES), 160.0, tol=1e-5)
        grad, stable = batched_exact_grad(net, M, alone, L, t)
        stable_fracs.append(float(stable.mean()))
        if gated:
            ok = right(alone[..., -1], t, degrees=35.0)
            grad = np.where(ok[..., None], 0.0, grad)
        g = grad.mean(1)
        L = np.clip(L + eta * np.tanh(g * gain), net.L_min + 2.0, net.L_max - 2.0)
    return L, float(np.mean(stable_fracs))


def train_teacherless(net: IsoNet, L0: np.ndarray, mode: str = "lnV", steps: int = 450,
                      rng: np.random.Generator | None = None, eta: float = 1.5,
                      mistune: float = 0.05):
    """Control (d): pure unsupervised descent on ln V or V with NO teacher and NO error signal."""
    rng = rng or np.random.default_rng(1)
    L = np.array(L0, float, copy=True)
    B = len(L)
    for _ in range(steps):
        mist = mistune * rng.normal(size=(B, net.n)) if mistune else None
        M = net.matrix(L, mist)
        alone = net.settle(M, net.start(B, rng, EXAMPLES), 140.0, tol=1e-4)
        V, dlnV = net.energy_and_grad(alone, L)
        if mode == "lnV":
            g = -dlnV.mean(1)
        elif mode == "V":
            dV = dlnV * (V + 1e-18)
            g = -dV.mean(1)
        else:
            raise ValueError(mode)
        L = np.clip(L + eta * np.tanh(g * 10.0), net.L_min + 2.0, net.L_max - 2.0)
    return L


def verify_adjoint_fd(net: IsoNet):
    """Sanity-check batched_exact_grad against central finite differences on 1 random network."""
    rng = np.random.default_rng(7)
    L = init_lengths(net, rng, 1, lo=36.0, hi=74.0)
    M = net.matrix(L)
    u0 = net.start(1, rng, EXAMPLES)
    ua = net.settle(M, u0, 400.0, tol=1e-9)
    t = TASKS["XOR"]
    g_adj, stable = batched_exact_grad(net, M, ua, L, t)
    errs = []
    eps = 1e-3
    for k in range(0, net.K, 8):
        Lp = L.copy(); Lp[0, k] += eps
        Lm = L.copy(); Lm[0, k] -= eps
        up = net.settle(net.matrix(Lp), ua, 400.0, tol=1e-9)
        um = net.settle(net.matrix(Lm), ua, 400.0, tol=1e-9)
        loss_p = 0.5 * abs(up[0, :, -1] - t) ** 2
        loss_m = 0.5 * abs(um[0, :, -1] - t) ** 2
        fd = -(loss_p - loss_m) / (2 * eps)
        for e in range(4):
            if stable[0, e] and abs(fd[e]) > 1e-5:
                errs.append(abs(g_adj[0, e, k] - fd[e]) / abs(fd[e]))
    med = float(np.median(errs)) if errs else float("nan")
    print(f"[Sanity] Batched adjoint vs FD median rel err = {med:.2e} (n={len(errs)}, stable={stable.mean()*100:.0f}%)", flush=True)


def main():
    p = Params(thickness=0.020, motor=0.5)
    net = IsoNet(hidden=16, p=p)
    B = 24
    task = "XOR"

    verify_adjoint_fd(net)

    rng0 = np.random.default_rng(42)
    L0 = init_lengths(net, rng0, B, lo=36.0, hi=74.0)

    print("\n=== NULL-CONTROL BATTERY (XOR, H=16, fixed th=0.020, B=24, seed=42) ===", flush=True)

    # 0. Baseline: clean contrastive d(ln V)/dL (gated teacher >35 deg)
    t0 = time.time()
    L_base, _ = train(net, task, L0, steps=500, rng=np.random.default_rng(42))
    sc_base = score(net, task, L_base, starts=16)
    print(f"0. Baseline d(ln V)/dL (gated)    | 100%:{int((sc_base>0.99).sum()):2d}/{B} mean={sc_base.mean():.3f} | {summarize(L_base, net.lam)} | {time.time()-t0:.1f}s", flush=True)

    # a. Snapped random lengths (no learning)
    t0 = time.time()
    L_snap = np.round(2.0 * L0 / net.lam) * (net.lam / 2.0)
    sc_snap = score(net, task, L_snap, starts=16)
    print(f"a. Snapped random (no learning)   | 100%:{int((sc_snap>0.99).sum()):2d}/{B} mean={sc_snap.mean():.3f} | {summarize(L_snap, net.lam)} | {time.time()-t0:.1f}s", flush=True)

    # b1. Random sign per wrong example (exact same gate >35 deg + tanh, scale=1.0)
    t0 = time.time()
    L_r1 = train_random_sign(net, task, L0, steps=500, rng=np.random.default_rng(42), scale=1.0, per_example=True)
    sc_r1 = score(net, task, L_r1, starts=16)
    print(f"b1. Random sign/ex (same gate)    | 100%:{int((sc_r1>0.99).sum()):2d}/{B} mean={sc_r1.mean():.3f} | {summarize(L_r1, net.lam)} | {time.time()-t0:.1f}s", flush=True)

    # b2. Random sign/ex smaller scale (0.02, typical d(lnV)/dL magnitude)
    t0 = time.time()
    L_r2 = train_random_sign(net, task, L0, steps=500, rng=np.random.default_rng(42), scale=0.02, per_example=True)
    sc_r2 = score(net, task, L_r2, starts=16)
    print(f"b2. Random sign/ex (scale=0.02)   | 100%:{int((sc_r2>0.99).sum()):2d}/{B} mean={sc_r2.mean():.3f} | {summarize(L_r2, net.lam)} | {time.time()-t0:.1f}s", flush=True)

    # b3. Random sign/step (stops when all 4 right)
    t0 = time.time()
    L_r3 = train_random_sign(net, task, L0, steps=500, rng=np.random.default_rng(42), scale=1.0, per_example=False)
    sc_r3 = score(net, task, L_r3, starts=16)
    print(f"b3. Random walk (stop if 4/4 ok)  | 100%:{int((sc_r3>0.99).sum()):2d}/{B} mean={sc_r3.mean():.3f} | {summarize(L_r3, net.lam)} | {time.time()-t0:.1f}s", flush=True)

    # c1. Exact adjoint gradient (ungated, gain=100 because |exact_grad| ~ 1e-2)
    t0 = time.time()
    L_c1, st1 = train_exact_adjoint(net, task, L0, steps=500, rng=np.random.default_rng(42), gated=False, gain=100.0)
    sc_c1 = score(net, task, L_c1, starts=16)
    print(f"c1. Exact adjoint (ungated)       | 100%:{int((sc_c1>0.99).sum()):2d}/{B} mean={sc_c1.mean():.3f} (stable={st1*100:.0f}%) | {summarize(L_c1, net.lam)} | {time.time()-t0:.1f}s", flush=True)

    # c2. Exact adjoint gradient (same >35 deg gate, gain=100)
    t0 = time.time()
    L_c2, st2 = train_exact_adjoint(net, task, L0, steps=500, rng=np.random.default_rng(42), gated=True, gain=100.0)
    sc_c2 = score(net, task, L_c2, starts=16)
    print(f"c2. Exact adjoint (gated >35 deg) | 100%:{int((sc_c2>0.99).sum()):2d}/{B} mean={sc_c2.mean():.3f} (stable={st2*100:.0f}%) | {summarize(L_c2, net.lam)} | {time.time()-t0:.1f}s", flush=True)

    print("\n=== CONTROL (d): TEACHERLESS PURE DESCENT (NO TEACHER, NO ERROR SIGNAL) ===", flush=True)
    net2 = IsoNet(hidden=16, p=Params(omega=3.75, thickness=0.020, motor=0.5))
    for mode in ("lnV", "V"):
        t0 = time.time()
        L_u1 = train_teacherless(net, L0, mode=mode, steps=450, rng=np.random.default_rng(42))
        sc_u1 = score(net, task, L_u1, starts=16)
        L_u2 = train_teacherless(net2, L_u1, mode=mode, steps=450, rng=np.random.default_rng(43))
        sc_u2 = score(net2, task, L_u2, starts=16)
        print(f"d-{mode:3s} at ω1=3.00 (no teacher)    | XOR 100%:{int((sc_u1>0.99).sum()):2d}/{B} mean={sc_u1.mean():.3f} | {summarize(L_u1, net.lam)}", flush=True)
        print(f"d-{mode:3s} after ω->3.75 (no teacher) | XOR 100%:{int((sc_u2>0.99).sum()):2d}/{B} mean={sc_u2.mean():.3f} | {summarize(L_u2, net2.lam)} | {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
