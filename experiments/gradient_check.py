"""Phase 2A: exact steady-state (adjoint) gradient vs. the local contrastive ln V rule.   numpy only.

Sections
  A. exact adjoint gradient  -dL/dL_k  vs finite differences, and vs g_local (several conditions)
  B. continuum V(L, dphi) closed form, quantization positions, contrastive-flow zeros
  C. resonance probe (L = m*lambda/2): exact gradient and g_local near the 'hilltop'
Run:  python -m experiments.gradient_check [--quick]
"""
import sys
import numpy as np

P = dict(omega=3.0, motor=0.5, friction=0.05, amplitude=0.1, tension=30.65, density=0.1,
         air=0.25, inner=25 / 16, units=100, thickness=0.020)
LAM = 2 * np.pi / P['omega'] * np.sqrt(P['tension'] / P['density'])
MU, GAM, W, H_TH = P['motor'], P['friction'], P['omega'], P['thickness']
NF = 3  # nodes 0,1 inputs, 2 reference


# ------------------------------------------------------------------ string physics
def _zk(L, p):
    n, w = p['units'], p['omega']
    dx = np.asarray(L, float) / n
    kap = (p['tension'] + 1j * w * p['density'] * p['inner']) / dx
    z = np.arccos(1 - (w ** 2 - 1j * w * p['air']) * p['density'] * dx / (2 * kap) + 0j)
    return dx, kap, np.where(z.imag > 0, -z, z)


def sx(L, p=P):
    """(s_self, x_cross) of a unit-thickness string."""
    n = p['units']
    dx, kap, z = _zk(L, p)
    e = lambda m: np.exp(-1j * m * z)
    sn = 1 - e(2 * n)
    return kap * (e(1) * (1 - e(2 * (n - 1))) / sn - 1), kap * e(n - 1) * (1 - e(2)) / sn


def PR(L, p=P):
    """P(L), R(L): V = P(|ua|^2+|ub|^2) + 2 Re(R ua conj(ub))."""
    L = np.atleast_1d(np.asarray(L, float))
    n = p['units']
    dx, kap, z = _zk(L, p)
    z = z[:, None]
    j = np.arange(n + 1)
    sn = np.sin(z * n)
    a, b = np.sin(z * (n - j)) / sn, np.sin(z * j) / sn
    da, db = np.diff(a, axis=1), np.diff(b, axis=1)
    k = 0.25 * p['tension'] * p['amplitude'] ** 2 / dx[:, None]
    return (k * abs(da) ** 2).sum(1), (k * da * db.conj()).sum(1)


def dfd(f, L, rel=1e-5):
    """central finite difference d f / d L (f may be complex / tuple)."""
    h = rel * np.asarray(L, float)
    fp, fm = f(L + h), f(L - h)
    if isinstance(fp, tuple):
        return tuple((a - b) / (2 * h) for a, b in zip(fp, fm))
    return (fp - fm) / (2 * h)


# ------------------------------------------------------------------ network
def topology(H):
    out = NF + H
    links = [(i, NF + k) for i in range(NF) for k in range(H)] + [(NF + k, out) for k in range(H)] + [(2, out)]
    return np.array(links), out + 1


def build_M(L, links, n):
    s, x = sx(L)
    s, x = s * H_TH, x * H_TH
    M = np.zeros((n, n), complex)
    for k, (i, j) in enumerate(links):
        M[i, i] += s[k]; M[j, j] += s[k]; M[i, j] += x[k]; M[j, i] += x[k]
    return -1j / W * M


def residual(uf, M, uc, beta, t):
    u = np.concatenate([uc, uf])
    f = (M @ u)[NF:] + (MU * (1 - abs(uf) ** 2) - GAM) * uf
    f[-1] += beta * (t - uf[-1])
    return f


def jac(uf, M, beta):
    """Real-ified Jacobian of the free-node field w.r.t. (Re u, Im u); J = S + K (K antisymmetric = reactive)."""
    A = M[NF:, NF:] + np.diag(MU - GAM - 2 * MU * abs(uf) ** 2)
    A[-1, -1] -= beta
    B = np.diag(-MU * uf ** 2)
    Ap, Am = A + B, A - B
    return np.block([[Ap.real, -Am.imag], [Ap.imag, Am.real]])


def pack(c):
    return np.concatenate([c.real, c.imag])


def solve_eq(M, uc, beta, t, u0, tol=1e-12, iters=600):
    """Pseudo-transient continuation (backward Euler, growing dt) -> stable fixed point of du/dt=F."""
    u = u0.copy(); m = len(u); dt = 0.5
    r = np.linalg.norm(residual(u, M, uc, beta, t))
    for _ in range(iters):
        if r < tol:
            break
        J = jac(u, M, beta)
        d = np.linalg.solve(np.eye(2 * m) / dt - J, pack(residual(u, M, uc, beta, t)))
        un = u + d[:m] + 1j * d[m:]
        rn = np.linalg.norm(residual(un, M, uc, beta, t))
        if rn < r:
            u, r, dt = un, rn, min(dt * 2, 1e9)
        else:
            dt /= 2
            if dt < 1e-8:
                break
    J = jac(u, M, beta)
    return u, r < 1e-9 and np.linalg.eigvals(J).real.max() < 0


def free_state(M, uc, t, rng, m, tries=25):
    for _ in range(tries):
        u0 = 0.9 * np.exp(2j * np.pi * rng.random(m))
        u, ok = solve_eq(M, uc, 0.0, t, u0)
        if ok:
            return u
    return None


def taught_state(M, uc, t, beta, ua, steps=8):
    u = ua
    for j in range(1, steps + 1):
        u, ok = solve_eq(M, uc, beta * j / steps, t, u)
    return u, ok


# ------------------------------------------------------------------ exact adjoint gradient
def exact_grad(L, links, n, uc, t, ua, M=None):
    """-dLoss/dL_k with Loss = 1/2|u_out - t|^2 at the free steady state.
       J dx = -F_L dL  =>  dLoss/dL_k = -lam^T F_{L_k},  J^T lam = dLoss/dx."""
    M = build_M(L, links, n) if M is None else M
    m = n - NF
    J = jac(ua, M, 0.0)
    gx = np.zeros(2 * m); gx[m - 1] = (ua[-1] - t).real; gx[2 * m - 1] = (ua[-1] - t).imag
    lam = np.linalg.solve(J.T, gx)
    ds, dx_ = dfd(sx, L)
    u = np.concatenate([uc, ua])
    out = np.zeros(len(L))
    for k, (a, b) in enumerate(links):
        c = np.zeros(m, complex)
        f = -1j / W * H_TH
        if a >= NF: c[a - NF] += f * (ds[k] * u[a] + dx_[k] * u[b])
        if b >= NF: c[b - NF] += f * (ds[k] * u[b] + dx_[k] * u[a])
        out[k] = lam @ pack(c)          # = -dLoss/dL_k
    return out, J


def loss(L, links, n, uc, t, ua0):
    u, ok = solve_eq(build_M(L, links, n), uc, 0.0, t, ua0)
    return 0.5 * abs(u[-1] - t) ** 2


# ------------------------------------------------------------------ local observables
def energy_terms(u_full, L, links):
    a, b = u_full[links[:, 0]], u_full[links[:, 1]]
    Pp, Rr = PR(L)
    dP, dR = dfd(PR, L)
    sh, ab = abs(a) ** 2 + abs(b) ** 2, a * np.conj(b)
    V = Pp * sh + 2 * (Rr * ab).real
    dV = dP * sh + 2 * (dR * ab).real
    ds, dx_ = dfd(sx, L)
    # virtual-work (reactive+dissipative) bilinear form  Re[conj(u)^T dM/dL u] with the string's own endpoints
    dW = (H_TH / W) * ((ds.imag) * sh + 2 * dx_.imag * (np.conj(a) * b).real)
    return V, dV, dW


def cos_sign(a, b, thr=1e-3):
    cs = a @ b / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-300)
    msk = abs(a) > thr * abs(a).max()
    return cs, 100 * np.mean(np.sign(a[msk]) == np.sign(b[msk]))


def run_trial(rng, H, L, inputs, targets, beta, fd_links=0):
    links, n = topology(H); K = len(links); m = n - NF
    M = build_M(L, links, n)
    ex = np.zeros(K); gl = np.zeros(K); gV = np.zeros(K); gW = np.zeros(K)
    fd_err, ratio = [], []
    skipped = 0
    for inp, t in zip(inputs, targets):
        uc = np.array([inp[0], inp[1], 1.0], complex)
        ua = free_state(M, uc, t, rng, m)
        if ua is None:
            skipped += 1; continue
        ut, ok = taught_state(M, uc, t, beta, ua)
        e, _ = exact_grad(L, links, n, uc, t, ua, M)
        Va, dVa, dWa = energy_terms(np.concatenate([uc, ua]), L, links)
        Vt, dVt, dWt = energy_terms(np.concatenate([uc, ut]), L, links)
        ex += e
        gl += -(dVt / Vt - dVa / Va)
        gV += -(dVt - dVa)
        gW += (dWt - dWa)
        for k in rng.choice(K, fd_links, replace=False) if fd_links else []:
            h = 1e-5 * L[k]
            Lp, Lm = L.copy(), L.copy(); Lp[k] += h; Lm[k] -= h
            fd = -(loss(Lp, links, n, uc, t, ua) - loss(Lm, links, n, uc, t, ua)) / (2 * h)
            fd_err.append(abs(fd - e[k]) / (abs(e[k]) + 1e-12 * abs(e).max() + 1e-14))
    return ex, gl, gV, gW, fd_err, skipped


def lengths(rng, K, mode):
    if mode == 'random':
        return rng.uniform(1.0, 2.0, K) * LAM
    base = rng.choice([1.0, 1.5, 2.0], K)
    return (base + 0.01 * rng.choice([-1, 1], K)) * LAM


def tasks(rng, kind):
    if kind == 'binary':   # XOR, phases 0/180
        inp = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
        return [(complex(a), complex(b)) for a, b in inp], [-1, 1, 1, -1]
    ph = rng.uniform(0, 2 * np.pi, (4, 3))
    return [(np.exp(1j * r[0]), np.exp(1j * r[1])) for r in ph], list(np.exp(1j * ph[:, 2]))


def section_A(quick):
    H, nets = 6, (2 if quick else 5)
    print("\n=== A. exact adjoint gradient vs local rule (H=%d hidden, %d nets/cell, 4 examples summed) ===" % (H, nets))
    print("%-9s %-7s %-5s | %8s | %-26s %-26s %-26s | skip" % (
        "lengths", "task", "beta", "FDerr", "g_lnV cos / sign%", "g_V cos / sign%", "g_W cos / sign%"))
    for mode in ('random', 'resonant'):
        for kind in ('binary', 'phase'):
            for beta in (0.05, 2.0):
                rng = np.random.default_rng(1)
                R, fd, sk = [], [], 0
                for _ in range(nets):
                    K = len(topology(H)[0])
                    L = lengths(rng, K, mode)
                    inp, tg = tasks(rng, kind)
                    ex, gl, gv, gw, fe, s = run_trial(rng, H, L, inp, tg, beta, fd_links=2)
                    sk += s
                    if np.linalg.norm(ex) > 0:
                        R.append([cos_sign(ex, gl), cos_sign(ex, gv), cos_sign(ex, gw)]); fd += fe
                R = np.array(R)  # nets x 3 x 2
                mu = R.mean(0) if len(R) else np.full((3, 2), np.nan)
                print("%-9s %-7s %-5g | %8.1e | %+8.3f / %5.1f%%        %+8.3f / %5.1f%%        %+8.3f / %5.1f%%        | %d" % (
                    mode, kind, beta, np.median(fd) if fd else np.nan, mu[0, 0], mu[0, 1], mu[1, 0], mu[1, 1], mu[2, 0], mu[2, 1], sk))


# ------------------------------------------------------------------ B. continuum / quantization
def V_disc(L, dphi, p=P):
    Pp, Rr = PR(L, p)
    return Pp * 2 + 2 * (Rr * np.exp(-1j * dphi)).real     # ua=1, ub=e^{i dphi}: ua*conj(ub)=e^{-i dphi}


def V_cont(L, dphi, p=P):
    k = p['omega'] * np.sqrt(p['density'] / p['tension']); th = k * L / 2
    Kc = p['tension'] * p['amplitude'] ** 2 * k / 4
    E, O = th / np.cos(th) ** 2 - np.tan(th), th / np.sin(th) ** 2 + 1 / np.tan(th)
    return Kc * (np.cos(dphi / 2) ** 2 * E + np.sin(dphi / 2) ** 2 * O)


def section_B():
    print("\n=== B1. discrete V vs continuum closed form  V = K[cos^2(dphi/2) E + sin^2(dphi/2) O],  E=th sec^2 th - tan th, O=th csc^2 th + cot th ===")
    p0 = dict(P, air=0.0, inner=0.0)
    Ls = np.array([1.13, 1.31, 1.77, 2.21]) * LAM
    for d in (0.0, 1.0, np.pi / 2, np.pi):
        print("  dphi=%.3f  max rel err (lossless, N=100): %.2e" % (d, np.max(abs(V_disc(Ls, d, p0) / V_cont(Ls, d, p0) - 1))))
    print("\n=== B2. minimum of V inside each half-wave window: predicted L/lambda = n + th0, n+1-th0 with th0 = atan(sqrt|tan(dphi/2)|)/pi ===")
    grid = np.linspace(0.505, 1.995, 4000) * LAM
    print("  %-8s %-10s | lossless: argmin in (1,1.5)  (1.5,2) | lossy(actual params): (1,1.5)  (1.5,2)" % ("dphi", "predicted"))
    for d in (0.0, 0.5, np.pi / 2, 2.5, np.pi):
        t0 = np.arctan(np.sqrt(abs(np.tan(d / 2)))) / np.pi
        row = []
        for p in (p0, P):
            v = V_disc(grid, d, p)
            row += [grid[(grid > 1.0 * LAM) & (grid < 1.5 * LAM)][np.argmin(v[(grid > 1.0 * LAM) & (grid < 1.5 * LAM)])] / LAM,
                    grid[(grid > 1.5 * LAM) & (grid < 2.0 * LAM)][np.argmin(v[(grid > 1.5 * LAM) & (grid < 2.0 * LAM)])] / LAM]
        print("  %-8.3f %.3f/%.3f  |          %.3f        %.3f             |        %.3f   %.3f" % (d, 1 + t0, 2 - t0, *row))
    print("\n=== B3. contrastive 1-D flow g(L) = -(dlnV_taught/dL - dlnV_alone/dL), actual lossy V: zeros (L/lambda) and stability (dg/dL<0 => attractor) ===")
    Lg = np.linspace(0.6, 2.4, 40001) * LAM
    for dt_, da_ in ((0.0, np.pi), (np.pi, 0.0), (0.0, np.pi / 2), (np.pi, np.pi / 2), (np.pi / 2, 0.0), (np.pi / 2, np.pi)):
        lnv = lambda d: np.gradient(np.log(V_disc(Lg, d)), Lg)
        g = -(lnv(dt_) - lnv(da_))
        idx = np.where(np.sign(g[:-1]) * np.sign(g[1:]) < 0)[0]
        zs = ["%.3f(%s)" % (Lg[i] / LAM, 'attr' if g[i] > 0 else 'REP') for i in idx if abs(g[i] - g[i + 1]) < 5 * np.median(abs(g))]
        print("  taught dphi=%.2f alone dphi=%.2f : %s" % (dt_, da_, ' '.join(zs)))


# ------------------------------------------------------------------ C. resonance probe
def section_C():
    print("\n=== C. resonance probe: one string L_k = (m/2)lambda + delta, rest random; XOR, beta=0.05; mean over 4 examples ===")
    H = 6
    links, n = topology(H); K = len(links); m = n - NF
    rng = np.random.default_rng(3)
    L0 = rng.uniform(1.0, 2.0, K) * LAM
    k = NF * H  # first hidden->out link
    inp, tg = tasks(rng, 'binary')
    print("  %-7s %-8s | %-12s %-12s %-12s %-12s" % ("m/2", "delta/lam", "exact", "g_lnV", "|s|", "|dlnV_a/dL|"))
    for mh in (2, 3, 4):
        L = L0.copy(); L[k] = mh * 0.5 * LAM
        M0 = build_M(L, links, n)
        u0s = []
        for i, t in zip(inp, tg):
            uc = np.array([i[0], i[1], 1.0], complex); u0s.append(free_state(M0, uc, t, rng, m))
        for dl in (-0.05, -0.01, -0.002, 0.0, 0.002, 0.01, 0.05):
            L = L0.copy(); L[k] = (mh * 0.5 + dl) * LAM
            M = build_M(L, links, n)
            ex = gl = da = 0.0
            for (i, t), u0 in zip(zip(inp, tg), u0s):
                if u0 is None: continue
                uc = np.array([i[0], i[1], 1.0], complex)
                ua, ok = solve_eq(M, uc, 0.0, t, u0)
                ut, _ = taught_state(M, uc, t, 0.05, ua)
                e, _ = exact_grad(L, links, n, uc, t, ua, M)
                Va, dVa, _ = energy_terms(np.concatenate([uc, ua]), L, links)
                Vt, dVt, _ = energy_terms(np.concatenate([uc, ut]), L, links)
                ex += e[k]; gl += -(dVt[k] / Vt[k] - dVa[k] / Va[k]); da += abs(dVa[k] / Va[k])
            print("  %-7g %+8.3f | %+12.3e %+12.3e %12.3f %12.3e" % (mh * 0.5, dl, ex / 4, gl / 4, abs(sx(L[k])[0]) * H_TH, da / 4))
        print()


if __name__ == '__main__':
    quick = '--quick' in sys.argv
    print("lambda = %.4f   N=%d   a-priori: only L, V(L), M(L) are used" % (LAM, P['units']))
    section_A(quick)
    section_B()
    section_C()
