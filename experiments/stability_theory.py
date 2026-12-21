"""Phase 3: stability of the fixed points r'(L*)=0 of the contrastive length rule.   numpy only.

S1  r(L)=R/P: closed form, r*=-(-1)^m, r''(L*)=(-1)^m k^2 at L*=m*lambda/2 (checked on the discrete string)
S2  mean drift <g>(L) for a distribution of taught correlations c_m around the free one c_s
    -> first-order (bias) term vs. second-order (Jensen / variance) term; which harmonics are attractors
S3  discrete map L' = L + eta*tanh(10 g): multiplier mu = 1 - 10*eta*kappa, kappa = -d<g>/dL at L*
S4  how much of the g_lnV vs exact-gradient mismatch is K (J != J^T) and how much is the observable
Run: python -m experiments.stability_theory
"""
import numpy as np
from experiments.gradient_check import (P, LAM, PR, dfd, topology, build_M, free_state, taught_state,
                                   exact_grad, energy_terms, jac, pack, sx, NF, W, H_TH, tasks, lengths)

K0 = P['omega'] * np.sqrt(P['density'] / P['tension'])      # wavenumber k
P0 = dict(P, air=0.0, inner=0.0)                              # lossless limit


def r_of_L(L, p):
    Pp, Rr = PR(L, p)
    return Rr / Pp


def S1():
    print("=== S1. r=R/P  (lossless closed form: r = -2(phi cos phi + sin phi)/(2 phi + sin 2phi), phi=kL) ===")
    print("  m   L*/lam | r*(disc)  -(-1)^m | r''(disc)   (-1)^m k^2  | lossy: Re r*   Re r''   argmax/min shift (lam)")
    for m in (2, 3, 4, 5):
        Ls = 0.5 * m * LAM
        h = 1e-3 * LAM
        row = []
        for p in (P0, P):
            Lg = Ls + np.linspace(-0.08, 0.08, 4001) * LAM
            r = r_of_L(Lg, p).real
            i = np.argmin(r) if m % 2 == 0 else np.argmax(r)       # extremum of r nearest to m*lam/2
            r2 = (r_of_L(Ls + h, p) - 2 * r_of_L(Ls, p) + r_of_L(Ls - h, p)).real / h ** 2
            row.append((r_of_L(Ls, p).real[0], r2[0], (Lg[i] - Ls) / LAM))
        phi = K0 * Ls
        rc = -2 * (phi * np.cos(phi) + np.sin(phi)) / (2 * phi + np.sin(2 * phi))
        print("  %d  %5.2f  | %+7.4f  %+7.4f  | %+9.5f  %+9.5f   | %+7.4f %+9.5f  %+.4f   (closed form r*=%+.4f)" % (
            m, m / 2, row[0][0], -(-1) ** m, row[0][1], (-1) ** m * K0 ** 2, row[1][0], row[1][1], row[1][2], rc[0] if hasattr(rc, '__len__') else rc))


def dlnV(L, c, p):
    """d lnV/dL for equal-amplitude ends with correlation c=cos(dphi) (a=1, b=e^{i dphi}), ends frozen."""
    ph = np.arccos(np.clip(c, -1, 1))
    def lnV(Lx):
        Pp, Rr = PR(Lx, p)
        return np.log(2 * Pp + 2 * (Rr * np.exp(-1j * ph)).real)
    return dfd(lnV, L)


def mean_g(L, cs, cms, wts, p):
    return -(sum(w * dlnV(L, cm, p) for cm, w in zip(cms, wts)) - dlnV(L, cs, p))


def S2(p=P):
    print("\n=== S2. mean drift <g>(L) = -(<dlnV(c_m)> - dlnV(c_s)); zero near m*lam/2 and its stability (attr / REP) ===")
    print("  <g> ~ eps*r''*[ -<d>/(1+r c)^2 + r*var/(1+r c)^3 ],  d=c_m-c_s   (r=-1 even m, r=+1 odd m)")
    sc = [("zero-mean noise   c_s=0.3  d=+-0.3", 0.3, [0.0, 0.6], [.5, .5]),
          ("zero-mean noise   c_s=-0.4 d=+-0.3", -0.4, [-0.7, -0.1], [.5, .5]),
          ("teacher raises c  c_s=0.3  d=+0.3", 0.3, [0.6], [1.]),
          ("teacher lowers c  c_s=0.3  d=-0.3", 0.3, [0.0], [1.]),
          ("one-sided at lock c_s=0.95 d=-0.2", 0.95, [0.75], [1.]),
          ("one-sided at lock c_s=-0.95 d=+0.2", -0.95, [-0.75], [1.]),
          ("symm. noise near  c_s=0.9  d=+-0.1 (clip)", 0.9, [0.8, 1.0], [.5, .5])]
    print("  %-44s | %s" % ("scenario", "  ".join("m=%d(L=%.1fl)" % (m, m / 2) for m in (2, 3, 4, 5))))
    for name, cs, cms, wts in sc:
        out = []
        for m in (2, 3, 4, 5):
            Lg = (0.5 * m + np.linspace(-0.12, 0.12, 6001)) * LAM
            g = mean_g(Lg, cs, cms, wts, p)
            idx = np.where(np.sign(g[:-1]) * np.sign(g[1:]) < 0)[0]
            idx = [i for i in idx if abs(g[i] - g[i + 1]) < 5 * np.median(abs(g))]
            j = min(idx, key=lambda i: abs(Lg[i] - 0.5 * m * LAM)) if idx else None
            out.append("%+.3f %-4s" % ((Lg[j] / LAM - m / 2), 'attr' if g[j] > g[j + 1] else 'REP') if j is not None else "  none     ")
        print("  %-44s | %s" % (name, "   ".join(out)))


def S3():
    print("\n=== S3. discrete map  L' = L + eta*tanh(10 g),  g ~ -kappa*eps  =>  mu = 1 - 10*eta*kappa ===")
    eta = 1.5
    print("  k^2 = %.5f /length^2 ;  10*eta*k^2 = %.4f ;  r'' = (-1)^m k^2 so kappa = k^2 * A* (A* = effective <(c_m-c_s)/((1+r c_m)(1+r c_s))>)" % (K0 ** 2, 10 * eta * K0 ** 2))
    print("  monotone convergence : 0 < A* < 1/(10 eta k^2) = %.2f" % (1 / (10 * eta * K0 ** 2)))
    print("  damped oscillation   : %.2f < A* < %.2f" % (1 / (10 * eta * K0 ** 2), 2 / (10 * eta * K0 ** 2)))
    print("  period-2 limit cycle : A* > %.2f, amplitude <= eta/2 = %.2f length units = %.4f lambda" % (2 / (10 * eta * K0 ** 2), eta / 2, eta / 2 / LAM))
    for A in (0.5, 2.0, 3.0, 6.0):
        kap = K0 ** 2 * A; e = 0.3; tr = []
        for _ in range(60):
            e = e - eta * np.tanh(10 * kap * e); tr.append(e)
        print("  A*=%.1f  mu=%+.3f  -> eps after 58,59,60 steps: %+.4f %+.4f %+.4f  (|eps|/lam = %.4f)" % (A, 1 - 10 * eta * kap, tr[-3], tr[-2], tr[-1], abs(tr[-1]) / LAM))


def S4(nets=4, H=6):
    print("\n=== S4. split of the g_lnV-vs-exact mismatch: K (adjoint J^-T vs EP J^-1) and observable (lnV vs EP-ideal) ===")
    rng = np.random.default_rng(5)
    res = []
    links, n = topology(H); m = n - NF
    for _ in range(nets):
        L = lengths(rng, len(links), 'random'); inp, tg = tasks(rng, 'binary'); M = build_M(L, links, n)
        ex = ep = gl = gv = 0
        for i, t in zip(inp, tg):
            uc = np.array([i[0], i[1], 1.0], complex)
            ua = free_state(M, uc, t, rng, m)
            if ua is None: continue
            ut, _ = taught_state(M, uc, t, 0.05, ua)
            e, J = exact_grad(L, links, n, uc, t, ua, M)
            gx = np.zeros(2 * m); gx[m - 1] = (ua[-1] - t).real; gx[2 * m - 1] = (ua[-1] - t).imag
            lam_ep = np.linalg.solve(J, gx)                      # EP-ideal "adjoint": J^-1 instead of J^-T
            ds, dx_ = dfd(sx, L); u = np.concatenate([uc, ua]); epk = np.zeros(len(L))
            for k, (a, b) in enumerate(links):
                c = np.zeros(m, complex); f = -1j / W * H_TH
                if a >= NF: c[a - NF] += f * (ds[k] * u[a] + dx_[k] * u[b])
                if b >= NF: c[b - NF] += f * (ds[k] * u[b] + dx_[k] * u[a])
                epk[k] = lam_ep @ pack(c)
            Va, dVa, _ = energy_terms(np.concatenate([uc, ua]), L, links)
            Vt, dVt, _ = energy_terms(np.concatenate([uc, ut]), L, links)
            ex = ex + e; ep = ep + epk; gl = gl + (-(dVt / Vt - dVa / Va)); gv = gv + (-(dVt - dVa))
        if np.ndim(ex) == 0: continue
        cs = lambda a, b: a @ b / (np.linalg.norm(a) * np.linalg.norm(b))
        res.append([cs(ex, ep), cs(ep, gl), cs(ep, gv), cs(ex, gl), cs(ex, gv)])
    r = np.array(res).mean(0)
    print("  cos(exact, EP-ideal)   [effect of K != 0]          = %+.3f" % r[0])
    print("  cos(EP-ideal, g_lnV)   [effect of observable lnV]  = %+.3f" % r[1])
    print("  cos(EP-ideal, g_V)     [observable V (no log)]      = %+.3f" % r[2])
    print("  cos(exact, g_lnV) = %+.3f ;  cos(exact, g_V) = %+.3f   (mean over %d nets)" % (r[3], r[4], len(res)))


if __name__ == '__main__':
    S1(); S2(P0); S2(P); S3(); S4()
