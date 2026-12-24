"""C11 - where weighted rules can differ from L in direction: conflicts between patterns inside a string (no training, saved states only).
Exact fact: with per-example contributions -r' w_e delta_e and positive weights w_e, sign(g_w) = sign(g_L) on every string whose active
examples all push the same way (all delta_e of one sign). A direction difference between ANY positive-weight rule and L therefore needs a
'conflict': at least two active examples with opposite signs of delta on that string.
Descriptive (POST HOC) on the saved G8 states: how often strings are in conflict, whether every sign difference F vs L is a conflict,
and how each rule resolves conflicts (fraction of conflict strings whose net contribution points toward the harmonic l_m).
Usage: python -X utf8 c11_conflict_check.py <G8 dir experiments/g8_direction_size>"""
import sys, os, numpy as np
from scipy.optimize import brentq
G8 = sys.argv[1]
def P(*a): print(*a); sys.stdout.flush()
T, rho_, w, eta, gam = 30.65, 0.1, 3.0, 25/16, 0.25
C = T + 1j*w*rho_*eta; q = np.sqrt(rho_*(w**2 - 1j*w*gam)/C); q = -q if q.imag > 0 else q
k, kap = q.real, -q.imag; half = np.pi/k
def IJ(L):
    a, b = k*L, kap*L
    I = np.sinh(2*b)/(4*kap) + np.sin(2*a)/(4*k); J = .5*(np.cos(a)*np.sinh(b)/kap + np.cosh(b)*np.sin(a)/k)
    dI = .5*(np.cosh(2*b) + np.cos(2*a)); dJ = np.cos(a)*np.cosh(b) + .5*np.sin(a)*np.sinh(b)*(kap/k - k/kap)
    return I, J, dI, dJ
def r_and_dr(L):
    I, J, dI, dJ = IJ(L); return -J/I, -(dJ*I - J*dI)/I**2
cuts = np.array([brentq(lambda x_: IJ(x_)[1], (m + .3)*half, (m + .7)*half, xtol=1e-13) for m in range(1, 10)]); cuts = cuts[(cuts > 14) & (cuts < 178)]
Lm_of = lambda L: half*(np.searchsorted(cuts, L) + 1)
links = np.array([(i, 3 + kk) for i in range(3) for kk in range(16)] + [(3 + kk, 19) for kk in range(16)] + [(2, 19)])
inp = np.zeros(65, bool); inp[:48] = True
P("== Conflicts between patterns inside a string, saved G8 states (it 49, 99, 199, 499; 120 networks per arm; POST HOC) ==")
P(" conflict = at least two active examples whose delta (hence contribution -r' w delta, w > 0) have opposite signs on that string")
for rule in ('LL', 'FF'):
    Ls, cs, ct, ac, gLs, gFs = [], [], [], [], [], []
    for it in (49, 99, 199, 499):
        for s in (73129, 73139, 73141, 73156, 73167):
            z = np.load(os.path.join(G8, 'runs', f'{s}_{rule}.npz')); p = f'pre_update_{it}_'
            u_s, u_t = z[p + 'alone'], z[p + 'taught']
            a_s, b_s, a_t, b_t = u_s[..., links[:, 0]], u_s[..., links[:, 1]], u_t[..., links[:, 0]], u_t[..., links[:, 1]]
            cs.append(2*(a_s*b_s.conj()).real/(abs(a_s)**2 + abs(b_s)**2)); ct.append(2*(a_t*b_t.conj()).real/(abs(a_t)**2 + abs(b_t)**2))
            Ls.append(z[p + 'L']); ac.append(z[p + 'active']); gLs.append(z[p + 'gL']); gFs.append(z[p + 'gF'])
    L, c_s, c_t, act, gL, gF = map(np.concatenate, (Ls, cs, ct, ac, gLs, gFs))
    r, dr = r_and_dr(L); R = r[:, None, :]; Ds, Dt = 1 + R*c_s, 1 + R*c_t; d = (c_t - c_s)*act[:, :, None]
    pos, neg = (d > 0).any(1), (d < 0).any(1); conf = pos & neg; moving = np.abs(gL) > 1e-12
    eps = L - Lm_of(L)
    inward = lambda g: (np.sign(g)*np.sign(eps) < 0)
    gT1 = -dr*(d/Dt).mean(1); gLT_ = gT1                      # w = 1/D_t (T1 and LT share the weighting; LT keeps L's direction)
    dis = moving & (np.abs(gF) > 1e-12) & (np.sign(gF) != np.sign(gL))
    na = act.sum(1)
    P(f" [{rule} states] strings with d_L != 0: {int(moving.sum())}; in conflict: {conf[moving].mean():.3f}"
      f" (input strings {conf[moving & inp[None, :]].mean():.3f}, output side {conf[moving & ~inp[None, :]].mean():.3f})")
    P(f"     sign(g_F) != sign(g_L): {int(dis.sum())} strings, of which in conflict: {int((dis & conf).sum())} -> every direction difference is a conflict: {bool((dis <= conf).all())}")
    P(f"     conflict share by number of active examples (network-steps with 2/3/4 active): "
      + ", ".join(f"{j}: {conf[moving & (na[:, None] == j)].mean():.3f}" for j in (2, 3, 4) if (moving & (na[:, None] == j)).any()))
    P(f"     net contribution toward l_m, conflict strings: L {inward(gL)[moving & conf].mean():.3f}, F {inward(gF)[moving & conf].mean():.3f},"
      f" w = 1/D_t {inward(gT1)[moving & conf].mean():.3f} | conflict-free strings (all rules agree): {inward(gL)[moving & ~conf].mean():.3f}")
