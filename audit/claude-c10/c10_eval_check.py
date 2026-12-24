"""C10 - independent re-evaluation of saved G7/G8 lengths (no training): my own NumPy integrator with exact impedances
(no interpolation tables, no import of Astra's code or the model). Reproduces Astra's scores and adds impedance-level
decompositions that the bundle does not contain (post hoc, exploratory).
Usage: python -X utf8 c10_eval_check.py <bundle dir audit/astra-g5-g8>"""
import sys, os, time, numpy as np
from scipy.optimize import brentq
BUN = sys.argv[1]
T, rho, w, eta, gam, hth = 30.65, 0.1, 3.0, 25/16, 0.25, 0.02
C = T + 1j*w*rho*eta; q = np.sqrt(rho*(w**2 - 1j*w*gam)/C); q = -q if q.imag > 0 else q
k, kap = q.real, -q.imag; lam0 = 2*np.pi*np.sqrt(T/rho)/w; half = np.pi/k
J = lambda L: .5*(np.cos(k*L)*np.sinh(kap*L)/kap + np.cosh(kap*L)*np.sin(k*L)/k)
cuts = np.array([brentq(J, (m + .3)*half, (m + .7)*half, xtol=1e-13) for m in range(1, 10)]); cuts = cuts[(cuts > 14) & (cuts < 178)]
basin = lambda L: np.searchsorted(cuts, L) + 1
snap = lambda L: np.minimum(178, half*basin(L))
co = (-1j/w)*hth*C*q
imp = lambda L: (-co/np.tan(q*L), co/np.sin(q*L))          # self (diagonal) and cross coefficient of each string
EX = np.array([[1, 1, 1], [1, -1, 1], [-1, 1, 1], [-1, -1, 1]], float); ANS = np.array([-1, 1, 1, -1.])
def starts99(n):
    r = np.random.default_rng(99); ini = 0.9*np.exp(2j*np.pi*r.random((16, 24, 4, 17)))
    return np.tile(ini.transpose(1, 0, 2, 3).reshape(24, 64, 17), (n//24, 1, 1))
def settle(s, b, ini, steps=round(240/0.18)):
    """Star network: 16 hidden + 1 output oscillator, inputs fixed; explicit Euler, factor 0.5*dt = 0.09 (as the model)."""
    n = len(s); out = np.empty((n, 64), complex)
    for c0 in range(0, n, 120):
        sl = slice(c0, min(n, c0 + 120)); ss, bb, m_ = s[sl], b[sl], min(n, c0 + 120) - c0
        dh = ss[:, :64].reshape(m_, 4, 16).sum(1)[:, None, :]; do = ss[:, 48:].sum(1)[:, None]
        drv = np.einsum('ei,nij->nej', EX, bb[:, :48].reshape(m_, 3, 16))[:, np.arange(64) % 4, :]
        dro = bb[:, 64][:, None]; cc = bb[:, 48:64][:, None, :]
        h = ini[sl, :, :16].copy(); o = ini[sl, :, 16].copy()
        for _ in range(steps):
            f = dro + (h*cc).sum(-1)
            h = h + 0.09*(drv + dh*h + cc*o[..., None] + (0.45 - 0.5*(h.real**2 + h.imag**2))*h)
            o = o + 0.09*(f + do*o + (0.45 - 0.5*(o.real**2 + o.imag**2))*o)
        out[sl] = o
    return out*np.tile(ANS, 16)
strict = lambda z: (z.real > np.abs(z.imag)).all(1)
cmp = np.load(os.path.join(BUN, 'compact.npz')); arm = cmp['arm']; ARMS = ('LL', 'LF', 'FL', 'FF', 'L', 'F', 'S', 'P', 'R')
def P(*a): print(*a); sys.stdout.flush()
t0 = time.time(); X = cmp['final_lengths']; ini = starts99(len(X))
sF, bF = imp(X); zf = settle(sF, bF, ini)
ang = np.rad2deg(np.abs(np.angle(zf)))
P("== A. Re-evaluation of the 1080 final networks (seed-99 starts, exact impedances) ==")
P(f" strict (45 deg) trial decisions different from the archive: {int(((ang < 45) != (cmp['archive_angles'] < 45)).sum())} of {ang.size}; "
  f"max |angle - archived| = {np.abs(ang - cmp['archive_angles']).max():.2e} deg; vs Astra's recomputed outputs: max |z - z_Astra| = {np.abs(zf - cmp['final']).max():.1e}  ({time.time() - t0:.0f}s)")
P(" strict networks: " + ", ".join(f"{a} {int(strict(zf[arm == a]).sum())}" for a in ARMS) + "; sign-correct networks: " + ", ".join(f"{a} {int((zf[arm == a].real > 0).all(1).sum())}" for a in ARMS))
XP = snap(X); sP, bP = imp(XP); zp = settle(sP, bP, ini)
zi = settle(*imp(snap(cmp['initial_lengths'])), ini)
P(" projected to the harmonic of each basin: " + ", ".join(f"{a} {int(strict(zp[arm == a]).sum())} (+{int((strict(zp[arm == a]) & ~strict(zf[arm == a])).sum())}/-{int((~strict(zp[arm == a]) & strict(zf[arm == a])).sum())})" for a in ARMS))
P(" projected initial lengths (no training): " + ", ".join(f"{a} {int(strict(zi[arm == a]).sum())}" for a in ARMS)
  + f";  max|z - Astra| final-proj {np.abs(zp - cmp['project']).max():.1e}, initial-proj {np.abs(zi - cmp['initial_project']).max():.1e}")
r2 = np.random.default_rng(20261224); init = 0.9*np.exp(2j*np.pi*r2.random((2, 120, 64, 17))); ini2 = np.vstack([init[0]]*4 + [init[1]]*5)
zn = settle(sF, bF, ini2); znp = settle(sP, bP, ini2)
P(" fresh starts (stream 20261224): final " + ", ".join(f"{a} {int(strict(zn[arm == a]).sum())}" for a in ARMS[:7]) + " | projected " + ", ".join(f"{a} {int(strict(znp[arm == a]).sum())}" for a in ARMS[:7])
  + f";  max|z - Astra| {np.abs(zn - cmp['new_final']).max():.1e}, {np.abs(znp - cmp['new_project']).max():.1e}")
P(" sign-correct trials with fresh starts: " + ", ".join(f"{a} {int((zn[arm == a].real > 0).sum())}/7680" for a in ('LL', 'LF', 'FL', 'FF', 'L', 'F', 'S')))

P("\n== B. Astra's partial interventions (bundle: breakdown.json) reproduced, G8 cells and G7 L, F ==")
sel = np.isin(arm, ('LL', 'LF', 'FL', 'FF', 'L', 'F')); Xs, XPs, ini_s, a_s = X[sel], XP[sel], ini[sel], arm[sel]
s0, b0 = sF[sel], bF[sel]; s1, b1 = sP[sel], bP[sel]
mix = lambda L48, Lout: np.column_stack((L48, Lout))
conds = {
    'inputs (48 input-side strings projected)': imp(mix(XPs[:, :48], Xs[:, 48:])),
    'output (17 output-side strings projected)': imp(mix(Xs[:, :48], XPs[:, 48:])),
    'halfdist (every string halfway)': imp((Xs + XPs)/2),
    'project_im (Re final + i Im harmonic)': (s0.real + 1j*s1.imag, b0.real + 1j*b1.imag),
    'project_re (Re harmonic + i Im final)': (s1.real + 1j*s0.imag, b1.real + 1j*b0.imag),
}
base = strict(settle(s0, b0, ini_s))
for name, (s_, b_) in conds.items():
    zz = strict(settle(s_, b_, ini_s))
    P(f" {name:44s}: " + ", ".join(f"{a} {int(zz[a_s == a].sum())}" for a in ('LL', 'LF', 'FL', 'FF', 'L', 'F')))

P("\n== C. New decomposition (post hoc, exploratory): which part of the impedance carries the recovery? ==")
P(" each string has a self term s (enters the diagonal: Re = damping, Im = frequency pull) and a cross term B (coupling).")
P(" 'phase' = keep |.| of the final length, take arg of the harmonic; 'modulus' = the reverse.")
ph = lambda a, b: np.abs(a)*np.exp(1j*np.angle(b))
new = {
    'full projection (reference)': (s1, b1),
    'self only (s harmonic, B final)': (s1, b0),
    'cross only (B harmonic, s final)': (s0, b1),
    'phase only, s and B': (ph(s0, s1), ph(b0, b1)),
    'modulus only, s and B': (ph(s1, s0), ph(b1, b0)),
    'phase of B only (|B|, s final)': (s0, ph(b0, b1)),
    'phase of s only (|s|, B final)': (ph(s0, s1), b0),
    'Im(s) only to harmonic (Re s, B final)': (s0.real + 1j*s1.imag, b0),
}
for name, (s_, b_) in new.items():
    zz = strict(settle(s_, b_, ini_s))
    P(f" {name:44s}: " + ", ".join(f"{a} {int(zz[a_s == a].sum())} (+{int((zz & ~base)[a_s == a].sum())}/-{int((~zz & base)[a_s == a].sum())})" for a in ('LL', 'LF', 'FL', 'FF', 'L', 'F')))
P("\n== D. Which strings carry the recovery? (post hoc; lengths projected only for the named subset) ==")
mb = basin(Xs); typ_in = np.zeros(65, bool); typ_in[:48] = True
subsets = {'m=2 strings only': mb == 2, 'm>=3 strings only': mb >= 3, 'input-side m=2 only': (mb == 2) & typ_in[None, :],
           'input-side m>=3 only': (mb >= 3) & typ_in[None, :], 'ref->output string only': np.tile(np.arange(65) == 64, (len(Xs), 1)),
           'hidden->output strings only': np.tile((np.arange(65) >= 48) & (np.arange(65) < 64), (len(Xs), 1)),
           'everything except ref->output': np.tile(np.arange(65) != 64, (len(Xs), 1))}
for name, msk in subsets.items():
    zz = strict(settle(*imp(np.where(msk, XPs, Xs)), ini_s))
    P(f" {name:44s}: " + ", ".join(f"{a} {int(zz[a_s == a].sum())}" for a in ('LL', 'LF', 'FL', 'FF', 'L', 'F')))
P(f"\n total time {time.time() - t0:.0f}s")
