"""C11.3 - independent numerical verification of saved runs (no training, no import of the model or of CG's code).
(1) Re-evaluates the final lengths of each condition with my own integrator on the G8 evaluation (default_rng(99) starts, 16 x 4 trials,
    240 s, strict 45 deg) and compares with the archived hits and angles. Impedances: exact (default) or my own rebuild of the model's
    6000-point tables (--tables), to separate table effects from integration.
(2) Rebuilds the update step of each condition at every saved snapshot from the saved states (lengths, free and taught states, teacher
    gate) with my own implementation of the rule formulas and my own rebuild of the r, r' tables, and compares with the archived step.
Condition formulas: G8 (LL, LF, FL, FF) as in g8_run.py. This script was used only to validate the method on G8 (seed 73129). Its G9
branches follow my earlier draft (G9_design_draft.md) and are NOT the frozen G9 formulas: the G9 verification is c11_verify_g9.py.
Usage: python -X utf8 c11_verify_runs.py <run dir with runs/> <seed> <cond,cond,...> [--tables]"""
import sys, os, time, numpy as np
RUN, SEED, CONDS = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(','); TABLES = '--tables' in sys.argv
def P(*a): print(*a); sys.stdout.flush()
# ---- string physics (parameters of isonet/params.py as used by G7/G8) ----
T, rho, w, eta, gam, hth = 30.65, 0.1, 3.0, 25/16, 0.25, 0.02
C = T + 1j*w*rho*eta; q = np.sqrt(rho*(w**2 - 1j*w*gam)/C); q = -q if q.imag > 0 else q
co = (-1j/w)*hth*C*q
Lg = np.linspace(12.0, 180.0, 6000)                                   # my rebuild of the model's tables (same grid and formulas)
s_g, x_g = -co/np.tan(q*Lg), co/np.sin(q*Lg)
a_, b_ = q.real*Lg, q.imag*Lg
sinhc = lambda x_: np.divide(np.sinh(x_), x_, out=np.ones_like(x_), where=x_ != 0)
Ig = Lg/2*(sinhc(2*b_) + np.sinc(2*a_/np.pi)); Jg = Lg/2*(np.cos(a_)*sinhc(b_) + np.cosh(b_)*np.sinc(a_/np.pi))
pref = np.abs(q/np.sin(q*Lg))**2                                        # T A^2/4 omitted: it cancels in r and r'
Pg, Rg = pref*Ig, -pref*Jg; dPg, dRg = np.gradient(Pg, Lg), np.gradient(Rg, Lg)
def imp(L):
    if TABLES:
        it_ = lambda tab: np.interp(L, Lg, tab.real) + 1j*np.interp(L, Lg, tab.imag)
        return it_(s_g), it_(x_g)
    return -co/np.tan(q*L), co/np.sin(q*L)
def r_tab(L):
    Pp, Rr, dP, dR = (np.interp(L, Lg, t_) for t_ in (Pg, Rg, dPg, dRg)); return Rr/Pp, (dR*Pp - Rr*dP)/Pp**2
EX = np.array([[1, 1, 1], [1, -1, 1], [-1, 1, 1], [-1, -1, 1]], float); ANS = np.array([-1, 1, 1, -1.])
links = np.array([(i, 3 + k) for i in range(3) for k in range(16)] + [(3 + k, 19) for k in range(16)] + [(2, 19)])
def starts99(n_nets):
    r_ = np.random.default_rng(99); ini = 0.9*np.exp(2j*np.pi*r_.random((16, n_nets, 4, 17)))
    return ini.transpose(1, 0, 2, 3).reshape(n_nets, 64, 17)          # trial index = start*4 + example, as in g8_run.py
def settle(s, b, ini, steps=round(240/0.18)):
    """Star network (16 hidden + 1 output; inputs and reference forced); explicit Euler with 0.5*dt = 0.09, as the model."""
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
# ---- rule formulas ----
def bisect_K(A, goal):
    lo, hi = np.zeros(len(A)), np.full(len(A), 1e6)
    for _ in range(200):
        K = (lo + hi)/2; low = (1.5*np.tanh(K[:, None]*A)).sum(1) < goal; lo[low] = K[low]; hi[~low] = K[~low]
    return (lo + hi)/2
def steps_of(cond, L, ua, ut):
    r, dr = r_tab(L); R = r[:, None, :]
    a_s, b_s, a_t, b_t = ua[..., links[:, 0]], ua[..., links[:, 1]], ut[..., links[:, 0]], ut[..., links[:, 1]]
    c_s = 2*(a_s*b_s.conj()).real/(abs(a_s)**2 + abs(b_s)**2 + 1e-30); c_t = 2*(a_t*b_t.conj()).real/(abs(a_t)**2 + abs(b_t)**2 + 1e-30)
    dl = c_t - c_s; Ds = 1 + R*c_s; Dt = Ds + R*dl
    gL = -dr*dl.mean(1)
    gF = -dr*(dl/(Ds**2 + 1e-30) - (R*dl**2)/(Ds**2*Dt + 1e-30)).mean(1)            # = -r'<delta/(D_s D_t)>, written as the model's A1 + A2
    dL, dF = 1.5*np.tanh(10*gL), 1.5*np.tanh(10*gF)
    if cond == 'LL': return dL, gL, gF
    if cond == 'FF': return dF, gL, gF
    if cond == 'LF': return np.sign(dL)*np.abs(dF), gL, gF
    if cond == 'FL': return np.sign(dF)*np.abs(dL), gL, gF
    if cond == 'T1': return 1.5*np.tanh(10*(-dr*(dl/Dt).mean(1))), gL, gF
    W = {'LM': np.ones_like(Ds), 'LS': 1/Ds, 'LT': 1/Dt, 'LR': Dt, 'LI': (Dt < Ds).astype(float)}
    if cond not in W: raise SystemExit(f"condition {cond}: formula not implemented here (LSH needs the saved permutations; align with the frozen protocol)")
    A = 10*np.abs(-dr*(dl*W[cond]).mean(1)); goal = np.abs(dF).sum(1); K = bisect_K(A, goal)
    return np.where(goal[:, None] > 0, np.sign(dL)*1.5*np.tanh(K[:, None]*A), 0.), gL, gF
# ---- (1) re-evaluation ----
t0 = time.time(); Z = {c_: np.load(os.path.join(RUN, 'runs', f'{SEED}_{c_}.npz')) for c_ in CONDS}
X = np.concatenate([Z[c_]['L_final'] for c_ in CONDS]); nn = len(Z[CONDS[0]]['L_final'])
zf = settle(*imp(X), np.tile(starts99(nn), (len(CONDS), 1, 1)))
ang = np.rad2deg(np.abs(np.angle(zf))); hits = ang < 45
P(f"== (1) seed {SEED}: re-evaluation of the final lengths with my integrator ({'my rebuilt 6000-point tables' if TABLES else 'exact impedances'}) ==")
P("   condition  perfect (mine / archive)  trial decisions different  max |angle - archived| (deg)")
tot_diff = 0
for i, c_ in enumerate(CONDS):
    sl = slice(i*nn, (i + 1)*nn); ha, aa = Z[c_]['hits'], Z[c_]['angles']
    nd = int((hits[sl] != ha).sum()); tot_diff += nd
    P(f"   {c_:6s}      {int(hits[sl].all(1).sum()):3d} / {int(ha.all(1).sum()):3d}                  {nd:5d} of {ha.size}             {np.abs(ang[sl] - aa).max():.2e}")
P(f"   ({time.time() - t0:.0f}s)")
# ---- (2) step reconstruction ----
P(f"== (2) seed {SEED}: update steps rebuilt from the saved states (my tables and formulas) vs the archived step ==")
P("   condition  snapshot   max|step - archived|   max|gL - archived|   max|gF - archived|   sign mismatches (|step| > 1e-9) / at rounding level")
for c_ in CONDS:
    z_ = Z[c_]; its = sorted({int(k.split('_')[2]) for k in z_.files if k.startswith('pre_update_') and k.endswith('_step')})
    for it in its:
        p_ = f'pre_update_{it}_'
        st, gL, gF = steps_of(c_, z_[p_ + 'L'], z_[p_ + 'alone'], z_[p_ + 'taught'])
        sa = z_[p_ + 'step']
        P(f"   {c_:6s}     it {it:3d}     {np.abs(st - sa).max():.2e}            {np.abs(gL - z_[p_ + 'gL']).max():.2e}           {np.abs(gF - z_[p_ + 'gF']).max():.2e}"
          f"         {int(((np.sign(st) != np.sign(sa)) & (np.maximum(abs(st), abs(sa)) > 1e-9)).sum())} / {int(((np.sign(st) != np.sign(sa)) & (np.maximum(abs(st), abs(sa)) <= 1e-9)).sum())}")
