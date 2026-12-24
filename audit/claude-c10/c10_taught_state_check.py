"""C10b - mathematical basis of the taught-state weighting, and one-step map of the weighting family (POST HOC).
Part 1 (exact algebra, no data): the relative contrasts C_alpha = <((D_t/D_s)^alpha - 1)/alpha> (P: alpha=1, F: alpha->0, T: alpha=-1),
their per-example weights, the Itakura-Saito decompositions, exchange symmetry, and the sign of the extra terms inside each basin.
Part 2 (saved states, one step): per-example weights w = D_s^-a D_t^-b for a,b in {0,1,2}, used (i) as sizes with L's direction and
(ii) with their own direction, all matched to F's total motion per network and instant, as in Control A.
Part 3 (saved states): what the taught state adds given the free state: the factor rho = D_s/D_t.
Read-only; exact string functions; no training; no network integration.
Usage: python -X utf8 c10_taught_state_check.py <G7 dir experiments/g7_confirmation> <G8 dir experiments/g8_direction_size> [summary.json]"""
import sys, os, json, numpy as np
from scipy.optimize import brentq
G7, G8 = sys.argv[1:3]; OUT = sys.argv[3] if len(sys.argv) > 3 else 'c10_taught_state_summary.json'
T, rho_, w, eta, gam = 30.65, 0.1, 3.0, 25/16, 0.25
C = T + 1j*w*rho_*eta; q = np.sqrt(rho_*(w**2 - 1j*w*gam)/C); q = -q if q.imag > 0 else q
k, kap = q.real, -q.imag; half = np.pi/k; lam0 = 2*np.pi*np.sqrt(T/rho_)/w
def IJ(L):
    a, b = k*L, kap*L
    I = np.sinh(2*b)/(4*kap) + np.sin(2*a)/(4*k); J = .5*(np.cos(a)*np.sinh(b)/kap + np.cosh(b)*np.sin(a)/k)
    dI = .5*(np.cosh(2*b) + np.cos(2*a)); dJ = np.cos(a)*np.cosh(b) + .5*np.sin(a)*np.sinh(b)*(kap/k - k/kap)
    return I, J, dI, dJ
def r_and_dr(L):
    I, J, dI, dJ = IJ(L); return -J/I, -(dJ*I - J*dI)/I**2
cuts = np.array([brentq(lambda x: IJ(x)[1], a, b, xtol=1e-13) for a, b in [((m + .3)*half, (m + .7)*half) for m in range(1, 10)]])
cuts = cuts[(cuts > 14) & (cuts < 178)]
basin = lambda L: np.searchsorted(cuts, L) + 1
Lm_of = lambda L: half*basin(L)
phase = lambda L: np.rad2deg(np.abs(np.angle(np.sin(q*Lm_of(L))/np.sin(q*L))))
links = np.array([(i, 3 + kk) for i in range(3) for kk in range(16)] + [(3 + kk, 19) for kk in range(16)] + [(2, 19)])
def corr(u):
    a, b = u[..., links[:, 0]], u[..., links[:, 1]]; S = abs(a)**2 + abs(b)**2; return 2*(a*b.conj()).real/S
SEEDS8, SEEDS7 = (73129, 73139, 73141, 73156, 73167), (60413, 60427, 60443, 60457, 60493)
ld = lambda d, s, r: np.load(os.path.join(d, 'runs', f'{s}_{r}.npz'))
def P(*a): print(*a); sys.stdout.flush()
summary = {}

# ============================== Part 1: exact algebra ==============================
P("== Part 1. Exact algebra of the relative contrasts (random cases, double precision) ==")
rng = np.random.default_rng(1)
n = 400000
r = rng.uniform(-.999, .999, n); cs = rng.uniform(-1, 1, n); ct = rng.uniform(-1, 1, n)
Ds, Dt = 1 + r*cs, 1 + r*ct; d = ct - cs; x = Dt/Ds
def C_alpha(al, r_):
    Ds_, Dt_ = 1 + r_*cs, 1 + r_*ct
    return np.log(Dt_/Ds_) if al == 0 else ((Dt_/Ds_)**al - 1)/al
h = 1e-6
worst = {}
for al in (1., .5, 0., -.5, -1.):
    fd = (C_alpha(al, r + h) - C_alpha(al, r - h))/(2*h)
    an = d*Ds**(-(1 + al))*Dt**(-(1 - al))
    worst[al] = float(np.max(np.abs(fd - an)/(1 + np.abs(an))))
P(" [1a] dC_alpha/dr = delta * D_s^-(1+alpha) * D_t^-(1-alpha): max rel. error of the analytic weight vs finite differences:",
  {f'alpha={a:+.1f}': f'{v:.1e}' for a, v in worst.items()})
DIS = lambda a_, b_: a_/b_ - np.log(a_/b_) - 1
e1 = np.max(np.abs(((x - 1) - np.log(x)) - DIS(Dt, Ds))); e2 = np.max(np.abs((np.log(x) - (1 - 1/x)) - DIS(Ds, Dt)))
P(f" [1b] C_P - C_F = D_IS(D_t||D_s) (err {e1:.1e}); C_F - C_T = D_IS(D_s||D_t) (err {e2:.1e}); both >= 0: "
  f"{bool((DIS(Dt, Ds) >= -1e-15).all() and (DIS(Ds, Dt) >= -1e-15).all())}; zero only if delta*r = 0")
for nm, f_, an in (('D_IS(D_t||D_s)', lambda r_: DIS(1 + r_*ct, 1 + r_*cs), r*d**2/(Ds**2*Dt)),
                   ('D_IS(D_s||D_t)', lambda r_: DIS(1 + r_*cs, 1 + r_*ct), r*d**2/(Ds*Dt**2))):
    fd = (f_(r + h) - f_(r - h))/(2*h)
    P(f" [1c] d/dr {nm} = {'r d^2/(Ds^2 Dt)' if 't||' in nm else 'r d^2/(Ds Dt^2)'}: max rel. err {np.max(np.abs(fd - an)/(1 + np.abs(an))):.1e}; "
      f"sign(d/d|r|) >= 0 in all cases: {bool((np.sign(r)*an >= -1e-15).all())}")
sw = {al: float(np.max(np.abs(C_alpha(al, r) + (((Ds/Dt)**(-al) - 1)/(-al) if al != 0 else np.log(Ds/Dt))))) for al in (1., .5, 0., -.5, -1.)}
P(" [1d] exchange s<->t maps C_alpha to -C_(-alpha): max error", {f'{a:+.1f}': f'{v:.1e}' for a, v in sw.items()}, "-> only alpha=0 (F) is antisymmetric")
wa = lambda al: Ds**(-(1 + al))*Dt**(-(1 - al))
e3 = max(np.max(np.abs(wa(al) - Ds**-2*(Ds/Dt)**(1 - al))/wa(al)) for al in (1., 0., -1.))
P(f" [1e] w_alpha = D_s^-2 * rho^(1-alpha) with rho = D_s/D_t: max rel. err {e3:.1e}  (P: rho^0, F: rho^1, T: rho^2)")
gTF = d/Dt**2 - d/(Ds*Dt); gPF = d/Ds**2 - d/(Ds*Dt)
P(f" [1f] per example: T-F = -r d^2/(Ds Dt^2) (err {np.max(np.abs(gTF + r*d**2/(Ds*Dt**2))):.1e}); P-F = +r d^2/(Ds^2 Dt) (err {np.max(np.abs(gPF - r*d**2/(Ds**2*Dt))):.1e});"
      " in g = -r' <.>: T-F = +r r' d^2/(Ds Dt^2), P-F = -r r' d^2/(Ds^2 Dt)")
Dm = 1 + r*(cs + ct)/2; sm = np.abs(r*d/Dm) < 1e-3
for al in (1., 0., -1.):
    lead = Dm**-2*(1 + al*r*d/Dm)
    P(f" [1g] alpha={al:+.0f}: w = Dmid^-2 (1 + alpha r d/Dmid) + O(d^2): max rel. err for |r d/Dmid|<1e-3: {np.max(np.abs(wa(al)[sm] - lead[sm])/wa(al)[sm]):.1e}")
# sign of r r' within each basin, exact functions on a fine grid
Lg = np.linspace(14, 178, 400_001); rg, drg = r_and_dr(Lg); eps = Lg - Lm_of(Lg)
far = (np.abs(eps) > 1e-6) & (np.min(np.abs(Lg[:, None] - cuts[None, :]), 1) > 1e-6)
okS = np.sign(rg*drg)[far] == -np.sign(eps)[far]
P(f" [1h] inside every basin sign(r r') = -sign(eps) (|r| is largest at the harmonic): {bool(okS.all())} on {far.sum()} grid points of [14,178]")
P("      => T's extra term always points toward the current harmonic, P's always away, for every example with delta != 0 (exact).")
nu = np.where(basin(Lg) % 2 == 0, 1., -1.); P(f" [1i] inside basin m, sign r = -(-1)^m everywhere: {bool((np.sign(rg[far]) == -nu[far]).all())}"
  " => for a push, D_t < D_s (rho > 1) exactly when nu*delta > 0, i.e. when the push moves the string toward its harmonic")
inw1, out1 = Dt < Ds, Dt > Ds; ar = np.abs(r); ad = np.abs(d)
b_ok = {'P inward |d|/Ds^2 < 1/(|r|Ds)': bool((ad/Ds**2 < 1/(ar*Ds))[inw1].all()),
        'F outward |d|/(Ds Dt) < 1/(|r|Ds)': bool((ad/(Ds*Dt) < 1/(ar*Ds))[out1].all()),
        'T outward |d|/Dt^2 <= 1/(4|r|Ds)': bool((ad/Dt**2 <= 1/(4*ar*Ds)*(1 + 1e-12))[out1].all()),
        'rho outward |d|Ds/Dt < Ds/|r|': bool((ad*Ds/Dt < Ds/ar)[out1].all())}
P(" [1j] bounds for a given free state (inward = D_t < D_s): P bounds inward contributions, F, T and rho bound outward ones;"
  " the inward contributions of F, T, rho grow without bound as D_t -> 0:", b_ok)
summary['part1'] = {'bounds': b_ok, 'weight_fd_err': worst, 'IS_err': [float(e1), float(e2)], 'exchange_err': sw, 'sign_rr_inside_basin': bool(okS.all())}

# ============================== Part 2: one step, weighting map ==============================
def bisect_match(A, goal):
    lo, hi = np.zeros(len(A)), np.full(len(A), 1e6)
    for _ in range(200):
        K = (lo + hi)/2; low = (1.5*np.tanh(K[:, None]*A)).sum(1) < goal; lo[low] = K[low]; hi[~low] = K[~low]
    return 1.5*np.tanh(K[:, None]*A)
def load(tag, d, seeds, rule):
    ls, cs_, bs, gLs, gFs, sd = [], [], [], [], [], []
    for it in (49, 99, 199, 499):
        for s in seeds:
            z = ld(d, s, rule); p = f'pre_update_{it}_'
            l, c, b = z[p + 'L'], corr(z[p + 'alone']), corr(z[p + 'taught']); rr, dr = r_and_dr(l)
            gF_own = -dr*((b - c)/((1 + rr[:, None, :]*c)*(1 + rr[:, None, :]*b))).mean(1); gL_own = -dr*(b - c).mean(1)
            if rule in ('LL', 'FF'): gL, gF = z[p + 'gL'], z[p + 'gF']
            elif rule == 'L': gL, gF = z[p + 'g'], gF_own
            else: gL, gF = gL_own, z[p + 'g']
            for lst, v in ((ls, l), (cs_, c), (bs, b), (gLs, gL), (gFs, gF), (sd, np.full(24, s))): lst.append(v)
    return map(np.concatenate, (ls, cs_, bs, gLs, gFs, sd))
P("\n== Part 2. One step from saved states (POST HOC): per-example weight w = D_s^-a D_t^-b, matched to F's total motion ==")
P(" (a,b)=(0,0) is L (sizes: LM), (2,0) the free-state weight (P part), (1,1) F, (0,2) the taught-state weight; a+b=2 are the relative contrasts.")
P(" A: L's direction with the size of each weighting (as LM/LPs/LF/LTs).  B: each weighting with its own direction, same matched motion.")
for tag, d, seeds, rule in (('LL', G8, SEEDS8, 'LL'), ('L', G7, SEEDS7, 'L')):
    l, c, b, gL, gF, sd = load(tag, d, seeds, rule)
    rr, dr = r_and_dr(l); R = rr[:, None, :]; Ds_, Dt_ = 1 + R*c, 1 + R*b; dc = b - c
    dL, dF = 1.5*np.tanh(10*gL), 1.5*np.tanh(10*gF); sgn = np.sign(dL); goal = np.abs(dF).sum(1)
    ph0 = phase(l); dist = np.abs(l - Lm_of(l))/lam0; eps_ = l - Lm_of(l)
    nid = np.array([f"{s_}_{i % 24}" for i, s_ in enumerate(sd)]); uids = list(dict.fromkeys(nid))
    def ev(st):
        l2 = l + st; dphi = ph0 - phase(l2); dlen = dist - np.abs(l2 - Lm_of(l2))/lam0
        v = dphi.mean(1); return dphi.mean(), 1e3*dlen.mean(), np.array([v[nid == u].mean() for u in uids])
    res = {}
    for a in (0, 1, 2):
        for bb in (0, 1, 2):
            g = gL if (a, bb) == (0, 0) else (gF if (a, bb) == (1, 1) else -dr*(dc*Ds_**(-a)*Dt_**(-bb)).mean(1))
            size = np.abs(dF) if (a, bb) == (1, 1) else bisect_match(10*np.abs(g), goal)
            okg = np.abs(g) > 1e-12
            inw = float(np.mean((np.sign(g)*np.sign(eps_) < 0)[okg]))
            agree = float(np.mean((np.sign(g) == np.sign(gL))[okg & (np.abs(gL) > 1e-12)]))
            pa, la, na = ev(sgn*size); pb, lb_, nb = ev(np.sign(g)*size)
            res[(a, bb)] = dict(A=(pa, la), B=(pb, lb_), inward=inw, agree_with_L=agree, netA=na, netB=nb)
    base = res[(0, 0)]['netA']
    P(f" [{tag}] (a,b)   A: phase drop  length drop  nets>LM | B: phase drop  length drop | own direction inward | sign = sign(L)")
    for (a, bb), v in res.items():
        P(f"   ({a},{bb})     {v['A'][0]:8.4f}  {v['A'][1]:8.4f}    {int((v['netA'] > base).sum()):3d}/120 | {v['B'][0]:8.4f}  {v['B'][1]:8.4f}   |   {v['inward']:.3f}   |  {v['agree_with_L']:.3f}")
    # the taught-state factor alone, without free-state strain normalisation: w = rho^b = D_s^b D_t^-b, i.e. (a,b) = (-b,b)
    P("   taught-state factor alone, w = rho^b (rho = D_s/D_t; b=1: 'L rho', b=2: 'L rho^2'); A / B phase drop, nets>LM (A), own-direction inward, natural step")
    for bb in (1, 2):
        g = -dr*(dc*Ds_**bb*Dt_**(-bb)).mean(1); size = bisect_match(10*np.abs(g), goal); okg = np.abs(g) > 1e-12
        pa, la, na = ev(sgn*size); pb, lb_, nb = ev(np.sign(g)*size); st = 1.5*np.tanh(10*g)
        res[(-bb, bb)] = dict(A=(pa, la), B=(pb, lb_), inward=float(np.mean((np.sign(g)*np.sign(eps_) < 0)[okg])),
                              agree_with_L=float(np.mean((np.sign(g) == np.sign(gL))[okg & (np.abs(gL) > 1e-12)])), netA=na, netB=nb)
        P(f"     rho^{bb}: A {pa:.4f} ({int((na > base).sum())}/120 > LM)  B {pb:.4f}  inward {res[(-bb, bb)]['inward']:.3f}  sign=sign(L) {res[(-bb, bb)]['agree_with_L']:.3f}"
          f" | natural: mean|step| {np.abs(st).mean():.4f}, saturated {np.mean(np.abs(st) > 1.425):.4f}, phase drop {ev(st)[0]:+.4f}")
    # G8-style hybrids with NATURAL donor sizes (local, no matching): L's direction, donor's own 1.5 tanh(10 g)
    P("   L direction + donor's natural size (local hybrids, no matching): phase drop, length drop, mean|step|")
    for nm, g in (('LF (F)', gF), ('LP (P, a=2,b=0)', -dr*(dc/Ds_**2).mean(1)), ('LT (T, a=0,b=2)', -dr*(dc/Dt_**2).mean(1)), ('L-Lrho (rho)', -dr*(dc*Ds_/Dt_).mean(1))):
        st = sgn*np.abs(1.5*np.tanh(10*g)); pa, la, _ = ev(st); P(f"     {nm:17s} {pa:.4f}  {la:.4f}  {np.abs(st).mean():.4f}")
    # the relative family with fractional alpha, both readings
    P(f"   relative family alpha (w = D_s^-(1+alpha) D_t^-(1-alpha)), A / B phase drop:")
    fam = {}
    for al in (1., .5, 0., -.5, -1., -1.5, -2.):
        g = gF if al == 0 else -dr*(dc*Ds_**(-(1 + al))*Dt_**(-(1 - al))).mean(1)
        size = np.abs(dF) if al == 0 else bisect_match(10*np.abs(g), goal)
        fam[al] = (ev(sgn*size)[0], ev(np.sign(g)*size)[0], float(np.mean((np.sign(g)*np.sign(eps_) < 0)[np.abs(g) > 1e-12])))
        P(f"     alpha={al:+.1f}: A {fam[al][0]:.4f}  B {fam[al][1]:.4f}  own-direction inward {fam[al][2]:.3f}")
    # specificity controls for the taught factor (post hoc)
    P("   specificity controls, matched to F's motion (A: L direction; B: own direction):")
    rngp = np.random.default_rng(7); ctrl = {}
    for nm, wt in (('D_t (reversed taught factor, (0,-1))', Dt_), ('D_s (reversed free factor, (-1,0))', Ds_), ('1/rho = D_t/D_s, (1,-1)', Dt_/Ds_),
                   ('1[D_t<D_s] (inward pushes only)', (Dt_ < Ds_).astype(float)), ('1[D_t>D_s] (outward pushes only)', (Dt_ > Ds_).astype(float))):
        g = -dr*(dc*wt).mean(1); size = bisect_match(10*np.abs(g), goal)
        pa, la, na = ev(sgn*size); pb, lb_, nb = ev(np.sign(g)*size)
        ctrl[nm] = dict(A=(pa, la), B=(pb, lb_), netA_gt_LM=int((na > base).sum()))
        P(f"     {nm:38s} A {pa:.4f} ({int((na > base).sum()):3d}/120 > LM)  B {pb:.4f}")
    for nm, wt in (('1/D_t permuted among the 4 examples', 1/Dt_), ('rho permuted among the 4 examples', Ds_/Dt_)):
        vals = []
        for _ in range(5):
            wp = np.take_along_axis(wt, np.argsort(rngp.random(wt.shape), axis=1), axis=1)
            g = -dr*(dc*wp).mean(1); size = bisect_match(10*np.abs(g), goal); vals.append(ev(sgn*size)[0])
        ctrl[nm] = dict(A_mean=float(np.mean(vals)), A_sd=float(np.std(vals)))
        P(f"     {nm:38s} A {np.mean(vals):.4f} +- {np.std(vals):.4f} (5 permutations of each string's 4 weights)")
    # natural (unmatched) steps of the relative rules on these states
    P("   natural steps 1.5 tanh(10 g) on these states (no matching): mean |step|, share saturated (>1.425), one-step phase drop")
    nat = {}
    for nm, g in (('L', gL), ('P (alpha=+1)', -dr*(dc/Ds_**2).mean(1)), ('F (alpha=0)', gF), ('T (alpha=-1)', -dr*(dc/Dt_**2).mean(1)),
                  ('1/D_s (a=1,b=0)', -dr*(dc/Ds_).mean(1)), ('1/D_t (a=0,b=1)', -dr*(dc/Dt_).mean(1))):
        st = 1.5*np.tanh(10*g); nat[nm] = (float(np.abs(st).mean()), float(np.mean(np.abs(st) > 1.425)), ev(st)[0], ev(sgn*np.abs(st))[0])
        P(f"     {nm:16s} {nat[nm][0]:.4f}  {nat[nm][1]:.4f}  {nat[nm][2]:+.4f}   (with L's direction and this natural size: {nat[nm][3]:+.4f})")
    summary[tag] = {'grid': {f'{a},{bb}': {kk: (vv if not isinstance(vv, np.ndarray) else None) for kk, vv in v.items() if kk not in ('netA', 'netB')}
                             for (a, bb), v in res.items()}, 'alpha_family': {str(al): v for al, v in fam.items()},
                 'specificity': ctrl, 'natural_steps': nat}

# ============================== Part 3: what the taught state adds ==============================
P("\n== Part 3. Given the free state, the taught state enters only through rho = D_s/D_t (exact: rho > 1 <=> push toward the harmonic) ==")
for tag, d, seeds, rule in (('LL', G8, SEEDS8, 'LL'), ('FF', G8, SEEDS8, 'FF')):
    l, c, b, gL, gF, sd = load(tag, d, seeds, rule)
    rr, dr = r_and_dr(l); R = rr[:, None, :]; nu = -np.sign(rr)[:, None, :]; dc = b - c; act = dc != 0
    rho = (1 + R*c)/(1 + R*b); inw = nu*dc > 0
    consistent = bool(((rho > 1) == inw)[act & (np.abs(dc) > 1e-12)].all())
    qs = lambda v: np.percentile(v, [10, 50, 90]).round(3).tolist()
    P(f" [{tag}] rho>1 exactly for inward pushes: {consistent}; rho for inward pushes P10/50/90 {qs(rho[act & inw])}, outward {qs(rho[act & ~inw])}")
    for m_ in (2, 3, 4):
        mk = act & (basin(l) == m_)[:, None, :]
        Ds3, Dt3 = (1 + R*c), (1 + R*b)
        sh = lambda wgt: float((np.abs(dc*wgt))[mk & inw].sum()/np.abs(dc*wgt)[mk].sum())
        P(f"     m={m_}: median rho inward {np.median(rho[mk & inw]):.3f}, outward {np.median(rho[mk & ~inw]):.3f}; share of each rule's weighted |push| that goes to inward pushes: "
          f"L {sh(np.ones_like(dc)):.3f}, P {sh(1/Ds3**2):.3f}, F {sh(1/(Ds3*Dt3)):.3f}, T {sh(1/Dt3**2):.3f}, L*rho {sh(Ds3/Dt3):.3f}")
    # room asymmetry (exact): z = (1 - nu c)/2 is the position between the low-tension mode (z=0, D = 1-|r|) and the tense mode (z=1, D = 1+|r|);
    # D = 1 - |r| + 2|r| z, a push moves z by dz = -nu*delta/2 within [-z_s, 1 - z_s]; inward (toward the harmonic) <=> dz < 0
    zs = (1 - nu*c)/2; dz = -nu*dc/2; ar_ = np.abs(R)
    room_ok = bool(((dz >= -zs - 1e-12) & (dz <= 1 - zs + 1e-12)).all()) and bool(np.allclose(1 + R*c, 1 - ar_ + 2*ar_*zs))
    inp = np.zeros(65, bool); inp[:48] = True
    m2 = act & (basin(l) == 2)[:, None, :] & inp[None, None, :]
    Ds2, Dt2 = 1 + R*c, 1 + R*b
    wts = {'L': np.ones_like(dc), 'P': 1/Ds2**2, 'F': 1/(Ds2*Dt2), 'T': 1/Dt2**2}
    P(f"   [{tag}] input strings m=2, binned by the free position z_s (inward room); exact: D = 1-|r|+2|r|z and dz in [-z_s, 1-z_s]: {room_ok}")
    P("     z_s bin    share of examples | inward by count | inward by |dz| | mean |dz| in / out | share of each rule's weighted |push| in this bin (L, P, F, T)")
    rows = []
    for lo_, hi_ in ((0, .1), (.1, .5), (.5, 1.01)):
        sel = m2 & (zs >= lo_) & (zs < hi_)
        shr = {k_: float(np.abs(dz*w_)[sel].sum()/np.abs(dz*w_)[m2].sum()) for k_, w_ in wts.items()}
        inw_b = {k_: float(np.abs(dz*w_)[sel & (dz < 0)].sum()/np.abs(dz*w_)[sel].sum()) for k_, w_ in wts.items()}
        row = (float(sel.sum()/m2.sum()), float(np.mean((dz < 0)[sel])), float(np.abs(dz)[sel & (dz < 0)].sum()/np.abs(dz)[sel].sum()),
               float(np.abs(dz)[sel & (dz < 0)].mean()), float(np.abs(dz)[sel & (dz > 0)].mean()), shr, inw_b)
        rows.append(row)
        P(f"     [{lo_:.1f},{min(hi_, 1):.1f})   {row[0]:.3f}            |  {row[1]:.3f}          |  {row[2]:.3f}         |  {row[3]:.3f} / {row[4]:.3f}      | "
          + ", ".join(f"{k_} {v_:.3f}" for k_, v_ in shr.items())
          + " | inward share of each rule's weighted |push| inside the bin: " + ", ".join(f"{k_} {v_:.3f}" for k_, v_ in inw_b.items()))
    summary.setdefault('part3', {})[tag] = {'room_identity_ok': room_ok, 'z_bins': rows}
json.dump(summary, open(OUT, 'w'), indent=1, default=float)
P(f"\n summary written to {os.path.basename(OUT)}")
