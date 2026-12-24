"""C10 - frame check of the per-example analysis (POST HOC, written after seeing c10_data_check D2).
Question: section D2 of c10_data_check classifies each (string, example) pair by the MIDPOINT nu*(c_s+c_t)/2, which
contains the nudged state and therefore partly the teacher's push itself. Is "strained examples push strings off their
harmonic, and F does not listen to them" a selection artefact of that classification?
Here the same saved states are classified by the FREE state alone (nu*c_s, fixed before the teacher acts), and several
per-example weightings are compared. Read-only; exact functions; no training; no network integration.
Usage: python -X utf8 c10_frame_check.py <G7 dir experiments/g7_confirmation> <G8 dir experiments/g8_direction_size>"""
import sys, os, numpy as np
from scipy.optimize import brentq
G7, G8 = sys.argv[1:3]
T, rho, w, eta, gam = 30.65, 0.1, 3.0, 25/16, 0.25
C = T + 1j*w*rho*eta; q = np.sqrt(rho*(w**2 - 1j*w*gam)/C); q = -q if q.imag > 0 else q
k, kap = q.real, -q.imag; half = np.pi/k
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
links = np.array([(i, 3 + kk) for i in range(3) for kk in range(16)] + [(3 + kk, 19) for kk in range(16)] + [(2, 19)])
def corr(u):
    a, b = u[..., links[:, 0]], u[..., links[:, 1]]; S = abs(a)**2 + abs(b)**2; return 2*(a*b.conj()).real/S
SEEDS8, SEEDS7 = (73129, 73139, 73141, 73156, 73167), (60413, 60427, 60443, 60457, 60493)
ld = lambda d, s, r: np.load(os.path.join(d, 'runs', f'{s}_{r}.npz'))
def P(*a): print(*a); sys.stdout.flush()
side_in = np.zeros(65, bool); side_in[:48] = True
P("== Frame check: classification by the free state only (post hoc) ==")
P(" nu = -sign r(L); free-state compatibility nu*c_s: +1 = free endpoints in the low-strain mode of the current harmonic, -1 = strained.")
P(" inward push = nu*dc > 0 (moves the string toward its harmonic under L and F alike).")
for tag, d, seeds, rule in (('LL', G8, SEEDS8, 'LL'), ('L', G7, SEEDS7, 'L'), ('FF', G8, SEEDS8, 'FF'), ('F', G7, SEEDS7, 'F')):
    ls, cs, bs = [], [], []
    for it in (49, 99, 199, 499):
        for s in seeds:
            z = ld(d, s, rule); p = f'pre_update_{it}_'
            ls.append(z[p + 'L']); cs.append(corr(z[p + 'alone'])); bs.append(corr(z[p + 'taught']))
    l, c, b = np.concatenate(ls), np.concatenate(cs), np.concatenate(bs)
    rr, dr = r_and_dr(l); R = rr[:, None, :]; nu = -np.sign(rr)[:, None, :]
    Ds, Dt, Dm = 1 + R*c, 1 + R*b, 1 + R*(c + b)/2
    dc = b - c; act = dc != 0; inw = nu*dc > 0; fs = nu*c
    eps = (l - half*basin(l))
    P(f"\n [{tag}] active pairs {int(act.sum())}")
    P("   free-state bin nu*c_s   share   frac inward push   median |dc|   mean F weight inward / outward (same bin)   share of L |sum| / F |sum|")
    wF = 1/(Ds*Dt); totL = np.abs(dc[act]).sum(); totF = np.abs((wF*dc)[act]).sum()
    for lo, hi in ((-1.01, -.5), (-.5, 0), (0, .5), (.5, .9), (.9, 1.01)):
        mk = act & (fs >= lo) & (fs < hi)
        if mk.sum() == 0: continue
        wi, wo = wF[mk & inw].mean(), wF[mk & ~inw].mean()
        P(f"   [{max(lo, -1):+.1f},{min(hi, 1):+.1f})          {mk.sum()/act.sum():.3f}   {inw[mk].mean():.3f}             {np.median(np.abs(dc[mk])):.4f}       "
          f"{wi:9.3f} / {wo:9.3f}  (x{wi/wo:5.2f})                {np.abs(dc[mk]).sum()/totL:.3f} / {np.abs((wF*dc)[mk]).sum()/totF:.3f}")
    for nm, msk in (('input-side', side_in), ('output-side', ~side_in)):
        mk = act & msk[None, None, :]
        P(f"   {nm:11s}: frac inward push, free state low-strain {inw[mk & (fs > 0)].mean():.3f} vs strained {inw[mk & (fs < 0)].mean():.3f}; share of pairs strained {np.mean(fs[mk] < 0):.3f}")
    # per-string direction under different per-example weightings
    wts = {'1 (= L)': np.ones_like(dc), '1/Ds^2 (free-state frame; = P part)': 1/Ds**2, '1/Dt^2 (nudged-state frame)': 1/Dt**2,
           '1/Dmid^2 (midpoint, symmetric in s,t)': 1/Dm**2, '1/(Ds Dt) (= F)': wF, '1/Ds (half-log, free frame)': 1/Ds}
    P("   per-string fraction of directions pointing inward, by per-example weighting (same sign rule -r' sum w dc):")
    for nm, ww in wts.items():
        g = -dr*(ww*dc).mean(1); ok = np.abs(g) > 1e-12
        tot = np.abs((ww*dc)[act]).sum()
        P(f"     {nm:40s} {np.mean((np.sign(g)*np.sign(eps) < 0)[ok]):.3f}   share of |sum| from free-strained pairs {np.abs((ww*dc)[act & (fs < 0)]).sum()/tot:.3f}")
    # majority idealisation: number of examples (of 4) with a strained FREE state per string, final saved instant it 499
    last = slice(len(l) - 24*len(seeds), len(l))
    nstr = (fs[last] < 0).sum(1)
    for nm, msk in (('input-side', side_in), ('output-side', ~side_in)):
        h = np.bincount(nstr[:, msk].ravel(), minlength=5)/nstr[:, msk].size
        P(f"   it 499, {nm:11s}: distribution of the number of examples (0..4) with a strained free state per string: "
          + " ".join(f"{i}:{v:.3f}" for i, v in enumerate(h)) + "   (majority idealisation predicts exactly 1)")
    # the detuned strings of L: input-side, basin 2, |eps| > 0.01 lambda0 at it 499
    lam0 = 2*np.pi*np.sqrt(T/rho)/w
    bm = basin(l[last]); mk = (bm == 2) & side_in[None, :] & (np.abs(eps[last]) > 0.01*lam0)
    if mk.sum():
        a_, i_, fs_, c_, dc_ = act[last], inw[last], fs[last], c[last], dc[last]
        out_strained = (a_ & ~i_ & (fs_ < 0)).sum(1)[mk].sum(); out_all = (a_ & ~i_).sum(1)[mk].sum()
        P(f"   it 499, input-side m=2 strings detuned by >0.01 lambda0: {int(mk.sum())}; of their outward pushes, share from free-strained examples "
          f"{out_strained/max(out_all, 1):.3f}; of their inward pushes, share from free-low-strain examples "
          f"{(a_ & i_ & (fs_ > 0)).sum(1)[mk].sum()/max((a_ & i_).sum(1)[mk].sum(), 1):.3f}")

# ---------------- time course: is L's residual detuning a stall or slow convergence? ----------------
P("\n== Time course of the tuning (post hoc): median |eps|/lambda0 by group, at the saved instants and at the end ==")
P(" groups: input-side strings of harmonic 2 / input-side m>=3 / output-side (hidden->output and ref->output); 'net inward' = share of strings")
P(" of the group whose L sum nu*<dc> (and F sum nu*<w dc>) points inward at that instant (first-order stability of the harmonic under each rule).")
lam0 = 2*np.pi*np.sqrt(T/rho)/w
for tag, d, seeds, rule in (('LL', G8, SEEDS8, 'LL'), ('L', G7, SEEDS7, 'L'), ('FF', G8, SEEDS8, 'FF'), ('F', G7, SEEDS7, 'F')):
    P(f" [{tag}]")
    for it in (0, 49, 99, 199, 499, 'final'):
        ls, cs, bs = [], [], []
        try:
            for s in seeds:
                z = ld(d, s, rule)
                if it == 'final': ls.append(z['L_final'])
                else:
                    p = f'pre_update_{it}_'; ls.append(z[p + 'L']); cs.append(corr(z[p + 'alone'])); bs.append(corr(z[p + 'taught']))
        except KeyError:
            P(f"   it {it}: not saved in this run"); continue
        l = np.concatenate(ls); eps = np.abs(l - half*basin(l))/lam0; bm = basin(l)
        grp = {'in m2': side_in[None, :] & (bm == 2), 'in m>=3': side_in[None, :] & (bm >= 3), 'out': ~side_in[None, :] & np.ones_like(bm, bool)}
        line = f"   it {str(it):5s}: " + "  ".join(f"{g} {np.median(eps[mk]):.2e} (n={int(mk.sum())})" for g, mk in grp.items())
        if cs:
            c, b = np.concatenate(cs), np.concatenate(bs); rr, dr = r_and_dr(l); R = rr[:, None, :]; nu = -np.sign(rr)
            dc = b - c; wF = 1/((1 + R*c)*(1 + R*b)); sL = nu*dc.mean(1); sF = nu*(wF*dc).mean(1)
            mk = grp['in m2']; okL, okF = mk & (np.abs(sL) > 1e-12), mk & (np.abs(sF) > 1e-12)
            line += f" | in m2 net inward: L {np.mean(sL[okL] > 0):.3f} F {np.mean(sF[okF] > 0):.3f}; active examples {np.mean(dc[:, :, 0] != 0):.3f}"
        P(line)

# ---------------- Control A with free-state selections (post hoc) ----------------
P("\n== Control A, one step from L's saved states, with FREE-STATE selections (post hoc; same metric and matching as c10_data_check D) ==")
P(" LC  = L on examples with low-strain MIDPOINT (as in c10_data_check; partly contains the teacher's push); LCs = L sign + LC size")
P(" LCf = L on examples with low-strain FREE state nu*c_s>0, own sign;  LCfs = L sign + LCf size")
P(" LPs = L sign + size of the free-state-weighted sum (1/Ds^2, = G6 P part);  LTs = L sign + size of the nudged-state-weighted sum (1/Dt^2)")
Lm_of = lambda L: half*basin(L)
phase = lambda L: np.rad2deg(np.abs(np.angle(np.sin(q*Lm_of(L))/np.sin(q*L))))
def bisect_match(A, goal):
    lo, hi = np.zeros(len(A)), np.full(len(A), 1e6)
    for _ in range(200):
        K = (lo + hi)/2; low = (1.5*np.tanh(K[:, None]*A)).sum(1) < goal; lo[low] = K[low]; hi[~low] = K[~low]
    return 1.5*np.tanh(K[:, None]*A)
for tag, d, seeds, rule in (('LL', G8, SEEDS8, 'LL'), ('L', G7, SEEDS7, 'L')):
    ls, cs, bs, gLs, gFs, sd = [], [], [], [], [], []
    for it in (49, 99, 199, 499):
        for s in seeds:
            z = ld(d, s, rule); p = f'pre_update_{it}_'
            l, c, b = z[p + 'L'], corr(z[p + 'alone']), corr(z[p + 'taught']); rr, dr = r_and_dr(l)
            gF_own = -dr*((b - c)/((1 + rr[:, None, :]*c)*(1 + rr[:, None, :]*b))).mean(1)
            gL, gF = (z[p + 'gL'], z[p + 'gF']) if rule == 'LL' else (z[p + 'g'], gF_own)
            for lst, v in ((ls, l), (cs, c), (bs, b), (gLs, gL), (gFs, gF), (sd, np.full(24, s))): lst.append(v)
    l, c, b, gL, gF, sd = map(np.concatenate, (ls, cs, bs, gLs, gFs, sd))
    rr, dr = r_and_dr(l); R = rr[:, None, :]; nu = -np.sign(rr)[:, None, :]; dc = b - c
    Ds, Dt = 1 + R*c, 1 + R*b
    dL, dF = 1.5*np.tanh(10*gL), 1.5*np.tanh(10*gF); sgn = np.sign(dL); goal = np.abs(dF).sum(1)
    g_mid = -dr*np.where(nu*(c + b)/2 > 0, dc, 0.).mean(1)
    g_free = -dr*np.where(nu*c > 0, dc, 0.).mean(1)
    g_P = -dr*(dc/Ds**2).mean(1); g_T = -dr*(dc/Dt**2).mean(1)
    steps = {'LL': dL, 'LM': sgn*bisect_match(10*np.abs(gL), goal), 'LF': sgn*np.abs(dF), 'FF': dF,
             'LC': np.sign(g_mid)*bisect_match(10*np.abs(g_mid), goal), 'LCs': sgn*bisect_match(10*np.abs(g_mid), goal),
             'LCf': np.sign(g_free)*bisect_match(10*np.abs(g_free), goal), 'LCfs': sgn*bisect_match(10*np.abs(g_free), goal),
             'LPs': sgn*bisect_match(10*np.abs(g_P), goal), 'LTs': sgn*bisect_match(10*np.abs(g_T), goal)}
    ph0 = phase(l); dist = np.abs(l - Lm_of(l))/lam0
    nid = np.array([f"{s_}_{i % 24}" for i, s_ in enumerate(sd)]); uids = list(dict.fromkeys(nid))
    out = {}
    for kk, st in steps.items():
        l2 = l + st; dphi = ph0 - phase(l2); dlen = dist - np.abs(l2 - Lm_of(l2))/lam0
        v = dphi.mean(1); out[kk] = np.array([v[nid == u].mean() for u in uids])
        P(f"   [{tag}] {kk:4s}: mean phase drop {dphi.mean():.4f} deg; length drop {1e3*dlen.mean():.4f} (1e-3 lambda0)")
    for a_, b_ in (('LCf', 'LM'), ('LCfs', 'LM'), ('LF', 'LCfs'), ('LPs', 'LM'), ('LF', 'LPs'), ('LTs', 'LM'), ('LC', 'LCf')):
        dd = out[a_] - out[b_]; P(f"   [{tag}] {a_} > {b_} (phase) in {int((dd > 0).sum())}/120 networks")
