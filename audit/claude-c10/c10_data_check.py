"""C10 - independent data audit of Astra's G5-G8 bundle (branch audit/astra-g5-g8, d1339aa). Read-only; no training,
no network integration (that is in c10_eval_check.py). No import of Astra's code or of the model.
Usage: python -X utf8 c10_data_check.py <bundle dir audit/astra-g5-g8> <G7 dir experiments/g7_confirmation> <G8 dir experiments/g8_direction_size>"""
import sys, os, json, numpy as np
from scipy.optimize import brentq
from scipy import stats
BUN, G7, G8 = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c8_stats import exact_mcnemar, holm
# ---------------- own physics (exact functions, no tables) ----------------
T, rho, w, eta, gam, hth = 30.65, 0.1, 3.0, 25/16, 0.25, 0.02
C = T + 1j*w*rho*eta; q = np.sqrt(rho*(w**2 - 1j*w*gam)/C); q = -q if q.imag > 0 else q
k, kap = q.real, -q.imag; lam0 = 2*np.pi*np.sqrt(T/rho)/w; half = np.pi/k
def IJ(L):
    a, b = k*L, kap*L
    I = np.sinh(2*b)/(4*kap) + np.sin(2*a)/(4*k); J = .5*(np.cos(a)*np.sinh(b)/kap + np.cosh(b)*np.sin(a)/k)
    dI = .5*(np.cosh(2*b) + np.cos(2*a)); dJ = np.cos(a)*np.cosh(b) + .5*np.sin(a)*np.sinh(b)*(kap/k - k/kap)
    return I, J, dI, dJ
def dPR(L):  # derivatives of P = I/H and R = -J/H (positive constant K dropped)
    I, J, dI, dJ = IJ(L); H = np.sin(k*L)**2 + np.sinh(kap*L)**2; dH = k*np.sin(2*k*L) + kap*np.sinh(2*kap*L)
    return (dI*H - I*dH)/H**2, -(dJ*H - J*dH)/H**2
def r_and_dr(L):
    I, J, dI, dJ = IJ(L); return -J/I, -(dJ*I - J*dI)/I**2
cuts = np.array([brentq(lambda x: IJ(x)[1], a, b, xtol=1e-13) for a, b in [((m + .3)*half, (m + .7)*half) for m in range(1, 10)]])
cuts = cuts[(cuts > 14) & (cuts < 178)]
basin = lambda L: np.searchsorted(cuts, L) + 1
Lm_of = lambda L: half*basin(L)
phase = lambda L: np.rad2deg(np.abs(np.angle(np.sin(q*Lm_of(L))/np.sin(q*L))))  # |arg B(L)/B(L_m)|, B = -i h C q /(w sin qL)
phislope = lambda L: np.abs((-q/np.tan(q*L)).imag)                                   # |phi'(L)|
links = np.array([(i, 3 + kk) for i in range(3) for kk in range(16)] + [(3 + kk, 19) for kk in range(16)] + [(2, 19)])
def corr(u):
    a, b = u[..., links[:, 0]], u[..., links[:, 1]]; S = abs(a)**2 + abs(b)**2; return 2*(a*b.conj()).real/S
SEEDS8, SEEDS7 = (73129, 73139, 73141, 73156, 73167), (60413, 60427, 60443, 60457, 60493)
CELLS8, RULES7 = ('LL', 'LF', 'FL', 'FF'), ('L', 'F', 'S', 'P', 'R')
ld = lambda d, s, r: np.load(os.path.join(d, 'runs', f'{s}_{r}.npz'))
cmp = np.load(os.path.join(BUN, 'compact.npz'))
def P(*a): print(*a); sys.stdout.flush()

P("== A. Integrity of Astra's reduced data against the original runs (G7 4c43f6d, G8 a51e9ad) ==")
arm, seed = cmp['arm'], cmp['seed']
order = [(s, r, G8) for r in CELLS8 for s in SEEDS8] + [(s, r, G7) for r in RULES7 for s in SEEDS7]
okL = okL0 = okang = True; row = 0
for s, r, d in order:
    z = ld(d, s, r); sl = slice(row, row + 24); row += 24
    okL &= np.array_equal(cmp['final_lengths'][sl], z['L_final']); okL0 &= np.array_equal(cmp['initial_lengths'][sl], z['L0'])
    okang &= np.array_equal(cmp['archive_angles'][sl], z['angles']); assert (arm[sl] == r).all() and (seed[sl] == s).all()
P(f" final lengths identical: {okL}; initial lengths identical: {okL0}; archived angles identical: {okang} (1080 networks, 9 arms x 5 seeds x 24)")
# snapshot states of the linear trajectories
snap = {}
for tag, d, seeds, rule in (('LL', G8, SEEDS8, 'LL'), ('L', G7, SEEDS7, 'L'), ('FF', G8, SEEDS8, 'FF'), ('F', G7, SEEDS7, 'F')):
    rows = {kk: [] for kk in ('l', 'c', 'b', 'gL', 'gF', 'dL', 'dF', 'seed', 'it', 'act', 'Ss', 'St')}
    for it in (49, 99, 199, 499):
        for s in seeds:
            z = ld(d, s, rule); p = f'pre_update_{it}_'
            l, c, b = z[p + 'L'], corr(z[p + 'alone']), corr(z[p + 'taught'])
            rr, dr = r_and_dr(l); A = (b - c)/((1 + rr[:, None, :]*c)*(1 + rr[:, None, :]*b))
            gL_own, gF_own = -dr*(b - c).mean(1), -dr*A.mean(1)
            if rule in ('LL', 'FF'): gL, gF = z[p + 'gL'], z[p + 'gF']
            elif rule == 'L': gL, gF = z[p + 'g'], gF_own          # G7 L stores only its own g; F computed here (exact functions)
            else: gL, gF = gL_own, z[p + 'g']                      # G7 F stores only its own g; L computed here
            inten = lambda u: abs(u[..., links[:, 0]])**2 + abs(u[..., links[:, 1]])**2
            for kk, v in (('l', l), ('c', c), ('b', b), ('gL', gL), ('gF', gF), ('seed', np.full(24, s)), ('it', np.full(24, it)), ('act', z[p + 'active']),
                          ('Ss', inten(z[p + 'alone'])), ('St', inten(z[p + 'taught']))):
                rows[kk].append(v)
            rows['dL'].append(1.5*np.tanh(10*gL)); rows['dF'].append(1.5*np.tanh(10*gF))
    snap[tag] = {kk: np.concatenate(v) for kk, v in rows.items()}
for tag in ('LL', 'L'):   # FF and F states are not in Astra's compact file; they are read from the original runs only
    S_ = snap[tag]; ax = lambda key: cmp[f'{tag}_{key}']
    # compact rows are ordered (seed, it) -> reorder mine to match by (seed, it)
    keyc = np.array([f'{a}_{b}' for a, b in zip(ax('seed'), ax('it'))]); keym = np.array([f'{a}_{b}' for a, b in zip(S_['seed'], S_['it'])])
    idx = np.concatenate([np.flatnonzero(keym == kc)[:1] for kc in dict.fromkeys(keyc)])  # first row of each block
    perm = np.concatenate([np.arange(i, i + 24) for i in idx])
    for kk in S_: S_[kk] = S_[kk][perm]
    P(f" {tag} snapshots (it 49,99,199,499; 480 network-states): lengths equal {np.array_equal(S_['l'], ax('l'))}; "
      f"max|c - compact| {abs(S_['c'] - ax('c')).max():.1e}; max|b - compact| {abs(S_['b'] - ax('b')).max():.1e}; "
      f"max|dL - compact LL| {abs(S_['dL'] - ax('LL')).max():.1e}; max|dF - compact FF| {abs(S_['dF'] - ax('FF')).max():.1e}")
P("  (G8: dL,dF are the run's own stored values; G7: dF recomputed here with exact r,r'. Differences ~1e-4 or less come from the")
P("   model's interpolated tables vs exact functions and only matter where |g| ~ 0.)")

P("\n== B. 45 deg (frozen criterion) vs 90 deg (sign only, post hoc) from the archived angles ==")
ang = cmp['archive_angles']; worst = ang.max(1)
P(" arm   strict45  sign90  median worst  worst in [35,45)  worst>=45 but <90   (gate of the teacher: 35 deg)")
for a_ in CELLS8 + RULES7:
    wv = worst[arm == a_]
    P(f" {a_:3s}   {int((wv < 45).sum()):5d}    {int((wv < 90).sum()):5d}    {np.median(wv):8.2f}      {int(((wv >= 35) & (wv < 45)).sum()):5d}          {int(((wv >= 45) & (wv < 90)).sum()):5d}")
P(" threshold sweep (networks with all 64 trials below threshold), G8:")
for th in (15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90):
    P("   " + f"{th:2d} deg: " + "  ".join(f"{a_} {int((worst[arm == a_] < th).sum()):3d}" for a_ in CELLS8) + "   |  G7 " + "  ".join(f"{a_} {int((worst[arm == a_] < th).sum()):3d}" for a_ in ('L', 'F', 'S')))
z = cmp['final']; x, y = z.real, np.abs(z.imag)
def macc(a_): return x[arm == a_].mean(), y[arm == a_].mean()
for A_, B_ in (('LL', 'FF'), ('L', 'F')):
    (x1, y1), (x2, y2) = macc(A_), macc(B_); dm = (x2 - y2) - (x1 - y1)
    P(f" margin x-|y| {A_}->{B_}: mean x {x1:.4f}->{x2:.4f}, mean|y| {y1:.4f}->{y2:.4f}; share of the mean-margin gain from |y|: {100*(y1 - y2)/dm:.1f}%")
P(" cross-check of Astra's recomputed outputs: strict decisions from compact 'final' == archived angles<45: "
  f"{np.array_equal(z.real > np.abs(z.imag), ang < 45)}")
nf = cmp['new_final']; P(" fresh starts (Astra's second stream, not re-integrated here): strict " + ", ".join(f"{a_} {int((nf[arm == a_].real > abs(nf[arm == a_].imag)).all(1).sum())}" for a_ in CELLS8 + ('L', 'F', 'S'))
  + "; sign-correct trials " + ", ".join(f"{a_} {int((nf[arm == a_].real > 0).sum())}/7680" for a_ in ('LL', 'FF', 'L', 'F')))

P("\n== C. Paired counts (red = unit) from the archived angles; Holm within each family ==")
perf = {a_: (worst[arm == a_] < 45) for a_ in CELLS8 + RULES7}
for fam in ([('FL', 'LL'), ('FF', 'LF'), ('LF', 'LL'), ('FF', 'FL')], [('F', 'L'), ('F', 'P'), ('F', 'R')], [('F', 'S')]):
    rows = [(x_, y_, int((perf[x_] & ~perf[y_]).sum()), int((perf[y_] & ~perf[x_]).sum())) for x_, y_ in fam]
    pr = [exact_mcnemar(b_, c_) for _, _, b_, c_ in rows]; ph = holm(pr)
    P("  " + "; ".join(f"{x_}-{y_}: {b_}/{c_} p={p_:.2e} Holm {hp:.2e}" for (x_, y_, b_, c_), p_, hp in zip(rows, pr, ph)))
b_, c_ = int((perf['F'] & ~perf['S']).sum()), int((perf['S'] & ~perf['F']).sum())
P(f"  F vs S: {b_}/{c_}, exact p={exact_mcnemar(b_, c_):.3f}; difference {100*(perf['F'].mean() - perf['S'].mean()):+.1f} points. "
  "With 5 discordant pairs in 120 the 95% half-width is about +-3.6 points: no equivalence can be claimed (no margin was fixed).")

P("\n== D. Control A re-implemented (exact B(L), own basin limits): same total motion per network and instant ==")
def bisect_match(A, goal):  # 1.5 tanh(K A) summed over links == goal, per row
    lo, hi = np.zeros(len(A)), np.full(len(A), 1e6)
    for _ in range(200):
        K = (lo + hi)/2; low = (1.5*np.tanh(K[:, None]*A)).sum(1) < goal; lo[low] = K[low]; hi[~low] = K[~low]
    return 1.5*np.tanh(K[:, None]*A)
rng = np.random.default_rng(20261224)
BINS = np.array([0, .001, .003, .01, .02, .05, .1, .15, .3])
def shuffle_within_bins(size, dist, seeds_n=20, extra=None):
    outs = []
    for _ in range(seeds_n):
        s2 = size.copy(); bins = np.digitize(dist, BINS) if extra is None else np.digitize(dist, BINS) + 100*extra
        for i in range(size.shape[0]):
            for bb in np.unique(bins[i]):
                j = np.flatnonzero(bins[i] == bb); s2[i, j] = size[i, j[rng.permutation(len(j))]]
        outs.append(s2)
    return outs
summary = {}
for tag in ('LL', 'L'):
    S_ = snap[tag]; l, dL, dF, gL = S_['l'], S_['dL'], S_['dF'], S_['gL']
    rr, _ = r_and_dr(l); E = 1/(1 - rr**2); Sph = (phislope(l)/k)**2
    eps = l - Lm_of(l); dist = np.abs(eps)/lam0; sgn = np.sign(dL)
    goal = np.abs(dF).sum(1)
    _, dr_ = r_and_dr(l); nu_ = -np.sign(rr)[:, None, :]; compat = nu_*(S_['c'] + S_['b'])/2   # +1 = low-strain mode of the current harmonic
    gC = -dr_*np.where(compat > 0, S_['b'] - S_['c'], 0.).mean(1)                            # L computed on low-strain examples only (diagnostic)
    wex = 1/((1 + rr[:, None, :]*S_['c'])*(1 + rr[:, None, :]*S_['b'])); actx = (S_['b'] - S_['c']) != 0
    Wbar = np.where(actx.any(1), (wex*actx).sum(1)/np.maximum(actx.sum(1), 1), 1.)            # mean weight over the active examples
    steps = {'LL': dL, 'FF': dF, 'LF': sgn*np.abs(dF),
             'LM': sgn*bisect_match(10*np.abs(gL), goal),
             'LE': sgn*bisect_match(10*np.abs(gL)*E, goal),          # L sizes scaled by the identity's envelope 1/(1-r^2)
             'LP': sgn*bisect_match(10*np.abs(gL)*Sph, goal),        # L sizes scaled by the phase sensitivity (phi'/k)^2
             'LC': np.sign(gC)*bisect_match(10*np.abs(gC), goal),    # sign and size of L on low-strain examples only
             'LCs': sgn*bisect_match(10*np.abs(gC), goal),           # L's sign, size of L on low-strain examples only
             'LW': sgn*bisect_match(10*np.abs(gL)*Wbar, goal)}       # L x F's mean example weight of that string (no between-example reweighting)
    shuf = shuffle_within_bins(np.abs(dF), dist)
    side = np.tile((np.arange(65) >= 48).astype(int), (len(l), 1))
    shuf2 = shuffle_within_bins(np.abs(dF), dist, extra=10*basin(l) + side)
    assert max(abs(np.abs(steps[kk]).sum(1) - goal).max() for kk in ('LM', 'LE', 'LP', 'LC', 'LCs', 'LW')) < 1e-9
    assert all(((l + s_ > 14) & (l + s_ < 178)).all() for s_ in steps.values())
    ph0 = phase(l)
    def metrics(st):
        l2 = l + st; ph1 = phase(l2); e2 = np.abs(l2 - Lm_of(l2))/lam0
        dphi = ph0 - ph1; dlen = dist - e2
        logp = np.where(dist > 1e-4, -np.log(np.maximum(e2, 1e-12)/dist), np.nan)
        return dict(phase=dphi.mean(), length=1e3*dlen.mean(), log=np.nanmedian(logp), closer=np.mean(e2 < dist),
                    cross=int((basin(l2) != basin(l)).sum()), byseed=[dphi[S_['seed'] == s].mean() for s in np.unique(S_['seed'])],
                    dphi=dphi, dlen=dlen)
    M = {kk: metrics(v) for kk, v in steps.items()}
    Ms = [metrics(sgn*s_) for s_ in shuf]; Ms2 = [metrics(sgn*s_) for s_ in shuf2]
    P(f" [{tag}] {len(l)} network-states x 65 links = {l.size} observations; motion per network-state: L own {np.abs(dL).sum(1).mean():.3f}, matched {goal.mean():.3f}")
    P("   step   mean phase drop (deg)   mean length drop (1e-3 lambda0)   median log-progress   frac closer   basin changes   by seed (phase)")
    for kk in ('LL', 'LM', 'LE', 'LP', 'LW', 'LCs', 'LF', 'LC', 'FF'):
        m_ = M[kk]; P(f"   {kk:3s}    {m_['phase']:8.4f}               {m_['length']:8.4f}                      {m_['log']:8.4f}         {m_['closer']:.3f}       {m_['cross']:5d}        {np.round(m_['byseed'], 3).tolist()}")
    sh = {kk2: np.mean([m_[kk2] for m_ in Ms]) for kk2 in ('phase', 'length', 'log', 'closer')}
    sh2 = {kk2: np.mean([m_[kk2] for m_ in Ms2]) for kk2 in ('phase', 'length', 'log', 'closer')}
    P(f"   LFperm {sh['phase']:8.4f}               {sh['length']:8.4f}                      {sh['log']:8.4f}         {sh['closer']:.3f}       (F sizes permuted among links of the same network-state and distance bin; 20 draws)")
    P(f"   LFperm2 {sh2['phase']:7.4f}               {sh2['length']:8.4f}                      {sh2['log']:8.4f}         {sh2['closer']:.3f}       (same, within distance bin x harmonic m x input/output side)")
    P("   [LE: L sizes x envelope 1/(1-r^2); LP: L sizes x (phi'/k)^2; LW: L sizes x the string's mean example weight 1/(Ds Dt);")
    P("    LC: L restricted to low-strain examples (nu*cbar>0), own sign; LCs: L sign + LC size. All matched to F's total motion.]")
    # network-level paired comparison (average over the network's 4 states x 65 links), seed = block
    net = lambda dd: dd.reshape(-1, 65).mean(1)    # per network-state
    # group by network identity: rows are ordered (seed, it) blocks of 24 -> network id = (seed, index)
    nid = np.array([f"{s_}_{i % 24}" for i, s_ in enumerate(S_['seed'])])
    def bynetwork(dd):
        v = net(dd); return np.array([v[nid == u].mean() for u in dict.fromkeys(nid)])
    for a_, b2 in (('LF', 'LM'), ('LE', 'LM'), ('LP', 'LM'), ('LF', 'LE'), ('LW', 'LM'), ('LF', 'LW'), ('LCs', 'LM'), ('LC', 'LF')):
        dd = bynetwork(M[a_]['dphi']) - bynetwork(M[b2]['dphi']); dlen = bynetwork(M[a_]['dlen']) - bynetwork(M[b2]['dlen'])
        P(f"   {a_}-{b2}: phase: networks with {a_}>{b2} {int((dd > 0).sum())}/120 (Wilcoxon p={stats.wilcoxon(dd).pvalue:.1e}); "
          f"length: {int((dlen > 0).sum())}/120 (p={stats.wilcoxon(dlen).pvalue:.1e}); seeds with {a_}>{b2} (phase) {int(sum(np.array(M[a_]['byseed']) > np.array(M[b2]['byseed'])))}/5")
    # where does LF gain over LM? (bands x direction of L)
    inward = np.sign(eps)*sgn < 0
    P("   decomposition (share of matched motion | phase-drop contribution per observation):")
    for band, sel in (('center <0.001', dist < .001), ('near 0.001-0.05', (dist >= .001) & (dist < .05)), ('far >=0.05', dist >= .05)):
        for dname, dsel in (('L inward', inward), ('L outward', ~inward)):
            mk = sel & dsel
            P(f"     {band:16s} {dname:9s} n={int(mk.sum()):5d}: motion LM {np.abs(steps['LM'])[mk].sum()/np.abs(steps['LM']).sum():.3f} LF {np.abs(steps['LF'])[mk].sum()/np.abs(steps['LF']).sum():.3f} LE {np.abs(steps['LE'])[mk].sum()/np.abs(steps['LE']).sum():.3f} | "
              f"drop LM {M['LM']['dphi'][mk].sum()/l.size:+.4f} LF {M['LF']['dphi'][mk].sum()/l.size:+.4f} LE {M['LE']['dphi'][mk].sum()/l.size:+.4f}")
    # does F's size favour links where L's direction is right? within distance bins
    ratio = np.abs(dF)/np.maximum(np.abs(dL), 1e-300); bins = np.digitize(dist, BINS)
    rows = []
    for bb in range(1, len(BINS)):
        mk = bins == bb
        if mk.sum() > 200: rows.append((BINS[bb - 1], BINS[bb] if bb < len(BINS) else np.inf, int(mk.sum()), np.median(ratio[mk & inward]), np.median(ratio[mk & ~inward]), inward[mk].mean()))
    P("   median |dF|/|dL| by distance bin, for links where L points inward vs outward (and fraction inward):")
    for lo_, hi_, n_, ri, ro, fi in rows: P(f"     [{lo_:.3f},{hi_:.3f}) lambda0  n={n_:5d}: inward {ri:7.3f}  outward {ro:7.3f}  frac inward {fi:.3f}")
    # does the realised F/L size ratio follow the identity's envelope / the phase sensitivity / the endpoint state?
    act = (np.abs(S_['b'] - S_['c']) > 0)
    nuC = -np.sign(rr)[:, None, :]*(S_['c'] + S_['b'])/2                        # compatible fraction indicator nu*cbar per example
    wabs = np.abs(S_['b'] - S_['c']); compat = (wabs*nuC).sum(1)/np.maximum(wabs.sum(1), 1e-300)
    ok = (np.abs(dL) > 1e-6) & (np.abs(dF) > 1e-6) & (wabs.sum(1) > 1e-9)
    lr = np.log(ratio[ok])
    def r2(xs):
        X = np.column_stack([np.ones(ok.sum())] + [v[ok] for v in xs]); beta, *_ = np.linalg.lstsq(X, lr, rcond=None)
        return 1 - ((lr - X@beta)**2).sum()/((lr - lr.mean())**2).sum()
    P(f"   log(|dF|/|dL|) per link (n={ok.sum()}): R^2 explained by log envelope 1/(1-r^2): {r2([np.log(E)]):.3f}; by log phase sensitivity (phi'/k)^2: {r2([np.log(Sph)]):.3f};")
    P(f"     by the endpoint state (|dc|-weighted nu*cbar): {r2([compat]):.3f}; by envelope + state: {r2([np.log(E), compat, np.log(E)*compat]):.3f};"
      f" Spearman(ratio, phase sensitivity) {stats.spearmanr(ratio[ok], Sph[ok])[0]:+.3f}")
    nearm2 = ok & (basin(l) == 2) & (dist < .02)
    P(f"     links of harmonic 2 within 0.02 lambda0 (envelope ~ constant, 9.5-11.1): |dF|/|dL| percentiles 10/50/90 = {np.round(np.percentile(ratio[nearm2], [10, 50, 90]), 2).tolist()} (n={int(nearm2.sum())})")
    summary[tag] = {kk: (M[kk]['phase'], M[kk]['length']) for kk in M}; summary[tag]['LFperm'] = (sh['phase'], sh['length'])

P("\n== D2. Per example: where does the teacher push a string, and how much does each rule listen? (saved states, it 49-499) ==")
P(" compat = nu*(c_s+c_t)/2 with nu = -sign r(L): +1 = endpoints in the low-strain mode of the string's current harmonic,")
P(" -1 = in the strained mode. 'inward push' = nu*dc > 0, which moves the string toward its harmonic for L and F alike (sign r' = nu sign eps).")
P(" (LL, L = linear trajectories; FF, F = log trajectories, read from the original runs: checks that the pattern is not an artefact of L's states)")
for tag in ('LL', 'L', 'FF', 'F'):
    S_ = snap[tag]; l = S_['l']; rr, dr_ = r_and_dr(l); nu_ = -np.sign(rr)[:, None, :]
    c_, b_ = S_['c'], S_['b']; dc = b_ - c_; comp = nu_*(c_ + b_)/2; wgt = 1/((1 + rr[:, None, :]*c_)*(1 + rr[:, None, :]*b_))
    act = dc != 0; push = (nu_*dc > 0)
    P(f" [{tag}] active (string, example) pairs: {int(act.sum())}")
    P("   compat bin        share of pairs  frac inward push   median weight 1/(Ds Dt)   share of L's |sum|   share of F's |sum|")
    totL = np.abs(dc[act]).sum(); totF = np.abs((wgt*dc)[act]).sum()
    for lo_, hi_ in ((-1.01, -.5), (-.5, 0), (0, .5), (.5, .9), (.9, 1.01)):
        mk = act & (comp >= lo_) & (comp < hi_)
        P(f"   [{max(lo_, -1):+.1f},{min(hi_, 1):+.1f})      {mk.sum()/act.sum():.3f}          {push[mk].mean():.3f}            {np.median(wgt[mk]):9.3f}              {np.abs(dc[mk]).sum()/totL:.3f}              {np.abs((wgt*dc)[mk]).sum()/totF:.3f}")
    side_in = np.zeros(65, bool); side_in[:48] = True
    for nm, msk in (('input-side', side_in), ('output-side', ~side_in)):
        mk = act & msk[None, None, :]
        P(f"   {nm:11s}: frac inward push in low-strain examples {push[mk & (comp > 0)].mean():.3f} vs strained {push[mk & (comp < 0)].mean():.3f}; "
          f"share of pairs low-strain {np.mean(comp[mk] > 0):.3f}")
    eps = l - Lm_of(l); gl = -dr_*dc.mean(1); gf = -dr_*(wgt*dc).mean(1)
    gpos = -dr_*np.where(comp > 0, dc, 0).mean(1); gneg = -dr_*np.where(comp < 0, dc, 0).mean(1)
    inw = lambda g: (np.sign(g)*np.sign(eps) < 0)[np.abs(g) > 1e-12].mean()
    P(f"   per string, fraction of directions pointing inward: L {inw(gl):.3f}; F {inw(gf):.3f}; L on low-strain examples only {inw(gpos):.3f}; L on strained examples only {inw(gneg):.3f}")
    dP_, dR_ = dPR(l); Ss, St = S_['Ss'], S_['St']
    v_e = -((St - Ss)*dP_[:, None, :] + (St*b_ - Ss*c_)*dR_[:, None, :])          # direct-energy contrast V, per example
    v_in = (np.sign(v_e)*np.sign(eps)[:, None, :] < 0); gv = v_e.mean(1)
    P(f"   direct energy V (needs intensities; computed here from the saved phasors): per string inward {inw(gv):.3f}; per example inward push "
      f"low-strain {v_in[act & (comp > 0)].mean():.3f} vs strained {v_in[act & (comp < 0)].mean():.3f}; share of V's |sum| from strained examples "
      f"{np.abs(v_e[act & (comp < 0)]).sum()/np.abs(v_e[act]).sum():.3f} (L {np.abs(dc[act & (comp < 0)]).sum()/np.abs(dc[act]).sum():.3f}, F {np.abs((wgt*dc)[act & (comp < 0)]).sum()/np.abs((wgt*dc)[act]).sum():.3f})")
    Ds_, Dt_ = 1 + rr[:, None, :]*c_, 1 + rr[:, None, :]*b_
    contrib = {'V (direct energy)': v_e, 'L (linear)': -dr_[:, None, :]*dc, 'S (keeps intensity)': -dr_[:, None, :]*(St*b_/Dt_ - Ss*c_/Ds_),
               'F (log)': -dr_[:, None, :]*wgt*dc, 'P part (dc/Ds^2)': -dr_[:, None, :]*dc/Ds_**2, 'R part (-r dc^2/(Ds^2 Dt))': -dr_[:, None, :]*(-rr[:, None, :]*dc**2/(Ds_**2*Dt_))}
    P("   same states, every rule: per-string inward fraction | share of the rule's |sum| from strained examples | inward fraction of per-example pushes")
    for nm, ce in contrib.items():
        P(f"     {nm:26s} {inw(ce.mean(1)):.3f} | {np.abs(ce[act & (comp < 0)]).sum()/np.abs(ce[act]).sum():.3f} | {(np.sign(ce)*np.sign(eps)[:, None, :] < 0)[act].mean():.3f}")
    bm = basin(l)
    for m_ in (2, 3, 4):
        mk = (bm == m_) & (np.abs(gl) > 1e-12); mkx = act & (bm == m_)[:, None, :]
        P(f"     m={m_}: share of L's |sum| from strained examples {np.abs(dc[mkx & (comp < 0)]).sum()/np.abs(dc[mkx]).sum():.3f}, of F's {np.abs((wgt*dc)[mkx & (comp < 0)]).sum()/np.abs((wgt*dc)[mkx]).sum():.3f}; "
          f"median |dc| strained {np.median(np.abs(dc[mkx & (comp < 0)])):.4f} vs low-strain {np.median(np.abs(dc[mkx & (comp > 0)])):.4f}")
        P(f"     m={m_}: L {np.mean((np.sign(gl)*np.sign(eps) < 0)[mk]):.3f}  F {np.mean((np.sign(gf)*np.sign(eps) < 0)[mk]):.3f}  low-strain only {np.mean((np.sign(gpos)*np.sign(eps) < 0)[mk & (np.abs(gpos) > 1e-12)]):.3f}  strained only {np.mean((np.sign(gneg)*np.sign(eps) < 0)[mk & (np.abs(gneg) > 1e-12)]):.3f}")

P("\n== D3. G7 rules in their own saved states (it 49-499): step size, saturation and overshoot (verifies C8's untested P remark) ==")
P(" rule  mean|step|  frac |step|>1.4 (tanh saturated)  frac overshoot (inward and |step|>2|eps|)  frac one-step basin change  frac inward")
for r_ in RULES7:
    st, ee, bc, inn = [], [], [], []
    for s in SEEDS7:
        z_ = ld(G7, s, r_)
        for it in (49, 99, 199, 499):
            l_ = z_[f'pre_update_{it}_L']; d_ = 1.5*np.tanh(10*z_[f'pre_update_{it}_g']); e_ = l_ - Lm_of(l_)
            st.append(d_.ravel()); ee.append(e_.ravel()); bc.append((basin(np.clip(l_ + d_, 14, 178)) != basin(l_)).ravel())
    st, ee, bc = map(np.concatenate, (st, ee, bc)); inw = np.sign(st)*np.sign(ee) < 0
    P(f"  {r_}    {np.abs(st).mean():.4f}        {np.mean(np.abs(st) > 1.4):.4f}                          {np.mean(inw & (np.abs(st) > 2*np.abs(ee))):.4f}                                   {bc.mean():.4f}              {inw[st != 0].mean():.3f}")

P("\n== E. Final tuning by harmonic index m (final lengths, all links) ==")
P(" arm   m:  n   median |eps|/lambda0   median |phase dev| (deg)   (phase slope k coth u falls with m: x3.3, x2.3, x1.8 at m=2,3,4)")
fl = cmp['final_lengths']
for a_ in ('LL', 'LF', 'FL', 'FF', 'L', 'F', 'S', 'R'):
    Lx = fl[arm == a_]; mm = basin(Lx); e = np.abs(Lx - Lm_of(Lx))/lam0; pdv = phase(Lx)
    P(f" {a_:3s} " + "  ".join(f"m{m_}: {int((mm == m_).sum()):4d} {np.median(e[mm == m_]):9.2e} {np.median(pdv[mm == m_]):9.3g}" for m_ in (1, 2, 3, 4, 5) if (mm == m_).sum() > 20)
      + "   | input-side m2 median |eps| " + f"{np.median(e[:, :48][mm[:, :48] == 2]):.2e}, output-side m2 {np.median(e[:, 48:][mm[:, 48:] == 2]):.2e}")
P(" ratio of median phase deviation m2/m4 (=1 if precision were allocated to equalise phase error):")
for a_ in ('LL', 'FF', 'L', 'F', 'S'):
    Lx = fl[arm == a_]; mm = basin(Lx); pdv = phase(Lx); e = np.abs(Lx - Lm_of(Lx))/lam0
    P(f"   {a_:3s}: phase m2/m4 {np.median(pdv[mm == 2])/np.median(pdv[mm == 4]):.2f}; length m2/m4 {np.median(e[mm == 2])/np.median(e[mm == 4]):.2f}")

P("\n== F. Teacher activity at the saved instants (fraction of active examples; all 4 inactive = neutral set) ==")
for d, cells, seeds in ((G8, CELLS8, SEEDS8), (G7, ('L', 'F', 'S'), SEEDS7)):
    for r_ in cells:
        acts = {it: np.concatenate([ld(d, s, r_)[f'pre_update_{it}_active'] for s in seeds]) for it in (0, 99, 499)}
        P(f"  {r_:3s} " + "  ".join(f"it{it}: active {a.mean():.3f}, networks fully neutral {int((~a.any(1)).sum()):3d}/120" for it, a in acts.items()))
json.dump({t: {kk: [float(v[0]), float(v[1])] for kk, v in s.items()} for t, s in summary.items()}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'c10_controlA_summary.json'), 'w'), indent=1)
