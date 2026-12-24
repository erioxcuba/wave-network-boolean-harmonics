"""C13 - independent check of G12a on the frozen G11 states (no training, no new trajectories).

Reads the G12a bundle as data only (np.load with allow_pickle=False, json). Nothing from the bundle is imported or run.
Own code for: string tables (closed forms), endpoint correlations, the four G11 signals (L, C, H, F), realized steps,
the active-example decomposition F = A + B (covariance in pairwise form), the all-four variant, the per-network budget
matching (Brent, not bisection) and the one-step geometry.
  A  integrity (SHA256SUMS, SHA256_before, model copies and G7-L files against the hashes G11 recorded)
  B  G11 corrections: signals and realized steps of the 4 rule files x 4 snapshots; delta on inactive examples; tables
  C  decomposition and every G12a summary (13 collections), both averaging conventions
  D  equal-motion comparison and one-step geometry; convention and norm sensitivity
  E-G post hoc: what the geometric endpoints measure; direction vs size; where F puts its motion
  H  G11 summaries recomputed from the stored arrays (no simulation); exact McNemar and Holm
  I  post hoc: strings still detuned at step 200 by their class at step 0

Usage: python -I -X utf8 c13_verify.py <dir audit/g12a of the G12a branch> <dir with the G7 run files 6xxxx_L.npz>
"""
import sys, json, hashlib, time
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

T0 = time.time()
ROOT = Path(sys.argv[1]); G11 = ROOT/'reference'/'g11'
SEEDS = (60413, 60427, 60443, 60457, 60493); RULES = ('L', 'C', 'H', 'F'); STEPS = (49, 99, 199)
COLL = [('common', 0)] + [(r, s) for r in RULES for s in STEPS]
def P(*a): print(*a, flush=True)
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

# ---------------- physics: closed forms of the continuum string (Params defaults of the model) ----------------
OM, TEN, RHO, ETA, GAM, AMP = 3.0, 30.65, 0.1, 25/16, 0.25, 0.1
CC = TEN + 1j*OM*RHO*ETA
q = np.sqrt(RHO*(OM**2 - 1j*OM*GAM)/CC)            # principal root, as in the model (Im q < 0)
k = q.real; LAMD = 2*np.pi/k                       # damped wavelength
def PR(L):
    """Energy coefficients of V = P(|a|^2+|b|^2) + 2 R Re(a conj b) (R is real here)."""
    a, b = k*L, q.imag*L
    I = L/2*(np.sinh(2*b)/(2*b) + np.sin(2*a)/(2*a))
    J = L/2*(np.cos(a)*np.sinh(b)/b + np.cosh(b)*np.sin(a)/a)
    pref = TEN*AMP**2/4*np.abs(q/np.sin(q*L))**2
    return pref*I, -pref*J
GRID = np.linspace(12., 180., 6000)                 # the rule is defined on the model's tables: same grid, np.gradient slopes
PG, RG = PR(GRID); dPG, dRG = np.gradient(PG, GRID), np.gradient(RG, GRID)
def r_of(L): return np.interp(L, GRID, RG)/np.interp(L, GRID, PG)
def dr_of(L):
    p_, r_ = np.interp(L, GRID, PG), np.interp(L, GRID, RG)
    return (np.interp(L, GRID, dRG)*p_ - r_*np.interp(L, GRID, dPG))/p_**2
def r_exact(L): P_, R_ = PR(L); return R_/P_
def dr_exact(L, h=1e-5): return (r_exact(L + h) - r_exact(L - h))/(2*h)

LINKS = np.array([(i, 3 + j) for i in range(3) for j in range(16)] + [(3 + j, 19) for j in range(16)] + [(2, 19)])
def corr(u):
    a, b = u[..., LINKS[:, 0]], u[..., LINKS[:, 1]]
    return 2*(a*b.conj()).real/(abs(a)**2 + abs(b)**2 + 1e-30)
def step(L, g): return np.clip(L + 1.5*np.tanh(10*g), 14, 178) - L
def dist(L): return np.abs(L - LAMD/2*np.round(2*L/LAMD))/LAMD   # distance to nearest damped harmonic m*lambda_d/2, in lambda_d
def Qprod(r): return np.prod(-r[:, :64].reshape(-1, 4, 16), axis=1)  # motif j = {A->h_j, B->h_j, ref->h_j, h_j->out}

cal = json.load(open(G11/'calibration.json', encoding='utf-8')); ALPHA = cal['alpha']
res = json.load(open(ROOT/'results.json', encoding='utf-8')); ROWS = {(r['trajectory'], r['step']): r for r in res['rows']}

# ---------------- A. integrity ----------------
P('== A. Integrity ==')
sums = [l.split() for l in open(ROOT/'SHA256SUMS', encoding='utf-8').read().splitlines() if l.strip()]
bad = [f for h, f in sums if sha(ROOT/f.lstrip('*')) != h]
P(f' SHA256SUMS: {len(sums) - len(bad)}/{len(sums)} files match' + (f'; MISMATCH {bad}' if bad else ''))
before = [l.split() for l in open(ROOT/'SHA256_before', encoding='utf-8').read().splitlines() if l.strip()]
P(f' SHA256_before: ' + ', '.join(f'{f} {"ok" if sha(ROOT/f) == h else "DIFFERENT"}' for h, f in before))
orig = cal['original_hashes']; G7 = Path(sys.argv[2]) if len(sys.argv) > 2 else None
P(f' G11 calibration lists {len(orig)} original hashes; model copies in the bundle: ' +
  ', '.join(f'{n} {"ok" if sha(ROOT/"reference"/"model"/n) == h else "DIFFERENT"}' for n, h in orig.items() if not n.startswith('runs/')))

# ---------------- load the 13 collections ----------------
Z = {(s, r): np.load(G11/'runs'/f'{s}_{r}.npz', allow_pickle=False) for s in SEEDS for r in RULES}
def collection(traj, t):
    src = 'L' if traj == 'common' else traj
    v = {key: np.concatenate([Z[s, src][f'pre_{t}_{key}'] for s in SEEDS]) for key in ('L', 'alone', 'taught', 'active', 'g', 'd')}
    return v

# ---------------- B. signals and steps of G11 ----------------
P('\n== B. G11 corrections (signals g and realized steps d) recomputed from the stored endpoint states ==')
same0 = all(np.array_equal(Z[s, 'L'][f'pre_0_{key}'], Z[s, r][f'pre_0_{key}']) for s in SEEDS for r in RULES for key in ('L', 'alone', 'taught', 'active'))
P(f' step-0 state (L, alone, taught, active) bit-identical in the four rule files: {same0}')
l0_g7 = None
if G7 is not None:
    l0_g7 = max(float(abs(Z[s, 'L']['L0'] - np.load(G7/f'{s}_L.npz', allow_pickle=False)['L_final']).max()) for s in SEEDS)
    eq_l0 = all(np.array_equal(Z[s, r]['L0'], Z[s, 'L']['L0']) for s in SEEDS for r in RULES)
    P(f' G11 L0 vs G7-L final lengths (commit 4c43f6d copy): max diff {l0_g7:.1e}; L0 identical across the four rules: {eq_l0}')
    eq_pre0 = all(np.array_equal(Z[s, 'L']['pre_0_L'], Z[s, 'L']['L0']) for s in SEEDS)
    P(f' pre_0_L equals L0: {eq_pre0}')
    P(' G7-L run files used by G11 (hashes in calibration.json) vs my copy of G7 (4c43f6d): ' +
      ', '.join(f'{n.split("/")[-1]} {"ok" if sha(G7/n.split("/")[-1]) == h else "DIFFERENT"}' for n, h in orig.items() if n.startswith('runs/')))
STORE = {}
worst = dict(g=0., d=0.); worst_rel = 0.; inact = 0.; minD = 9.; maxabsr = 0.; tab_vs_exact = []; nchk = 0
def signals(v):
    L = v['L']; cs, ct = corr(v['alone']), corr(v['taught']); de = ct - cs
    r, dr = r_of(L), dr_of(L)
    Ds, Dt = 1 + r[:, None, :]*cs, 1 + r[:, None, :]*ct
    gL = -dr*de.mean(1); w = 1/(Ds*Dt); gF = -dr*(w*de).mean(1)
    return dict(L=L, act=v['active'], cs=cs, ct=ct, de=de, r=r, dr=dr, w=w, Ds=Ds, Dt=Dt, gL=gL, gF=gF, gH=gL/(1 - r**2), gC=ALPHA*gL, v=v)
# every stored (rule file, snapshot) pair: 4 rules x {0, 49, 99, 199}; the step-0 files hold each rule's own first signal
for rule in RULES:
    for t in (0,) + STEPS:
        v = {key: np.concatenate([Z[s, rule][f'pre_{t}_{key}'] for s in SEEDS]) for key in ('L', 'alone', 'taught', 'active', 'g', 'd')}
        S = signals(v); nat = S['g' + rule]; nchk += 1
        worst['g'] = max(worst['g'], float(abs(nat - v['g']).max())); worst['d'] = max(worst['d'], float(abs(step(S['L'], nat) - v['d']).max()))
        worst_rel = max(worst_rel, float((abs(nat - v['g'])/np.maximum(abs(v['g']), 1e-300))[abs(v['g']) > 1e-8].max()))
        inact = max(inact, float(abs(S['de'][~S['act']]).max()) if (~S['act']).any() else 0.)
        minD = min(minD, float(S['Ds'].min()), float(S['Dt'].min())); maxabsr = max(maxabsr, float(abs(S['r']).max()))
        tab_vs_exact.append(np.abs(S['dr'] - dr_exact(S['L'])).ravel()/np.maximum(np.abs(dr_exact(S['L'])).ravel(), 1e-12))
        if t == 0 and rule == 'L': STORE['common', 0] = S
        elif t > 0: STORE[rule, t] = S
tve = np.concatenate(tab_vs_exact)
P(f' {nchk} (rule, snapshot) pairs, own signal of each rule file vs stored g: max abs error {worst["g"]:.1e} (max rel. error where |g|>1e-8: {worst_rel:.1e}); realized step vs stored d: {worst["d"]:.1e}')
P(f' delta = c_t - c_s on inactive examples: max |delta| = {inact:.1e}  (must be exactly 0 for p*mean_active = mean_4)')
P(f' positivity of the weights: min over all D_s, D_t = {minD:.4f} (> 0), max |r| = {maxabsr:.4f}')
P(f' table slope r\' vs closed-form r\' (central difference): median rel. diff {np.median(tve):.1e}, p99 {np.quantile(tve, .99):.1e} (the rule is defined with the table slope)')
P(f' max |r| over the whole table [12, 180]: {np.abs(RG/PG).max():.5f}; with |c| <= 1 this gives D >= {1 - np.abs(RG/PG).max():.5f} > 0 for any state, so every weight w is positive')
offs = []
for m_ in range(1, 10):
    Lm = m_*np.pi/k
    if 14 < Lm < 178:
        z_ = brentq(dr_of, Lm - .3, Lm + .3, xtol=1e-14); xs = np.linspace(Lm - .05, Lm + .05, 200001)
        offs.append((m_, (z_ - Lm)/LAMD, (xs[np.argmax(abs(r_of(xs)))] - Lm)/LAMD))
P(' table floor: fixed point of the tabulated rule (zero of the tabulated r\') and peak of the tabulated |r|, offset from m*lambda_d/2 in lambda_d: '
  + ', '.join(f'm={m_} {a_:.2e} / {b_:+.1e}' for m_, a_, b_ in offs) + f'; grid step {(GRID[1] - GRID[0])/LAMD:.1e} lambda_d')

# ---------------- C. decomposition and G12a numbers ----------------
P('\n== C. Decomposition F = A + B (active examples) and the G12a summaries ==')
def decompose(S):
    act, w, de, dr, gL, gF = S['act'], S['w'], S['de'], S['dr'], S['gL'], S['gF']
    n = act.sum(1); p = n/4.
    A = np.zeros_like(gF); B = np.zeros_like(gF); Aall = gL*w.mean(1)
    for i in range(len(n)):
        if n[i] == 0: continue
        wa, da = w[i][act[i]], de[i][act[i]]                       # (n, K)
        A[i] = gL[i]*wa.mean(0)
        # pairwise form of the population covariance: Cov = (1/(2 n^2)) sum_ij (w_i - w_j)(d_i - d_j)
        cov = ((wa[:, None, :] - wa[None, :, :])*(da[:, None, :] - da[None, :, :])).sum((0, 1))/(2*n[i]**2)
        B[i] = -dr[i]*p[i]*cov
    Ball = -dr*((w*de).mean(1) - w.mean(1)*de.mean(1))
    return A, B, Aall, Ball, n
def diag(F, A, B, conflict, mask):
    f, a, b = F[mask], A[mask], B[mask]; both = (abs(f) > 1e-12) & (abs(a) > 1e-12); rev = both & (f*a < 0)
    return dict(links=int(mask.sum()), nonzero_both=int(both.sum()), reversals=int(rev.sum()), reversal_fraction_both=float(rev[both].mean()) if both.any() else None,
                B_l1_over_F_l1=float(abs(b).sum()/max(abs(f).sum(), 1e-30)), F_A_cos=float(f @ a/(np.linalg.norm(f)*np.linalg.norm(a))) if np.linalg.norm(a)*np.linalg.norm(f) > 0 else None,
                fraction_F_mass_on_reversed=float(abs(f[rev]).sum()/max(abs(f).sum(), 1e-30)), conflict_links=int(conflict[mask].sum()),
                reverse_without_conflict=int((rev & ~conflict[mask]).sum()))
err_id = err_all = err_one = 0.; cmp_worst = {}; mism = []
for traj, t in COLL:
    S = STORE[traj, t]; A, B, Aall, Ball, n = decompose(S); F = S['gF']
    err_id = max(err_id, float(abs(F - A - B).max())); err_all = max(err_all, float(abs(F - Aall - Ball).max()))
    if (n == 1).any(): err_one = max(err_one, float(abs(B[n == 1]).max()))
    conflict = (S['de'] > 1e-10).any(1) & (S['de'] < -1e-10).any(1)
    S.update(A=A, B=B, Aall=Aall, Ball=Ball, n=n, conflict=conflict)
    full = np.ones_like(F, bool); row = ROWS[traj, t]
    mine = dict(n_counts=np.bincount(n, minlength=5).tolist(), active=diag(F, A, B, conflict, full), allfour=diag(F, Aall, Ball, conflict, full),
                by_n={str(j): diag(F, A, B, conflict, np.broadcast_to((n == j)[:, None], F.shape)) for j in range(5)})
    S['diag'] = mine
    for key in ('reversals', 'nonzero_both', 'conflict_links', 'reverse_without_conflict'):
        for conv, rk in (('active', 'active_decomp'), ('allfour', 'full_decomp')):
            if mine[conv][key] != row[rk][key]: mism.append((traj, t, conv, key, mine[conv][key], row[rk][key]))
    if mine['n_counts'] != row['n_counts']: mism.append((traj, t, 'n_counts', mine['n_counts'], row['n_counts']))
    for key in ('B_l1_over_F_l1', 'F_A_cos', 'reversal_fraction_both', 'fraction_F_mass_on_reversed'):
        cmp_worst[key] = max(cmp_worst.get(key, 0.), abs(mine['active'][key] - row['active_decomp'][key]), abs(mine['allfour'][key] - row['full_decomp'][key]))
    for j in range(5):
        a_, b_ = mine['by_n'][str(j)], row['by_n'][str(j)]
        if a_['reversals'] != b_['reversals'] or a_['nonzero_both'] != b_['nonzero_both']:
            mism.append((traj, t, 'by_n', j, 'reversals/nonzero_both', (a_['reversals'], a_['nonzero_both']), (b_['reversals'], b_['nonzero_both'])))
P(f' |F - (A + B)| with B from the pairwise covariance formula: {err_id:.1e}; all-four variant |F - (Aall + Ball)|: {err_all:.1e}; max |B| with one active example: {err_one:.1e}')
P(f' integer counts vs results.json (n per network, nonzero links, reversals, conflict links, reversals without conflict, per n; both conventions): '
  + ('all equal in the 13 collections' if not mism else f'{len(mism)} differences (mine, theirs): {mism}'))
P(f' max |mine - results.json| over the 13 collections, both conventions: ' + ', '.join(f'{k} {v:.1e}' for k, v in cmp_worst.items()))
near = {}
for traj, t, *_ in [m for m in mism if m[0] != 'geom']:
    S = STORE[traj, t]; F = S['gF']
    for nm, A_ in (('A', S['A']), ('Aall', S['Aall'])):
        mn = np.minimum(abs(F), abs(A_)); near[traj, t, nm] = int(((mn > 1e-13) & (mn < 1e-11)).sum())
P(f' the count differences sit at the 1e-12 tolerance: links with min(|F|,|A|) between 1e-13 and 1e-11 in those collections: {near}')
P('\n collection   n=0..4 networks      reversals (share of links with F,A != 0)   F mass on reversed   sum|B|/sum|F|   cos(A,F)   [all-four: sum|B|/sum|F|, cos]')
for traj, t in COLL:
    d = STORE[traj, t]['diag']; a, f4 = d['active'], d['allfour']
    P(f' {traj:>6}_{t:<4} {str(d["n_counts"]):22s} {a["reversals"]:5d}/{a["nonzero_both"]:<5d} = {a["reversal_fraction_both"]:.3f}             {a["fraction_F_mass_on_reversed"]:.3f}              {a["B_l1_over_F_l1"]:.3f}          {a["F_A_cos"]:.3f}      [{f4["B_l1_over_F_l1"]:.3f}, {f4["F_A_cos"]:.3f}]')
d0 = STORE['common', 0]['diag']
P(' common state, reversals by number of active examples n=1..4: ' + ', '.join(f'{j}: {d0["by_n"][str(j)]["reversals"]}/{d0["by_n"][str(j)]["nonzero_both"]} = {d0["by_n"][str(j)]["reversal_fraction_both"]:.4f}' for j in range(1, 5)))

# sign identity: w*delta = (1/D_s - 1/D_t)/r  =>  F = -(r'/r) mean(1/D_s - 1/D_t),  L = -(r'/r) mean(D_t - D_s)
S = STORE['common', 0]; r3 = S['r'][:, None, :]; Ds, Dt = 1 + r3*S['cs'], 1 + r3*S['ct']
idd = abs(S['w']*S['de'] - (1/Ds - 1/Dt)/r3)/np.maximum(abs(S['w']*S['de']), 1e-300)
P(f' identity w*delta = (1/D_s - 1/D_t)/r: max rel. error {float(idd[abs(S["w"]*S["de"]) > 1e-12].max()):.1e} (common state)')

# ---------------- D. matched budgets: own root finder ----------------
P('\n== D. Equal total realized motion per network (own Brent root finder) and one-step geometry ==')
def match(L, g, target):
    out = np.zeros_like(L); scale = np.zeros(len(L)); ok = np.ones(len(L), bool)
    for i in range(len(L)):
        if target[i] == 0: continue
        f = lambda s: abs(step(L[i], s*g[i])).sum() - target[i]
        hi = 1.
        while f(hi) < 0 and hi < 1e12: hi *= 2
        if f(hi) < 0: ok[i] = False; continue
        s = brentq(f, 0., hi, xtol=1e-15, rtol=4*np.finfo(float).eps, maxiter=500)
        scale[i] = s; out[i] = step(L[i], s*g[i])
    return out, scale, ok
def geom(L, d, mask):
    r0, r1 = r_of(L), r_of(L + d); q0, q1 = Qprod(r0), Qprod(r1); dq = q1 - q0
    m2 = np.broadcast_to(mask[:, None], L.shape); mq = np.broadcast_to(mask[:, None], q0.shape)
    good, badq = (q0 > 0) & mq, (q0 < 0) & mq
    return dict(move=float(abs(d[m2]).mean()), ddist=float((dist(L + d) - dist(L))[m2].mean()), dabsr=float((abs(r1) - abs(r0))[m2].mean()),
                dQgood=float(dq[good].mean()) if good.any() else float('nan'), dQbad=float(dq[badq].mean()) if badq.any() else float('nan'),
                repairs=int((badq & (q1 > 0)).sum()), breaks=int((good & (q1 < 0)).sum()))
gw = {}; per_seed = {'A': 0, 'H': 0}; per_seed_r = {'A': 0, 'H': 0}; budget_err = 0.; scale_cmp = 0.
for traj, t in COLL:
    S = STORE[traj, t]; L = S['L']; dF = step(L, S['gF']); target = abs(dF).sum(1)
    dA, sA, okA = match(L, S['A'], target); dH, sH, okH = match(L, S['gH'], target)
    budget_err = max(budget_err, float(abs(abs(dA).sum(1) - target).max()), float(abs(abs(dH).sum(1) - target).max()))
    ok = okA & okH; S.update(dF=dF, dA=dA, dH=dH, ok=ok, target=target, sA=sA, sH=sH)
    G = {name: geom(L, d, ok) for name, d in (('A', dA), ('H', dH), ('F', dF))}; gw[traj, t] = G
    row = ROWS[traj, t]['matched_geom']
    for name, mykey, theirkey in [(n_, a_, b_) for n_ in 'AHF' for a_, b_ in (('ddist', 'delta_distance_lambda'), ('dabsr', 'delta_abs_r'), ('dQgood', 'delta_Q_good'), ('dQbad', 'delta_Q_bad'))]:
        scale_cmp = max(scale_cmp, abs(G[name][mykey] - row[name][theirkey]))
    for name in 'AHF':
        if G[name]['repairs'] != row[name]['repairs'] or G[name]['breaks'] != row[name]['breaks']: mism.append(('geom', traj, t, name))
    for i, s in enumerate(SEEDS):
        msk = ok & (np.arange(len(L))//24 == i)
        gs = {name: geom(L, d, msk) for name, d in (('A', dA), ('H', dH), ('F', dF))}
        for o in 'AH':
            per_seed[o] += gs['F']['ddist'] < gs[o]['ddist']; per_seed_r[o] += gs['F']['dabsr'] > gs[o]['dabsr']
P(f' feasible: {sum(int(STORE[c]["ok"].sum()) for c in COLL)}/1560 network states; max budget error {budget_err:.1e}; max |mine - results.json| over the matched geometry means: {scale_cmp:.1e};'
  f' repairs/breaks: {"identical" if not [m for m in mism if m[0] == "geom"] else [m for m in mism if m[0] == "geom"]}')
# convention check: the matched comparison with the all-four mean weight (Aall = g_L * mean_4(w)) instead of the active mean
conv = []
for c in COLL:
    S = STORE[c]; dAall, _, okAll = match(S['L'], S['Aall'], S['target'])
    conv.append((geom(S['L'], dAall, S['ok'] & okAll)['ddist'], gw[c]['A']['ddist'], gw[c]['F']['ddist']))
P(' matched geometry with the all-four mean weight instead of the active mean (d(dist), Aall vs A vs F): ' + ', '.join(f'{c[0]}_{c[1]} {x[0]:+.1e}/{x[1]:+.1e}/{x[2]:+.1e}' for c, x in zip(COLL, conv)))
P(f' F lowers the distance more than matched A in {sum(gw[c]["F"]["ddist"] < gw[c]["A"]["ddist"] for c in COLL)}/13 collections and than matched H in {sum(gw[c]["F"]["ddist"] < gw[c]["H"]["ddist"] for c in COLL)}/13;'
  f' per collection and seed: vs A {per_seed["A"]}/65, vs H {per_seed["H"]}/65; F raises |r| more: vs A {per_seed_r["A"]}/65, vs H {per_seed_r["H"]}/65')
P('\n collection   mean |step|   d(dist)/lambda_d: A, H, F          d|r|: A, H, F                       dQ(Q>0): A, H, F             dQ(Q<0): A, H, F           repairs/breaks A, H, F')
for c in COLL:
    G = gw[c]
    P(f' {c[0]:>6}_{c[1]:<4} {G["F"]["move"]:.5f}    ' + ', '.join(f'{G[x]["ddist"]:+.2e}' for x in 'AHF') + '   ' + ', '.join(f'{G[x]["dabsr"]:+.2e}' for x in 'AHF')
      + '   ' + ', '.join(f'{G[x]["dQgood"]:+.4f}' for x in 'AHF') + '   ' + ', '.join(f'{G[x]["dQbad"]:+.4f}' for x in 'AHF') + '   ' + ', '.join(f'{G[x]["repairs"]}/{G[x]["breaks"]}' for x in 'AHF'))

# sensitivity of the matched comparison to the norm of the budget (post hoc): sum of squares and maximum instead of sum of |d|
def match_norm(L, g, target, norm):
    out = np.zeros_like(L)
    for i in range(len(L)):
        if target[i] == 0: continue
        f = lambda s: norm(step(L[i], s*g[i])) - target[i]
        hi = 1.
        while f(hi) < 0 and hi < 1e12: hi *= 2
        out[i] = step(L[i], brentq(f, 0., hi, xtol=1e-15, maxiter=500)*g[i])
    return out
wins = {'L2': [0, 0], 'Linf': [0, 0]}; rows_n = []
for c in COLL:
    S = STORE[c]; L = S['L']; ok = S['ok']
    for nm, norm in (('L2', lambda x: np.sqrt((x**2).sum())), ('Linf', lambda x: abs(x).max())):
        tgt = np.array([norm(x) for x in S['dF']])
        gA, gH, gF_ = geom(L, match_norm(L, S['A'], tgt, norm), ok), geom(L, match_norm(L, S['gH'], tgt, norm), ok), geom(L, S['dF'], ok)
        wins[nm][0] += gF_['ddist'] < gA['ddist']; wins[nm][1] += gF_['ddist'] < gH['ddist']
        if c == ('common', 0): rows_n.append(f'{nm}: A {gA["ddist"]:+.2e} (motion {gA["move"]:.4f}), H {gH["ddist"]:+.2e} (motion {gH["move"]:.4f}), F {gF_["ddist"]:+.2e}')
P(' norm sensitivity (match the sum of squares or the largest |step| instead of the sum of |step|): F lowers the distance more than A / H in '
  + ', '.join(f'{nm} {w[0]}/13, {w[1]}/13' for nm, w in wins.items()) + ' collections; common state: ' + '; '.join(rows_n))

# ---------------- E. post hoc: what the geometric endpoints measure ----------------
P('\n== E. Post hoc: the geometric endpoints are one quantity (tuning within the current basin) ==')
agree = []; agree_far = []; wagree = []
for c in COLL:
    S = STORE[c]; L = S['L']
    for d in (S['dF'], S['dA'], S['dH']):
        dd, dr_ = dist(L + d) - dist(L), abs(r_of(L + d)) - abs(r_of(L))
        same_basin = np.round(2*L/LAMD) == np.round(2*(L + d)/LAMD)
        m = (abs(d) > 1e-9) & same_basin & (abs(dd) > 1e-12) & (abs(dr_) > 1e-12)
        ok_ = (dd < 0) == (dr_ > 0)
        agree.append(ok_[m].mean()); agree_far.append(ok_[m & (dist(L) > .005) & (dist(L + d) > .005)].mean())
        wagree.append(abs(d)[m & ok_].sum()/abs(d)[m].sum())
P(f' per moving string (same nearest harmonic before and after): "distance falls" <=> "|r| rises" in {min(agree):.4f}-{max(agree):.4f} of strings, '
  f'{min(wagree):.4f}-{max(wagree):.4f} of the motion; strings farther than 0.005 lambda_d before and after: {min(agree_far):.4f}-{max(agree_far):.4f} (39 step sets)')
S = STORE['common', 0]; L = S['L']; d = S['dF']; dd, dr_ = dist(L + d) - dist(L), abs(r_of(L + d)) - abs(r_of(L))
m = (abs(d) > 1e-9) & (abs(dd) > 1e-12) & (abs(dr_) > 1e-12); bad_ = m & ((dd < 0) != (dr_ > 0))
P(f' common state, F: disagreements {int(bad_.sum())} of {int(m.sum())} moving strings; their median distance {np.median(dist(L)[bad_]):.1e} lambda_d (all moving: {np.median(dist(L)[m]):.1e}); '
  f'grid step of the tables = {(GRID[1] - GRID[0])/LAMD:.1e} lambda_d; their share of |d(dist)|: {abs(dd[bad_]).sum()/abs(dd[m]).sum():.4f}')
# first-order criterion from w*delta = (1/D_s - 1/D_t)/r: F raises |r| iff mean_4(1/D_t) > mean_4(1/D_s); L, A, H iff mean_4(D_t) < mean_4(D_s)
crit = []
for c in COLL:
    S = STORE[c]; L = S['L']
    predF = (1/S['Dt']).mean(1) > (1/S['Ds']).mean(1); predL = S['Dt'].mean(1) < S['Ds'].mean(1)
    for pred, d, g in ((predF, S['dF'], S['gF']), (predL, S['dA'], S['A'])):
        dr_ = abs(r_of(L + d)) - abs(r_of(L)); small = (abs(d) > 1e-9) & (abs(d) < 0.05) & (abs(g) > 1e-12) & (abs(dr_) > 1e-14) & (dist(L) > .005)
        crit.append(((dr_ > 0) == pred)[small].mean())
P(f' first-order criterion (F raises |r| iff mean(1/D_t) > mean(1/D_s); A, H, L iff mean(D_t) < mean(D_s)) vs realized sign of d|r|,'
  f' steps < 0.05 on strings farther than 0.005 lambda_d: agreement {min(crit):.4f}-{max(crit):.4f}')
S = STORE['common', 0]
tunF = ((1/S['Dt']).mean(1) > (1/S['Ds']).mean(1))[abs(S['gF']) > 1e-12].mean(); tunL = (S['Dt'].mean(1) < S['Ds'].mean(1))[abs(S['gL']) > 1e-12].mean()
P(f' common state, strings with a signal whose first-order move raises |r| (tunes): F {tunF:.3f}, L/A/H {tunL:.3f}')
for c in COLL:
    S = STORE[c]; m = (abs(S['gF']) > 1e-12) & (abs(S['A']) > 1e-12)
    S['tunF'] = ((1/S['Dt']).mean(1) > (1/S['Ds']).mean(1)); S['tunL'] = (S['Dt'].mean(1) < S['Ds'].mean(1))
P(' tuning share among strings with a signal, F vs L-direction rules, by collection: ' + ', '.join(
    f'{c[0]}_{c[1]} {STORE[c]["tunF"][abs(STORE[c]["gF"]) > 1e-12].mean():.2f}/{STORE[c]["tunL"][abs(STORE[c]["gL"]) > 1e-12].mean():.2f}' for c in COLL))
S = STORE['common', 0]; L = S['L']
for name, d in (('F', S['dF']), ('A', S['dA']), ('H', S['dH'])):
    r0, r1 = r_of(L), r_of(L + d); q0, q1 = Qprod(r0), Qprod(r1)
    flips = (np.sign(r0) != np.sign(r1)).sum()
    # Q change if only the moduli changed (signs frozen): shows dQ is |r| amplification
    q_mod = np.prod(-(np.sign(r0)*abs(r1))[:, :64].reshape(-1, 4, 16), axis=1)
    good, badq = q0 > 0, q0 < 0
    P(f' common, {name}: strings changing the sign of r: {int(flips)}/7800; dQ(Q>0) {float((q1 - q0)[good].mean()):+.5f} vs moduli-only {float((q_mod - q0)[good].mean()):+.5f};'
      f' dQ(Q<0) {float((q1 - q0)[badq].mean()):+.5f} vs moduli-only {float((q_mod - q0)[badq].mean()):+.5f}; motifs with Q<0: {int(badq.sum())}/1920')

# ---------------- F. post hoc: direction vs size inside the matched comparison ----------------
P('\n== F. Post hoc split of F - A(matched) into direction (sign) and size (G8/G9-style hybrids at the same budget) ==')
P(' all steps have the same total realized motion per network as F. Direction from L (= sign of A, H) or from F; sizes from the named rule.')
P(' LM = L with a common gain per network (G9 arm LM); LF = sign(L)*|d_F| (G8/G9 arm LF); F_LM = sign(F)*|d_LM|; F_A = sign(F)*|d_A matched|')
P(' collection   d(dist)/lambda_d: LM, A, LF, F_LM, F_A, F                              share of F\'s d(dist) reached: LM, A, LF, F_LM, F_A   | d|r|: LM, LF, F_LM, F')
split = {}; shares = {key: [] for key in ('LM', 'A', 'LF', 'F_LM', 'F_A')}
for c in COLL:
    S = STORE[c]; L = S['L']; ok = S['ok']
    dLM, _, okLM = match(L, S['gL'], S['target']); S['dLM'] = dLM
    sgnL = np.sign(S['gL']); sgnF = np.sign(S['gF'])
    hyb = dict(LM=dLM, A=S['dA'], LF=np.clip(L + sgnL*abs(S['dF']), 14, 178) - L, F_LM=np.clip(L + sgnF*abs(dLM), 14, 178) - L,
               F_A=np.clip(L + sgnF*abs(S['dA']), 14, 178) - L, F=S['dF'])
    G = {n_: geom(L, d, ok & okLM) for n_, d in hyb.items()}; split[c] = G
    for key in shares: shares[key].append(G[key]['ddist']/G['F']['ddist'])
    P(f' {c[0]:>6}_{c[1]:<4} ' + ', '.join(f'{G[x]["ddist"]:+.2e}' for x in G) + '   ' + ', '.join(f'{G[x]["ddist"]/G["F"]["ddist"]:+.2f}' for x in ('LM', 'A', 'LF', 'F_LM', 'F_A'))
      + '   | ' + ', '.join(f'{G[x]["dabsr"]:+.1e}' for x in ('LM', 'LF', 'F_LM', 'F')))
P(' range over the 13 collections of the share of F\'s distance reduction: ' + ', '.join(f'{key} {min(v):+.2f} to {max(v):+.2f}' for key, v in shares.items()))
deficit = 0.
for c in COLL:
    S = STORE[c]; L = S['L']; tot = abs(S['dF']).sum()
    for sg, sz in ((np.sign(S['gL']), abs(S['dF'])), (np.sign(S['gF']), abs(S['dLM'])), (np.sign(S['gF']), abs(S['dA']))):
        deficit = max(deficit, 1 - abs(np.clip(L + sg*sz, 14, 178) - L).sum()/tot)
P(f' budget check: the hybrids differ from F\'s total motion only through the bounds and zero signals: max relative deficit {deficit:.1e}')
# where does F's tuning come from: conflict vs no conflict, reversed vs not
P('\n common state, share of F\'s and matched A\'s distance change by string class (sum of d(dist) over strings, lambda_d):')
S = STORE['common', 0]; L = S['L']
rev = (abs(S['gF']) > 1e-12) & (abs(S['A']) > 1e-12) & (S['gF']*S['A'] < 0)
cls = {'no conflict': ~S['conflict'], 'conflict, same sign': S['conflict'] & ~rev, 'conflict, reversed': rev}
for name, d in (('F', S['dF']), ('A', S['dA']), ('H', S['dH'])):
    dd = dist(L + d) - dist(L)
    P(f'  {name}: total {dd.sum():+.4f}; ' + '; '.join(f'{k_} ({int(m.sum())} strings) {dd[m].sum():+.4f}, motion {abs(d[m]).sum():.2f}' for k_, m in cls.items()))

# ---------------- G. post hoc: which strings get F's motion ----------------
P('\n== G. Post hoc: how F allocates the same budget (common state and F trajectory) ==')
for c in (('common', 0), ('L', 49), ('F', 49), ('F', 199)):
    S = STORE[c]; L = S['L']; d0 = dist(L)
    bins = [0, .005, .02, .05, .1, .26]
    out = []
    for name, d in (('F', S['dF']), ('A', S['dA']), ('H', S['dH'])):
        tot = abs(d).sum(); out.append(name + ' ' + ' '.join(f'{abs(d)[(d0 >= lo) & (d0 < hi)].sum()/tot:.2f}' for lo, hi in zip(bins[:-1], bins[1:])))
    shares = ' '.join(f'{((d0 >= lo) & (d0 < hi)).mean():.2f}' for lo, hi in zip(bins[:-1], bins[1:]))
    P(f' {c[0]}_{c[1]}: share of strings by distance bin [0,.005,.02,.05,.1,.25] lambda_d: {shares} | share of motion: ' + ' | '.join(out))
    toward = {}
    for name, d in (('F', S['dF']), ('A', S['dA']), ('H', S['dH'])):
        mv = abs(d) > 1e-9; dd = dist(L + d) - dist(L)
        toward[name] = f'{(dd[mv] < 0).mean():.3f} of moving strings, {abs(d)[mv & (dd < 0)].sum()/abs(d).sum():.3f} of motion'
    P('   moves toward the nearest harmonic: ' + '; '.join(f'{k_} {v_}' for k_, v_ in toward.items()))

# ---------------- H. G11 summary numbers recomputed from the stored arrays (no simulation) ----------------
P('\n== H. G11 summaries recomputed from the stored arrays (hits, angles, lengths, crossings, motion); no simulation ==')
g11 = json.load(open(G11/'G11_results.json', encoding='utf-8'))
cuts = Z[SEEDS[0], 'L']['cuts']; same_cuts = all(np.array_equal(Z[s, r]['cuts'], cuts) for s in SEEDS for r in RULES)
cuts_mine = np.array([brentq(lambda x: np.interp(x, GRID, RG), a_, b_) for a_, b_ in zip(np.arange(1, 10)*np.pi/k + .3*np.pi/k, np.arange(1, 10)*np.pi/k + .7*np.pi/k)])
P(f' stored basin cuts identical in all files: {same_cuts}; vs zeros of the tabulated R: max diff {abs(np.sort(cuts) - cuts_mine[:len(cuts)]).max():.1e}')
def cat(rule, key): return np.concatenate([Z[s, rule][key] for s in SEEDS])
hdr = ' rule  perfect at 0/50/100/200     by seed (200)        fresh  rescued/lost  mean acc   mean dist  within .01  fav. motifs  crossings  changed basins  motion/link  median worst angle'
P(hdr); diffs = []
for rule in RULES:
    hits = {t: cat(rule, f'hits_{t}') for t in (0, 50, 100, 200)}; perf = {t: hits[t].all(1) for t in hits}
    Lf = cat(rule, 'L_200'); L0 = cat(rule, 'L0'); same_final = np.array_equal(Lf, cat(rule, 'L_final'))
    dd = dist(Lf); qf = Qprod(r_of(Lf)); bs0, bsf = np.searchsorted(cuts, L0), np.searchsorted(cuts, Lf)
    worst_ang = cat(rule, 'angles_200').max(1)
    mine = dict(perfect=int(perf[200].sum()), by_seed=[int(perf[200][i*24:(i + 1)*24].sum()) for i in range(5)], fresh_perfect=int(cat(rule, 'hits_fresh_final').all(1).sum()),
                rescues=int((perf[200] & ~perf[0]).sum()), lost=int((~perf[200] & perf[0]).sum()), total_crossings=int(cat(rule, 'crossings').sum()),
                changed_basins=int((bs0 != bsf).sum()), motion_mean_per_link=float(cat(rule, 'motion').mean()), median_worst_angle=float(np.median(worst_ang)))
    curve = [int(perf[t].sum()) for t in (0, 50, 100, 200)]
    ref = g11['summary'][rule]; c200 = ref['curve'][3]
    for key in mine:
        if isinstance(mine[key], float): diffs.append(abs(mine[key] - ref[key]))
        elif mine[key] != ref[key]: diffs.append(('MISMATCH', rule, key, mine[key], ref[key]))
    if curve != [c_['perfect'] for c_ in ref['curve']]: diffs.append(('MISMATCH curve', rule, curve))
    for key, val in (('mean_accuracy', hits[200].mean()), ('distance_damped', dd.mean()), ('within_001', (dd < .01).mean()), ('favorable_motifs', (qf > 0).mean())):
        diffs.append(abs(float(val) - c200[key]))
    P(f' {rule}     {str(curve):24s} {str(mine["by_seed"]):20s} {mine["fresh_perfect"]:4d}   {mine["rescues"]:3d}/{mine["lost"]:<3d}      {hits[200].mean():.4f}    {dd.mean():.6f}   {(dd < .01).mean():.4f}     {(qf > 0).mean():.4f}     {mine["total_crossings"]:5d}      {mine["changed_basins"]:4d}           {mine["motion_mean_per_link"]:.4f}       {mine["median_worst_angle"]:.2f}   (L_200 == L_final: {same_final})')
num = [d_ for d_ in diffs if not isinstance(d_, tuple)]; mm = [d_ for d_ in diffs if isinstance(d_, tuple)]
P(f' vs G11_results.json: integer fields ' + ('all equal' if not mm else f'MISMATCHES {mm}') + f'; max abs diff of the real-valued fields {max(num):.1e}')
p95 = {rule: float(np.quantile(dist(cat(rule, 'L_200')), .95)) for rule in RULES}; med = {rule: float(np.median(dist(cat(rule, 'L_200')))) for rule in RULES}
P(' distance to harmonic at step 200, median / p95 (lambda_d): ' + ', '.join(f'{r_} {med[r_]:.2e} / {p95[r_]:.2e}' for r_ in RULES))
base = cat('L', 'hits_0').all(1); P(f' initial perfect (seed 99): {int(base.sum())}; initial fresh-start perfect is not stored per network (G11 reports {g11["baseline_fresh_perfect"]})')
pf = {rule: cat(rule, 'hits_200').all(1) for rule in RULES}
from scipy.stats import binomtest
pv = {}
for a_, b_ in (('H', 'C'), ('H', 'F'), ('F', 'L')):
    n1, n2 = int((pf[a_] & ~pf[b_]).sum()), int((~pf[a_] & pf[b_]).sum()); pv[a_ + '-' + b_] = binomtest(n1, n1 + n2, .5).pvalue
    P(f' discordant pairs {a_}-{b_}: {n1}/{n2}  (G11: {g11["paired"][a_ + "-" + b_]["a_only"]}/{g11["paired"][a_ + "-" + b_]["b_only"]}); exact McNemar p {pv[a_ + "-" + b_]:.4e} (G11 {g11["paired"][a_ + "-" + b_]["p_exact"]:.4e})')
o = sorted(pv, key=pv.get); holm = {}; run = 0.
for i, key in enumerate(o): run = max(run, min(1., (3 - i)*pv[key])); holm[key] = run
P(' Holm over the three: ' + ', '.join(f'{key} {holm[key]:.4e} (G11 {g11["paired"][key]["holm"]:.4e})' for key in pv))

# ---------------- I. post hoc: which strings stay detuned at step 200, by their class at the common step-0 state ----------------
P('\n== I. Post hoc: strings farther than 0.01 lambda_d at step 200, by their class at the common step-0 state ==')
S0 = STORE['common', 0]
rev0 = (abs(S0['gF']) > 1e-12) & (abs(S0['A']) > 1e-12) & (S0['gF']*S0['A'] < 0)
cls0 = {'no signal': (abs(S0['gF']) <= 1e-12), 'no conflict': ~S0['conflict'] & (abs(S0['gF']) > 1e-12), 'conflict, same sign': S0['conflict'] & ~rev0 & (abs(S0['gF']) > 1e-12), 'conflict, F reverses L': rev0}
P(' base rates at step 0 (share of the 7800 strings): ' + ', '.join(f'{k_} {m_.mean():.3f}' for k_, m_ in cls0.items()) + f'; strings farther than 0.01 at step 0: {(dist(S0["L"]) > .01).mean():.3f}')
for rule in RULES:
    far = dist(cat(rule, 'L_200')) > .01
    P(f' {rule}: {int(far.sum())} far strings; share by step-0 class: ' + ', '.join(f'{k_} {(far & m_).sum()/max(far.sum(), 1):.3f}' for k_, m_ in cls0.items())
      + '; fraction of each class still far: ' + ', '.join(f'{(far & m_).sum()/max(m_.sum(), 1):.3f}' for m_ in cls0.values()))

P(f'\n total time {time.time() - T0:.0f}s')
