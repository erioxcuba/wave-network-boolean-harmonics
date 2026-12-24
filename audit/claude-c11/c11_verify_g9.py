"""C11.2 / C11.3 - independent verification of the G9 package. No training; no import of CG's code or of the model; every formula is
re-implemented here from the frozen protocol (G9_PROTOCOL.md) and the model equations.
(1) Integrity and pairing: per-seed identity of L0 and of the training-RNG digest across the 10 conditions (JSON), L0 digests recomputed
    from the NPZ files, archived hits versus JSON scores, step-0 identity across conditions (seed 91009), and the G8 replay versus my copy of
    the G8 archive.
(2) Re-evaluation of all 2400 final networks with my own integrator on the G8/G9 evaluation (seed-99 starts, 16 x 4, 240 s, 45 deg), with
    exact impedances and with my own rebuild of the 6000-point tables.
(3) Seed 91009: every saved update step (10 conditions x 5 checkpoints) rebuilt from the saved states with my tables and formulas: realized-
    budget matching with boundary caps, my own bisection; LSH weights regenerated from the documented stream SeedSequence([seed, 932147]).
(4) Seed 91009: per-step matching records (motion_history), deficits, active-example counts, and how many LSH weights actually moved.
Usage: python -X utf8 c11_verify_g9.py <package dir audit/g9-c11> <unpacked G9_all_final_states dir> <G8 dir experiments/g8_direction_size>"""
import sys, os, json, glob, time, hashlib, numpy as np
PKG, FIN, G8 = sys.argv[1:4]
def P(*a): print(*a); sys.stdout.flush()
SEEDS = (91009, 91019, 91033, 91079, 91081, 91097, 91099, 91121, 91127, 91129)
RULES = ('LL', 'LM', 'LS', 'LT', 'LF', 'LR', 'LSH', 'LI', 'T1', 'FF'); MATCHED = ('LM', 'LS', 'LT', 'LR', 'LSH', 'LI'); CHECK = (0, 49, 99, 199, 499)
npz_path = lambda s, r: os.path.join(PKG, 'runs', f'{s}_{r}.npz') if s == 91009 else os.path.join(FIN, 'runs', f'{s}_{r}.npz')
js = {(s, r): json.load(open(os.path.join(FIN, 'runs', f'{s}_{r}.json'))) for s in SEEDS for r in RULES}
# ---------------- string physics (isonet/params.py values) ----------------
T, rho, w, eta, gam, hth = 30.65, 0.1, 3.0, 25/16, 0.25, 0.02
C = T + 1j*w*rho*eta; q = np.sqrt(rho*(w**2 - 1j*w*gam)/C); q = -q if q.imag > 0 else q
co = (-1j/w)*hth*C*q; Lg = np.linspace(12.0, 180.0, 6000)
s_g, x_g = -co/np.tan(q*Lg), co/np.sin(q*Lg)
a_, b_ = q.real*Lg, q.imag*Lg
sinhc = lambda x_: np.divide(np.sinh(x_), x_, out=np.ones_like(x_), where=x_ != 0)
Ig = Lg/2*(sinhc(2*b_) + np.sinc(2*a_/np.pi)); Jg = Lg/2*(np.cos(a_)*sinhc(b_) + np.cosh(b_)*np.sinc(a_/np.pi))
pref = np.abs(q/np.sin(q*Lg))**2; Pg, Rg = pref*Ig, -pref*Jg; dPg, dRg = np.gradient(Pg, Lg), np.gradient(Rg, Lg)
def imp(L, tables):
    if tables:
        it_ = lambda tab: np.interp(L, Lg, tab.real) + 1j*np.interp(L, Lg, tab.imag)
        return it_(s_g), it_(x_g)
    return -co/np.tan(q*L), co/np.sin(q*L)
def r_tab(L):
    Pp, Rr, dP, dR = (np.interp(L, Lg, t_) for t_ in (Pg, Rg, dPg, dRg)); return Rr/Pp, (dR*Pp - Rr*dP)/Pp**2
EX = np.array([[1, 1, 1], [1, -1, 1], [-1, 1, 1], [-1, -1, 1]], float); ANS = np.array([-1, 1, 1, -1.])
links = np.array([(i, 3 + k) for i in range(3) for k in range(16)] + [(3 + k, 19) for k in range(16)] + [(2, 19)])
def starts99(n_nets):
    r_ = np.random.default_rng(99); ini = 0.9*np.exp(2j*np.pi*r_.random((16, n_nets, 4, 17)))
    return ini.transpose(1, 0, 2, 3).reshape(n_nets, 64, 17)
def settle(s, b, ini, steps=round(240/0.18)):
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
t0 = time.time()
# ---------------- (1) integrity and pairing ----------------
P("== (1) Integrity and pairing ==")
okL0 = all(len({js[s, r]['L0_sha'] for r in RULES}) == 1 for s in SEEDS); okRNG = all(len({js[s, r]['training_rng_sha'] for r in RULES}) == 1 for s in SEEDS)
P(f"  per seed, one L0 digest and one training-RNG digest across the 10 conditions (JSON): {okL0} / {okRNG}")
bad_sha, bad_hits = [], []
for s in SEEDS:
    for r in RULES:
        z = np.load(npz_path(s, r))
        if hashlib.sha256(np.ascontiguousarray(z['L0']).tobytes()).hexdigest() != js[s, r]['L0_sha']: bad_sha.append((s, r))
        if not np.array_equal(z['hits'].sum(1), np.array(js[s, r]['scores_hits'])) or int((z['hits'].sum(1) == 64).sum()) != js[s, r]['perfect']: bad_hits.append((s, r))
P(f"  L0 digest recomputed from the NPZ equals the JSON digest in all 100 runs: {not bad_sha}; archived hits equal the JSON scores and perfect counts: {not bad_hits}")
z0 = {r: np.load(npz_path(91009, r)) for r in RULES}
same0 = all(np.array_equal(z0['LL'][k], z0[r][k]) for r in RULES for k in ('L0', 'pre_update_0_base', 'pre_update_0_alone', 'pre_update_0_taught', 'pre_update_0_gL', 'pre_update_0_gF'))
P(f"  seed 91009: step-0 lengths, settled, free and taught states and gL, gF identical across the 10 conditions: {same0}")
rep = {}
for r in ('LL', 'LF'):
    a, b = np.load(os.path.join(FIN, 'reference_replay', f'73129_{r}.npz')), np.load(os.path.join(G8, 'runs', f'73129_{r}.npz'))
    rep[r] = {k: bool(np.array_equal(a[k], b[k])) for k in ('L0', 'L_final', 'hits', 'angles')}
    snaps = sorted({k for k in b.files if k.startswith('pre_update_')} & set(a.files))
    rep[r]['checkpoint_arrays_identical'] = f"{sum(np.array_equal(a[k], b[k]) for k in snaps)}/{len(snaps)}"
P(f"  G9 replay of G8 seed 73129 versus my copy of the G8 archive (a51e9ad): {rep}")
P("  reduced NPZ files of the other 90 runs: keys " + str(sorted(np.load(npz_path(91019, 'LT')).files)))
# ---------------- (2) re-evaluation of all final networks ----------------
P("\n== (2) Re-evaluation of the 2400 final networks with my integrator (seed-99 starts, 16 x 4 trials, 240 s, strict 45 deg) ==")
X = np.concatenate([np.load(npz_path(s, r))['L_final'] for s in SEEDS for r in RULES])
HA = np.concatenate([np.load(npz_path(s, r))['hits'] for s in SEEDS for r in RULES]); AA = np.concatenate([np.load(npz_path(s, r))['angles'] for s in SEEDS for r in RULES])
lab = np.array([r for s in SEEDS for r in RULES for _ in range(24)])
ini = np.tile(starts99(24), (len(X)//24, 1, 1))
for tables in (False, True):
    t1 = time.time(); zf = settle(*imp(X, tables), ini); ang = np.rad2deg(np.abs(np.angle(zf))); hits = ang < 45
    P(f"  [{'my 6000-point tables' if tables else 'exact impedances'}] trial decisions different: {int((hits != HA).sum())} of {HA.size};"
      f" max |angle - archived| {np.abs(ang - AA).max():.2e} deg; perfect networks mine/archive: "
      + ", ".join(f"{r} {int(hits[lab == r].all(1).sum())}/{int(HA[lab == r].all(1).sum())}" for r in RULES) + f"  ({time.time() - t1:.0f}s)")
# ---------------- (3) step reconstruction, seed 91009 ----------------
P("\n== (3) Seed 91009: update steps rebuilt from the saved states (my tables, formulas, bisection and LSH stream) ==")
def signals(L, ua, ut):
    r, dr = r_tab(L); R = r[:, None, :]
    a_s, b_s, a_t, b_t = ua[..., links[:, 0]], ua[..., links[:, 1]], ut[..., links[:, 0]], ut[..., links[:, 1]]
    c_s = 2*(a_s*b_s.conj()).real/(abs(a_s)**2 + abs(b_s)**2 + 1e-30); c_t = 2*(a_t*b_t.conj()).real/(abs(a_t)**2 + abs(b_t)**2 + 1e-30)
    dl = c_t - c_s; Ds = 1 + R*c_s; Dt = Ds + R*dl
    gL = -dr*dl.mean(1); gF = -dr*(dl/(Ds**2 + 1e-30) - (R*dl**2)/(Ds**2*Dt + 1e-30)).mean(1)
    return dr, dl, Ds, Dt, gL, gF
def lsh_weights(Dt, act, keys):
    init = 1/Dt; wv = init.copy()
    for i in range(len(Dt)):
        ix = np.flatnonzero(act[i])
        if len(ix) < 2: continue
        for kk in range(Dt.shape[2]):
            perm = ix[np.argsort(keys[i, ix, kk])]; wv[i, ix, kk] = init[i, perm, kk]
    return wv
def matched(L, dL, dF, g):
    sg = np.sign(dL); goal = np.abs(np.clip(L + sg*np.abs(dF), 14, 178) - L).sum(1)
    A = 10*np.abs(g); el = (sg != 0) & (A > 0); A = np.where(el, A, 0.)
    cap = np.where(el, np.minimum(1.5, np.where(sg > 0, 178 - L, L - 14)), 0.)
    size = lambda K: np.minimum(cap, 1.5*np.tanh(K[:, None]*A))
    capacity = size(np.full(len(L), 1e6)).sum(1); infe = capacity < goal
    lo, hi = np.zeros(len(L)), np.full(len(L), 1e6)
    for _ in range(200):
        K = (lo + hi)/2; low = size(K).sum(1) < goal; lo[low] = K[low]; hi[~low] = K[~low]
    K = np.where(goal == 0, 0., np.where(infe, 1e6, (lo + hi)/2)); st = sg*size(K)
    return st, K, goal, np.abs(st).sum(1), infe
keys_by_it = {}
prng = np.random.default_rng(np.random.SeedSequence([91009, 932147]))
for it in range(500):
    kk_ = prng.random((24, 4, 65))
    if it in CHECK: keys_by_it[it] = kk_
P("   cond  it   max|step - saved|  max|g_w - saved|  max rel|K - saved| (feasible, goal>0)  budget / realized max diff  infeasible equal  LSH weights equal")
worst = {}
for r in RULES:
    z = z0[r]; worst[r] = 0.
    for it in CHECK:
        p_ = f'pre_update_{it}_'; L, ua, ut, act = z[p_ + 'L'], z[p_ + 'alone'], z[p_ + 'taught'], z[p_ + 'active']
        dr, dl, Ds, Dt, gL, gF = signals(L, ua, ut); dL, dF = 1.5*np.tanh(10*gL), 1.5*np.tanh(10*gF)
        wl = ''
        if r in ('LL', 'LM'): g = gL
        elif r in ('LF', 'FF'): g = gF
        else:
            if r == 'LSH':
                W = lsh_weights(Dt, act, keys_by_it[it]); wl = f"{np.array_equal(W, z[p_ + 'weights'])} (max diff {np.abs(W - z[p_ + 'weights']).max():.1e})"
            else: W = {'LS': 1/Ds, 'LT': 1/Dt, 'T1': 1/Dt, 'LR': Dt, 'LI': (Dt < Ds).astype(float)}[r]
            g = -dr*(dl*W).mean(1)
        if r in MATCHED:
            st, K, goal, real, infe = matched(L, dL, dF, g)
            ok = (goal > 0) & ~infe
            kd = float(np.max(np.abs(K[ok] - z[p_ + 'K'][ok])/np.maximum(np.abs(z[p_ + 'K'][ok]), 1e-300))) if ok.any() else 0.
            bd = max(np.abs(goal - z[p_ + 'budget']).max(), np.abs(real - z[p_ + 'realized']).max()); ie = bool(np.array_equal(infe, z[p_ + 'infeasible']))
        else:
            st = {'LL': dL, 'FF': dF, 'LF': np.sign(dL)*np.abs(dF), 'T1': 1.5*np.tanh(10*g)}[r]; kd, bd, ie = 0., 0., True
        ds = np.abs(st - z[p_ + 'step']).max(); worst[r] = max(worst[r], ds)
        P(f"   {r:4s} {it:3d}     {ds:.2e}          {np.abs(g - z[p_ + 'g_w']).max():.2e}             {kd:.1e}                         {bd:.1e}             {ie}        {wl}")
P("  worst step difference per condition: " + ", ".join(f"{r} {v:.1e}" for r, v in worst.items()))
# ---------------- (4) per-step matching records, seed 91009 ----------------
P("\n== (4) Seed 91009: per-step records (500 steps x 24 networks): matching error, deficits, active examples, LSH weights moved ==")
P("   cond   max|goal - realized| (feasible)  infeasible steps  deficit total  realized/LF-budget  steps with >=2 active  with 0 active")
for r in RULES:
    h = z0[r]['motion_history']; go, ac, de, cp, K, inf, el, na = (h[..., i] for i in range(8))
    feas = (inf == 0)
    err = float(np.abs(go - ac)[feas].max()) if r in MATCHED else float('nan')
    P(f"   {r:4s}        {err:.1e}                        {int(inf.sum()):4d}          {de.sum():.4f}          {ac.sum()/max(go.sum(), 1e-300):.4f}            {np.mean(na >= 2):.3f}            {np.mean(na == 0):.3f}")
zz = z0['LSH']; moved, tot, ident = 0, 0, 0
for it in CHECK:
    p_ = f'pre_update_{it}_'; act = zz[p_ + 'active']; Dt = signals(zz[p_ + 'L'], zz[p_ + 'alone'], zz[p_ + 'taught'])[3]
    Wsv = zz[p_ + 'weights']; m_ = np.broadcast_to(act[:, :, None], Wsv.shape)
    moved += int((m_ & (Wsv != 1/Dt)).sum()); tot += int(m_.sum())
P(f"   LSH at the 5 checkpoints: active example-link weights that actually changed: {moved}/{tot} = {moved/max(tot, 1):.3f}")
P(f"\n(total {time.time() - t0:.0f}s)")
