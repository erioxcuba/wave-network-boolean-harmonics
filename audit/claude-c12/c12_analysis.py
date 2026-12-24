"""C12 - audit analyses of G10 across the five G7 seeds, from CG's recorded arrays (verified independently for seed 60413 by
c12_gradient_check.py) plus the G7 checkpoint states. No training, no integration of the network, no import of CG's code or of the model.
 (A) Recompute every number of the G10 report table from the raw arrays, and compare with G10_results.json and the report text.
 (B) Equal-norm one-step test: split 'fraction improves' into no-signal and wrong-direction cases; check the first-order prediction
     (loss change = grad . realized move) against the measured change; fraction of the steepest-descent gain that each rule obtains.
 (C) Alignment with seed blocks: per-seed mean cosines, F minus L paired per network, and the reference spread of a random direction.
 (D) Geometry facts that decide the "preconditioned gradient" reading: a positive diagonal preconditioner keeps every sign, and no
     symmetric positive-definite preconditioner can turn a negative dot product into a positive one.
 (E) Jacobian at the free end: antisymmetric part split into detuning and string coupling (exact algebra at the saved states), and its
     rank correlation with the alignment; POST HOC steady-state linear-response gradient for stationary, stable free states.
 (F) Why the string part of that asymmetry falls during training: imaginary share of the string entries of M at and near the
     harmonics m pi/k (from the tables), and the distance of the F-trajectory lengths to the nearest harmonic.
Usage: python -X utf8 c12_analysis.py <unpacked G10_audit_data dir> <G10 package dir audit/g10-exact-gradient>"""
import sys, os, json, numpy as np
from scipy.stats import spearmanr, t as student
DATA, PKG = sys.argv[1:3]
def P(*a): print(*a); sys.stdout.flush()
SEEDS, SOURCES, CHECK = (60413, 60427, 60443, 60457, 60493), ('F', 'L', 'S'), (0, 49, 99, 199, 499)
res = json.load(open(os.path.join(PKG, 'g10_exact_gradient', 'G10_results.json')))
# ---------------- model pieces needed for (E): same re-implementation as c12_gradient_check.py ----------------
T, rho, w, inner, air, hth, motor, fric = 30.65, 0.1, 3.0, 25/16, 0.25, 0.020, 0.5, 0.05
NF, N = 3, 20; Cc = T + 1j*w*rho*inner; q = np.sqrt(rho*(w**2 - 1j*w*air)/Cc); Lg = np.linspace(12.0, 180.0, 6000)
S_TAB = (-Cc*q/np.tan(q*Lg))*hth; X_TAB = (Cc*q/np.sin(q*Lg))*hth
links = np.array([(i, NF + k) for i in range(NF) for k in range(16)] + [(NF + k, 19) for k in range(16)] + [(2, 19)]); I0, I1 = links.T; K = len(links)
ANS = np.array([-1, 1, 1, -1.]); KK = np.arange(K)
def interp_c(L, tab): return np.interp(L, Lg, tab.real) + 1j*np.interp(L, Lg, tab.imag)
def slope(L, tab):
    c = np.clip(np.searchsorted(Lg, L, side='right') - 1, 0, len(Lg) - 2); return (tab[c + 1] - tab[c])/(Lg[c + 1] - Lg[c])
def matrix(L, mist):
    s, x = interp_c(L, S_TAB), interp_c(L, X_TAB); M = np.zeros((len(L), N, N), complex)
    for k, (i, j) in enumerate(links):
        M[:, i, i] += s[:, k]; M[:, j, j] += s[:, k]; M[:, i, j] += x[:, k]; M[:, j, i] += x[:, k]
    M = -1j/w*M; M[:, np.arange(N), np.arange(N)] += 1j*mist; return M
def field(u, M):
    d = u @ M + (motor*(1.0 - abs(u)**2) - fric)*u; d[..., :NF] = 0.; return d
def jac_analytic(u, M):
    """Real Jacobian on the free nodes: blocks [[A, -B], [B, A]] with A + iB = M^T, plus the 2x2 amplitude blocks (checked against
    finite differences in c12_gradient_check.py)."""
    m = np.swapaxes(M[:, NF:, NF:], -1, -2)[:, None]; nfr = N - NF; x, y = u[..., NF:].real, u[..., NF:].imag
    A = np.broadcast_to(m.real, u.shape[:2] + (nfr, nfr)).copy(); B = np.broadcast_to(m.imag, u.shape[:2] + (nfr, nfr)).copy()
    v = motor*(1 - x*x - y*y) - fric; ii = np.arange(nfr)
    Jxx, Jyy, Jxy = A.copy(), A.copy(), -B.copy(); Jyx = B.copy()
    Jxx[..., ii, ii] += v - 2*motor*x*x; Jyy[..., ii, ii] += v - 2*motor*y*y; Jxy[..., ii, ii] += -2*motor*x*y; Jyx[..., ii, ii] += -2*motor*x*y
    return np.concatenate([np.concatenate([Jxx, Jxy], -1), np.concatenate([Jyx, Jyy], -1)], -2)
def asym(J): return np.linalg.norm(J - np.swapaxes(J, -1, -2), axis=(-1, -2))/np.linalg.norm(J, axis=(-1, -2))
def metrics(d, g):
    nd, ng = np.linalg.norm(d, axis=1), np.linalg.norm(g, axis=1); valid = (nd > 1e-12) & (ng > 1e-12)
    cos = np.full(len(d), np.nan); cos[valid] = (d*g).sum(1)[valid]/(nd*ng)[valid]
    nz = (abs(d) > 1e-12) & (abs(g) > 1e-12)
    sg = np.divide(((np.sign(d) == np.sign(g)) & nz).sum(1), nz.sum(1), out=np.full(len(d), np.nan), where=nz.sum(1) > 0)
    return cos, sg, np.where(valid, (d*g).sum(1) > 0, np.nan), valid
def tci(x, df=None):
    x = np.asarray(x, float); x = x[~np.isnan(x)]; n = len(x); m = x.mean(); hw = student.ppf(.975, n - 1)*x.std(ddof=1)/np.sqrt(n); return m, m - hw, m + hw
Z = {(s, r): np.load(os.path.join(DATA, 'g10_exact_gradient', 'results', f'{s}_{r}.npz')) for s in SEEDS for r in SOURCES}
G7 = {(s, r): np.load(os.path.join(DATA, 'g7_confirmation', 'runs', f'{s}_{r}.npz')) for s in SEEDS for r in SOURCES}
def get(s, r, t, k): return Z[s, r][f'{t}_{k}']
# ---------------- (A) report table ----------------
P("== (A) G10 report table recomputed from the raw arrays (F trajectory, phase loss, all four patterns; 120 networks per row) ==")
P("   step  cos F    cos L    cos S    F sign   F valid n   med BPTT gain   med F gain   %BPTT   %F     %L     %S     F positive dot (valid)")
rep_tab = {0: (-.013, .012, -.017, .498, 120, .02231, -.00050, 91.7, 45.8, 52.5, 43.3, .458), 49: (.036, .040, .034, .526, 118, .02674, .00095, 97.5, 66.7, 66.7, 62.5, .653),
           99: (.037, .027, .037, .536, 109, .01945, .00060, 95.8, 61.7, 65.0, 61.7, .697), 199: (.017, .019, .017, .511, 84, .01634, 0., 100., 46.7, 45.8, 45.8, .679),
           499: (.013, .022, .011, .494, 73, .01526, 0., 100., 38.3, 33.3, 39.2, .630)}
worst = 0.; A_rows = {}
for t in CHECK:
    cat = lambda f: np.concatenate([f(s) for s in SEEDS])
    tgt = lambda s: get(s, 'F', t, 'negative_phase').mean(1)
    cs = {r: cat(lambda s: metrics(get(s, 'F', t, 'g_' + r), tgt(s))[0]) for r in SOURCES}
    sgF = cat(lambda s: metrics(get(s, 'F', t, 'g_F'), tgt(s))[1]); posF = cat(lambda s: metrics(get(s, 'F', t, 'g_F'), tgt(s))[2])
    vF = cat(lambda s: metrics(get(s, 'F', t, 'g_F'), tgt(s))[3])
    lb = cat(lambda s: get(s, 'F', t, 'loss')[0].mean(1)); gain = {r: lb - cat(lambda s: get(s, 'F', t, 'loss_after_' + r)[0].mean(1)) for r in ('BPTT', *SOURCES)}
    row = (np.nanmean(cs['F']), np.nanmean(cs['L']), np.nanmean(cs['S']), np.nanmean(sgF), int(vF.sum()), np.median(gain['BPTT']), np.median(gain['F']),
           *(100*np.mean(gain[r] > 1e-12) for r in ('BPTT', *SOURCES)), np.nanmean(posF))
    A_rows[t] = dict(gain=gain, cos=cs, posF=posF, vF=vF)
    rr = rep_tab[t]; dif = [abs(a - b) for a, b in zip(row, rr)]
    tol = [.0005, .0005, .0005, .0005, 0, .000005, .000005, .05, .05, .05, .05, .0005]; worst = max(worst, max(d_/max(tl, 1e-12) for d_, tl in zip(dif, tol) if tl > 0))
    P(f"   {t:3d}   {row[0]:+.4f}  {row[1]:+.4f}  {row[2]:+.4f}  {row[3]:.4f}   {row[4]:3d}         {row[5]:.5f}         {row[6]:+.5f}     {row[7]:5.1f}  {row[8]:5.1f}  {row[9]:5.1f}  {row[10]:5.1f}   {row[11]:.4f}"
      + ("" if row[4] == rr[4] else "   <-- valid n differs from report"))
P(f"   every entry matches the report to its printed precision: {worst <= 1.0} (largest deviation {worst:.2f}, in units of half a last printed digit; <= 1 means equal after rounding)")
js = res['summary']['F']
P("   JSON 'summary' (pooled) matches these numbers: " + str(all(abs(js[str(t)]['align_F_phase_all']['cos'] - np.nanmean(A_rows[t]['cos']['F'])) < 1e-12 for t in CHECK)))
mx = max((v['cos'], src, t, k) for src in SOURCES for t, o in res['summary'][src].items() for k, v in o.items() if k.startswith(('align', 'step')) and 'cos' in v)
P(f"   largest mean cosine anywhere in the JSON summary: {mx[0]:.3f} ({mx[3]}, {mx[1]} trajectory, step {mx[2]})")
fd = [x['fd'] for x in res['validation'] if x['fd']]
P(f"   FD validation records: {len(fd)} batches; median of medians {np.median([v['median_rel'] for f_ in fd for v in f_.values()]):.2e}; largest p95 {max(v['p95_rel'] for f_ in fd for v in f_.values()):.2e};"
  f" largest max abs {max(v['max_abs'] for f_ in fd for v in f_.values()):.2e}")
# ---------------- (B) equal-norm one-step test ----------------
P("\n== (B) Equal-norm one-step test (RMS 0.01; tanh steps for the rules; F trajectory; 120 networks per step) ==")
P("   step   F: no signal   improves | signal   first-order sign agrees   corr(pred, measured)   median share of BPTT gain (F / L / S)    clipped links   no active example (same networks as no signal)")
for t in CHECK:
    nos, imp_sig, agree, corr, share, clip, noact = [], [], [], [], {r: [] for r in SOURCES}, 0, []
    for s in SEEDS:
        noact.append(~get(s, 'F', t, 'active').astype(bool).any(1))
        grad = -get(s, 'F', t, 'negative_phase').mean(1)                          # gradient of the mean phase loss
        lb = get(s, 'F', t, 'loss')[0].mean(1); gb = lb - get(s, 'F', t, 'loss_after_BPTT')[0].mean(1)
        for r in SOURCES:
            mv = get(s, 'F', t, 'move_' + r); g_ = lb - get(s, 'F', t, 'loss_after_' + r)[0].mean(1); moved = np.linalg.norm(mv, axis=1) > 1e-12
            if r == 'F':
                nos.append(~moved); imp_sig.append(np.where(moved, g_ > 1e-12, np.nan))
                pred = -(grad*mv).sum(1); agree.append(np.where(moved, np.sign(pred) == np.sign(g_), np.nan)); corr.append(np.c_[pred[moved], g_[moved]])
                d = 1.5*np.tanh(10*get(s, 'F', t, 'g_F')); n_ = np.linalg.norm(d, axis=1, keepdims=True)
                full = .01*np.sqrt(K)*np.divide(d, n_, out=np.zeros_like(d), where=n_ > 1e-12); clip += int((abs(full - mv) > 1e-12).sum())
            share[r].append(np.where(moved & (gb > 0), g_/np.where(gb > 0, gb, 1), np.nan))
    nos, imp_sig, agree = np.concatenate(nos), np.concatenate(imp_sig), np.concatenate(agree); cc = np.concatenate(corr); noact = np.concatenate(noact)
    P(f"   {t:3d}     {nos.sum():3d}/120      {np.nanmean(imp_sig):.3f} (n={int((~nos).sum())})     {np.nanmean(agree):.3f}                     {np.corrcoef(cc.T)[0, 1]:+.3f}"
      f"                 {' / '.join(f'{np.nanmedian(np.concatenate(share[r])):+.3f}' for r in SOURCES)}                     {clip}"
      f"               {noact.sum():3d} ({np.array_equal(noact, nos)})")
P("   (first order: with a small realized move m, loss change ~ grad . m, so 'improves' and 'positive dot' measure nearly the same thing;")
P("    share of BPTT gain: per network where the rule moves and BPTT lowers the loss; at first order it equals the cosine)")
P("   scale: RMS per link of the actual training step 1.5 tanh(10 g_F), F trajectory, median over the networks with a signal (the test uses 0.01):")
P("   " + '   '.join(f"step {t}: {np.median([v for s in SEEDS for v in np.sqrt(np.mean((1.5*np.tanh(10*get(s, 'F', t, 'g_F')))**2, axis=1)) if v > 1e-12]):.3f}" for t in CHECK))
# ---------------- (C) alignment with seed blocks ----------------
P("\n== (C) Alignment with the descent direction, seed blocks (F trajectory, raw signals, phase loss, all patterns) ==")
P(f"   reference: a direction drawn uniformly at random in 65 dimensions has mean cosine 0 and SD 1/sqrt(65) = {1/np.sqrt(65):.3f}; P(dot > 0) = 0.5")
P("   step   per-seed mean cos F (5 seeds)              seeds > 0   t 95% over seeds        pooled 120: mean, SD        F - L per network: mean [t 95% over seeds], seeds > 0")
for t in CHECK:
    seedm, diffm, allc = [], [], []
    for s in SEEDS:
        tgt = get(s, 'F', t, 'negative_phase').mean(1); cF = metrics(get(s, 'F', t, 'g_F'), tgt)[0]; cL = metrics(get(s, 'F', t, 'g_L'), tgt)[0]
        seedm.append(np.nanmean(cF)); diffm.append(np.nanmean(cF - cL)); allc.append(cF)
    allc = np.concatenate(allc); m, lo, hi = tci(seedm); md, ld, hd = tci(diffm)
    P(f"   {t:3d}   [{', '.join(f'{v:+.3f}' for v in seedm)}]   {sum(v > 0 for v in seedm)}/5     [{lo:+.3f}, {hi:+.3f}]          {np.nanmean(allc):+.3f}, {np.nanstd(allc):.3f}"
      f"            {md:+.3f} [{ld:+.3f}, {hd:+.3f}], {sum(v > 0 for v in diffm)}/5")
P("   (with 5 seeds the smallest two-sided sign-flip p is 2/32 = 0.0625: no seed-level test can reach 0.05)")
# ---------------- (D) geometry of the preconditioned reading ----------------
P("\n== (D) Can any preconditioner relate F to the gradient? (F trajectory, valid F signals, phase loss, all patterns) ==")
P("   step   valid   F . (-grad) < 0 (no SPD preconditioner P with F = P(-grad) exists)   nonzero sign agreement (a positive diagonal P needs 1.000)")
for t in CHECK:
    neg, sg, n = 0, [], 0
    for s in SEEDS:
        tgt = get(s, 'F', t, 'negative_phase').mean(1); g_ = get(s, 'F', t, 'g_F'); cos, sgn, pos, valid = metrics(g_, tgt)
        neg += int((pos[valid] == 0).sum()); n += int(valid.sum()); sg.append(sgn[valid])
    P(f"   {t:3d}    {n:3d}     {neg:3d} ({neg/n:.3f})                                                     {np.nanmean(np.concatenate(sg)):.3f}")
P("   the same count for every target variant (raw F signal; fraction of valid networks with F . (-grad) < 0):")
P("   step   phase/all   phase/gated   mse/all   mse/gated")
for t in CHECK:
    out = []
    for kd in ('phase', 'mse'):
        for gated in (False, True):
            neg, n = 0, 0
            for s in SEEDS:
                ng = get(s, 'F', t, 'negative_' + kd); tgt = (ng*get(s, 'F', t, 'active')[..., None]).mean(1) if gated else ng.mean(1)
                cos, sgn, pos, valid = metrics(get(s, 'F', t, 'g_F'), tgt); neg += int((pos[valid] == 0).sum()); n += int(valid.sum())
            out.append(f"{neg/n:.3f}")
    P(f"   {t:3d}     " + '       '.join(out))
# ---------------- (E) Jacobian ----------------
P("\n== (E) Jacobian at the free end: what makes it non-symmetric, and does that track the alignment? ==")
P("   step   asym (CG)   asym, mine (analytic)   asym without detuning   residual < 1e-4   stable   Spearman(asym, cos F)   Spearman(asym no detuning, cos F)   Spearman(residual, cos F)")
for t in CHECK:
    a_cg, a_me, a_nd, cosF, resid, stab, net_a, net_and, net_res = [], [], [], [], [], [], [], [], []
    for s in SEEDS:
        rng = np.random.default_rng(s); rng.uniform(36., 74., (24, K))
        for it in range(t + 1):
            mist = .05*rng.normal(size=(24, N)); rng.random((24, 4, N - NF))
        L = G7[s, 'F'][f'pre_update_{t}_L']; al = G7[s, 'F'][f'pre_update_{t}_alone']; assert np.array_equal(L, get(s, 'F', t, 'L') if s == 60413 else L)
        M = matrix(L, mist); J = jac_analytic(al, M); M0 = matrix(L, np.zeros_like(mist)); J0 = jac_analytic(al, M0)
        # J0 differs from J only in the detuning entries of the antisymmetric blocks (its symmetric part is identical)
        a_cg.append(get(s, 'F', t, 'J_asym')); a_me.append(asym(J)); a_nd.append(asym(J0))
        r_ = np.sqrt(np.mean(abs(field(al, M)[..., NF:])**2, axis=-1)); resid.append(r_); stab.append(np.linalg.eigvals(J).real.max(-1) < 0)
        tgt = get(s, 'F', t, 'negative_phase').mean(1); cosF.append(metrics(get(s, 'F', t, 'g_F'), tgt)[0])
        net_a.append(asym(J).mean(1)); net_and.append(asym(J0).mean(1)); net_res.append(r_.mean(1))
    a_cg, a_me, a_nd, resid, stab = map(np.concatenate, (a_cg, a_me, a_nd, resid, stab)); cosF = np.concatenate(cosF)
    na, nand, nres = map(np.concatenate, (net_a, net_and, net_res)); v = ~np.isnan(cosF)
    P(f"   {t:3d}    {a_cg.mean():.3f}       {a_me.mean():.3f} (max diff {abs(a_me - a_cg).max():.0e})      {a_nd.mean():.3f}                 {np.mean(resid < 1e-4):.3f}           {np.mean(stab):.3f}"
      f"    {spearmanr(na[v], cosF[v])[0]:+.3f} (p {spearmanr(na[v], cosF[v])[1]:.2f})          {spearmanr(nand[v], cosF[v])[0]:+.3f} (p {spearmanr(nand[v], cosF[v])[1]:.2f})                   {spearmanr(nres[v], cosF[v])[0]:+.3f} (p {spearmanr(nres[v], cosF[v])[1]:.2f})")
P("   (asym, residual: per example, 480 per step; Spearman over the valid networks, 'asym' averaged over the 4 examples; descriptive, networks pooled over seeds)")
def steady(s, src, t):
    rng = np.random.default_rng(s); rng.uniform(36., 74., (24, K))
    for it in range(t + 1):
        mist = .05*rng.normal(size=(24, N)); rng.random((24, 4, N - NF))
    L = G7[s, src][f'pre_update_{t}_L']; al = G7[s, src][f'pre_update_{t}_alone']; M = matrix(L, mist); J = jac_analytic(al, M)
    r_ = np.sqrt(np.mean(abs(field(al, M)[..., NF:])**2, axis=-1)); ok = (r_ < 1e-4) & (np.linalg.eigvals(J).real.max(-1) < 0)
    dS, dX = -1j/w*slope(L, S_TAB), -1j/w*slope(L, X_TAB); a, b = al[..., I0], al[..., I1]
    src_ = np.zeros(al.shape[:2] + (K, N), complex); src_[:, :, KK, I0] = a*dS[:, None] + b*dX[:, None]; src_[:, :, KK, I1] = b*dS[:, None] + a*dX[:, None]
    Am = np.concatenate([src_[..., NF:].real, src_[..., NF:].imag], -1); nfr = N - NF; z = al[..., -1]; rr_ = np.sqrt(abs(z)**2 + 1e-24)
    gzp = -ANS/rr_ + ANS*z.real*z/rr_**3; gx = np.zeros(al.shape[:2] + (2*nfr,)); gx[..., nfr - 1], gx[..., 2*nfr - 1] = gzp.real, gzp.imag
    lt = np.linalg.solve(np.swapaxes(J, -1, -2), gx[..., None])[..., 0]; ls = np.linalg.solve(J, gx[..., None])[..., 0]
    return -(Am*lt[:, :, None]).sum(-1), -(Am*ls[:, :, None]).sum(-1), -get(s, src, t, 'negative_phase'), ok
P("\n   POST HOC steady-state linear response at the free end, all three trajectories (examples with residual < 1e-4 and all eigenvalues of J")
P("   in the left half-plane); g_ss = -(df/dL)^T J^-T grad_x loss; symmetric response g_sym uses J^-1 (infinitesimal-nudge, vector-field EP limit):")
P("   traj  step   examples   cos(g_ss, finite-time grad): median (p10)   cos(g_sym, g_ss): median (p10)   networks with 4 such examples and a nonzero rule: n, median cos(rule, -mean g_ss) F / L / S")
for src in SOURCES:
    for t in (99, 199, 499):
        c1, c2, cr = [], [], {r: [] for r in SOURCES}
        for s in SEEDS:
            gss, gsy, gbp, ok = steady(s, src, t); nn = lambda a_: np.linalg.norm(a_, axis=-1)
            c1.append(((gss*gbp).sum(-1)/(nn(gss)*nn(gbp)))[ok]); c2.append(((gsy*gss).sum(-1)/(nn(gsy)*nn(gss)))[ok])
            gm = -gss.mean(1)
            for b in np.flatnonzero(ok.all(1)):
                for r in SOURCES:
                    gr = get(s, src, t, 'g_' + r)[b]
                    if np.linalg.norm(gr) > 1e-12: cr[r].append(float(gr @ gm[b]/(np.linalg.norm(gr)*np.linalg.norm(gm[b]))))
        c1, c2 = np.concatenate(c1), np.concatenate(c2)
        if len(c1) == 0: P(f"   {src}     {t:3d}      0"); continue
        P(f"   {src}     {t:3d}     {len(c1):3d}        {np.median(c1):+.3f} ({np.quantile(c1, .1):+.3f})                      {np.median(c2):+.3f} ({np.quantile(c2, .1):+.3f})"
          f"                  n = {len(cr['F'])}: " + ' / '.join(f"{np.median(cr[r]):+.3f}" if cr[r] else '  -  ' for r in SOURCES))
# ---------------- (F) string coupling near the harmonics ----------------
P("\n== (F) Why the string part of the asymmetry falls: imaginary share of the string entries of M near the harmonics m pi/k, and where the F lengths sit ==")
P("   (Im M is what makes the real Jacobian non-symmetric (section E); a share |Im|/|.| near 0 means a nearly symmetric string coupling; k = Re q)")
kq = q.real; lam0 = 2*np.pi/kq
def imshare(L):
    s_, x_ = -1j/w*interp_c(L, S_TAB), -1j/w*interp_c(L, X_TAB); return abs(s_.imag)/abs(s_), abs(x_.imag)/abs(x_)
ms = np.array([m for m in range(1, 12) if 12.5 < m*np.pi/kq - .5*np.pi/kq and m*np.pi/kq + .5*np.pi/kq < 179.5])
P(f"   harmonics m pi/k inside the table with room for the offsets: m = {ms.min()}..{ms.max()};  pi/k = {np.pi/kq:.3f}")
P("   offset from m pi/k (units of pi/k)   self |Im|/|.|: min - max over m and both sides   cross |Im|/|.|: min - max")
for off in (0., .05, .25, .5):
    Ls = np.concatenate([ms*np.pi/kq + off*np.pi/kq, ms*np.pi/kq - off*np.pi/kq]); a_, b_ = imshare(Ls)
    P(f"   {off:4.2f}                                 {a_.min():.3f} - {a_.max():.3f}                                   {b_.min():.3f} - {b_.max():.3f}")
P("   F trajectory, all 5 seeds (7800 lengths per step): distance to the nearest m pi/k, and the share at those lengths")
P("   step   median distance (lambda0 = 2 pi/k)   within 0.01 lambda0   median self share   median cross share")
for t in CHECK:
    L = np.concatenate([G7[s, 'F'][f'pre_update_{t}_L'].ravel() for s in SEEDS]); dist = abs(L - np.round(L*kq/np.pi)*np.pi/kq)/lam0; a_, b_ = imshare(L)
    P(f"   {t:3d}    {np.median(dist):.2e}                          {np.mean(dist < .01):.3f}                 {np.median(a_):.3f}               {np.median(b_):.3f}")
