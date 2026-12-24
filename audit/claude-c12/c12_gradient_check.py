"""C12 - independent check of G10 (finite-time task gradient versus the local rules F, L, S) for seed 60413. No training, no new
experiment, no import of CG's code or of the model: the continuum-string network of G7 is re-implemented here from the model equations
(isonet/params.py values; g6_reference continuum formulas), and the gradient is computed by FORWARD-MODE (tangent-linear) differentiation
of the explicit Euler map, all 65 length directions at once. CG used reverse mode (adjoint); agreement of the two methods checks both.
What is checked, per source trajectory (F, L, S) and pre-update step (0, 49, 99, 199, 499):
 (0) impedance tables: slope of the piecewise-linear interpolation (the derivative of the numerical map) against in-cell finite
     differences and against the analytic derivative of the continuum impedances;
 (1) replay: L0, mistuning and initial phases regenerated from the G7 seed; settled and free states versus the G7 checkpoints;
 (2) the three rules recomputed from the saved free and taught states, against CG's arrays and G7's saved signal;
 (3) per-example gradients of the phase loss and of the MSE loss, mine (forward mode) against CG's (reverse mode);
 (4) my forward-mode gradients against central finite differences inside the interpolation cells (my own random directions);
 (5) alignment metrics (cosine, nonzero sign agreement, positive dot, norms) from my arrays, against those from CG's arrays;
 (6) the equal-norm one-step test (RMS 0.01, clip [14, 178], fixed base step count) re-run with my integrator;
 (7) the real Jacobian at the free end, built by finite differences of the vector field, and its antisymmetric part;
 (8) POST HOC diagnostic (not in G10): steady-state linear-response gradient at the free end, -(df/dL)^T J^-T grad_x loss, and the
     "symmetric-response" version that uses J^-1 instead of J^-T, for examples whose free state is stationary and linearly stable.
Usage: python -X utf8 c12_gradient_check.py <unpacked G10_audit_data dir> <G10 package dir audit/g10-exact-gradient> [out.npz]"""
import sys, os, json, time, numpy as np
DATA, PKG = sys.argv[1:3]; OUT = sys.argv[3] if len(sys.argv) > 3 else None
def P(*a): print(*a); sys.stdout.flush()
SEED, SOURCES, CHECK = 60413, ('F', 'L', 'S'), (0, 49, 99, 199, 499)
if os.environ.get('C12_QUICK'): SOURCES, CHECK = ('F',), (0,)      # smoke test only
# ---------------- model (isonet/params.py; g6_reference continuum formulas; isonet/network.py dynamics) ----------------
T, rho, w, inner, air, hth, motor, fric, amp = 30.65, 0.1, 3.0, 25/16, 0.25, 0.020, 0.5, 0.05, 0.1
H = 0.5*0.18; NBASE = int(round(140/0.18)); NFREE = int(round(55/0.18)); NF = 3; N = 20
Cc = T + 1j*w*rho*inner; q = np.sqrt(rho*(w**2 - 1j*w*air)/Cc)
Lg = np.linspace(12.0, 180.0, 6000)
S_TAB = (-Cc*q/np.tan(q*Lg))*hth; X_TAB = (Cc*q/np.sin(q*Lg))*hth          # self and cross impedance (times thickness)
a_, b_ = q.real*Lg, q.imag*Lg
sinhc = lambda x_: np.divide(np.sinh(x_), x_, out=np.ones_like(x_), where=x_ != 0)
I_ = Lg/2*(sinhc(2*b_) + np.sinc(2*a_/np.pi)); J_ = Lg/2*(np.cos(a_)*sinhc(b_) + np.cosh(b_)*np.sinc(a_/np.pi))
pref = T*amp**2/4*np.abs(q/np.sin(q*Lg))**2; P_TAB, R_TAB = pref*I_, -pref*J_
dP_TAB, dR_TAB = np.gradient(P_TAB, Lg), np.gradient(R_TAB, Lg)
links = np.array([(i, NF + k) for i in range(NF) for k in range(16)] + [(NF + k, 19) for k in range(16)] + [(2, 19)]); I0, I1 = links.T; K = len(links)
EX = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]], float); ANS = np.array([-1, 1, 1, -1.])
def interp_c(L, tab): return np.interp(L, Lg, tab.real) + 1j*np.interp(L, Lg, tab.imag)
def cell(L): return np.clip(np.searchsorted(Lg, L, side='right') - 1, 0, len(Lg) - 2)
def slope(L, tab):
    """Exact derivative of np.interp on the cell that contains L (right-hand cell at a node)."""
    c = cell(L); return (tab[c + 1] - tab[c])/(Lg[c + 1] - Lg[c])
def matrix(L, mist):
    s, x = interp_c(L, S_TAB), interp_c(L, X_TAB); M = np.zeros((len(L), N, N), complex)
    for k, (i, j) in enumerate(links):
        M[:, i, i] += s[:, k]; M[:, j, j] += s[:, k]; M[:, i, j] += x[:, k]; M[:, j, i] += x[:, k]
    M = -1j/w*M; M[:, np.arange(N), np.arange(N)] += 1j*mist
    return M
def field(u, M):
    d = u @ M + (motor*(1.0 - abs(u)**2) - fric)*u; d[..., :NF] = 0.; return d
def start(rng, B):
    u = np.zeros((B, 4, N), complex); u[..., 2] = 1.0; u[..., :2] = EX
    u[..., NF:] = np.exp(2j*np.pi*rng.random(u[..., NF:].shape))*0.9; return u
KK = np.arange(K)
def source(u, dS, dX):
    """u @ dM/dL_k for every link k: (B, E, K, N)."""
    a, b = u[..., I0], u[..., I1]; src = np.zeros(u.shape[:2] + (K, N), complex)
    src[:, :, KK, I0] = a*dS[:, None, :] + b*dX[:, None, :]; src[:, :, KK, I1] = b*dS[:, None, :] + a*dX[:, None, :]
    return src
def forward(M, u0, nb=None, dS=None, dX=None):
    """Settle (early stop as the model unless nb is given), then NFREE free steps. With dS, dX: tangents du/dL_k for all k."""
    u = u0.copy(); Tg = None if dS is None else np.zeros(u.shape[:2] + (K, N), complex)
    def step(u, Tg):
        d = field(u, M)
        if Tg is not None:
            s = (motor*(1.0 - abs(u)**2) - fric)[:, :, None, :]; uu = u[:, :, None, :]
            inc = Tg @ M[:, None] + source(u, dS, dX) + s*Tg - 2*motor*uu*(uu.conj()*Tg).real
            inc[..., :NF] = 0.; Tg = Tg + H*inc
        return u + H*d, Tg, d
    for j in range(NBASE if nb is None else nb):
        u, Tg, d = step(u, Tg)
        if nb is None and j > 20 and j % 10 == 0 and float(np.max(np.abs(d[..., NF:]))) < 1e-4: break
    nbase = j + 1; base = u.copy()
    for j in range(NFREE): u, Tg, _ = step(u, Tg)
    return base, u, nbase, Tg
def losses(z):
    r = np.sqrt(abs(z)**2 + 1e-24); return np.stack([1 - (z*ANS).real/r, .5*abs(z - ANS)**2])
def gz(z, kind):
    """dl/dRe z + i dl/dIm z, derived here: phase l = 1 - y x/r -> -y/r + y x z/r^3 (y real); mse -> z - y."""
    if kind == 'mse': return z - ANS
    r = np.sqrt(abs(z)**2 + 1e-24); return -ANS/r + ANS*z.real*z/r**3
def rules(al, ta, L):
    Pp, Rr, dP, dR = (np.interp(L, Lg, t_) for t_ in (P_TAB, R_TAB, dP_TAB, dR_TAB))
    r, dr = Rr/Pp, (dR*Pp - Rr*dP)/Pp**2
    def obs(u):
        a, b = u[..., I0], u[..., I1]; S_ = abs(a)**2 + abs(b)**2; return S_, 2*(a*b.conj()).real/(S_ + 1e-30)
    Ss, cs = obs(al); St, ct = obs(ta); r3 = r[:, None, :]; Ds, Dt = 1 + r3*cs, 1 + r3*ct; dl = ct - cs
    g = {'L': -dr*dl.mean(1), 'F': -dr*(dl/(Ds*Dt)).mean(1), 'S': -dr*(St*ct/Dt - Ss*cs/Ds).mean(1)}
    def dlnV(u):   # model's energy_and_grad (analytic branch), for the identity F = mean(dlnV_free - dlnV_taught)
        a, b = u[..., I0], u[..., I1]; sh = abs(a)**2 + abs(b)**2; ab = a*b.conj()
        V = Pp[:, None]*sh + 2*(Rr[:, None]*ab).real; dV = dP[:, None]*sh + 2*(dR[:, None]*ab).real; return dV/(V + 1e-18)
    return g, (dlnV(al) - dlnV(ta)).mean(1)
def metrics(d, g):
    nd, ng = np.linalg.norm(d, axis=1), np.linalg.norm(g, axis=1); valid = (nd > 1e-12) & (ng > 1e-12)
    cos = np.full(len(d), np.nan); cos[valid] = (d*g).sum(1)[valid]/(nd*ng)[valid]
    nz = (abs(d) > 1e-12) & (abs(g) > 1e-12)
    sg = np.divide(((np.sign(d) == np.sign(g)) & nz).sum(1), nz.sum(1), out=np.full(len(d), np.nan), where=nz.sum(1) > 0)
    return dict(cos=cos, sign=sg, pos=np.where(valid, (d*g).sum(1) > 0, np.nan), nd=nd, ng=ng, valid=valid)
def jac_free(u, M):
    """Real Jacobian of the vector field restricted to the free nodes, by central differences (h = 1e-6); (B, E, 34, 34)."""
    nfr = N - NF; Jm = np.zeros(u.shape[:2] + (2*nfr, 2*nfr)); h = 1e-6
    for m in range(2*nfr):
        e = np.zeros(N, complex); e[NF + m % nfr] = h if m < nfr else 1j*h
        dp, dm = field(u + e, M)[..., NF:], field(u - e, M)[..., NF:]
        col = (dp - dm)/(2*h); Jm[..., :nfr, m], Jm[..., nfr:, m] = col.real, col.imag
    return Jm
t0 = time.time()
z7 = {s: np.load(os.path.join(DATA, 'g7_confirmation', 'runs', f'{SEED}_{s}.npz')) for s in SOURCES}
z10 = {s: np.load(os.path.join(DATA, 'g10_exact_gradient', 'results', f'{SEED}_{s}.npz')) for s in SOURCES}
res = json.load(open(os.path.join(PKG, 'g10_exact_gradient', 'G10_results.json')))
# ---------------- (0) tables ----------------
P("== (0) Impedance tables: the derivative used is the slope of the piecewise-linear interpolation ==")
Ls = np.concatenate([z7[s][f'pre_update_{t}_L'].ravel() for s in SOURCES for t in CHECK])
c = cell(Ls); gap = np.minimum(Ls - Lg[c], Lg[c + 1] - Ls); hh = 0.25*gap
for nm, tab, an in (('self', S_TAB, Cc*q**2/np.sin(q*Ls)**2*hth), ('cross', X_TAB, -Cc*q**2*np.cos(q*Ls)/np.sin(q*Ls)**2*hth)):
    sl = slope(Ls, tab); fd = (interp_c(Ls + hh, tab) - interp_c(Ls - hh, tab))/(2*hh)
    rel_fd = abs(fd - sl)/abs(sl); rel_an = abs(an - sl)/abs(an)
    P(f"  {nm:5s}: in-cell central difference vs slope: max rel {rel_fd.max():.1e} (median eps {np.median(hh):.1e});"
      f"  slope vs analytic dZ/dL of the continuum string: median rel {np.median(rel_an):.1e}, p99 {np.quantile(rel_an, .99):.1e}, max {rel_an.max():.1e}")
P(f"  lengths at the 15 checkpoints: {Ls.size}; on a grid node: {int((gap == 0).sum())}; grid step {Lg[1] - Lg[0]:.5f}")
# ---------------- main loop over source trajectories and checkpoints ----------------
rows = []; keep = {}
for src in SOURCES:
    rng = np.random.default_rng(SEED); L0 = rng.uniform(36., 74., (24, K)); assert np.array_equal(L0, z7[src]['L0'])
    for it in range(500):
        mist = .05*rng.normal(size=(24, N)); u0 = start(rng, 24)
        if it > max(CHECK): break
        if it not in CHECK: continue
        tt = time.time(); p7 = f'pre_update_{it}_'; p10 = f'{it}_'
        L = z7[src][p7 + 'L']; M = matrix(L, mist); dS, dX = -1j/w*slope(L, S_TAB), -1j/w*slope(L, X_TAB)
        base, al, nb, Tg = forward(M, u0, None, dS, dX)
        row = dict(src=src, it=it, nb=nb, nb_cg=int(z10[src][p10 + 'base_steps']),
                   u0_diff=float(abs(u0 - z10[src][p10 + 'u0']).max()), mist_equal=bool(np.array_equal(mist, z10[src][p10 + 'mist'])),
                   L_equal=bool(np.array_equal(L, z10[src][p10 + 'L'])), base_err=float(abs(base - z7[src][p7 + 'base']).max()),
                   alone_err=float(abs(al - z7[src][p7 + 'alone']).max()))
        active = ~((base[..., -1]*ANS).real > np.cos(np.deg2rad(35.))*abs(base[..., -1]))      # teacher gate of the model (35 deg)
        row['active_equal'] = bool(np.array_equal(active, z7[src][p7 + 'active']))
        ta = z7[src][p7 + 'taught']; g, native = rules(z7[src][p7 + 'alone'], ta, L)
        row['rule_err_vs_cg'] = max(float(abs(g[r] - z10[src][p10 + 'g_' + r]).max()) for r in SOURCES)
        row['rule_err_vs_g7'] = float(abs(g[src] - z7[src][p7 + 'g']).max()); row['native_F_err'] = float(abs(g['F'] - native).max())
        z = al[..., -1]; To = Tg[..., -1]                                      # (B, E), (B, E, K)
        grad = {kd: (gz(z, kd).conj()[..., None]*To).real for kd in ('phase', 'mse')}   # dl_e/dL_k
        for kd in ('phase', 'mse'):
            neg_cg = z10[src][p10 + 'negative_' + kd]; mine = -grad[kd]
            num = np.linalg.norm(mine - neg_cg, axis=-1); den = np.linalg.norm(neg_cg, axis=-1)
            row[f'grad_{kd}_maxabs'] = float(abs(mine - neg_cg).max()); row[f'grad_{kd}_maxrel'] = float((num/np.maximum(den, 1e-300)).max())
        # (4) finite differences inside the interpolation cells, my own directions
        vr = np.random.default_rng(1201 + it + 1000*SOURCES.index(src)); v = vr.normal(size=L.shape); v /= np.linalg.norm(v, axis=1, keepdims=True)
        c = cell(L); gp = np.minimum(L - Lg[c], Lg[c + 1] - L); e = np.minimum(1e-4, .25*np.min(gp/np.maximum(abs(v), 1e-30), axis=1))
        for fac in (1.0, 0.1):
            h_ = e*fac; lp = losses(forward(matrix(L + h_[:, None]*v, mist), u0, nb)[1][..., -1]); lm = losses(forward(matrix(L - h_[:, None]*v, mist), u0, nb)[1][..., -1])
            fd = (lp - lm)/(2*h_[None, :, None])
            for ix, kd in enumerate(('phase', 'mse')):
                pr = (grad[kd]*v[:, None, :]).sum(-1); rel = abs(pr - fd[ix])/np.maximum(np.maximum(abs(pr), abs(fd[ix])), 1e-10)
                row[f'fd{fac}_{kd}_med'] = float(np.median(rel)); row[f'fd{fac}_{kd}_p95'] = float(np.quantile(rel, .95)); row[f'fd{fac}_{kd}_maxabs'] = float(abs(pr - fd[ix]).max())
        row['fd_eps_min'] = float(e.min())
        # (6) equal-norm one-step test
        bp = -grad['phase'].mean(1); cand = {'BPTT': bp, **{r: 1.5*np.tanh(10*g[r]) for r in SOURCES}}
        l_before = losses(z); after = {}
        for r, d in cand.items():
            n_ = np.linalg.norm(d, axis=1, keepdims=True); dl_ = .01*np.sqrt(K)*np.divide(d, n_, out=np.zeros_like(d), where=n_ > 1e-12)
            Lp = np.clip(L + dl_, 14, 178); after[r] = losses(forward(matrix(Lp, mist), u0, nb)[1][..., -1])
            row[f'after_{r}_maxabs'] = float(abs(after[r] - z10[src][p10 + 'loss_after_' + r]).max())
            row[f'move_{r}_maxabs'] = float(abs((Lp - L) - z10[src][p10 + 'move_' + r]).max())
        row['loss_maxabs'] = float(abs(l_before - z10[src][p10 + 'loss']).max())
        # (7) Jacobian at the free end
        Jm = jac_free(al, M); asym = np.linalg.norm(Jm - np.swapaxes(Jm, -1, -2), axis=(-1, -2))/np.linalg.norm(Jm, axis=(-1, -2))
        resid = np.sqrt(np.mean(abs(field(al, M)[..., NF:])**2, axis=-1))
        row['asym_maxabs'] = float(abs(asym - z10[src][p10 + 'J_asym']).max()); row['resid_maxrel'] = float((abs(resid - z10[src][p10 + 'residual'])/z10[src][p10 + 'residual']).max())
        Bm = M.imag[:, NF:, NF:]; nfr = N - NF                                   # J - J^T = [[0, -2B], [2B, 0]] with B = Im M (free block)
        pred = np.zeros_like(Jm); pred[..., :nfr, nfr:] = -2*Bm[:, None]; pred[..., nfr:, :nfr] = 2*Bm[:, None]
        row['antisym_structure_err'] = float(abs((Jm - np.swapaxes(Jm, -1, -2)) - pred).max())
        row['mist_share_of_B'] = float(np.median(np.linalg.norm(mist[:, NF:], axis=1)/np.linalg.norm(Bm, axis=(1, 2))))
        # (8) steady-state linear response (post hoc diagnostic)
        dfdL = source(al, dS, dX)[..., NF:]                                     # (B, E, K, 17) complex
        A = np.concatenate([dfdL.real, dfdL.imag], -1)                          # (B, E, K, 34)
        gx = np.zeros(al.shape[:2] + (2*nfr,)); gzp = gz(z, 'phase'); gx[..., nfr - 1], gx[..., 2*nfr - 1] = gzp.real, gzp.imag
        lam_t = np.linalg.solve(np.swapaxes(Jm, -1, -2), gx[..., None])[..., 0]; lam_s = np.linalg.solve(Jm, gx[..., None])[..., 0]
        g_ss, g_sym = -(A*lam_t[:, :, None, :]).sum(-1), -(A*lam_s[:, :, None, :]).sum(-1)   # dl_e/dL (steady state) and symmetric-response version
        stable = np.linalg.eigvals(Jm).real.max(-1) < 0
        keep[src, it] = dict(L=L, grad_phase=grad['phase'], grad_mse=grad['mse'], g=g, active=active, l_before=l_before, after=after,
                             asym=asym, resid=resid, g_ss=g_ss, g_sym=g_sym, stable=stable, mist=mist)
        row['secs'] = round(time.time() - tt, 1); rows.append(row)
        P(f"  done {src} it={it} ({row['secs']} s)")
P(f"\n== (1) Replay of the G7 checkpoints (seed {SEED}) ==")
P("   src   it   base steps mine/CG   max|u0 - CG|   mist = CG   L = CG   max|base - G7|   max|free - G7|   teacher gate = G7")
for r_ in rows: P(f"   {r_['src']}   {r_['it']:3d}     {r_['nb']}/{r_['nb_cg']}          {r_['u0_diff']:.1e}       {r_['mist_equal']}      {r_['L_equal']}     {r_['base_err']:.1e}          {r_['alone_err']:.1e}          {r_['active_equal']}")
P("   (u0 = 0.9 exp(2 pi i x): the last bit of the complex exponential differs between NumPy versions; mist and L are bit-identical)")
P("\n== (2) Rules recomputed from the saved free and taught states ==")
P(f"   max |mine - CG| over F, L, S: {max(r_['rule_err_vs_cg'] for r_ in rows):.1e};  max |mine - G7 saved signal of the source rule|: {max(r_['rule_err_vs_g7'] for r_ in rows):.1e};"
  f"  identity F = mean(dlnV_free - dlnV_taught): max error {max(r_['native_F_err'] for r_ in rows):.1e}")
P("\n== (3) Per-example task gradients: my forward mode against CG's reverse mode ==")
P("   src   it   phase: max abs   max rel (per example, norm)    mse: max abs   max rel")
for r_ in rows: P(f"   {r_['src']}   {r_['it']:3d}        {r_['grad_phase_maxabs']:.1e}     {r_['grad_phase_maxrel']:.1e}                      {r_['grad_mse_maxabs']:.1e}     {r_['grad_mse_maxrel']:.1e}")
P("\n== (4) My forward-mode gradients against central finite differences inside the cells (one random unit direction per network) ==")
P("   src   it   eps=e: median / p95 rel (phase)   eps=e/10: median / p95 rel (phase)   max abs (e, e/10)   smallest e")
for r_ in rows: P(f"   {r_['src']}   {r_['it']:3d}     {r_['fd1.0_phase_med']:.1e} / {r_['fd1.0_phase_p95']:.1e}             {r_['fd0.1_phase_med']:.1e} / {r_['fd0.1_phase_p95']:.1e}              {r_['fd1.0_phase_maxabs']:.0e}, {r_['fd0.1_phase_maxabs']:.0e}     {r_['fd_eps_min']:.1e}")
P(f"   MSE loss: worst median rel {max(max(r_['fd1.0_mse_med'], r_['fd0.1_mse_med']) for r_ in rows):.1e}, worst p95 {max(max(r_['fd1.0_mse_p95'], r_['fd0.1_mse_p95']) for r_ in rows):.1e}")
P("\n== (5) Alignment with the descent direction -grad(mean phase loss), F trajectory, 24 networks per step: mine vs CG's per_seed entry ==")
P("   it    rule   cos (mine / CG)        sign agreement (mine / CG)   positive dot (mine / CG)   valid n")
for it in CHECK:
    kp = keep['F', it]; tgt = -kp['grad_phase'].mean(1)
    for r in SOURCES:
        m_ = metrics(kp['g'][r], tgt); cg = res['per_seed'][str(SEED)][str(it)][r]
        P(f"   {it:3d}    {r}     {np.nanmean(m_['cos']):+.4f} / {cg['cos']:+.4f}       {np.nanmean(m_['sign']):.4f} / {cg['sign']:.4f}              {np.nanmean(m_['pos']):.4f} / {cg['dot_positive']:.4f}          {int(m_['valid'].sum())}/{cg['n_valid']}")
P("\n== (6) Equal-norm one-step test re-run with my integrator: largest differences from CG's arrays ==")
P(f"   loss before: {max(r_['loss_maxabs'] for r_ in rows):.1e};  realized moves: {max(r_[f'move_{r}_maxabs'] for r_ in rows for r in ('BPTT', *SOURCES)):.1e};"
  f"  loss after (BPTT, F, L, S): " + ', '.join(f"{max(r_[f'after_{r}_maxabs'] for r_ in rows):.1e}" for r in ('BPTT', *SOURCES)))
P("   F trajectory, phase loss summed over the 4 examples (mean), fraction of the 24 networks whose loss drops (> 1e-12), mine:")
for it in CHECK:
    kp = keep['F', it]; lb = kp['l_before'][0].mean(1)
    P(f"   it {it:3d}: " + '   '.join(f"{r} {np.mean((lb - kp['after'][r][0].mean(1)) > 1e-12):.3f}" for r in ('BPTT', *SOURCES)))
P("\n== (7) Jacobian of the vector field at the free end (real coordinates, free nodes), mine by finite differences ==")
P(f"   asymmetry |J - J^T|/|J|: max |mine - CG| {max(r_['asym_maxabs'] for r_ in rows):.1e};  residual RMS: max rel diff {max(r_['resid_maxrel'] for r_ in rows):.1e}")
P(f"   J - J^T equals [[0, -2B], [2B, 0]] with B = Im(M) on the free nodes (reactive impedance and detuning): max error {max(r_['antisym_structure_err'] for r_ in rows):.1e}")
P(f"   detuning share of |B| (median per network): {np.median([r_['mist_share_of_B'] for r_ in rows]):.3f}")
for it in CHECK:
    kp = keep['F', it]; P(f"   F it {it:3d}: mean asymmetry {kp['asym'].mean():.3f}; median residual {np.median(kp['resid']):.2e}; residual < 1e-4: {np.mean(kp['resid'] < 1e-4):.3f}; linearly stable: {np.mean(kp['stable']):.3f}")
P("\n== (8) POST HOC: steady-state linear response at the free end, per example (examples with residual < 1e-4 and stable J) ==")
P("   src  it    n    cos(steady-state grad, finite-time grad)   cos(symmetric-response, steady-state)   median |g_sym| / |g_ss|")
for src in SOURCES:
    for it in CHECK:
        kp = keep[src, it]; ok = (kp['resid'] < 1e-4) & kp['stable']
        if ok.sum() == 0: P(f"   {src}   {it:3d}    0"); continue
        a1, a2, a3 = kp['g_ss'][ok], kp['grad_phase'][ok], kp['g_sym'][ok]
        cs1 = (a1*a2).sum(-1)/(np.linalg.norm(a1, axis=-1)*np.linalg.norm(a2, axis=-1)); cs2 = (a3*a1).sum(-1)/(np.linalg.norm(a3, axis=-1)*np.linalg.norm(a1, axis=-1))
        P(f"   {src}   {it:3d}  {int(ok.sum()):3d}     median {np.median(cs1):+.4f}  (p10 {np.quantile(cs1, .1):+.3f})                  median {np.median(cs2):+.4f}  (p10 {np.quantile(cs2, .1):+.3f}, p90 {np.quantile(cs2, .9):+.3f})          {np.median(np.linalg.norm(a3, axis=-1)/np.linalg.norm(a1, axis=-1)):.3f}")
if OUT:
    np.savez_compressed(OUT, **{f'{s}_{t}_{k}': (v if not isinstance(v, dict) else np.stack([v[r] for r in sorted(v)]))
                                for (s, t), kp in keep.items() for k, v in kp.items() if k in ('grad_phase', 'grad_mse', 'asym', 'resid', 'g_ss', 'g_sym', 'stable')})
P(f"\n(total {time.time() - t0:.0f} s)")
