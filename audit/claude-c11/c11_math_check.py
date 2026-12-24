"""C11.1 - mathematical audit for G9. No training, no new variants, no network integration, no import of the model or of CG's code.
Part A (sympy, exact algebra): the C10b identities and the algebra behind the G9 condition formulas.
Part B (mpmath interval arithmetic, certified): basin geometry of r(l) = R/P on [14, 178]. Exactly one extremum of r per basin, at
        l_m = m*pi/k, so that sign(r r') = -sign(l - l_m) everywhere else. Also I > 0 and |r| < 1.
Part C (exact examples): V = S*P*D versus D, and D versus the phase difference of the two end oscillators. Modal reading of D.
Part D (saved G7/G8 states, descriptive, POST HOC): how often D_t < D_s goes with V_t < V_s and with a smaller phase deviation.
Part E (saved G8 states, structure only, no performance metric): properties of the condition formulas that matter for G9.
Usage: python -X utf8 c11_math_check.py <G7 dir experiments/g7_confirmation> <G8 dir experiments/g8_direction_size> [summary.json]"""
import sys, os, json, time, numpy as np
import sympy as sp
from mpmath import mp, iv, mpf, mpc, sqrt as msqrt, pi as mpi
from scipy.optimize import brentq
G7, G8 = sys.argv[1:3]; OUT = sys.argv[3] if len(sys.argv) > 3 else 'c11_math_summary.json'
def P(*a): print(*a); sys.stdout.flush()
summary = {}; t0 = time.time()

# ============================== Part A: exact algebra (sympy) ==============================
P("== Part A. Exact algebra (sympy). Notation: D_s = 1 + r c_s, D_t = 1 + r c_t, delta = c_t - c_s, rho = D_s/D_t ==")
r, cs, ct, al, h, cm = sp.symbols('r c_s c_t alpha h c_m', real=True)
Dsp, Dtp = sp.symbols('D_s D_t', positive=True)
Ds, Dt = 1 + r*cs, 1 + r*ct; d = ct - cs
A = {}
def zero(name, expr, simp=sp.simplify):
    v = simp(expr); A[name] = bool(v == 0); P(f"  [{name}] {'OK' if v == 0 else 'FAIL -> ' + str(v)}")
zero('A1  c_t D_s - c_s D_t = delta', ct*Ds - cs*Dt - d)
Ca = ((Dt/Ds)**al - 1)/al
zero('A2a dC_alpha/dr = (D_t/D_s)^alpha * dln(D_t/D_s)/dr', sp.diff(Ca, r) - (Dt/Ds)**al*sp.diff(sp.log(Dt) - sp.log(Ds), r))
zero('A2b dln(D_t/D_s)/dr = delta/(D_s D_t)', sp.diff(sp.log(Dt) - sp.log(Ds), r) - d/(Ds*Dt))
zero('A2c (D_t/D_s)^alpha/(D_s D_t) = D_s^-(1+alpha) D_t^-(1-alpha)  [D > 0]', (Dtp/Dsp)**al/(Dsp*Dtp) - Dsp**(-(1 + al))*Dtp**(-(1 - al)),
     simp=lambda e: sp.simplify(sp.powsimp(sp.expand_power_base(e, force=True), force=True)))
zero('A2d lim_{alpha->0} C_alpha = ln(D_t/D_s)', sp.limit(((Dtp/Dsp)**al - 1)/al, al, 0) - sp.log(Dtp/Dsp), simp=lambda e: sp.simplify(sp.expand_log(e, force=True)))
x = Dtp/Dsp; DIS = lambda a_, b_: a_/b_ - sp.log(a_/b_) - 1
zero('A3a C_P - C_F = D_IS(D_t||D_s)', (x - 1) - sp.log(x) - DIS(Dtp, Dsp), simp=lambda e: sp.simplify(sp.expand_log(e, force=True)))
zero('A3b C_F - C_T = D_IS(D_s||D_t)', sp.log(x) - (1 - 1/x) - DIS(Dsp, Dtp), simp=lambda e: sp.simplify(sp.expand_log(e, force=True)))
zero('A3c d/dr D_IS(D_t||D_s) = r delta^2/(D_s^2 D_t)', sp.diff(Dt/Ds - sp.log(Dt/Ds) - 1, r) - r*d**2/(Ds**2*Dt))
zero('A3d d/dr D_IS(D_s||D_t) = r delta^2/(D_s D_t^2)', sp.diff(Ds/Dt - sp.log(Ds/Dt) - 1, r) - r*d**2/(Ds*Dt**2))
zero('A4  exchange s<->t: C_alpha -> -C_(-alpha)', ((Dsp/Dtp)**al - 1)/al + ((Dtp/Dsp)**(-al) - 1)/(-al), simp=lambda e: sp.simplify(sp.powsimp(e, force=True)))
zero('A5  w_alpha = D_s^-2 rho^(1-alpha)', Dsp**(-(1 + al))*Dtp**(-(1 - al)) - Dsp**-2*(Dsp/Dtp)**(1 - al),
     simp=lambda e: sp.simplify(sp.powsimp(sp.expand_power_base(e, force=True), force=True)))
zero('A6a T - F per example: delta/D_t^2 - delta/(D_s D_t) = -r delta^2/(D_s D_t^2)', d/Dt**2 - d/(Ds*Dt) + r*d**2/(Ds*Dt**2))
zero('A6b P - F per example: delta/D_s^2 - delta/(D_s D_t) = +r delta^2/(D_s^2 D_t)', d/Ds**2 - d/(Ds*Dt) - r*d**2/(Ds**2*Dt))
zero('A6c G6: A2 = -r delta^2/(D_s^2 D_t) = (delta/D_s^2)(rho - 1)', -r*d**2/(Ds**2*Dt) - d/Ds**2*(Ds/Dt - 1))
wa = (1 + r*(cm - h/2))**(-(1 + al))*(1 + r*(cm + h/2))**(-(1 - al)); Dm = 1 + r*cm
ser = sp.series(wa, h, 0, 2).removeO()
zero('A7  midpoint: w_alpha = Dmid^-2 (1 + alpha r delta/Dmid) + O(delta^2)', ser - Dm**-2*(1 + al*r*h/Dm), simp=lambda e: sp.simplify(sp.powsimp(e, force=True)))
ar, nu = sp.symbols('a_r nu', real=True); c = sp.symbols('c', real=True)
for nv in (1, -1):
    z = (1 - nv*c)/2
    zero(f'A8  nu={nv:+d}: with r = -nu|r|, D = 1 - |r| + 2|r| z, z = (1 - nu c)/2', (1 + (-nv*ar)*c) - (1 - ar + 2*ar*z))
# modal decomposition of the string energy: V = S P D is the energy of two string modes with stiffness P(1+r) and P(1-r)
Sx, X, Pp = sp.symbols('S X P', positive=True)          # X = 2 Re(a b*), so c = X/S; |s|^2 = (S+X)/2 (a+b mode), |d|^2 = (S-X)/2 (a-b mode)
zero('A9  V = P S + R X = P(1+r)|s|^2 + P(1-r)|d|^2, with s = (a+b)/sqrt2, d = (a-b)/sqrt2', Pp*Sx + r*Pp*X - (Pp*(1 + r)*(Sx + X)/2 + Pp*(1 - r)*(Sx - X)/2))
P("      -> D = V/(P S) is the intensity-weighted mean of the two modal stiffnesses 1-|r| (soft mode) and 1+|r| (stiff mode);"
  " z = fraction of the end intensity in the stiff mode. D_t < D_s <=> the teacher moves intensity FRACTION into the soft mode.")
# the rules as derivatives with respect to the length, end states frozen
l = sp.symbols('ell', real=True); Pf, rf = sp.Function('P')(l), sp.Function('r')(l)
Ss, St = sp.symbols('S_s S_t', positive=True)
Vs, Vt = Ss*Pf*(1 + rf*cs), St*Pf*(1 + rf*ct)
zero('A10 g_L = -r\' delta = -d/dl (D_t - D_s)', -sp.diff(rf*(ct - cs), l) + sp.diff(rf, l)*d)
zero('A11 g_F = -r\' delta/(D_s D_t) = -d/dl (ln V_t - ln V_s) (S frozen; P and S cancel)', -sp.diff(sp.log(Vt) - sp.log(Vs), l) + sp.diff(rf, l)*d/((1 + rf*cs)*(1 + rf*ct)))
zero('A12 -d/dl (V_t - V_s) = -P\'(S_t - S_s) - (rP)\'(S_t c_t - S_s c_s)  (intensity term present)', -sp.diff(Vt - Vs, l) + sp.diff(Pf, l)*(St - Ss) + sp.diff(rf*Pf, l)*(St*ct - Ss*cs))
P("      -> L descends the contrast of the NORMALIZED factor D; F descends the contrast of ln V, which at frozen ends equals that of ln D;"
  " the direct energy rule (V) keeps the intensity term. No G9 condition uses S or V: all use only c and r.")
# effect of one example's contribution on |r| (any positive weight w): d|r|/dl * (-r' w delta) = -w r'^2 sign(r) delta
w_ = sp.symbols('w', positive=True); rp = sp.symbols('rp', real=True)
for sr in (1, -1):
    zero(f'A13 sign(r)={sr:+d}: d|r|/dl * (-r\' w delta) = -w r\'^2 sign(r) delta', sr*rp*(-rp*w_*d) + w_*rp**2*sr*d)
P("      -> for every positive weight, one example's contribution raises |r| <=> sign(r) delta < 0 <=> r delta < 0 <=> D_t < D_s <=> rho > 1"
  " (exact, any length, r' != 0). 'Toward the harmonic' needs Part B: |r| has a single maximum per basin, at l_m.")
# G9 condition algebra (definitions as in G9_design_draft.md; to be re-checked against the frozen protocol)
zero('A14 LT weight 1/D_t = rho/D_s; LF weight 1/(D_s D_t) = rho/D_s^2; LR weight D_t = D_s/rho', (1/Dt - (Ds/Dt)/Ds) + (1/(Ds*Dt) - (Ds/Dt)/Ds**2) + (Dt - Ds/(Ds/Dt)))
zero('A15 T1 - F per example: delta/D_t - delta/(D_s D_t) = r c_s delta/(D_s D_t)', d/Dt - d/(Ds*Dt) - r*cs*d/(Ds*Dt))
zero('A16 T1 - L per example: delta/D_t - delta = -r c_t delta/D_t', d/Dt - d + r*ct*d/Dt)
P("      -> in g = -r'<.>: g_T1 - g_F = -r r'<c_s delta/(D_s D_t)>, g_T1 - g_L = r r'<c_t delta/D_t>: no fixed sign (c_s delta, c_t delta take both signs),"
  " unlike T - F and P - F (A6). T1 = (a,b) = (0,1) is outside the alpha family (a + b = 2).")
summary['partA'] = A

# ============================== Part B: certified basin geometry (interval arithmetic) ==============================
P("\n== Part B. Certified basin geometry of r(l) = -J/I on [14, 178] (mpmath interval arithmetic, 30 digits) ==")
mp.dps = 50; iv.dps = 30
Tm, RHOm, Wm, ETAm, GAMm = mpf('30.65'), mpf('0.1'), mpf(3), mpf(25)/16, mpf('0.25')
Cm = Tm + mpc(0, 1)*Wm*RHOm*ETAm; qm = msqrt(RHOm*(Wm**2 - mpc(0, 1)*Wm*GAMm)/Cm); qm = -qm if qm.imag > 0 else qm
km, kapm = qm.real, -qm.imag
KI, KAI = iv.mpf([km - mpf(10)**-40, km + mpf(10)**-40]), iv.mpf([kapm - mpf(10)**-40, kapm + mpf(10)**-40])
GI = (KAI/KI - KI/KAI)/2
def ivf(X):
    a, b = KI*X, KAI*X
    e1, e2 = iv.exp(b), iv.exp(-b); sh, ch = (e1 - e2)/2, (e1 + e2)/2
    f1, f2 = iv.exp(2*b), iv.exp(-2*b); sh2, ch2 = (f1 - f2)/2, (f1 + f2)/2
    sa, ca, s2a, c2a = iv.sin(a), iv.cos(a), iv.sin(2*a), iv.cos(2*a)
    I = sh2/(4*KAI) + s2a/(4*KI); J = (ca*sh/KAI + ch*sa/KI)/2
    dI = (ch2 + c2a)/2; dJ = ca*ch + GI*sa*sh
    ddI = KAI*sh2 - KI*s2a; ddJ = -KI*sa*ch + KAI*ca*sh + GI*(KI*ca*sh + KAI*sa*ch)
    return {'I': I, 'J': J, 'dJ': dJ, 'N': dJ*I - J*dI, 'dN': ddJ*I - J*ddI}   # r = -J/I, r' = -N/I^2
excl = lambda v: v.a > 0 or v.b < 0
def certify(key, dkey, lo=14, hi=178, w0=mpf('0.25'), wmin=mpf(10)**-9):
    todo, cand, nev = [], [], 0
    x_ = mpf(lo)
    while x_ < hi: todo.append((x_, min(x_ + w0, mpf(hi)))); x_ += w0
    while todo:
        x0, x1 = todo.pop(); nev += 1
        if excl(ivf(iv.mpf([x0, x1]))[key]): continue
        if x1 - x0 > wmin: m_ = (x0 + x1)/2; todo += [(x0, m_), (m_, x1)]
        else: cand.append((x0, x1))
    cand.sort(); cl = []
    for x0, x1 in cand:
        if cl and x0 <= cl[-1][1]: cl[-1][1] = max(cl[-1][1], x1)
        else: cl.append([x0, x1])
    out = []
    for c0, c1 in cl:
        pieces = [c0 + (c1 - c0)*i/64 for i in range(65)]
        dv = [ivf(iv.mpf([pieces[i], pieces[i + 1]]))[dkey] for i in range(64)]
        mono = all(excl(v) for v in dv) and (all(v.a > 0 for v in dv) or all(v.b < 0 for v in dv))
        f0, f1 = ivf(iv.mpf(c0))[key], ivf(iv.mpf(c1))[key]
        change = (f0.b < 0 and f1.a > 0) or (f0.a > 0 and f1.b < 0)
        out.append(dict(lo=c0, hi=c1, simple_zero=bool(mono and change)))
    return out, nev
posI = all(ivf(iv.mpf([mpf(14) + i*mpf('0.25'), mpf(14) + (i + 1)*mpf('0.25')]))['I'].a > 0 for i in range(656))
zN, nN = certify('N', 'dN'); zJ, nJ = certify('J', 'dJ')
harm = [m_*mpi/km for m_ in range(1, 12) if 14 < m_*mpi/km < 178]
inN = [any(z_['lo'] <= hm <= z_['hi'] for z_ in zN) for hm in harm]
# N vanishes exactly at k l = m pi (symbolic check)
aa, bb, kk, kp, mm = sp.symbols('a b k kappa m', real=True)
Nsym = (sp.cos(aa)*sp.cosh(bb) + (kp/kk - kk/kp)/2*sp.sin(aa)*sp.sinh(bb))*(sp.sinh(2*bb)/(4*kp) + sp.sin(2*aa)/(4*kk)) \
       - (sp.cos(aa)*sp.sinh(bb)/kp + sp.cosh(bb)*sp.sin(aa)/kk)/2*(sp.cosh(2*bb) + sp.cos(2*aa))/2
Nh = [sp.simplify(sp.expand_trig(Nsym.subs(aa, mm_*sp.pi)).rewrite(sp.exp)) for mm_ in (1, 2, 3)]
P(f"  [B1] I > 0 on [14,178] (certified; also I = int_0^l |cos(qx)|^2 dx > 0): {posI}.  |r| < 1: Cauchy-Schwarz, |J| = |int cos(q(l-x)) conj(cos qx) dx| < I (strict, q not real)")
P(f"  [B2] zeros of r' (N = J'I - JI'): {len(zN)} certified simple zeros ({nN} interval evaluations); all simple: {all(z_['simple_zero'] for z_ in zN)};"
  f" each contains a harmonic m pi/k: {all(inN)} ({len(harm)} harmonics in range); N(k l = m pi) = 0 symbolically: {[str(v) for v in Nh]}")
P(f"  [B3] zeros of r (J = 0, basin boundaries): {len(zJ)} certified simple zeros ({nJ} evaluations); all simple: {all(z_['simple_zero'] for z_ in zJ)};"
  f" boundaries (to 1e-9): {[round(float((z_['lo'] + z_['hi'])/2), 6) for z_ in zJ]}")
pts = sorted([(float(hm), 'h') for hm in harm] + [(float((z_['lo'] + z_['hi'])/2), 'c') for z_ in zJ])
alt = all(pts[i][1] != pts[i + 1][1] for i in range(len(pts) - 1)) and pts[0][1] == 'h'
edges = [mpf(14)] + [mpf(p_[0]) for p_ in pts] + [mpf(178)]
pieces_ok, nb = [], 0
for i in range(len(edges) - 1):
    mid = (edges[i] + edges[i + 1])/2; v = ivf(iv.mpf(mid))
    basin_m = 1 + sum(1 for z_ in zJ if z_['hi'] < mid); lm = basin_m*mpi/km; eps = mid - lm
    s_rr = (1 if (v['J'].a > 0) == (v['N'].a > 0) else -1) if excl(v['J']) and excl(v['N']) else 0   # sign(r r') = sign(J N) (I > 0)
    s_r = -1 if v['J'].a > 0 else 1                                                                   # sign r = -sign J
    pieces_ok.append(bool(s_rr == (-1 if eps > 0 else 1)) and bool(s_r == -(1 if basin_m % 2 == 0 else -1)))
P(f"  [B4] harmonics and boundaries alternate, starting with l_1: {alt}; on each of the {len(pieces_ok)} open pieces r and r' keep their sign"
  f" (no other zeros, B2-B3), and at a midpoint: sign(r r') = -sign(l - l_m) and sign r = -(-1)^m: {all(pieces_ok)}")
P("      => [D, computer-assisted] inside every basin of [14,178], |r| rises strictly toward l_m = m pi/k and falls after it; so a contribution"
  " raises |r| exactly when it moves l toward l_m (with A13: rho > 1 <=> the example's contribution moves l toward l_m).")
P("      Limit: the model uses 6000-point tables for r and r'; their extremum is displaced by ~1e-6 lambda0 (C10 1.4); the equivalence holds for"
  " the tables except within that distance of l_m.")
summary['partB'] = dict(I_positive=bool(posI), n_zeros_rprime=len(zN), n_zeros_r=len(zJ), harmonics_bracketed=bool(all(inN)),
                        all_simple=bool(all(z_['simple_zero'] for z_ in zN + zJ)), alternate=bool(alt), sign_pieces=bool(all(pieces_ok)))

# ============================== exact functions (double precision) used below ==============================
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
cuts = np.array([brentq(lambda x_: IJ(x_)[1], (m_ + .3)*half, (m_ + .7)*half, xtol=1e-13) for m_ in range(1, 10)]); cuts = cuts[(cuts > 14) & (cuts < 178)]
basin = lambda L: np.searchsorted(cuts, L) + 1
P(f"  check: double-precision boundaries agree with the certified ones: max diff {max(abs(cuts[i] - float((zJ[i]['lo'] + zJ[i]['hi'])/2)) for i in range(len(cuts))):.1e}")

# ============================== Part C: V versus D versus the phase difference (exact examples) ==============================
P("\n== Part C. V = S P D, D, and the phase difference of the end oscillators: exact examples on one basin-2 string ==")
P("  identities: V_t/V_s = (S_t/S_s)(D_t/D_s) = (S_t/S_s)/rho (P is the same in both phases); c = A cos(dphi) with A = 2|a||b|/S in (0,1];"
  " nu*c changes by  A_mid * nu*dcos(dphi)  +  nu*cos(dphi)_mid * dA  (exact product rule)")
lx = 2*half - 0.3; rx, drx = r_and_dr(np.array([lx])); rx = float(rx[0]); nux = 1.
def st(a_, b_):
    S_ = abs(a_)**2 + abs(b_)**2; c_ = 2*(a_*np.conj(b_)).real/S_; A_ = 2*abs(a_)*abs(b_)/S_
    dev = abs(np.angle(a_*np.conj(b_))) if nux > 0 else np.pi - abs(np.angle(a_*np.conj(b_)))
    return S_, c_, 1 + rx*c_, A_, np.rad2deg(dev)
E = lambda deg: np.exp(1j*np.deg2rad(deg))
cases = [('D down, V up      ', (1, E(30)), (1.2, 1.2*E(25))),
         ('D up,   V down    ', (1, E(25)), (0.8, 0.8*E(30))),
         ('D down, angle away', (1, 0.5*E(10)), (1, E(35))),
         ('D up,   angle in  ', (1, E(30)), (1, 0.4*E(10)))]
P(f"  string at l = l_2 - 0.3 (basin 2, nu = +1, preferred phase difference 0), r = {rx:.4f}")
P("  case                 S_s    S_t   D_s     D_t     rho    V_t/V_s  dev_s  dev_t   A_s   A_t")
exC = []
for nm, (as_, bs_), (at_, bt_) in cases:
    Ss_, cs_, Ds_, As_, ds_ = st(as_, bs_); St_, ct_, Dt_, At_, dt_ = st(at_, bt_)
    P(f"  {nm}  {Ss_:5.2f}  {St_:5.2f}  {Ds_:.4f}  {Dt_:.4f}  {Ds_/Dt_:.3f}   {St_*Dt_/(Ss_*Ds_):.3f}   {ds_:4.0f}   {dt_:4.0f}   {As_:.2f}  {At_:.2f}")
    exC.append(dict(case=nm.strip(), D_s=Ds_, D_t=Dt_, rho=Ds_/Dt_, V_ratio=St_*Dt_/(Ss_*Ds_), dev_s=ds_, dev_t=dt_))
okC = (exC[0]['D_t'] < exC[0]['D_s'] and exC[0]['V_ratio'] > 1, exC[1]['D_t'] > exC[1]['D_s'] and exC[1]['V_ratio'] < 1,
       exC[2]['D_t'] < exC[2]['D_s'] and exC[2]['dev_t'] > exC[2]['dev_s'], exC[3]['D_t'] > exC[3]['D_s'] and exC[3]['dev_t'] < exC[3]['dev_s'])
P(f"  all four counterexamples hold: {all(okC)}  ->  D_t < D_s implies neither V_t < V_s nor a phase difference closer to the preferred one.")
summary['partC'] = dict(examples=exC, all_hold=bool(all(okC)))

# ============================== Part D: saved states (descriptive, POST HOC) ==============================
P("\n== Part D. Saved states, active examples only (delta != 0), all 65 strings / input strings m=2 / hidden->output strings (POST HOC) ==")
links = np.array([(i, 3 + kk) for i in range(3) for kk in range(16)] + [(3 + kk, 19) for kk in range(16)] + [(2, 19)])
SEEDS8, SEEDS7 = (73129, 73139, 73141, 73156, 73167), (60413, 60427, 60443, 60457, 60493)
def load(dr_, seeds, rule):
    Ls, ua, ut, ac = [], [], [], []
    for it in (49, 99, 199, 499):
        for s in seeds:
            z_ = np.load(os.path.join(dr_, 'runs', f'{s}_{rule}.npz')); p_ = f'pre_update_{it}_'
            Ls.append(z_[p_ + 'L']); ua.append(z_[p_ + 'alone']); ut.append(z_[p_ + 'taught']); ac.append(z_[p_ + 'active'])
    return map(np.concatenate, (Ls, ua, ut, ac))
inp = np.zeros(65, bool); inp[:48] = True; hid = np.zeros(65, bool); hid[48:64] = True
partD = {}
for tag, dr_, seeds, rule in (('G8 LL', G8, SEEDS8, 'LL'), ('G8 FF', G8, SEEDS8, 'FF'), ('G7 L', G7, SEEDS7, 'L'), ('G7 F', G7, SEEDS7, 'F')):
    Ls, ua, ut, ac = load(dr_, seeds, rule)
    a_s, b_s, a_t, b_t = ua[..., links[:, 0]], ua[..., links[:, 1]], ut[..., links[:, 0]], ut[..., links[:, 1]]
    S_s, S_t = abs(a_s)**2 + abs(b_s)**2, abs(a_t)**2 + abs(b_t)**2
    c_s, c_t = 2*(a_s*b_s.conj()).real/S_s, 2*(a_t*b_t.conj()).real/S_t
    A_s, A_t = 2*abs(a_s)*abs(b_s)/S_s, 2*abs(a_t)*abs(b_t)/S_t
    ph_s, ph_t = np.angle(a_s*b_s.conj()), np.angle(a_t*b_t.conj())
    rr, _ = r_and_dr(Ls); R = rr[:, None, :]; m_ = basin(Ls); NU = np.where(m_ % 2 == 0, 1., -1.)[:, None, :]
    Ds_, Dt_ = 1 + R*c_s, 1 + R*c_t; Vr = S_t*Dt_/(S_s*Ds_)
    dev_s = np.where(NU > 0, abs(ph_s), np.pi - abs(ph_s)); dev_t = np.where(NU > 0, abs(ph_t), np.pi - abs(ph_t))
    amp = NU*.5*(np.cos(ph_s) + np.cos(ph_t))*(A_t - A_s); ang = NU*.5*(A_s + A_t)*(np.cos(ph_t) - np.cos(ph_s))
    err = np.max(np.abs(amp + ang - NU*(c_t - c_s)))
    base = ac[:, :, None] & (c_t != c_s)
    res = {}
    for gname, gm in (('all', np.ones(65, bool)), ('input m=2', None), ('hidden->out', hid)):
        msk = base & ((m_ == 2) & inp[None, :])[:, None, :] if gm is None else base & gm[None, None, :]
        inw, out = msk & (Dt_ < Ds_), msk & (Dt_ > Ds_)
        dz = np.abs(NU*(c_t - c_s))[msk]; sh_amp = (np.abs(amp)/(np.abs(amp) + np.abs(ang) + 1e-300))[msk]
        res[gname] = dict(n=int(msk.sum()), inward=float(inw.sum()/msk.sum()),
                          V_up_given_D_down=float((inw & (Vr > 1)).sum()/inw.sum()), V_down_given_D_up=float((out & (Vr < 1)).sum()/max(out.sum(), 1)),
                          dev_up_given_D_down=float((inw & (dev_t > dev_s)).sum()/inw.sum()), dev_down_given_D_up=float((out & (dev_t < dev_s)).sum()/max(out.sum(), 1)),
                          amp_share_median=float(np.median(sh_amp)), amp_dominates=float(np.mean(sh_amp > .5)),
                          amp_dominates_weighted=float(np.sum(dz*(sh_amp > .5))/np.sum(dz)),
                          opposite_signs=float(np.mean((np.sign(amp)*np.sign(ang) < 0)[msk])),
                          St_over_Ss_p10_50_90=[float(v) for v in np.percentile((S_t/S_s)[msk], [10, 50, 90])])
    partD[tag] = res
    P(f"  [{tag}] (product-rule decomposition error {err:.1e})")
    P("     group         n      D_t<D_s | V_t>V_s if D down | V_t<V_s if D up | dev up if D down | dev down if D up | amp. share med | amp. dominates (|d(nu c)|-weighted) | S_t/S_s p10/50/90")
    for gname, v in res.items():
        P(f"     {gname:11s} {v['n']:7d}   {v['inward']:.3f}   |      {v['V_up_given_D_down']:.3f}       |     {v['V_down_given_D_up']:.3f}      |"
          f"      {v['dev_up_given_D_down']:.3f}       |      {v['dev_down_given_D_up']:.3f}       |     {v['amp_share_median']:.3f}      |"
          f"   {v['amp_dominates']:.3f} ({v['amp_dominates_weighted']:.3f})   | {' / '.join(f'{x_:.3f}' for x_ in v['St_over_Ss_p10_50_90'])}")
P("  reading: 'dev' = angular distance of the phase difference of the two end oscillators from the preferred one (0 for even m, 180 deg for odd m);"
  " 'amp. share' = |amplitude-balance part| / (|amplitude part| + |angle part|) of the change of nu*c.")
summary['partD'] = partD

# ============================== Part E: structure of the G9 condition formulas on saved G8 states ==============================
P("\n== Part E. Structure of the condition formulas on saved G8 states (no performance metric; definitions of G9_design_draft.md) ==")
def bisect_K(Aw, goal):
    lo, hi = np.zeros(len(Aw)), np.full(len(Aw), 1e6)
    for _ in range(200):
        K = (lo + hi)/2; low = (1.5*np.tanh(K[:, None]*Aw)).sum(1) < goal; lo[low] = K[low]; hi[~low] = K[~low]
    return (lo + hi)/2
partE = {}
for tag, rule in (('G8 LL', 'LL'), ('G8 FF', 'FF')):
    Ls, ua, ut, ac = load(G8, SEEDS8, rule)
    gLs, gFs = [], []
    for it in (49, 99, 199, 499):
        for s in SEEDS8:
            z_ = np.load(os.path.join(G8, 'runs', f'{s}_{rule}.npz')); gLs.append(z_[f'pre_update_{it}_gL']); gFs.append(z_[f'pre_update_{it}_gF'])
    gL, gF = np.concatenate(gLs), np.concatenate(gFs); dL, dF = 1.5*np.tanh(10*gL), 1.5*np.tanh(10*gF)
    a_s, b_s, a_t, b_t = ua[..., links[:, 0]], ua[..., links[:, 1]], ut[..., links[:, 0]], ut[..., links[:, 1]]
    c_s = 2*(a_s*b_s.conj()).real/(abs(a_s)**2 + abs(b_s)**2); c_t = 2*(a_t*b_t.conj()).real/(abs(a_t)**2 + abs(b_t)**2)
    rr, drr = r_and_dr(Ls); R = rr[:, None, :]; Ds_, Dt_ = 1 + R*c_s, 1 + R*c_t; dl = c_t - c_s
    goal = np.abs(dF).sum(1)
    # E1 LF = matched arm with the F weight at K = 1
    pos = goal > 0; K_F = bisect_K(10*np.abs(gF[pos]), goal[pos])
    # E2 number of active examples per network-step: LSH (permutation of 1/D_t among active examples) equals LT when n_active <= 1
    na = ac.sum(1); dist_na = [int((na == j).sum()) for j in range(5)]
    frac_ident = float(((na == 1)).sum()/max((na >= 1).sum(), 1))
    p_ident_random = float(sum(dist_na[j]/max(sum(dist_na[1:]), 1)*(1/np.prod(range(1, j + 1))) for j in range(1, 5)))
    fix_frac = float(sum(dist_na[1:])/max(sum(j*dist_na[j] for j in range(1, 5)), 1))      # E[fixed points] = 1 for any n >= 1
    # E3 LI: strings with no inward push have g_LI = 0; deficit when the target is not reachable: goal >= 1.5 * #{g_LI != 0}
    inwd = (ac[:, :, None] & (Dt_ < Ds_)); gLI = -drr*(dl*inwd).mean(1); nLI = (np.abs(gLI) > 0).sum(1)
    defLI = (goal >= 1.5*nLI)[pos]; zero_LI = float(((np.abs(gLI) == 0) & (np.abs(dL) > 0)).sum()/max((np.abs(dL) > 0).sum(), 1))
    nLT = (np.abs(-drr*(dl/Dt_).mean(1)) > 0).sum(1); defLT = (goal >= 1.5*nLT)[pos]
    # E4 room to the clipping limits
    room = float(np.min(np.minimum(Ls - 14, 178 - Ls)))
    partE[tag] = dict(K_F_minus_1_max=float(np.max(np.abs(K_F - 1))), n_active_dist=dist_na, frac_LSH_identical_n1=frac_ident,
                      prob_identity_uniform_perm=p_ident_random, expected_fixed_weight_fraction=fix_frac, LI_deficit_frac=float(defLI.mean()), LI_zero_given_L_nonzero=zero_LI,
                      LT_deficit_frac=float(defLT.mean()), min_room_to_limits=room)
    P(f"  [{tag}] E1 matched arm with F's weight gives K = 1 (|K-1| max {partE[tag]['K_F_minus_1_max']:.1e}) -> LF is the matched arm of w = 1/(D_s D_t)")
    P(f"          E2 network-steps with 0/1/2/3/4 active examples: {dist_na}; with >= 1 active, {frac_ident:.3f} have exactly one -> there LSH = LT exactly;"
      f" a uniform random permutation is the identity with probability {p_ident_random:.3f} on average,"
      f" and leaves {fix_frac:.3f} of the active examples with their own weight (expected fixed points = 1 per string-step)")
    P(f"          E3 LI: strings with g_LI = 0 although d_L != 0: {zero_LI:.3f}; network-steps whose target is unreachable (deficit): LI {defLI.mean():.3f}, LT {defLT.mean():.3f}")
    P(f"          E4 smallest distance of any saved length to the limits 14/178: {room:.2f} (a step is at most 1.5)")
summary['partE'] = partE
P(f"\n(total {time.time() - t0:.0f}s)")
with open(OUT, 'w') as f: json.dump(summary, f, indent=1, default=str)
