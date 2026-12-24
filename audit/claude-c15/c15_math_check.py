"""C15, version 2: independent mathematical audit for the planned paper 1 (energy versus log-energy contrast,
stability of the harmonic string lengths). Revised after CG's review; version 1 is kept in the git history.

Starts from the continuum string equation, not from earlier conclusions; imports no project code.
    (T + i w rho eta_in) y'' + (w^2 rho - i w rho air) y = 0,  y(0)=a, y(L)=b  (time-harmonic, frozen ends)
    V = (T/4) A^2 int_0^L |y'|^2 dx  (time-averaged elastic potential energy, storage tension T)

Usage: python -I -X utf8 c15_math_check.py [G7 runs dir] [G1 results json]
  G7 runs dir: experiments/g7_confirmation/runs of branch experiment/g7-confirmation (commit 4c43f6d), read only.
  G1 results json: experiments/g1_boundary_results.json of experiment/g1-boundary-term-validation (commit ea4fd69).
Sections A-H need no data; I and J need the G7 runs; K needs the G1 json.
No training: no string length is ever updated. Section H is a 1-D toy map (no network), used only as a counterexample.
Section J re-integrates stored G7 networks with an own copy of the model equations (same tables, same explicit Euler
scheme) and the random draws of the training step, regenerated from the run's seed. It first checks that this
reproduces the stored states; then it moves single strings to their exact harmonic and differentiates numerically.
"""
import sys, os, json, numpy as np, mpmath as mp
from scipy.optimize import brentq
mp.mp.dps = 50
w, T, rho, air, eta_in, amp = 3.0, 30.65, 0.1, 0.25, 25 / 16, 0.1
Tc = T + 1j * w * rho * eta_in
k = np.sqrt((w ** 2 - 1j * w * air) * rho / Tc)
kr, ka = abs(k.real), abs(k.imag); K2 = kr ** 2 + ka ** 2; LAM = 2 * np.pi / kr
C0 = 0.25 * T * amp ** 2 * K2
mkr, mka = mp.mpf(kr), mp.mpf(ka); mC0 = mp.mpf(C0)
def NP(L, m=np): return 0.5 * (m.sinh(2 * ka * L) / (2 * ka) + m.sin(2 * kr * L) / (2 * kr))
def NR(L, m=np): return 0.5 * (m.cos(kr * L) * m.sinh(ka * L) / ka + m.sin(kr * L) * m.cosh(ka * L) / kr)
def Dd(L, m=np): return m.sin(kr * L) ** 2 + m.sinh(ka * L) ** 2
def P(L): return C0 * NP(L) / Dd(L)
def R(L): return -C0 * NR(L) / Dd(L)
def r(L): return R(L) / P(L)
# multiprecision versions
def mNP(L): return (mp.sinh(2 * mka * L) / (2 * mka) + mp.sin(2 * mkr * L) / (2 * mkr)) / 2
def mNR(L): return (mp.cos(mkr * L) * mp.sinh(mka * L) / mka + mp.sin(mkr * L) * mp.cosh(mka * L) / mkr) / 2
def mDd(L): return mp.sin(mkr * L) ** 2 + mp.sinh(mka * L) ** 2
def mP(L): return mC0 * mNP(L) / mDd(L)
def mR(L): return -mC0 * mNR(L) / mDd(L)
def mr(L): return mR(L) / mP(L)
print(f"k = {kr:.6f} - {ka:.6f} i ; lambda_d = 2pi/k_r = {LAM:.5f} ; |k|^2 = {K2:.6f}")

print("\n== A. Energia: forma cerrada frente a cuadratura directa de (T/4)A^2 int |y'|^2 ==")
rng = np.random.default_rng(1); xg, wg = np.polynomial.legendre.leggauss(400); err = 0; imR = 0; kk = kr - 1j * ka
for _ in range(200):
    L = rng.uniform(14, 178); a, b = rng.normal(size=2) + 1j * rng.normal(size=2)
    x = 0.5 * L * (xg + 1); yp = kk * (-a * np.cos(kk * (L - x)) + b * np.cos(kk * x)) / np.sin(kk * L)
    Vq = 0.25 * T * amp ** 2 * 0.5 * L * np.sum(wg * abs(yp) ** 2)
    S = abs(a) ** 2 + abs(b) ** 2; c = 2 * (a * np.conj(b)).real / S; Vc = P(L) * S * (1 + r(L) * c)
    err = max(err, abs(Vq - Vc) / Vq)
    cross = 0.5 * L * np.sum(wg * np.cos(kk * (L - x)) * np.conj(np.cos(kk * x)))
    imR = max(imR, abs(cross.imag) / abs(cross))
Ls = np.linspace(14, 178, 200001)
print(f" 200 casos al azar: error relativo maximo {err:.1e}; Im(integral cruzada)/|.| maximo {imR:.1e} (R es real)")
print(f" P > |R| en toda la malla: {bool(np.all(P(Ls) > abs(R(Ls))))}; max|r| = {abs(r(Ls)).max():.4f} (<1 por el amortiguamiento)")

print("\n== B. Puntos estacionarios (50 digitos) ==")
Lm = [m * mp.pi / mkr for m in range(1, 10)]
dP = max(abs(mp.diff(mP, L)) / mP(L) for L in Lm); dR = max(abs(mp.diff(mR, L)) / mP(L) for L in Lm); dr_ = max(abs(mp.diff(mr, L)) for L in Lm)
print(f" en k_r L = m pi (m=1..9): max|P'|/P = {mp.nstr(dP, 3)}, max|R'|/P = {mp.nstr(dR, 3)}, max|r'| = {mp.nstr(dr_, 3)}")
Lnom = [m * mp.pi / (w * mp.sqrt(mp.mpf(rho) / T)) for m in (2, 3)]
print(f" en la longitud de onda SIN amortiguar (m=2,3): r' = {[mp.nstr(mp.diff(mr, L), 3) for L in Lnom]} (no se anula: el armonico es el del numero de onda amortiguado)")
La = [(m + mp.mpf(1) / 2) * mp.pi / mkr for m in range(1, 9)]
print(f" en k_r L = (m+1/2) pi: max|P'|/P = {mp.nstr(max(abs(mp.diff(mP, L)) / mP(L) for L in La), 3)}, pero min|R'|/P = {mp.nstr(min(abs(mp.diff(mR, L)) / mP(L) for L in La), 3)} y min|r'| = {mp.nstr(min(abs(mp.diff(mr, L)) for L in La), 3)}")
def zeros(f):
    v = f(Ls); i = np.where(v[:-1] * v[1:] < 0)[0]; return np.array([brentq(f, Ls[j], Ls[j + 1], xtol=1e-12) for j in i])
h = 1e-5
fP = lambda L: (P(L + h) - P(L - h)) / (2 * h); fR = lambda L: (R(L + h) - R(L - h)) / (2 * h); fr = lambda L: (r(L + h) - r(L - h)) / (2 * h)
zP, zR, zr = zeros(fP) * kr / np.pi, zeros(fR) * kr / np.pi, zeros(fr) * kr / np.pi
print(f" ceros de P' en [14,178], en unidades de pi/k_r: {np.round(zP, 4).tolist()}")
print(f" ceros de R': {np.round(zR, 4).tolist()}")
print(f" ceros de r': {np.round(zr, 4).tolist()}")
print(" -> P', R' y r' solo coinciden en los enteros (armonicos). P' tambien se anula en los semienteros (antiresonancias).")

print("\n== C. Segundas derivadas en el armonico: formulas cerradas frente a derivacion numerica (50 digitos) ==")
worst = 0
rows = []
for m in range(1, 10):
    L = m * mp.pi / mkr; u = mka * L; nu = (-1) ** m
    Pm = mP(L); P2 = mp.diff(mP, L, 2); R2 = mp.diff(mR, L, 2); r2 = mp.diff(mr, L, 2)
    lam_m = 1 + 2 / mp.sinh(u) ** 2; ccrit = 2 * mp.cosh(u) / (1 + mp.cosh(u) ** 2); gam = 2 * mp.cosh(u) / mp.sinh(u) ** 2
    checks = [(P2 / Pm, -2 * K2 / mp.sinh(u) ** 2), (r2, nu * K2 / mp.cosh(u)), (mr(L), -nu / mp.cosh(u)),
              (R2, Pm * nu * K2 / mp.cosh(u) * lam_m), (-P2 / (nu * R2), ccrit)]
    worst = max(worst, max(abs(a - b) / abs(b) for a, b in checks))
    rows.append((m, float(L), float(mr(L)), float(ccrit), float(lam_m), float(gam)))
print(f" P''/P = -2|k|^2/sinh^2 u ; r'' = nu|k|^2/cosh u ; r* = -nu/cosh u ; R'' = P nu (|k|^2/cosh u) Lambda ; c_crit = -P''/(nu R'') = 2cosh u/(1+cosh^2 u): error relativo maximo {mp.nstr(worst, 3)}")
print("  m    L_m      r*       c_crit     Lambda_m   Gamma_m")
for m, L, rs, cc, lm, g in rows: print(f"  {m}  {L:7.3f}  {rs:+.4f}  {cc:.6f}  {lm:8.2f}  {g:7.2f}")

print("\n== D. Estabilidad local de cada regla en el armonico (x = (-1)^m c; kappa > 0 = restaura) ==")
# Closed forms (to verify):  relaxV: P K Lam S(x - cc) ; relaxLnV: |k|^2 (h(x) - Lam) ; conV: P K Lam mean[St(xt-cc) - Ss(xs-cc)]
# conLnV: |k|^2 mean[h(xt) - h(xs)] ; linear L (-r' mean(c_t - c_s)): K mean[xt - xs] ; with K = |k|^2/cosh u, h(x) = 1/(1 - x/cosh u)
def rules(L, st):
    Ss, cs, St, ct = st; Pm, Rm, rm = mP(L), mR(L), mr(L)
    dP_, dR_, dr__ = mp.diff(mP, L), mp.diff(mR, L), mp.diff(mr, L)
    mean = lambda v: sum(v) / len(v)
    return {'relaxV': -mean([s * (dP_ + dR_ * c) for s, c in zip(Ss, cs)]),
            'relaxLnV': -mean([dP_ / Pm + dr__ * c / (1 + rm * c) for c in cs]),
            'conV': -mean([st_ * (dP_ + dR_ * c_t) - s * (dP_ + dR_ * c) for s, c, st_, c_t in zip(Ss, cs, St, ct)]),
            'conLnV': -mean([dr__ * c_t / (1 + rm * c_t) - dr__ * c / (1 + rm * c) for c, c_t in zip(cs, ct)]),
            'L': -dr__ * mean([c_t - c for c, c_t in zip(cs, ct)])}
def closed(m, st):
    L = m * mp.pi / mkr; u = mka * L; nu = (-1) ** m; Kc = K2 / mp.cosh(u); lam_m = 1 + 2 / mp.sinh(u) ** 2
    cc = 2 * mp.cosh(u) / (1 + mp.cosh(u) ** 2); hh = lambda x: 1 / (1 - x / mp.cosh(u)); Pm = mP(L)
    Ss, cs, St, ct = st; xs = [nu * c for c in cs]; xt = [nu * c for c in ct]; mean = lambda v: sum(v) / len(v)
    return {'relaxV': Pm * Kc * lam_m * mean([s * (x - cc) for s, x in zip(Ss, xs)]),
            'relaxLnV': K2 * mean([hh(x) - lam_m for x in xs]),
            'conV': Pm * Kc * lam_m * mean([b * (y - cc) - a * (x - cc) for a, x, b, y in zip(Ss, xs, St, xt)]),
            'conLnV': K2 * mean([hh(y) - hh(x) for x, y in zip(xs, xt)]),
            'L': Kc * mean([y - x for x, y in zip(xs, xt)])}
worst = 0
for trial in range(60):
    m = int(rng.integers(1, 10)); nex = int(rng.integers(1, 5))
    st = [[mp.mpf(v) for v in rng.uniform(0.3, 2.5, nex)], [mp.mpf(v) for v in rng.uniform(-0.99, 0.99, nex)],
          [mp.mpf(v) for v in rng.uniform(0.3, 2.5, nex)], [mp.mpf(v) for v in rng.uniform(-0.99, 0.99, nex)]]
    L = m * mp.pi / mkr; num = {kx: -mp.diff(lambda y: rules(y, st)[kx], L) for kx in ('relaxV', 'relaxLnV', 'conV', 'conLnV', 'L')}
    cl = closed(m, st); worst = max(worst, max(abs(num[kx] - cl[kx]) / abs(cl[kx]) for kx in num))
print(f" 60 estados al azar (1-4 ejemplos, m=1..9): las 5 formulas cerradas de kappa coinciden con -dg/dL numerico; error relativo maximo {mp.nstr(worst, 3)}")
worst = 0
for trial in range(40):
    m = int(rng.integers(1, 10)); nex = int(rng.integers(1, 5)); L = m * mp.pi / mkr; u = mka * L; nu = (-1) ** m
    Ss, cs, St, ct = [[mp.mpf(v) for v in rng.uniform(lo, hi, nex)] for lo, hi in ((0.3, 2.5), (-0.99, 0.99), (0.3, 2.5), (-0.99, 0.99))]
    Pm = mP(L); rm = mr(L); P2P = -2 * K2 / mp.sinh(u) ** 2; r2 = nu * K2 / mp.cosh(u); mean = lambda v: sum(v) / len(v)
    dV = mean([Pm * b * (1 + rm * y) - Pm * a * (1 + rm * x) for a, x, b, y in zip(Ss, cs, St, ct)])
    alt = P2P * dV + Pm * r2 * mean([b * y - a * x for a, x, b, y in zip(Ss, cs, St, ct)])
    worst = max(worst, abs(alt - closed(m, [Ss, cs, St, ct])['conV']) / abs(alt))
print(f" forma 'energia' del coeficiente de V: kappa_V = (P''/P)<dV> + P r''<d(Sc)>, con P''/P = -2|k|^2/sinh^2 u < 0: error relativo maximo {mp.nstr(worst, 3)}")
# total versus frozen derivative: let the end states depend on L
m = 2; L2 = 2 * mp.pi / mkr
def st_of(Ly):
    e = Ly - L2
    return [[1 + mp.mpf('0.3') * e + mp.mpf('0.02') * e ** 2], [mp.mpf('0.2') + mp.mpf('0.05') * e], [mp.mpf('1.2') - mp.mpf('0.2') * e], [mp.mpf('0.5') + mp.mpf('0.04') * e - mp.mpf('0.01') * e ** 2]]
tot = {kx: -mp.diff(lambda y: rules(y, st_of(y))[kx], L2) for kx in ('conV', 'conLnV', 'L')}
fro = {kx: -mp.diff(lambda y: rules(y, st_of(L2))[kx], L2) for kx in ('conV', 'conLnV', 'L')}
print(f" estados que dependen de L: en el armonico, max|kappa_total - kappa_congelado|/|kappa| = {mp.nstr(max(abs(tot[kx] - fro[kx]) / abs(fro[kx]) for kx in tot), 3)} (exacto: r'(L*)=P'(L*)=R'(L*)=0 anula el termino de respuesta)")
Lo = L2 + mp.mpf('3.0')
gt = {kx: mp.diff(lambda y: rules(y, st_of(y))[kx], Lo) for kx in ('conV', 'conLnV')}; gf = {kx: mp.diff(lambda y: rules(y, st_of(Lo))[kx], Lo) for kx in ('conV', 'conLnV')}
print(f" a 3 unidades del armonico: dg/dL total frente a congelada: conV {mp.nstr(gt['conV'], 4)} vs {mp.nstr(gf['conV'], 4)}; conLnV {mp.nstr(gt['conLnV'], 4)} vs {mp.nstr(gf['conLnV'], 4)} (difieren fuera del armonico)")
# [v2] the energy itself is another matter: its total derivative does not vanish at L* when the end states depend on L
Vf_of = lambda y, st: mP(y) * st[0][0] * (1 + mr(y) * st[1][0])
dVtot = mp.diff(lambda y: Vf_of(y, st_of(y)), L2); dVfro = mp.diff(lambda y: Vf_of(y, st_of(L2)), L2)
s0 = st_of(L2); dS0 = mp.diff(lambda y: st_of(y)[0][0], L2); dc0 = mp.diff(lambda y: st_of(y)[1][0], L2)
pred = mP(L2) * (1 + mr(L2) * s0[1][0]) * dS0 + mP(L2) * s0[0][0] * mr(L2) * dc0
print(f" [v2] la energia misma no: dV/dL del estado libre en el armonico, total {mp.nstr(dVtot, 5)} frente a parcial {mp.nstr(dVfro, 3)}; "
      f"formula P(1+r*c)S' + P S r* c' = {mp.nstr(pred, 5)} (error relativo {mp.nstr(abs(pred - dVtot) / abs(dVtot), 3)})")
Vcg = lambda y: mP(y) * mp.exp(mp.mpf('0.1') * (y - L2))
print(f" [v2] ejemplo de CG (m=2, c=0, S=exp(0,1(L-L*))): dV/dL total {mp.nstr(mp.diff(Vcg, L2), 12)}, dlnV/dL total {mp.nstr(mp.diff(lambda y: mp.log(Vcg(y)), L2), 12)}; parcial 0")

print("\n== D2. [v2] Variantes de relajacion sin contraste: V, ln V y el estiramiento medio de 003 (G4: ~ V/(TL)) ==")
two = ((1.0, 0.9), (2.0, -0.5))
gV2 = lambda L: -sum(S_ * (fP(L) + fR(L) * c_) for S_, c_ in two) / len(two)
gF2 = lambda L: -sum(fP(L) / P(L) + fr(L) * c_ / (1 + r(L) * c_) for S_, c_ in two) / len(two)
print(f" dos estados (S, c) = {two}: ceros de la relajacion de V en [14,178], en unidades de pi/k_r: {np.round(zeros(gV2) * kr / np.pi, 3).tolist()}")
print(f"   ceros de la relajacion de ln V: {np.round(zeros(gF2) * kr / np.pi, 3).tolist()}")
print("   -> los enteros (armonicos) son ceros de las dos; los demas ceros dependen de la ponderacion (V pondera por S, ln V por 1/V)")
lam_nom = 2 * np.pi / (w * np.sqrt(rho / T)); sh003 = []; shV = []
for m in range(1, 10):
    nu = (-1) ** m; Lm_ = m * np.pi / kr
    for fun, acc_ in ((lambda L: P(L) * (1 + r(L) * nu) / L, sh003), (lambda L: P(L) * (1 + r(L) * nu), shV)):
        dfun = lambda L: (fun(L + 1e-6) - fun(L - 1e-6)) / 2e-6
        grid = np.linspace(Lm_ - 0.45 * np.pi / kr, Lm_ + 0.45 * np.pi / kr, 20001); i0 = int(np.argmin(fun(grid)))
        acc_.append((brentq(dfun, grid[i0 - 1], grid[i0 + 1], xtol=1e-12) - Lm_) / lam_nom)
print(f" un estado enganchado (x = 1, S = 1), m = 1..9: minimo de V/L desplazado respecto a k_r L = m pi, en lambda nominal: {[f'{v:+.4f}' for v in sh003]}")
print(f"   minimo de V en el mismo estado: {[f'{v:+.0e}' for v in shV]} (en el armonico)")
Ls2 = 2 * np.pi / kr; V2 = P(Ls2) * 1.0 * (1 + r(Ls2) * 0.9)
print(f" d/dL[V/(TL)] en el armonico = (V' - V/L)/(TL) = -V/(T L*^2) != 0 para todo estado; ej. m=2, S=1, c=0,9: {-V2 / (T * Ls2 ** 2):+.3e}")
print(" la busqueda por signo de 003 decide igual con V/L que con ln(V/L) (transformacion monotona): ahi V frente a ln V no cambia nada")

print("\n== E. V frente a ln V: mismo signo o no ==")
def kap_np(m, Ss, xs, St, xt):
    u = ka * m * np.pi / kr; Kc = K2 / np.cosh(u); lam_m = 1 + 2 / np.sinh(u) ** 2; cc = 2 * np.cosh(u) / (1 + np.cosh(u) ** 2)
    hh = lambda x: 1 / (1 - x / np.cosh(u)); Pm = P(m * np.pi / kr)
    return (Pm * Kc * lam_m * (St * (xt - cc) - Ss * (xs - cc)).mean(-1), K2 * (hh(xt) - hh(xs)).mean(-1), Kc * (xt - xs).mean(-1),
            Pm * Kc * lam_m * Ss[..., 0] * (xs[..., 0] - cc), K2 * (hh(xs[..., 0]) - lam_m))
N = 200000
for m in (1, 2, 5):
    xs = rng.uniform(-1, 1, (N, 1)); Ss = rng.uniform(0.3, 2.5, (N, 1))
    kV, kF, kL, rV, rF = kap_np(m, Ss, xs, Ss, xs)
    same_relax = np.mean(np.sign(rV) == np.sign(rF))
    xt = rng.uniform(-1, 1, (N, 1)); St = Ss * np.exp(rng.normal(0, 0.15, (N, 1)))
    kV, kF, kL, _, _ = kap_np(m, Ss, xs, St, xt); kV0, kF0, kL0, _, _ = kap_np(m, Ss, xs, Ss, xt)
    xs4 = rng.uniform(-1, 1, (N, 4)); xt4 = rng.uniform(-1, 1, (N, 4)); S4 = rng.uniform(0.3, 2.5, (N, 4))
    kV4, kF4, kL4, _, _ = kap_np(m, S4, xs4, S4, xt4)
    print(f" m={m}: relajacion de un estado, signo V == signo lnV: {same_relax:.4f}; contraste 1 ejemplo con dS=0: {np.mean(np.sign(kV0) == np.sign(kF0)):.4f}; "
          f"1 ejemplo con dS!=0 (sd 15%): {np.mean(np.sign(kV) == np.sign(kF)):.3f}; 4 ejemplos con dS=0: V/lnV {np.mean(np.sign(kV4) == np.sign(kF4)):.3f}, L/lnV {np.mean(np.sign(kL4) == np.sign(kF4)):.3f}")
st = (np.array([[1.0]]), np.array([[0.0]]), np.array([[1.2]]), np.array([[0.1]]))
kV, kF, kL, _, _ = kap_np(2, *st)
print(f" contraejemplo exacto (m=2, un ejemplo): S_s=1, x_s=0, S_t=1.2, x_t=0.1 -> kappa_V={kV[0]:+.3e} (repele), kappa_lnV={kF[0]:+.3e} (atrae), kappa_L={kL[0]:+.3e} (atrae)")
for name, vals in (('ambos restauran', (1, -0.1, 1, 0.5)), ('V repele y ln V restaura', (1, -0.1, 3, 0.5)), ('solo cambia la amplitud', (1, 0.2, 2, 0.2))):
    kV, kF, kL, _, _ = kap_np(2, *(np.array([[float(v)]]) for v in vals))
    print(f" [v2] contraejemplo de CG (m=2), {name}: S_s, c_s, S_t, c_t = {vals} -> kappa_V={kV[0]:+.6f} (15 kappa_V = {15 * kV[0]:.4f}), kappa_lnV={kF[0]:+.6f}, kappa_L={kL[0]:+.6f}")

print("\n== F. Rectificacion de fluctuaciones: condicional, con contraejemplos exactos (m=2, x0=0.3, d=0.4) ==")
m = 2; u = ka * m * np.pi / kr; hh = lambda x: 1 / (1 - x / np.cosh(u)); x0, d = 0.3, 0.4
cases = {'(a) libre fijo, ensenado = libre +/- d': [(x0, x0 + d), (x0, x0 - d)],
         '(b) ensenado fijo, libre = ensenado +/- d': [(x0 + d, x0), (x0 - d, x0)],
         '(c) intercambiables': [(x0 + d, x0 - d), (x0 - d, x0 + d)]}
for name, pairs in cases.items():
    Ed = np.mean([b - a for a, b in pairs]); Ed2 = np.mean([(b - a) ** 2 for a, b in pairs]); EF = np.mean([hh(b) - hh(a) for a, b in pairs])
    print(f" {name}: E[dx]={Ed:+.2f}, E[dx^2]={Ed2:.2f}; L: {'neutral' if abs(Ed) < 1e-12 else Ed}; lnV: E[h(x_t)-h(x_s)] = {EF:+.4f} -> {'restaura' if EF > 1e-12 else ('repele' if EF < -1e-12 else 'neutral')}")
print(" (a) y (b) tienen los mismos momentos de dx (media 0, E[dx^2]=0,16) y efecto de signo opuesto; (c) tiene E[dx^2] cuatro veces mayor y efecto nulo.")
print(" El signo lo decide que estado esta mas disperso (orden convexo de x_t frente a x_s), no E[dx^2].")

print("\n== G. Ruido multiplicativo: el armonico es punto fijo para cada realizacion (r'(L*)=0) ==")
for q in (0.1, 0.3, 0.6):
    lyap = 0.5 * np.log(abs(1 - q * q))
    print(f" multiplicador 1 +/- {q} con media cero (sin deriva media): exponente de Lyapunov {lyap:+.4f} por paso -> factor tras 500 pasos {np.exp(500 * lyap):.1e} (convergencia casi segura)")
print(" Condicion local correcta para el mapa estocastico: E ln|1 - 15 kappa_n| < 0 (no solo E[kappa] > 0).")

print("\n== H. Contraejemplo de juguete (1 cuerda, sin red): g = -r'(L) * xi con xi de media cero ==")
def toy(sig, drift=0.0, mode='const', n=20000, steps=500, seed=5):
    rg = np.random.default_rng(seed); L = rg.uniform(36, 74, n)
    for _ in range(steps):
        rp = (r(L + 1e-5) - r(L - 1e-5)) / 2e-5
        mu = drift if mode == 'const' else drift * np.sign(r(L))   # 'repel': kappa = r'' E[xi] < 0 at every harmonic
        xi = rg.normal(0, sig, n) + mu; L = np.clip(L + 1.5 * np.tanh(10 * (-rp * xi)), 14, 178)
    mm = L * kr / np.pi; dist = abs(mm - np.rint(mm)) * 0.5
    near = dist < 0.01; odd = (np.rint(mm).astype(int) % 2 == 1)
    return np.mean(near), np.mean(dist), (np.mean(odd[near]) if near.any() else np.nan)
for sig in (0.1, 0.3):
    f01, md, od = toy(sig); print(f" xi ~ N(0,{sig}): {100 * f01:.1f}% de cuerdas a <0,01 lambda tras 500 pasos (al azar: 4%), distancia media {md:.4f} lambda; fraccion impar entre las cuantizadas {od:.2f}")
f01, md, od = toy(0.3, drift=-0.05)
print(f" xi ~ N(-0.05,0.3) (sesgo medio constante): {100 * f01:.1f}% a <0,01 lambda; fraccion impar {od:.2f} -> un sesgo de signo fijo selecciona una paridad (restaura las impares, repele las pares)")
f01, md, od = toy(0.3, drift=0.05, mode='repel')
print(f" xi con deriva media repulsiva en todos los armonicos (0,05) y ruido 0,3: {100 * f01:.1f}% a <0,01 lambda, distancia media {md:.4f} lambda")
f01, md, od = toy(0.3, drift=0.01, mode='repel')
print(f" igual con deriva repulsiva debil (0,01): {100 * f01:.1f}% a <0,01 lambda (el ruido multiplicativo puede vencer una deriva media desfavorable)")

if len(sys.argv) > 1:
    RUNS = sys.argv[1]
    LINKS = np.array([(i, 3 + q) for i in range(3) for q in range(16)] + [(3 + q, 19) for q in range(16)] + [(2, 19)])
    SEEDS = (60413, 60427, 60443, 60457, 60493)
    def ccrit(m): u = ka * m * np.pi / kr; return 2 * np.cosh(u) / (1 + np.cosh(u) ** 2)
    def collect(rule, its, thr, keep_unchanged):
        """Strings within thr (in lambda_d) of k_r L = m pi, in networks with an active example; stored free/taught states."""
        rec = []
        for s in SEEDS:
            z = np.load(os.path.join(RUNS, f'{s}_{rule}.npz'))
            for it in its:
                Lc = z[f'pre_update_{it}_L']; al = z[f'pre_update_{it}_alone']; ta = z[f'pre_update_{it}_taught']; act = z[f'pre_update_{it}_active']
                mh = np.rint(Lc * kr / np.pi); near = abs(Lc * kr / np.pi - mh) * 0.5 < thr
                for bnet in range(Lc.shape[0]):
                    if not act[bnet].any(): continue
                    for q in np.where(near[bnet])[0]:
                        i, j = LINKS[q]; A_, B_, At, Bt = al[bnet, :, i], al[bnet, :, j], ta[bnet, :, i], ta[bnet, :, j]
                        Ss = abs(A_) ** 2 + abs(B_) ** 2; St = abs(At) ** 2 + abs(Bt) ** 2
                        mq = int(mh[bnet, q]); nu = (-1) ** mq
                        xs = nu * 2 * (A_ * B_.conj()).real / Ss; xt = nu * 2 * (At * Bt.conj()).real / St
                        if not keep_unchanged and np.all(abs(xt - xs) < 1e-14) and np.all(abs(St - Ss) < 1e-14): continue
                        kV, kF, kL, _, _ = kap_np(mq, Ss[None], xs[None], St[None], xt[None])
                        uq = ka * mq * np.pi / kr; Lq = mq * np.pi / kr; rq = r(Lq); Pq = P(Lq)
                        Vt = Pq * St * (1 + rq * nu * xt); Vs = Pq * Ss * (1 + rq * nu * xs); actv = abs(xt - xs) + abs(St - Ss) > 1e-14
                        rec.append(dict(key=(s, bnet, q, mq), seed=s, kV=kV[0], kF=kF[0], kL=kL[0],
                                        kV0=P(Lq) * K2 / np.cosh(uq) * (1 + 2 / np.sinh(uq) ** 2) * np.mean(0.5 * (St + Ss) * (xt - xs)),
                                        relax=np.mean(Ss * (xs - ccrit(mq))) > 0,
                                        e=15 * (-2 * K2 / np.sinh(uq) ** 2) * np.mean(Vt - Vs), c=15 * Pq * nu * K2 / np.cosh(uq) * np.mean(St * nu * xt - Ss * nu * xs),
                                        dV=np.mean(Vt - Vs), dSpos=list((St - Ss)[actv] > 0), dVpos=list((Vt - Vs)[actv] > 0)))
        return rec
    col = lambda rec, k_: np.array([x[k_] for x in rec])
    pct = lambda a: 100 * np.mean(a)
    print("\n== I. Contrafactual en el mismo estado (G7, solo lectura): cuerdas ya en un armonico, ejemplos con maestro ==")
    print(" (kappa = coeficiente restaurador, g = -kappa (L - L*); con el paso 1,5 tanh(10 g), el multiplicador lineal del mapa es mu = 1 - 15 kappa)")
    for rule, its in (('F', (99, 199)), ('S', (99, 199)), ('L', (199, 499))):
        rec = collect(rule, its, 0.005, False)
        kv, kf, kl = 15 * col(rec, 'kV'), 15 * col(rec, 'kF'), 15 * col(rec, 'kL')
        print(f" estados de la trayectoria {rule} (pasos {its}), {len(rec)} cuerdas en armonico con senal: restauran V {pct(kv > 0):.1f}%, lnV {pct(kf > 0):.1f}%, L {pct(kl > 0):.1f}%, relajacion de V {pct(col(rec, 'relax')):.1f}%; "
              f"sobrepaso (15 kappa > 2): V {pct(kv > 2):.2f}%, lnV {pct(kf > 2):.2f}%")
        print(f"   V sin el termino de amplitud (solo S_media*dx): restaura {pct(col(rec, 'kV0') > 0):.1f}%; ejemplos activos con dS>0: {pct([v for x in rec for v in x['dSpos']]):.1f}%, con dV>0: {pct([v for x in rec for v in x['dVpos']]):.1f}%")
        e_, c_, dV_ = col(rec, 'e'), col(rec, 'c'), col(rec, 'dV')
        print(f"   15*kappa_V = termino de energia (P''/P)<dV> {e_.mean():+.4f} + termino de correlacion {c_.mean():+.4f} (medias)")
        for kx, qv in (('lnV', kf), ('L', kl), ('V', kv)):
            qc = qv - qv.mean()
            print(f"   15*kappa {kx}: media {qv.mean():+.4f}, desv. tip. {qv.std():.4f}; E ln|1-15k| = {np.mean(np.log(abs(1 - qv))):+.4f} (solo la parte de ruido: {np.mean(np.log(abs(1 - qc))):+.4f})")
        # [v2] additions
        print(f"   [v2] media|termino de energia| / media|termino de correlacion| = {np.mean(abs(e_)) / np.mean(abs(c_)):.2f}; signo de kappa_V = -signo de <dV> en {pct(np.sign(kv) == -np.sign(dV_)):.1f}% "
              f"(con ln V: {pct(np.sign(kf) == -np.sign(dV_)):.1f}%)")
        print(f"   [v2] signos por cuerda: restauran las dos {pct((kv > 0) & (kf > 0)):.1f}%, solo ln V {pct((kv <= 0) & (kf > 0)):.1f}%, solo V {pct((kv > 0) & (kf <= 0)):.1f}%, ninguna {pct((kv <= 0) & (kf <= 0)):.1f}%")
        for kx, qv in (('V', kv), ('lnV', kf)):
            mu = 1 - qv
            print(f"   [v2] multiplicador mu de {kx}: repele (mu > 1) {pct(mu > 1):.1f}%, contrae sin sobrepaso (0 <= mu < 1) {pct((mu >= 0) & (mu < 1)):.1f}%, "
                  f"contrae con sobrepaso (-1 < mu < 0) {pct((mu > -1) & (mu < 0)):.1f}%, sobrepaso inestable (mu < -1) {pct(mu < -1):.2f}%")
        by = {}
        for x, a_, b_ in zip(rec, kv, kf): by.setdefault(x['key'], []).append((a_, b_))
        both = [v for v in by.values() if len(v) == 2]
        for idx, kx in ((0, 'V'), (1, 'lnV')):
            nr = np.array([sum(t[idx] > 0 for t in v) for v in both]); ly = np.array([np.mean([np.log(abs(1 - t[idx])) for t in v]) for v in both])
            print(f"   [v2] {len(both)} cuerdas en el mismo armonico y con senal en los dos pasos, {kx}: restaura en los dos {pct(nr == 2):.1f}%, en uno {pct(nr == 1):.1f}%, "
                  f"en ninguno {pct(nr == 0):.1f}%; media de ln|mu| en los dos pasos < 0 en {pct(ly < 0):.1f}%")
        seeds_ = col(rec, 'seed')
        print(f"   [v2] 15 kappa medio por semilla, V: {[round(float(kv[seeds_ == s].mean()), 3) for s in SEEDS]}; ln V: {[round(float(kf[seeds_ == s].mean()), 3) for s in SEEDS]}")
    print(" -- [v2] seleccion de CG (audit/cg-stability): paso 499, |L - L*| < 0,01 lambda_d, todas las cuerdas cercanas de redes con algun ejemplo activo --")
    print("    trayectoria: N | 15 kappa medio V / lnV / L | % kappa > 0 V / lnV / L | % 0 < 15 kappa < 2 V / lnV / L | terminos de V (energia, correlacion) | % <dV> > 0 | lnV+ y V- / V+ y lnV-")
    for rule in ('F', 'L', 'S', 'P', 'R'):
        rec = collect(rule, (499,), 0.01, True)
        kv, kf, kl = 15 * col(rec, 'kV'), 15 * col(rec, 'kF'), 15 * col(rec, 'kL')
        print(f"   {rule}: {len(rec)} | {kv.mean():+.5f} / {kf.mean():+.5f} / {kl.mean():+.5f} | {pct(kv > 0):.2f} / {pct(kf > 0):.2f} / {pct(kl > 0):.2f} | "
              f"{pct((kv > 0) & (kv < 2)):.2f} / {pct((kf > 0) & (kf < 2)):.2f} / {pct((kl > 0) & (kl < 2)):.2f} | {col(rec, 'e').mean():+.4f}, {col(rec, 'c').mean():+.4f} | "
              f"{pct(col(rec, 'dV') > 0):.1f} | {pct((kf > 0) & (kv < 0)):.2f} / {pct((kv > 0) & (kf < 0)):.2f}")

    print("\n== J. [v2] Derivada total frente a congelada en redes reales de G7 (sin entrenar: ninguna longitud se actualiza) ==")
    om, mot, fr_, thick, BB, NN = 3.0, 0.5, 0.05, 0.020, 24, 20
    Cq = T + 1j * om * rho * eta_in; qw = np.sqrt(rho * (om ** 2 - 1j * om * air) / Cq)
    GRID = np.linspace(12., 180., 6000); S_TAB = -Cq * qw / np.tan(qw * GRID) * thick; X_TAB = Cq * qw / np.sin(qw * GRID) * thick
    EXJ = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]], float); ANS = np.array([-1, 1, 1, -1.])
    def interp_c(L, tab): return np.interp(L, GRID, tab.real) + 1j * np.interp(L, GRID, tab.imag)
    def matrix(L, mist):
        s_, x_ = interp_c(L, S_TAB), interp_c(L, X_TAB); M = np.zeros((len(L), NN, NN), complex)
        for kq, (i, j) in enumerate(LINKS):
            M[:, i, i] += s_[:, kq]; M[:, j, j] += s_[:, kq]; M[:, i, j] += x_[:, kq]; M[:, j, i] += x_[:, kq]
        M = -1j / om * M; M[:, np.arange(NN), np.arange(NN)] += 1j * mist
        return M
    def settle(M, u, seconds, answer=None, push=0.0, tol=0.0, dt=0.18):
        steps = int(round(seconds / dt)); used = steps
        for st_ in range(steps):
            d_ = u @ M + (mot * (1.0 - abs(u) ** 2) - fr_) * u
            if answer is not None and np.any(push): d_[..., -1] += push * (answer - u[..., -1])
            d_[..., :3] = 0.0; u = u + 0.5 * dt * d_
            if tol > 0.0 and st_ > 20 and st_ % 10 == 0 and float(np.max(np.abs(d_[..., 3:]))) < tol: used = st_ + 1; break
        return u, used
    def right(zz, answer, degrees): return (zz * answer).real > np.cos(np.deg2rad(degrees)) * abs(zz)
    def draws(seed, wanted):
        rg = np.random.default_rng(seed); L0 = rg.uniform(36., 74., (BB, 65)); out = {}
        for it in range(max(wanted) + 1):
            mist = .05 * rg.normal(size=(BB, NN)); u = np.zeros((BB, 4, NN), complex); u[..., 2] = 1.0; u[..., :2] = EXJ
            u[..., 3:] = np.exp(2j * np.pi * rg.random(u[..., 3:].shape)) * 0.9
            if it in wanted: out[it] = (mist, u)
        return L0, out
    def phases(L, mist, u0):
        M = matrix(L, mist); base, used = settle(M, u0, 140., tol=1e-4); act = ~right(base[..., -1], ANS, 35.)
        pv = np.where(act, 2., 0.); al, _ = settle(M, base, 55.); ta, _ = settle(M, base, 55., ANS, pv)
        return base, act, al, ta, used
    def signals(L, Ss, cs, St, ct):
        rr, rp, PP, Pp = r(L), fr(L), P(L), fP(L)
        dVt = Pp * St * (1 + rr * ct) + PP * St * rp * ct; dVs = Pp * Ss * (1 + rr * cs) + PP * Ss * rp * cs
        return np.array([-rp * np.mean((ct - cs) / ((1 + rr * cs) * (1 + rr * ct))), -np.mean(dVt - dVs), -rp * np.mean(ct - cs)])
    lnV_ = lambda L, S_, c_: np.log(P(L) * S_ * (1 + r(L) * c_))
    hJ = 1e-4; DEL = np.array([-2 * hJ, -hJ, 0., hJ, 2 * hJ]); NJ = 6; pick = np.random.default_rng(15)
    rep = []; res = []
    for seed in SEEDS:
        z = np.load(os.path.join(RUNS, f'{seed}_F.npz')); L0, dr_ = draws(seed, (99, 199)); rep.append(('L0', np.array_equal(L0, z['L0'])))
        for it in (99, 199):
            mist, u0 = dr_[it]; L = z[f'pre_update_{it}_L']
            base, act, al, ta, used = phases(L, mist, u0)
            rep.append(('dif', max(abs(base - z[f'pre_update_{it}_base']).max(), abs(al - z[f'pre_update_{it}_alone']).max(), abs(ta - z[f'pre_update_{it}_taught']).max())))
            rep.append(('act', np.array_equal(act, z[f'pre_update_{it}_active']))); rep.append(('used', used))
            mh = np.rint(L * kr / np.pi); near = abs(L * kr / np.pi - mh) * 0.5 < 0.005; act0 = z[f'pre_update_{it}_active']
            cand = [pick.permutation(np.where(near[b])[0])[:NJ] if act0[b].any() else np.array([], int) for b in range(BB)]
            for rr_ in range(NJ):
                jb = np.array([c_[rr_] if len(c_) > rr_ else -1 for c_ in cand]); sel = np.where(jb >= 0)[0]
                if len(sel) == 0: continue
                Lst = mh[sel, jb[sel]] * np.pi / kr; i_, j_ = LINKS[jb[sel], 0], LINKS[jb[sel], 1]; stc = []
                for dl in DEL:
                    Lp = L.copy(); Lp[sel, jb[sel]] = Lst + dl; _, actp, alp, tap, usedp = phases(Lp, mist, u0)
                    a_s, b_s, a_t, b_t = alp[sel, :, i_], alp[sel, :, j_], tap[sel, :, i_], tap[sel, :, j_]
                    Ss = abs(a_s) ** 2 + abs(b_s) ** 2; St = abs(a_t) ** 2 + abs(b_t) ** 2
                    stc.append((Ss, 2 * (a_s * b_s.conj()).real / Ss, St, 2 * (a_t * b_t.conj()).real / St, actp[sel], usedp))
                for n_, b in enumerate(sel):
                    Lz = Lst[n_]; s0 = [stc[2][k_][n_] for k_ in range(4)]
                    if np.all(abs(s0[3] - s0[1]) < 1e-14) and np.all(abs(s0[2] - s0[0]) < 1e-14): continue
                    stq = [[stc[q_][k_][n_] for k_ in range(4)] for q_ in range(5)]
                    gt_ = [signals(Lz + DEL[q_], *stq[q_]) for q_ in (1, 3)]; gf_ = [signals(Lz + DEL[q_], *s0) for q_ in (1, 3)]
                    mq = int(round(Lz * kr / np.pi)); uq = ka * Lz; nu = (-1) ** mq; hq = lambda x: 1 / (1 - x / np.cosh(uq))
                    dls = (lnV_(Lz + hJ, stq[3][0], stq[3][1]) - lnV_(Lz - hJ, stq[1][0], stq[1][1])) / (2 * hJ)
                    dlt = (lnV_(Lz + hJ, stq[3][2], stq[3][3]) - lnV_(Lz - hJ, stq[1][2], stq[1][3])) / (2 * hJ)
                    res.append(dict(gate=any(not np.array_equal(stc[q_][4][n_], stc[2][4][n_]) for q_ in range(5)), used=len({stc[q_][5] for q_ in range(5)}) > 1,
                                    ktot=-(gt_[1] - gt_[0]) / (2 * hJ), kfro=-(gf_[1] - gf_[0]) / (2 * hJ), kcl=K2 * np.mean(hq(nu * s0[3]) - hq(nu * s0[1])),
                                    dls=dls, dlt=dlt, dfro=(lnV_(Lz + hJ, s0[0], s0[1]) - lnV_(Lz - hJ, s0[0], s0[1])) / (2 * hJ),
                                    dS=(stq[3][0] - stq[1][0]) / (2 * hJ) / s0[0], dc=(stq[3][1] - stq[1][1]) / (2 * hJ), live=-np.mean(dlt - dls)))
    print(f" reproduccion de los estados guardados (trayectoria F, 5 semillas, pasos 99 y 199) con el sorteo regenerado: L0 identicas {all(v for k_, v in rep if k_ == 'L0')}; "
          f"max|dif| de base, libre y ensenado = {max(v for k_, v in rep if k_ == 'dif'):.1e}; compuerta identica en {sum(v for k_, v in rep if k_ == 'act')}/10; "
          f"pasos de integracion de la base: {sorted({v for k_, v in rep if k_ == 'used'})} (778 = sin parada temprana)")
    ok = [x for x in res if not x['gate'] and not x['used']]
    kt, kf_, kc = np.array([x['ktot'] for x in ok]), np.array([x['kfro'] for x in ok]), np.array([x['kcl'] for x in ok]); rel = abs(kt - kf_) / abs(kf_)
    print(f" {len(res)} cuerdas llevadas exactamente a k_r L = m pi (hasta {NJ} por red, mismo sorteo del paso), plantilla de 5 longitudes con paso {hJ}: "
          f"cambia la compuerta en {sum(x['gate'] for x in res)}, cambia la parada de la base en {sum(x['used'] for x in res)}")
    print(f"   kappa con la respuesta de la red frente a kappa congelado, F / V / L: diferencia relativa maxima {', '.join(f'{v:.1e}' for v in rel.max(0))}; mediana {', '.join(f'{v:.0e}' for v in np.median(rel, 0))}")
    print(f"   kappa congelado de F frente a la formula cerrada |k|^2 <h(x_t) - h(x_s)>: diferencia relativa maxima {np.max(abs(kf_[:, 0] - kc) / abs(kc)):.1e}")
    q_ = lambda nm: np.abs(np.concatenate([x[nm] for x in ok]))
    print(f"   la energia NO es estacionaria: |d ln V/dL| total en L*, libre: mediana {np.median(q_('dls')):.3f}, p90 {np.quantile(q_('dls'), .9):.3f}; ensenado: mediana {np.median(q_('dlt')):.3f}, "
          f"p90 {np.quantile(q_('dlt'), .9):.3f} (por unidad de longitud); con extremos congelados: max {q_('dfro').max():.1e}")
    print(f"   respuesta de los extremos: |dS/dL|/S mediana {np.median(q_('dS')):.4f}, p90 {np.quantile(q_('dS'), .9):.4f}; |dc/dL| mediana {np.median(q_('dc')):.4f}, p90 {np.quantile(q_('dc'), .9):.4f}")
    lv = np.array([abs(x['live']) / abs(x['kfro'][0]) for x in ok]) / LAM
    print(f"   indicativo: una regla con derivadas totales (medida con extremos vivos) no tendria el armonico como cero; desplazamiento equivalente |g_vivo(L*)| / kappa_F: "
          f"mediana {np.median(lv):.3f} lambda, p90 {np.quantile(lv, .9):.2f} lambda")

if len(sys.argv) > 2:
    print("\n== K. [v2] Saltos de frecuencia de G1 en el continuo (lectura del JSON; recuentos rehechos desde las notas por red) ==")
    d1 = json.load(open(sys.argv[2], encoding='utf-8')); pr = d1['protocol']
    print(f" protocolo: B = {pr['batch']}, {pr['steps_jump']} pasos antes y {pr['steps_jump']} despues, semillas {pr['jump_seed_pre']} y {pr['jump_seed_post']} (una sola tanda)")
    for e in d1['models']:
        row = []
        for part in ('part_c_upward_jump', 'part_b_downward_jump'):
            for g in ('group_A', 'group_C2', 'group_B1'):
                sc = e[part][g]['scores']; n_ok = sum(v >= 1 - 1e-12 for v in sc)
                assert n_ok == e[part][g]['perfect']; row.append(f"{n_ok}/{len(sc)}")
            row.append(f"{100 * e[part]['group_A']['frac_within_0_01_lam']:.0f}%")
        print(f"  {e['model']:24s} subida 3,0->3,75: A {row[0]}, C2 {row[1]}, B1 {row[2]}, A a <0,01 lambda {row[3]} | bajada 3,0->2,25: A {row[4]}, C2 {row[5]}, B1 {row[6]}, A a <0,01 lambda {row[7]}")
