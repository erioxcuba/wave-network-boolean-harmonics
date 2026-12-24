"""C15: independent mathematical audit for the planned paper 1 (V versus ln V, harmonic selection).

Starts from the continuum string equation, not from earlier conclusions; imports no project code.
    (T + i w rho eta_in) y'' + (w^2 rho - i w rho air) y = 0,  y(0)=a, y(L)=b  (time-harmonic, frozen ends)
    V = (T/4) A^2 int_0^L |y'|^2 dx  (time-averaged elastic potential energy, storage tension T)

Usage: python -X utf8 c15_math_check.py [path to G7 runs dir]   (the optional part only reads stored states)
No training. Section H is a 1-D toy map (no network), used only as a counterexample.
"""
import sys, os, numpy as np, mpmath as mp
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
    print("\n== I. Contrafactual en el mismo estado (G7, solo lectura): cuerdas ya en un armonico, ejemplos con maestro ==")
    links_ = np.array([(i, 3 + q) for i in range(3) for q in range(16)] + [(3 + q, 19) for q in range(16)] + [(2, 19)])
    SEEDS = (60413, 60427, 60443, 60457, 60493)
    for rule, its in (('F', (99, 199)), ('S', (99, 199)), ('L', (199, 499))):
        acc = {kx: [] for kx in ('V', 'lnV', 'L', 'relaxV', 'V_sin_dS')}; over = {'V': [], 'lnV': []}; q15 = {'lnV': [], 'L': [], 'V': []}; dSpos = []; dVpos = []; eterm = []; cterm = []
        for s in SEEDS:
            z = np.load(os.path.join(RUNS, f'{s}_{rule}.npz'))
            for it in its:
                Lc = z[f'pre_update_{it}_L']; al = z[f'pre_update_{it}_alone']; ta = z[f'pre_update_{it}_taught']; act = z[f'pre_update_{it}_active']
                mh = np.rint(Lc * kr / np.pi); near = abs(Lc * kr / np.pi - mh) * 0.5 < 0.005
                for bnet in range(Lc.shape[0]):
                    if not act[bnet].any(): continue
                    for q in np.where(near[bnet])[0]:
                        i, j = links_[q]; A_ = al[bnet, :, i]; B_ = al[bnet, :, j]; At = ta[bnet, :, i]; Bt = ta[bnet, :, j]
                        Ss = abs(A_) ** 2 + abs(B_) ** 2; St = abs(At) ** 2 + abs(Bt) ** 2
                        nu = (-1) ** int(mh[bnet, q]); xs = nu * 2 * (A_ * B_.conj()).real / Ss; xt = nu * 2 * (At * Bt.conj()).real / St
                        if np.all(abs(xt - xs) < 1e-14) and np.all(abs(St - Ss) < 1e-14): continue
                        kV, kF, kL, rV, _ = kap_np(int(mh[bnet, q]), Ss[None], xs[None], St[None], xt[None])
                        acc['V'].append(kV[0] > 0); acc['lnV'].append(kF[0] > 0); acc['L'].append(kL[0] > 0); acc['relaxV'].append(np.mean(Ss * (xs - 2 * np.cosh(ka * mh[bnet, q] * np.pi / kr) / (1 + np.cosh(ka * mh[bnet, q] * np.pi / kr) ** 2))) > 0)
                        over['V'].append(15 * kV[0] > 2); over['lnV'].append(15 * kF[0] > 2)
                        mq = int(mh[bnet, q]); uq = ka * mq * np.pi / kr
                        kV0 = P(mq * np.pi / kr) * K2 / np.cosh(uq) * (1 + 2 / np.sinh(uq) ** 2) * np.mean(0.5 * (St + Ss) * (xt - xs))
                        acc['V_sin_dS'].append(kV0 > 0); q15['lnV'].append(15 * kF[0]); q15['L'].append(15 * kL[0]); q15['V'].append(15 * kV[0])
                        actv = abs(xt - xs) + abs(St - Ss) > 1e-14; dSpos.extend((St - Ss)[actv] > 0)
                        Lq = mq * np.pi / kr; rq = r(Lq); Pq = P(Lq); Vt = Pq * St * (1 + rq * nu * xt); Vs = Pq * Ss * (1 + rq * nu * xs)
                        dVpos.extend((Vt - Vs)[actv] > 0)
                        eterm.append(15 * (-2 * K2 / np.sinh(uq) ** 2) * np.mean(Vt - Vs)); cterm.append(15 * Pq * nu * K2 / np.cosh(uq) * np.mean(St * nu * xt - Ss * nu * xs))
        n_ = len(acc['V'])
        print(f" estados de la trayectoria {rule} (pasos {its}), {n_} cuerdas en armonico con senal: restauran V {100 * np.mean(acc['V']):.1f}%, lnV {100 * np.mean(acc['lnV']):.1f}%, L {100 * np.mean(acc['L']):.1f}%, relajacion de V {100 * np.mean(acc['relaxV']):.1f}%; "
              f"sobrepaso (15 kappa > 2): V {100 * np.mean(over['V']):.2f}%, lnV {100 * np.mean(over['lnV']):.2f}%")
        print(f"   V sin el termino de amplitud (solo S_media*dx): restaura {100 * np.mean(acc['V_sin_dS']):.1f}%; ejemplos activos con dS>0: {100 * np.mean(dSpos):.1f}%, con dV>0: {100 * np.mean(dVpos):.1f}%")
        print(f"   15*kappa_V = termino de energia (P''/P)<dV> {np.mean(eterm):+.4f} + termino de correlacion {np.mean(cterm):+.4f} (medias)")
        for kx in ('lnV', 'L', 'V'):
            qv = np.array(q15[kx]); qc = qv - qv.mean()
            print(f"   15*kappa {kx}: media {qv.mean():+.4f}, desv. tip. {qv.std():.4f}; E ln|1-15k| = {np.mean(np.log(abs(1 - qv))):+.4f} (solo la parte de ruido: {np.mean(np.log(abs(1 - qc))):+.4f})")
