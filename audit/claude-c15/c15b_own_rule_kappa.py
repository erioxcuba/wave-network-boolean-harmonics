"""C15, version 2.1 (erratum): restoring coefficient of every G7 rule in the states that the rule itself visited.

Post hoc and cross-sectional. No training: no string length is ever updated. Reads the stored G7 snapshots and the
published G7 summary (branch experiment/g7-confirmation, commit 4c43f6d). Imports no project code.

kappa is defined by g ~ -kappa (L - L*) at k_r L* = m pi. With the step 1.5 tanh(10 g), the linear multiplier of the
map is mu = 1 - 15 kappa. Rule signals as in g6_reference.compute_g6_components and g7_run.py, with <.> the mean over
the 4 XOR examples, d = c_t - c_s, D = 1 + r c_s and Dt = 1 + r c_t:
    L: g = -r' <d>        P: g = -r' <d/D^2>        R: g = -r' <-r d^2/(D^2 Dt)>
    F: g = -r' <d/(D Dt)> = P + R (the ln V contrast)        S: g = -r' <S_t c_t/Dt - S_s c_s/D>
    V (continuum controls; not run in G7): g = -<dV_t/dL - dV_s/dL>,
       kappa_V = (P''/P) <V_t - V_s> + P r'' <S_t c_t - S_s c_s>.
None of the five G7 rules contains the energy term (P''/P) <V_t - V_s>.

Usage: python -I -X utf8 c15b_own_rule_kappa.py <G7 runs dir> <G7_results.json>
  G7 runs dir: experiments/g7_confirmation/runs; G7_results.json: experiments/g7_confirmation/G7_results.json.
"""
import sys, os, json, numpy as np

w, T, rho, air, eta_in, amp = 3.0, 30.65, 0.1, 0.25, 25 / 16, 0.1
Tc = T + 1j * w * rho * eta_in
k = np.sqrt((w ** 2 - 1j * w * air) * rho / Tc)
kr, ka = abs(k.real), abs(k.imag); K2 = kr ** 2 + ka ** 2; LAM = 2 * np.pi / kr
C0 = 0.25 * T * amp ** 2 * K2
def NP(L): return 0.5 * (np.sinh(2 * ka * L) / (2 * ka) + np.sin(2 * kr * L) / (2 * kr))
def NR(L): return 0.5 * (np.cos(kr * L) * np.sinh(ka * L) / ka + np.sin(kr * L) * np.cosh(ka * L) / kr)
def Dd(L): return np.sin(kr * L) ** 2 + np.sinh(ka * L) ** 2
def P(L): return C0 * NP(L) / Dd(L)
def R(L): return -C0 * NR(L) / Dd(L)
def r(L): return R(L) / P(L)
def rp(L, h=1e-6): return (r(L + h) - r(L - h)) / (2 * h)

LINKS = np.array([(i, 3 + q) for i in range(3) for q in range(16)] + [(3 + q, 19) for q in range(16)] + [(2, 19)])
SEEDS = (60413, 60427, 60443, 60457, 60493)
RULES = ('F', 'S', 'R', 'L', 'P')
FORMS = ('L', 'P', 'R', 'F', 'S', 'V')
RUNS, RESULTS = sys.argv[1], sys.argv[2]
SUMMARY = json.load(open(RESULTS, encoding='utf8'))['summary']
print(f"k = {kr:.6f} - {ka:.6f} i ; lambda_d = 2pi/k_r = {LAM:.5f} ; |k|^2 = {K2:.6f}")

print("\n== A. Constantes en el armonico k_r L* = m pi: formas cerradas frente a diferencias finitas ==")
CONST = {}
for m in range(1, 12):
    Lq = m * np.pi / kr; u = ka * Lq; ch = np.cosh(u); nu = (-1) ** m; h = 1e-3
    rs = r(Lq); r2 = (r(Lq + h) - 2 * rs + r(Lq - h)) / h ** 2
    Pq = P(Lq); P2 = (P(Lq + h) - 2 * Pq + P(Lq - h)) / h ** 2
    assert abs(rs + nu / ch) < 1e-12 and abs(r2 - nu * K2 / ch) < 1e-5 * abs(r2)
    assert abs(P2 / Pq + 2 * K2 / np.sinh(u) ** 2) < 1e-5 * abs(P2 / Pq)
    CONST[m] = (Lq, rs, nu * K2 / ch, Pq, -2 * K2 / np.sinh(u) ** 2)
print(" r* = -(-1)^m/cosh u ; r'' = (-1)^m |k|^2/cosh u ; P''/P = -2|k|^2/sinh^2 u (m = 1..11, comprobado)")
print(" de ahi, kappa_R = (|k|^2/cosh^2 u) <d^2/(D^2 Dt)> >= 0 en todo estado, porque D, Dt > 0 (|r| < 1)")

def kappas(m, Ss, cs, St, ct):
    """kappa of the six rule forms at k_r L* = m pi for one string (arrays over the 4 examples)."""
    Lq, rs, r2, Pq, p2 = CONST[m]
    d = ct - cs; D = 1 + rs * cs; Dt = 1 + rs * ct
    return np.array([r2 * np.mean(d), r2 * np.mean(d / D ** 2), r2 * np.mean(-rs * d ** 2 / (D ** 2 * Dt)),
                     r2 * np.mean(d / (D * Dt)), r2 * np.mean(St * ct / Dt - Ss * cs / D),
                     p2 * np.mean(Pq * (St * (1 + rs * ct) - Ss * (1 + rs * cs))) + Pq * r2 * np.mean(St * ct - Ss * cs)])

def signal(rule, L, Ss, cs, St, ct):
    """G7 signal of the rule at the actual length L, with the analytic r(L) (the training code used lookup tables)."""
    rr = r(L); d = ct - cs; D = 1 + rr * cs; Dt = 1 + rr * ct
    A = {'L': d, 'P': d / D ** 2, 'R': -rr * d ** 2 / (D ** 2 * Dt), 'F': d / (D * Dt), 'S': St * ct / Dt - Ss * cs / D}[rule]
    return -rp(L) * np.mean(A)

def strings(rule, its, thr, need_active):
    """Strings within thr (in lambda_d) of k_r L = m pi in the stored pre-update snapshots of one G7 trajectory."""
    for s in SEEDS:
        z = np.load(os.path.join(RUNS, f'{s}_{rule}.npz'), allow_pickle=False)
        for it in its:
            Lc = z[f'pre_update_{it}_L']; al = z[f'pre_update_{it}_alone']; ta = z[f'pre_update_{it}_taught']
            act = z[f'pre_update_{it}_active']; gst = z[f'pre_update_{it}_g']
            mh = np.rint(Lc * kr / np.pi); near = abs(Lc * kr / np.pi - mh) * 0.5 < thr
            for b, q in zip(*np.where(near)):
                if need_active and not act[b].any(): continue
                i, j = LINKS[q]; As, Bs, At, Bt = al[b, :, i], al[b, :, j], ta[b, :, i], ta[b, :, j]
                Ss = abs(As) ** 2 + abs(Bs) ** 2; St = abs(At) ** 2 + abs(Bt) ** 2
                cs = 2 * (As * Bs.conj()).real / (Ss + 1e-30); ct = 2 * (At * Bt.conj()).real / (St + 1e-30)
                yield int(mh[b, q]), Lc[b, q], gst[b, q], Ss, cs, St, ct

print("\n== B. Validacion: senal guardada de cada regla frente a la formula, por distancia al armonico ==")
print(" (pasos 99, 199 y 499; cuerdas a < 0,01 lambda_d con senal no nula. Muy cerca del armonico domina el desfase del")
print("  cero de las tablas de G7, <= 1,5e-6 lambda: la comparacion solo tiene sentido a partir de 1e-5 lambda)")
for rule in RULES:
    rows = np.array([(abs(L - CONST[m][0]) / LAM, g, signal(rule, L, Ss, cs, St, ct))
                     for m, L, g, Ss, cs, St, ct in strings(rule, (99, 199, 499), 0.01, False) if g != 0])
    out = []
    for lo, hi in ((0, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2)):
        sel = (rows[:, 0] >= lo) & (rows[:, 0] < hi); g, gm = rows[sel, 1], rows[sel, 2]
        out.append(f"[{lo:.0e}, {hi:.0e}) n={sel.sum()}: signo {100 * np.mean(np.sign(g) == np.sign(gm)):.1f}%, "
                   f"error rel. mediano {np.median(abs(g - gm) / abs(g)):.1e}")
    print(f" {rule}: " + " | ".join(out))

for label, its, thr, only_signal in (("seleccion de CG: paso 499, |L - L*| < 0,01 lambda_d, todas las cuerdas cercanas de redes con algun ejemplo activo", (499,), 0.01, False),
                                     ("seleccion de C15: pasos 99 y 199, |L - L*| < 0,005 lambda_d, cuerdas con senal", (99, 199), 0.005, True)):
    print(f"\n== C. Coeficiente de cada regla en sus propios estados ({label}) ==")
    print(" trayectoria | N | 15 kappa propio medio | % kappa > 0 | % 0 < 15 kappa < 2 | media de ln|1 - 15 kappa| || G7 (G7_results.json): XOR | % a < 0,01 lambda | distancia media / lambda")
    allK = {}
    for rule in RULES:
        K = np.array([kappas(m, Ss, cs, St, ct) for m, L, g, Ss, cs, St, ct in strings(rule, its, thr, True)
                      if not (only_signal and np.all(abs(ct - cs) < 1e-14) and np.all(abs(St - Ss) < 1e-14))])
        allK[rule] = K; own = 15 * K[:, FORMS.index(rule)]; sm = SUMMARY[rule]
        print(f"  {rule} | {len(K)} | {own.mean():+.4f} | {100 * np.mean(own > 0):.1f} | {100 * np.mean((own > 0) & (own < 2)):.1f} | "
              f"{np.mean(np.log(abs(1 - own) + 1e-300)):+.4f} || {sm['perfect']}/{sm['n']} | {100 * sm['within_001']:.2f} | {sm['damped_d']:.4f}")
    print(" todas las formas de regla en los estados de cada trayectoria: 15 kappa medio (% kappa > 0)")
    print("  estados de \\ forma: " + " | ".join(FORMS))
    for rule, K in allK.items():
        print(f"  {rule}: " + " | ".join(f"{15 * K[:, n].mean():+.4f} ({100 * np.mean(K[:, n] > 0):.1f})" for n in range(len(FORMS))))
    for K in allK.values():
        assert np.allclose(K[:, 1] + K[:, 2], K[:, 3], rtol=1e-9, atol=1e-15) and np.all(K[:, 2] >= -1e-15)
    print("  identidades en cada cuerda: kappa_P + kappa_R = kappa_F y kappa_R >= 0 (comprobadas)")

print("\nLimites: analisis posterior a ver los datos y transversal (cada cuerda en uno o dos instantes). En P solo se miden las")
print("cuerdas que ya estan en un armonico, una muestra sesgada. No hay estados guardados de la regla V: su coeficiente solo")
print("se calcula en estados de otras reglas. El reparto P + R de F depende de la referencia (aqui, el estado libre).")
