"""C10 - independent mathematical check of Astra's G5-G8 identities. No project imports, no training.
Usage: python -X utf8 c10_math_check.py
Everything is recomputed from the string equations with my own formulas (mpmath, 50 digits) and numpy."""
import mpmath as mp, numpy as np
mp.mp.dps = 50
T, rho, w, eta, gam, h, A0 = mp.mpf('30.65'), mp.mpf('0.1'), mp.mpf(3), mp.mpf(25)/16, mp.mpf('0.25'), mp.mpf('0.02'), mp.mpf('0.1')
C = T + 1j*w*rho*eta                       # complex tension (viscous part)
q = mp.sqrt(rho*(w**2 - 1j*w*gam)/C)       # wavenumber, choose q = k - i kappa with k,kappa > 0
if mp.im(q) > 0: q = -q
k, kap = mp.re(q), -mp.im(q)
lam0 = 2*mp.pi/w*mp.sqrt(T/rho)            # nominal (lossless) wavelength used for distances
print(f"q = {mp.nstr(q,12)}  k = {mp.nstr(k,12)}  kappa = {mp.nstr(kap,12)}  pi/k = {mp.nstr(mp.pi/k,12)}  lambda0 = {mp.nstr(lam0,12)}")

# ---------- 1. V from first principles: time-averaged elastic energy (T/4) int |Y'|^2, endpoints a,b fixed ----------
def V_quad(L, a, b):
    Yp = lambda x: q*(b*mp.cos(q*x) - a*mp.cos(q*(L - x)))/mp.sin(q*L)
    return T/4*A0**2*mp.quad(lambda x: abs(Yp(x))**2, [0, L])
def PR(L):  # my closed forms (derived independently; same structure as the report)
    H = mp.sin(k*L)**2 + mp.sinh(kap*L)**2
    I = mp.sinh(2*kap*L)/(4*kap) + mp.sin(2*k*L)/(4*k)
    J = (mp.cos(k*L)*mp.sinh(kap*L)/kap + mp.cosh(kap*L)*mp.sin(k*L)/k)/2
    K = T*A0**2*abs(q)**2/4
    return K*I/H, -K*J/H
rng = np.random.default_rng(1)
err = 0
for L in [mp.mpf(x) for x in (17.3, 36.6, 40.0, 55.0, 61.2, 90.0)]:
    for _ in range(3):
        a = mp.mpc(*rng.normal(size=2)); b = mp.mpc(*rng.normal(size=2))
        S = abs(a)**2 + abs(b)**2; c = 2*mp.re(a*mp.conj(b))/S
        P, R = PR(L); err = max(err, abs(V_quad(L, a, b) - S*(P + R*c))/abs(S*P))
print(f"\n[1] V = S[P + R c] against direct quadrature of (T/4)|Y'|^2 (18 random cases): max relative error {mp.nstr(err,3)}")
print("    -> the energy is linear in S and S*c: no other endpoint statistic enters (exact, frozen endpoints).")

# ---------- 2. Stationary points, r_m, r''_m, phase slope of the cross coefficient ----------
r = lambda L: PR(L)[1]/PR(L)[0]
Bx = lambda L: -1j*h*C*q/(w*mp.sin(q*L))                    # cross coefficient (link transfer)
print("\n[2] at L_m = m pi/k (u = kappa L_m, nu = (-1)^m):")
print("  m   max|P'|,|R'|,|r'|      r_m + nu sech u    r''_m - nu|q|^2 sech u   phi'(L_m) + k coth u   1/(1-r_m^2)  coth^2 u  (phi'/k)^2")
for m in range(1, 7):
    L = m*mp.pi/k; u = kap*L; nu = (-1)**m
    d1 = max(abs(mp.diff(lambda x: PR(x)[0], L)), abs(mp.diff(lambda x: PR(x)[1], L)), abs(mp.diff(r, L)))
    e1 = r(L) + nu*mp.sech(u); e2 = mp.diff(r, L, 2) - nu*abs(q)**2*mp.sech(u)
    phip = mp.im(mp.diff(Bx, L)/Bx(L)); e3 = phip + k*mp.coth(u)
    print(f"  {m}   {mp.nstr(d1,2):>10s}   {mp.nstr(e1,2):>14s}   {mp.nstr(e2,2):>18s}   {mp.nstr(e3,2):>18s}   {float(1/(1-r(L)**2)):10.4f} {float(mp.coth(u)**2):9.4f} {float((phip/k)**2):9.4f}")

# ---------- 3. What the identity is: both sides are functions of u only ----------
print("\n[3] reformulation at L_m: P_m = (K/2kappa)coth u, |R_m| = (K/2kappa)csch u, hence P_m^2 - R_m^2 = (K/2kappa)^2 for every m")
Kc = T*A0**2*abs(q)**2/4
for m in range(1, 6):
    L = m*mp.pi/k; u = kap*L; P, R = PR(L)
    print(f"  m={m}: 2kappa P_m/K - coth u = {mp.nstr(2*kap*P/Kc - mp.coth(u),3)};  (P^2-R^2)/(K/2kappa)^2 - 1 = {mp.nstr((P**2-R**2)/(Kc/(2*kap))**2 - 1,3)}")
print("  => 1/(1-r_m^2) = P_m^2/(P_m^2-R_m^2) = (2 kappa P_m/K)^2 = coth^2 u = (phi'_m/k)^2:  the identity is 1 - sech^2 = tanh^2 applied to two")
print("     resonance-sharpness quantities of the same string (mean energy coefficient and phase slope), both set by u_m = m pi kappa/k only.")

# ---------- 4. Off the harmonic the two sides separate ----------
print("\n[4] the identity holds only at L_m (where r' = 0 and both updates vanish). Across basin m=2 (zeros of r at 28.68 / 46.58):")
print("   eps/lambda0   1/(1-r^2)   (phi'/k)^2   ratio")
for f in (-0.24, -0.15, -0.10, -0.05, -0.02, -0.01, 0, 0.01, 0.02, 0.05, 0.10, 0.15, 0.24):
    L = 2*mp.pi/k + f*lam0
    E = 1/(1 - r(L)**2); Ph = (mp.im(mp.diff(Bx, L)/Bx(L))/k)**2
    print(f"   {f:+.2f}        {float(E):8.3f}   {float(Ph):8.3f}   {float(E/Ph):6.3f}")

# ---------- 5. What 1/(1-r^2) is with respect to the per-example weight 1/(Ds Dt) ----------
print("\n[5] per-example weight w = 1/((1+r c_s)(1+r c_t)); at L_m its range and its relation to 1/(1-r^2):")
print("   m   min w (c=-nu)   max w (c=+nu)   max/min      sqrt(max*min)   mean of 1/(1+rc)^2 over uniform c   1/(1-r^2)")
for m in range(1, 6):
    u = kap*m*mp.pi/k; ar = mp.sech(u)
    wmin, wmax = 1/(1+ar)**2, 1/(1-ar)**2
    mean = mp.quad(lambda c: 1/(1 - ar*c)**2, [-1, 1])/2
    print(f"   {m}   {float(wmin):10.4f}   {float(wmax):12.2f}   {float(wmax/wmin):10.1f}   {float(mp.sqrt(wmax*wmin)):10.4f}   {float(mean):12.4f}   {float(1/(1-ar**2)):10.4f}")
print("   => 1/(1-r^2) is the geometric mean of the extreme weights and the uniform-c average of the infinitesimal weight.")
print("      The realised weight is set by where (c_s, c_t) sit: from coth^2(u/2) times smaller to coth^2(u/2) times larger than 1/(1-r^2)")
print("      (max/min = coth^4(u/2); coth^2(u/2) = 42.4 at m=2).")

# ---------- 6. Mode-fraction representation: exact for every L (nu := -sign r) ----------
R6 = np.random.default_rng(2); rr = R6.uniform(-0.99, 0.99, 200000); cs, ct = R6.uniform(-1, 1, (2, 200000))
nu = np.where(rr < 0, 1., -1.); ar = abs(rr)
z = lambda c: (1 - nu*c)/2; f = lambda c: (1 + ar)*z(c)/(1 + rr*c)
A = (ct - cs)/((1 + rr*cs)*(1 + rr*ct))
print(f"\n[6] Delta f = -nu (1-r^2) Delta c /(2 Ds Dt): max error {np.max(abs((f(ct)-f(cs)) + nu*(1-rr**2)*(ct-cs)/(2*(1+rr*cs)*(1+rr*ct)))):.1e} (200 000 random r, c_s, c_t);")
print(f"    A = -2 nu Delta f/(1-r^2): {np.max(abs(A + 2*nu*(f(ct)-f(cs))/(1-rr**2))):.1e};  z and f in [0,1]: {z(cs).min():.3f}..{z(cs).max():.3f}, {f(cs).min():.3f}..{f(cs).max():.3f}")
print("    -> holds at any length, not only near L_m. In terms of the SAME variable z: g_F = 2 nu r' <Delta z /(Ds Dt)> and g_L = 2 nu r' <Delta z>.")
print("       The factor coth^2 u in the report's map comes from rewriting Delta z/(Ds Dt) as Delta f/(1-r^2); it is not an extra gain of F over L.")

# ---------- 7. First-order map slope, checked by finite differences on the exact functions ----------
print("\n[7] linear map eps' = (1 + s) eps with s = d step/d L at L_m (fixed c_s, c_t; no gate change, no clip):")
for m in (2, 3, 4):
    Lm = m*mp.pi/k; u = kap*Lm; nu_ = (-1)**m
    for cs_, ct_ in ((0.70, 0.80), (-0.80, -0.70), (0.10, 0.20)):
        cs_v, ct_v = nu_*cs_, nu_*ct_          # nu*c = +1 is the compatible endpoint mode; every pair raises nu*c by 0.1 (stabilising direction)
        gF = lambda L: -mp.diff(r, L)*(ct_v - cs_v)/((1 + r(L)*cs_v)*(1 + r(L)*ct_v))
        gL = lambda L: -mp.diff(r, L)*(ct_v - cs_v)
        sF = mp.diff(lambda L: 1.5*mp.tanh(10*gF(L)), Lm); sL = mp.diff(lambda L: 1.5*mp.tanh(10*gL(L)), Lm)
        rm = r(Lm); dz = -nu_*(ct_v - cs_v)/2; df = (1 + abs(rm))*((1 - nu_*ct_v)/2/(1 + rm*ct_v) - (1 - nu_*cs_v)/2/(1 + rm*cs_v))
        sF_th = 30*abs(q)**2*mp.sech(u)*mp.coth(u)**2*df; sL_th = 30*abs(q)**2*mp.sech(u)*dz
        print(f"   m={m} nu*c_s={cs_:+.2f} nu*c_t={ct_:+.2f}:  s_F={float(sF):+.4f} (formula {float(sF_th):+.4f})   s_L={float(sL):+.4f} (formula {float(sL_th):+.4f})   s_F/s_L={float(sF/sL):7.2f}   coth^2u={float(mp.coth(u)**2):.2f}")
print("   (contraction needs -2 < s < 0; the ratio s_F/s_L is set by the state, not by coth^2 u)")

# ---------- 8. Tables used by the model vs analytic function ----------
X = np.linspace(12., 180., 6000)
kf, kapf = float(k), float(kap)
def prf(x):
    a, b = kf*x, kapf*x; I = np.sinh(2*b)/(4*kapf) + np.sin(2*a)/(4*kf); J = .5*(np.cos(a)*np.sinh(b)/kapf + np.cosh(b)*np.sin(a)/kf)
    H = np.sin(a)**2 + np.sinh(b)**2; return I/H, -J/H
Pt, Rt = prf(X); dPt, dRt = np.gradient(Pt, X), np.gradient(Rt, X)
rpt = (dRt*Pt - Rt*dPt)/Pt**2
zs = [X[i] - rpt[i]*(X[i+1]-X[i])/(rpt[i+1]-rpt[i]) for i in np.flatnonzero(np.diff(np.sign(rpt)))]
Lm = np.array([m*np.pi/kf for m in range(1, 10)])
zh = np.array([min(zs, key=lambda x: abs(x - L)) for L in Lm])
print(f"\n[8] zeros of the tabulated r' (6000-point grid, np.gradient) vs m pi/k: max |shift| = {np.max(abs(zh-Lm)):.2e} length units = {np.max(abs(zh-Lm))/float(lam0):.1e} lambda0")
print("    (two orders of magnitude below the final mean harmonic distance of FF, 1.5e-3 lambda0: the table shift is irrelevant here)")
