"""C1 audit (Claude): independent checks of the continuum string model. numpy/scipy only.
Reads isonet/ (discrete model) but modifies nothing."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))  # repo root
import numpy as np
from scipy.optimize import brentq
from scipy.stats import binomtest
from isonet.params import Params
from isonet.theory import response, elastic_energy_terms
p = Params(); w = p.omega; T = p.tension; rho = p.density; a_air = p.air; eta = p.inner; A = p.amplitude
Tc = T + 1j*w*rho*eta
k = np.sqrt((w**2 - 1j*w*a_air)*rho/Tc)
if k.imag > 0: k = -k            # e^{+iwt}: decaying wave e^{-ikx} needs Im k<0
kr, ki = k.real, -k.imag
lam = 2*np.pi/w*np.sqrt(T/rho); lam_eff = 2*np.pi/kr
print(f"k = {k:.6f}  lam(lossless)={lam:.4f}  lam_eff=2pi/Re k={lam_eff:.4f}")

# ---------- A. closed forms ----------
def PR_closed(L):
    L = np.asarray(L, float); s = np.sin(k*L); sb = np.conj(s)
    pref = 0.25*T*A**2*abs(k)**2/abs(s)**2
    Pi = 0.5*(np.sinh(2*ki*L)/(2*ki) + np.sin(2*kr*L)/(2*kr))
    Ri = -0.5*((s - sb)/(k - np.conj(k)) + (s + sb)/(k + np.conj(k)))
    return pref*Pi, pref*Ri
def PR_quad(L, nq=300):
    xg, wg = np.polynomial.legendre.leggauss(nq); out = []
    for l in np.atleast_1d(L):
        x = (xg+1)*l/2; ww = wg*l/2; s = np.sin(k*l)
        da = -k*np.cos(k*(l-x))/s; db = k*np.cos(k*x)/s; K = 0.25*T*A**2
        out.append((K*np.sum(ww*abs(da)**2), K*np.sum(ww*da*np.conj(db))))
    return np.array(out).T
Ls = np.random.default_rng(0).uniform(14, 178, 400)
Pc, Rc = PR_closed(Ls); Pq, Rq = PR_quad(Ls)
print("A. closed-form vs quadrature: max|dP|/P=%.2e  max|dR|/P=%.2e  max|ImRq|/P=%.2e  max|R|/P=%.4f"
      % (np.max(abs(Pc-Pq)/Pq), np.max(abs(Rc-Rq.real)/Pq), np.max(abs(Rq.imag)/Pq), np.max(abs(Rc)/Pc)))

# ---------- B. damping signs: power balance and Im Z <= 0 ----------
def Zc(L):
    s_ = np.sin(k*L); return -Tc*k*np.cos(k*L)/s_, Tc*k/s_
xg, wg = np.polynomial.legendre.leggauss(300); worst = 0; negdef = True
for l in Ls[:50]:
    ya, yb = np.exp(1j*0.3)*0.7, np.exp(-1j*1.1)*1.3
    s_, x_ = Zc(l); Fa = s_*ya + x_*yb; Fb = s_*yb + x_*ya
    Pin = -(w/2)*np.imag(Fa*np.conj(ya) + Fb*np.conj(yb))*A**2    # power delivered to string
    x = (xg+1)*l/2; ww = wg*l/2; sk = np.sin(k*l)
    y = (ya*np.sin(k*(l-x)) + yb*np.sin(k*x))/sk; dy = k*(-ya*np.cos(k*(l-x)) + yb*np.cos(k*x))/sk
    Pdis = 0.5*A**2*(w**2*rho*a_air*np.sum(ww*abs(y)**2) + w**2*rho*eta*np.sum(ww*abs(dy)**2))
    worst = max(worst, abs(Pin-Pdis)/Pdis)
    ev = np.array([(s_+x_).imag, (s_-x_).imag]); negdef &= bool(np.all(ev <= 1e-12))
print("B. power-in vs dissipation (air + Kelvin-Voigt): max rel err %.2e ; Im(Z) neg-semidef on all tested L: %s" % (worst, negdef))

# ---------- C. exact discrete decomposition and N scaling ----------
def disc_parts(L, N):
    q = Params(units=N); n = N; dx = L/n; kap = T/dx + 1j*w*rho*eta/dx
    z = np.arccos(1 - (w**2-1j*w*a_air)*rho*dx/(2*kap) + 0j); z = np.where(z.imag > 0, -z, z)
    return q, kap, z, dx
L = np.linspace(14, 178, 3000)
s_c, x_c = Zc(L)
print("C. scaling with N (medians over L in [14,178]):")
print("   N   |self_d-self_c|/|self|   after removing end term   |cross|rel   energy P rel   (identity residual)")
prev = None
for N in (50, 100, 200, 400, 800):
    q, kap, z, dx = disc_parts(L, N)
    sd, xd = response(q, L)
    ident = np.max(abs(sd - (-(w**2-1j*w*a_air)*rho*dx/2 - kap*np.sin(z)/np.tan(N*z))))   # exact identity
    e1 = np.median(abs(sd-s_c)/abs(s_c))
    s_noend = sd + (w**2-1j*w*a_air)*rho*dx/2
    e2 = np.median(abs(s_noend-s_c)/abs(s_c)); e3 = np.median(abs(xd-x_c)/abs(x_c))
    Pd, Rd = elastic_energy_terms(q, L); Pcont, _ = PR_closed(L); e4 = np.median(abs(Pd-Pcont)/Pcont)
    print(f"  {N:4d}   {e1*100:8.3f}%               {e2*100:8.4f}%            {e3*100:8.4f}%    {e4*100:8.4f}%   {ident:.1e}")

# ---------- D. extrema of r(L) in the damped continuum ----------
def rc(L): P_, R_ = PR_closed(L); return R_/P_
def drc(L, h=1e-5): return (rc(L+h)-rc(L-h))/(2*h)
def d2rc(L, h=1e-3): return (rc(L+h)-2*rc(L)+rc(L-h))/h**2
print("D. continuum with loss: extrema of r(L)")
print("   m   L*/lam_eff-m/2   L*/lam-m/2     r*        r''      r*r''/q^2   (lossless: r*=-(-1)^m, r*r''=-q^2)")
q2 = kr**2
for m in range(1, 11):
    c0 = m*lam_eff/2
    try: Ls_ = brentq(drc, c0-0.12*lam_eff, c0+0.12*lam_eff, xtol=1e-12)
    except Exception as ex: print("  ", m, "no bracket"); continue
    print(f"  {m:2d}   {(Ls_-c0)/lam_eff:+.5f}      {(Ls_-m*lam/2)/lam:+.5f}   {rc(Ls_):+.4f}  {d2rc(Ls_):+9.5f}   {rc(Ls_)*d2rc(Ls_)/q2:+.4f}")
print("   (r''/q^2 relative to lossless (-1)^m ; stability needs sign(r'')=sign(c_m-c_s))")

# ---------- D2. discrete minima shift of r(L) vs N ----------
def rdisc(Lv, N):
    q = Params(units=N); P_, R_ = elastic_energy_terms(q, Lv); return R_.real/P_
print("D2. position of r-extrema, discrete minus continuum (units lam):")
for m in (2, 3, 4, 5):
    c0 = m*lam_eff/2; Lg = np.linspace(c0-0.1*lam_eff, c0+0.1*lam_eff, 4001)
    out = []
    for N in (50, 100, 200, 400):
        r_ = rdisc(Lg, N); d = np.gradient(r_, Lg); i = np.where(np.diff(np.sign(d)) != 0)[0]
        if len(i) == 0: out.append(np.nan); continue
        i = i[np.argmin(abs(Lg[i]-c0))]; Lz = Lg[i] - d[i]*(Lg[i+1]-Lg[i])/(d[i+1]-d[i]); out.append(Lz)
    Lcont = brentq(drc, c0-0.12*lam_eff, c0+0.12*lam_eff, xtol=1e-12)
    print(f"   m={m}: " + "  ".join(f"N={N}:{(x-Lcont)/lam:+.5f}" for N, x in zip((50, 100, 200, 400), out)))

# ---------- E. paired statistics, worst case ----------
print("E. Paired exact McNemar, worst case compatible with 91/120 vs 116/120 (continuum fails only 4):")
for b in range(0, 5):
    c = 25 + b; pv = binomtest(c, b+c, 0.5).pvalue
    print(f"   discordant: disc-only={b}, cont-only={c}  ->  exact two-sided p={pv:.2e}")
print("   sign test over 5 seeds if all favour continuum: two-sided p=%.4f" % (2*0.5**5))

# ---------- F. exact result: r'(L)=0 at kr*L=m*pi ; r*=-(-1)^m/cosh(ki L*), r''=(-1)^m |k|^2/cosh(ki L*) ----------
print("F. analytic vs numeric (max abs error over m=1..10) and global count of r' zeros in [14,178]")
e1 = e2 = e3 = 0
for m in range(1, 11):
    Lm = m*np.pi/kr
    e1 = max(e1, abs(drc(Lm)))
    e2 = max(e2, abs(rc(Lm) + (-1)**m/np.cosh(ki*Lm)))
    e3 = max(e3, abs(d2rc(Lm) - (-1)**m*abs(k)**2/np.cosh(ki*Lm)))
print(f"   |r'(m pi/kr)|<={e1:.1e}  |r*-formula|<={e2:.1e}  |r''-formula|<={e3:.1e}")
Lg = np.linspace(14, 178, 200001); d = np.array([drc(x) for x in Lg[::50]]); Lz = Lg[::50]
zer = Lz[np.where(np.diff(np.sign(d)) != 0)[0]]
print("   zeros of r' in [14,178] at L/(lam_eff/2) =", np.round(zer/(lam_eff/2), 4))
from scipy.stats import beta
def cp(x, n): return beta.ppf(.025, x, n-x+1), beta.ppf(.975, x+1, n-x)
print("   Clopper-Pearson 95%%: 116/120 -> [%.3f, %.3f]; 91/120 -> [%.3f, %.3f]" % (*cp(116, 120), *cp(91, 120)))
