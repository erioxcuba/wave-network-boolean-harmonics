import mpmath as mp
mp.mp.dps=60
w=mp.mpf(3);T=mp.mpf('30.65');rho=mp.mpf('.1');C=T+1j*w*rho*mp.mpf(25)/16
q=mp.sqrt(rho*(w*w-1j*w/4)/C);k=q.real;kap=-q.imag
lam=2*mp.pi/w*mp.sqrt(T/rho)
def I(L):return mp.sinh(2*kap*L)/(4*kap)+mp.sin(2*k*L)/(4*k)
def J(L):return (mp.cos(k*L)*mp.sinh(kap*L)/kap+mp.cosh(kap*L)*mp.sin(k*L)/k)/2
def P(L):return I(L)*abs(q/mp.sin(q*L))**2*T/400
def R(L):return -J(L)*abs(q/mp.sin(q*L))**2*T/400
def r(L):return R(L)/P(L)
def M(L):return -1j*mp.mpf('.02')*C*q/(w*mp.sin(q*L))
for m in range(1,10):
 L=mp.pi*m/k;u=kap*L;nu=(-1)**m;a=mp.sech(u)
 s=mp.im(mp.diff(M,L)/M(L))
 for val in [mp.diff(P,L),mp.diff(R,L),mp.diff(r,L),r(L)+nu*a,mp.diff(r,L,2)-nu*abs(q)**2*a,s+k*mp.coth(u),(s/k)**2-1/(1-r(L)**2)]:
  assert abs(val)<mp.mpf('1e-53')
 alpha=[float(mp.arg(M(L+t*lam)/M(L))*180/mp.pi) for t in [.01,.05]]
 W=(s/k)**2
 print(m,'amplification envelope',float(W),'phase shift degrees at +.01,+.05 nominal wavelengths',alpha,'linear/full max relative slope *15',*[float(30*a*abs(q)**2*v) for v in (1,W)])
