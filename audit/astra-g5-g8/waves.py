"""Independent reconstruction. Lengths and checkpoints from G7/G8. No project imports."""
from pathlib import Path
import os
os.environ.setdefault('OMP_NUM_THREADS','5')
import numpy as np, ctypes as ct
ROOT=Path(__file__).resolve().parent
G7=Path(os.getenv('G7',ROOT.parent/'g7_confirmation'))
G8=Path(os.getenv('G8',ROOT.parent/'g8_direction_size'))
T=30.65; rho=.1; w=3.; h=.02
C=T+1j*w*rho*25/16
q=np.sqrt(rho*(w*w-1j*w*.25)/C); k=q.real; kap=-q.imag; l0=2*np.pi*np.sqrt(T/rho)/w
half=np.pi/k
X=np.linspace(12.,180.,6000)
# Analytic energy integrals from products of cosines. Derivative tables per original protocol.
def pr(x):
 a=k*x; b=kap*x
 I=np.sinh(2*b)/(4*kap)+np.sin(2*a)/(4*k)
 J=.5*(np.cos(a)*np.sinh(b)/kap+np.cosh(b)*np.sin(a)/k)
 const=.25*T*.1**2*abs(q/np.sin(q*x))**2
 return const*I,-const*J
P,R=pr(X); dp,dr=np.gradient(P,X),np.gradient(R,X)
co=(-1j/w)*h*C*q
ss=-co/np.tan(q*X); xx=co/np.sin(q*X)
def wave(x):return np.interp(x,X,ss),np.interp(x,X,xx)
def geom(x):
 p,t,a,b=[np.interp(x,X,y) for y in (P,R,dp,dr)]
 return p,t,a,b,t/p,(b-a*t/p)/p
ids=np.flatnonzero(np.diff(np.sign(R)))
cuts=X[ids]-R[ids]/np.diff(R)[ids]*np.diff(X)[ids]
cuts=cuts[(cuts>14)&(cuts<178)]
def basin(x):return np.searchsorted(cuts,x)+1
def snap(x):return np.minimum(178,half*basin(x))
def cases():
 for base,what in [(G8,['LL','LF','FL','FF']),(G7,['L','F','S','P','R'])]:
  for rule in what:
   for path in sorted((base/'runs').glob('*_'+rule+'.npz')):
    yield int(path.name.split('_')[0]),rule,path
def arrays():
 z=list(cases());keys=['L0','L_final','hits','angles','crossings']
 a={key:[] for key in keys}
 for _,_,path in z:
  with np.load(path) as dat:
   for key in keys:a[key].append(dat[key])
 return [r for s,r,p in z], {key:np.vstack(x) for key,x in a.items()}
def start():
 rng=np.random.default_rng(99)
 return 0.9*np.exp(2j*np.pi*rng.random((16,24,4,17))).transpose(1,0,2,3).reshape(24,64,17)
ex=np.array([[1,1,1],[1,-1,1],[-1,1,1],[-1,-1,1]],float)
ans=np.array([-1,1,1,-1])
def evaluate(x, override=None):
 s,b=wave(x) if override is None else override
 n=len(x)
 ini=np.tile(start(),(n//24,1,1))
 diag=np.column_stack((s[:,:64].reshape(n,4,16).sum(1),s[:,48:].sum(-1)))
 drive=np.empty((n,4,17),complex)
 drive[:,:,:16]=ex@b[:,:48].reshape(n,3,16)
 drive[:,:,16]=b[:,64,None]
 o=np.zeros((n,64),complex)
 lib=ct.CDLL(str(ROOT/'forward.so')); fn=lib.settle
 fn.restype=None; fn.argtypes=[ct.c_int]*3+[np.ctypeslib.ndpointer(dtype=np.complex128,flags='C_CONTIGUOUS')]*5
 fn(n,64,round(240/.18),*[np.ascontiguousarray(a) for a in (ini,diag,drive,b[:,48:64])],o)
 assert np.isfinite(o).all()
 return o*np.tile(ans,16)
