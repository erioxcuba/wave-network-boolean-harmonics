"""A disjoint phase-start stream. Same saved networks, integration and scoring.
Fresh starts vary by network, paired across rules for each experiment."""
from waves import *
def rescore(x, ini):
 s,b=wave(x)
 n=len(x)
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
if __name__=='__main__':
 rules,a=arrays()
 rng=np.random.default_rng(20261224)
 init=0.9*np.exp(2j*np.pi*rng.random((2,120,64,17)))
 ini=np.vstack([init[0]]*4+[init[1]]*5)
 os={}
 for name,l in [('final',a['L_final']),('project',snap(a['L_final']))]:
  o=rescore(l,ini)
  for r,z in zip(rules[::5],np.split(o,9)):
   print(name,r,(z.real>abs(z.imag)).all(1).sum(),(z.real>0).all(1).sum(),(z.real<=0).sum(),np.rad2deg(np.median(abs(np.angle(z)).max(1))))
  os[name]=o
 np.savez_compressed('fresh.npz',**os)
