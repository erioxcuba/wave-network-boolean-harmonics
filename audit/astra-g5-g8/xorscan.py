"""Re-evaluate with the same integrator, recording hidden states and their contribution to the output field."""
from waves import *
def full(x):
 s,b=wave(x);n=len(x)
 ini=np.tile(start(),(n//24,1,1))
 diag=np.column_stack((s[:,:64].reshape(n,4,16).sum(1),s[:,48:].sum(-1)))
 drive=np.empty((n,4,17),complex)
 drive[:,:,:16]=ex@b[:,:48].reshape(n,3,16)
 drive[:,:,16]=b[:,64,None]
 o=np.zeros((n,64,17),complex)
 lib=ct.CDLL(str(ROOT/'forward.so'));fn=lib.record
 fn.restype=None;fn.argtypes=[ct.c_int]*3+[np.ctypeslib.ndpointer(dtype=np.complex128,flags='C_CONTIGUOUS')]*5
 fn(n,64,round(240/.18),*[np.ascontiguousarray(a) for a in (ini,diag,drive,b[:,48:64])],o)
 z=o[:,:,-1]*np.tile(ans,16)
 hidden=o[:,:,:16]
 u=hidden.reshape(n,16,4,16).mean(1)
 xorfield=(u*b[:,None,48:64]*ans[None,:,None]).mean(1)
 return z,u,xorfield
def analyse(x):
 n=len(x)
 nu=((-1)**basin(x[:,:64])).reshape(-1,4,16)
 parity=nu.prod(1)
 z,u,f=full(x)
 y=np.tile(ans,16)
 out=(z.real>abs(z.imag)).all(1)
 field=np.sign(np.einsum('bik,ei->bek',nu[:,:3],ex))
 maj=field*nu[:,None,3]
 assert np.array_equal((maj*ans[None,:,None]).mean(1),parity/2)
 agree=((u.real*field)>0).mean((1,2))
 coeff=(z.real.reshape(n,16,4)).mean((1,2))
 residual=(abs(z.imag)).mean(1)
 frac=((f.real*parity)>0).mean(1)
 # triangle feasibility of majority rule in forced input drive at harmonic length
 wg=1/np.sinh(kap*basin(x[:,:48]).reshape(n,3,16)*half)
 triangle=(2*wg.max(1)<wg.sum(1)).mean(1)
 ret={'perfect':out,'parity':parity,'nplus':(parity>0).sum(1),'field':f,'pred_sign':frac,'majority':agree,'proj_real':coeff,'quad':residual,'tri':triangle,'response':z}
 return ret
def byrule(data):
 for i,r in enumerate(rules[::5]):
  v={k:d[i*120:(i+1)*120] for k,d in data.items()}
  print(r,'total+, all+,perfect_all+, signQ, majority, real,quad,triangle,field real,sd, signQ- given negative parity')
  e=v['field'].real[v['parity']<0]
  print((v["parity"]>0).sum(),(v['nplus']==16).sum(),(v['perfect']&(v['nplus']==16)).sum(),*[round(v[k].mean(),4) for k in ['pred_sign','majority','proj_real','quad','tri']], v['field'].sum(1).real.mean().round(3),v['field'].sum(1).real.std().round(3),(e<0).mean().round(3))
if __name__=='__main__':
 rules,a=arrays()
 for tag,x in [('final',a['L_final']),('project',snap(a['L_final'])),('initial_project',snap(a['L0']))]:
  v=analyse(x);assert np.array_equal(v['response'],np.load('rescore.npz')[tag])
  np.savez_compressed('parity_'+tag+'.npz',**v)
  print(tag);byrule(v)
