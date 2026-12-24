from waves import *
import time
t0=time.time()
rules,a=arrays()
def summary(tag,z):
 hit=np.rad2deg(abs(np.angle(z)))<45
 print(tag,[(r,int(y.all(1).sum()),round(y.mean(),4)) for r,y in zip(rules[::5],np.split(hit,len(hit)//120))],round(time.time()-t0,1),flush=True)
 return hit
x=a['L_final']; y=snap(x)
print('cuts',cuts,'half',half,'max basin',basin(x).max(),'m=10 count', (basin(x)==10).sum(), flush=True)
out={}
for tag,L in [('final',x),('project',y),('initial_project',snap(a['L0']))]:
 z=evaluate(L); hit=summary(tag,z)
 if tag=='final':
  print('different from archive',np.sum(hit!=a['hits']),np.max(abs(np.rad2deg(abs(np.angle(z)))-a['angles'])),flush=True)
 out[tag]=z
np.savez_compressed('rescore.npz',**out)
# Decompose the effect of final offsets, leaving the learned basin index fixed.
x=x[:720];y=y[:720]
out={};s,b=wave(x);S,B=wave(y)
for tag,L,override in [('inputs',np.column_stack((y[:,:48],x[:,48:])),None),('output',np.column_stack((x[:,:48],y[:,48:])),None),('halfdist',(x+y)/2,None),('project_im',x,(s.real+1j*S.imag,b.real+1j*B.imag)),('project_re',x,(S.real+1j*s.imag,B.real+1j*b.imag))]:
 z=evaluate(L,override);summary(tag,z);out[tag]=z
np.savez_compressed('offsets.npz',**out)
