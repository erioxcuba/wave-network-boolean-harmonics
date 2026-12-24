"""One-step swaps on archived states, using full, matched-motion and baseline steps.
All runs herein are open-loop evaluations. Activity and correlations are never fed into a second update."""
from decomp import *
import pandas as pd
def summary(state,it,name,z,before,motion):
 a=abs(np.angle(z))*180/np.pi
 margin=z.real-abs(z.imag)
 return dict(source=state,t=it,step=name,motion=motion,nperfect=(a<45).all(1).sum(),acc=(a<45).mean(),sign_ok=(z.real>0).mean(),signed=z.real.mean(),quad=abs(z.imag).mean(),angmean=a.mean(),margin=margin.mean(),meanworst=a.max(1).mean(),better=(margin.min(1)>before.min(1)).sum(),worse=(margin.min(1)<before.min(1)).sum())
def estimates():
 q=dict(np.load('states.npz'))
 # iterate the saved linear trajectories of G7 and G8, including their common initial states
 for source in ['LL','L']:
  for it in [0,49,99,199,499]:
   sel=(q['rule']==source)&(q['it']==it)
   x=q['l'][sel];ln=q['LL'][sel]; f=q['FF'][sel]
   mm=size_match(ln,f)
   alt={'pre':np.zeros_like(f),'LL':ln,'LF':q['LF'][sel],'LM':np.sign(ln)*mm,'FL':q['FL'][sel],'FF':f,'FM':np.sign(f)*mm,'V':q['V'][sel]}
   Y=np.vstack([np.clip(x+d,14,178) for d in alt.values()])
   data=np.split(evaluate(Y),len(alt));base=data[0].real-abs(data[0].imag)
   for (key,step),z in zip(alt.items(),data):
    yield summary(source,it,key,z,base,abs(step).sum(1).mean())
if __name__=='__main__':
 d=pd.DataFrame(estimates());d.to_csv('replay.csv',index=False)
 print(d[d.source=='LL'].round(4).to_string(index=False))
