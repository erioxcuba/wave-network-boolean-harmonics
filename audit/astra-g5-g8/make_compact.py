from waves import *
labels,a=arrays()
D=dict(arm=np.repeat(labels,24),seed=np.repeat([s for s,r,p in cases()],24),final_lengths=a['L_final'],initial_lengths=a['L0'],archive_angles=a['angles'],**dict(np.load('rescore.npz')))
for key,data in [(k,np.load(fn)) for k,fn in [('new_','fresh.npz'),('pilot_','pilot_scores.npz')]]:
 for name in data.files:D[key+name]=data[name]
st=np.load('states.npz')
for arm in ('L','LL'):
 sel=(st['rule']==arm)&(st['it']!=0)
 for field in ['l','LL','FF','seed','it','c','b']:
  D[arm+'_'+field]=st[field][sel]
np.savez_compressed('compact.npz',**D)
