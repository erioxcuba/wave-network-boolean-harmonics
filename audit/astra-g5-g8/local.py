from waves import *
import json
ii=np.r_[np.repeat([0,1,2],16),np.arange(3,19),2]
jj=np.r_[np.tile(np.arange(3,19),3),np.repeat(19,17)]
def endpoint(u):
 a,b=u[...,ii],u[...,jj]
 s=abs(a)**2+abs(b)**2
 return s,2*(a*np.conj(b)).real/s
def data(l,u,v):
 s,c=endpoint(u); t,f=endpoint(v)
 P,R,dP,dR,r,rp=[q[:,None,:] for q in geom(l)]
 d=1+r*c; h=1+r*f; delta=f-c
 A=delta/(d*h)
 # Check exact fraction of energy in the more strongly strained eigenmode at each current length
 a=abs(r); nu=np.where(r<0,1.,-1.)
 def z(c):return (1-nu*c)/2
 def frac(c):return (1+a)*z(c)/(1+r*c)
 Am=-2*nu*(frac(f)-frac(c))/(1-r*r)
 assert np.max(abs(A-Am))<2e-12
 mid=(c+f)/2
 # Symmetric secant vs midpoint
 X=delta/(1+r*mid)**2
 # state variables
 g=dict(L=-(rp*delta).mean(1),F=-(rp*A).mean(1),R=(rp*r*delta**2/(d*d*h)).mean(1),P=-(rp*delta/d**2).mean(1),V=-((t-s)*dP+(t*f-s*c)*dR).mean(1),S=-(rp*(t*f/h-s*c/d)).mean(1))
 g['native']=-((dP+dR*f)/(P+R*f)-(dP+dR*c)/(P+R*c)).mean(1)
 g['mid']=-(rp*X).mean(1)
 return g,(s,c,t,f,d,h,r,rp,A)
def post(g):return 1.5*np.tanh(10*g)
def calc(l,u,v):
 g,h=data(l,u,v)
 steps={r:post(b) for r,b in g.items()}
 d=steps['L']; f=steps['F']
 steps.update(LL=d,FF=f,LF=np.sign(d)*abs(f),FL=np.sign(f)*abs(d))
 return g,steps,h
def gather():
 # each row is a network, example data kept only for derived sample statistics
 a=[];mx={'native':0.,'g':0.,'step':0.,'final':0.,'leak':0.}
 for seed,rule,path in cases():
  with np.load(path) as p:
   for it in [0,49,99,199,499]:
    f=lambda key:p['pre_update_%d_%s'%(it,key)]
    l,u,v=[f(z) for z in ['L','alone','taught']]
    g,steps,hh=calc(l,u,v)
    def upd(key,z):mx[key]=max(mx[key],float(abs(z).max(initial=0)))
    upd('native',g['native']-g['F']);upd('leak',(v-u)[~f('active')])
    if len(rule)==2:
     for r0 in ['L','F']:
      upd('g',f('g'+r0)-g[r0]);upd('step',f('d'+r0)-steps[r0])
     upd('step',f('step')-steps[rule])
    else:upd('g',f('g')-g[rule])
    if it==499:upd('final',np.clip(l+steps[rule],14,178)-p['L_final'])
    s,c,t,b,d,h,r,rp,A=hh
    x=l-p['extrema'][basin(l)-1]
    rec={'seed':np.full(len(l),seed),'rule':np.full(len(l),rule),'it':np.full(len(l),it),'l':l,'err':x,**steps,'c':c,'b':b,'A':A,'r':r[:,0,:],'rp':rp[:,0,:],'h':h,'d':d,'active':f('active')}
    a.append(rec)
 print('max errors',mx)
 with open('checks.json','w') as f:json.dump(mx,f,indent=2)
 return {k:np.concatenate([row[k] for row in a]) for k in a[0]}
def progress(x,y):
 # relative decrease in distance to the current attractor, ignoring any basin change outside the measurement window
 return 1-abs((x+y)/x)
def multilog(x,y):
 return -np.log(abs((x+y)/x))
if __name__=='__main__':
 q=gather();np.savez('states.npz',**q)
 for r in ['LL','LF','FL','FF','L','F','S']:
  a=q['rule']==r
  for window in [(0.001,.05),(.05,.15)]:
   l=q['err'][a]; b=(abs(l)>=window[0]*l0)&(abs(l)<window[1]*l0); x=l[b]
   def study(y):
    e=progress(x,y)
    return np.array([e.mean(),multilog(x,y).mean(),(e>0).mean(),(e<0).mean(),(x*y<0).mean()])
   print(r,window,len(x),'mean fractional/log progress, closer, farther, sign inward')
   for key in ['LL','LF','FL','FF','V']:
    print(key,*study(q[key][a][b]).round(5))
