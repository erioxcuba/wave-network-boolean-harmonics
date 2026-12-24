import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import sys, pathlib, json, argparse, hashlib, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor,as_completed
ROOT=pathlib.Path(__file__).resolve().parent
G7=ROOT.parent/'g7_confirmation'
sys.path.insert(0,str(G7))
from g7_run import net_setup, SEEDS
from isonet.network import EXAMPLES,TASKS,right,N_FORCED
from isonet.train import init_lengths
from g6_reference import compute_g6_components
ANS=TASKS['XOR']; H=.09; CHECK=(0,49,99,199,499); SOURCES=('F','L','S'); RULES=SOURCES
NBASE=int(round(140/.18)); NFREE=int(round(55/.18))
def f(net,M,u):
    d=u@M+(net.p.motor*(1-abs(u)**2)-net.p.friction)*u
    d[...,:N_FORCED]=0.
    return d
def trajectory(net,M,u0,base_steps=None,save=False):
    u=u0.copy(); tr=[u.copy()] if save else None
    ns=NBASE if base_steps is None else base_steps
    for j in range(ns):
        d=f(net,M,u);u=u+H*d
        if save:tr.append(u)
        if base_steps is None and j>20 and j%10==0 and abs(d[...,N_FORCED:]).max()<1e-4:break
    base=u.copy(); nb=j+1
    for j in range(NFREE):
        u=u+H*f(net,M,u)
        if save:tr.append(u)
    return base,u,nb,np.asarray(tr) if save else None
def losses(z):
    r=np.sqrt(abs(z)**2+1e-24)
    return np.stack([1-(z*ANS).real/r,.5*abs(z-ANS)**2],axis=0)
def dloss(z,kind):
    if kind=='phase':
        r=np.sqrt(abs(z)**2+1e-24)
        return -ANS/r+(z*ANS).real*z/r**3
    return z-ANS
def slopes(net,L):
    grid=net.L_grid; k=np.searchsorted(grid,L,side='right')-1;k=np.clip(k,0,len(grid)-2)
    # np.interp slope of the actual dynamics, not dP/dL tabulation used in rule
    fac=-1j/net.p.omega/(grid[k+1]-grid[k])
    return (net.self_grid[k+1]-net.self_grid[k])*fac,(net.cross_grid[k+1]-net.cross_grid[k])*fac
def negative_grad(net,M,L,tr,kind):
    g=np.zeros_like(tr[-1]);g[...,-1]=dloss(tr[-1,...,-1],kind)
    i,j=net.links.T;ds,dx=slopes(net,L);ds=ds[:,None,:];dx=dx[:,None,:]
    adj=np.zeros((*g.shape[:2],net.K));MT=M.conj().swapaxes(-1,-2)
    for u in tr[-2::-1]:
        gd=H*g.copy();gd[...,:N_FORCED]=0.
        a,b=u[...,i],u[...,j]
        adj+=(gd[...,i].conj()*(a*ds+b*dx)+gd[...,j].conj()*(b*ds+a*dx)).real
        g=g+gd@MT+(net.p.motor*(1-abs(u)**2)-net.p.friction)*gd-2*net.p.motor*u*(gd.conj()*u).real
    return -adj
def jacobian_diagnostic(net,M,u):
    # real Jacobian per case, row-vector complex map u @ M
    m=M[:,N_FORCED:,N_FORCED:].transpose(0,2,1)
    B,E,n=u[...,N_FORCED:].shape;x=u[...,N_FORCED:].real;y=u[...,N_FORCED:].imag
    a=np.broadcast_to(m.real[:,None],(B,E,n,n)).copy();b=-np.broadcast_to(m.imag[:,None],(B,E,n,n)).copy()
    c=-b.copy();d=a.copy()
    ii=np.arange(n);mu=net.p.motor;v=mu*(1-x*x-y*y)-net.p.friction
    a[...,ii,ii]+=v-2*mu*x*x;d[...,ii,ii]+=v-2*mu*y*y;b[...,ii,ii]-=2*mu*x*y;c[...,ii,ii]-=2*mu*x*y
    J=np.concatenate([np.concatenate([a,b],-1),np.concatenate([c,d],-1)],-2)
    return np.linalg.norm(J-J.swapaxes(-1,-2),axis=(-1,-2))/np.linalg.norm(J,axis=(-1,-2)),np.sqrt(np.mean(abs(f(net,M,u)[...,N_FORCED:])**2,axis=-1))
def local_rules(net,al,ta,L):
    c=compute_g6_components(net,al,ta,L)
    return {'F':c['G6-F'],'L':c['G6-L'],'S':-c['dr'][:,0,:]*(c['S_ta']*c['c_ta']/c['D_ta']-c['S_al']*c['c_al']/c['D']).mean(1)}
def fdcheck(net,L,u0,mist,nb,neg,seed):
    rng=np.random.default_rng(seed);v=rng.normal(size=L.shape);v/=np.linalg.norm(v,axis=1,keepdims=True)
    grid=net.L_grid;k=np.searchsorted(grid,L,side='right')-1
    gap=np.minimum(L-grid[k],grid[k+1]-L)
    e=np.minimum(1e-4,.25*np.min(gap/np.maximum(abs(v),1e-30),axis=1))
    good=e>1e-10
    out={}
    for factor in (1.,.1):
        h=np.maximum(e*factor,1e-12);zp=trajectory(net,net.matrix(L+h[:,None]*v,mist),u0,nb)[1][...,-1];zm=trajectory(net,net.matrix(L-h[:,None]*v,mist),u0,nb)[1][...,-1]
        fd=(losses(zp)-losses(zm))/(2*h[None,:,None])
        for idx,kind in enumerate(('phase','mse')):
            pred=(-neg[kind]*v[:,None,:]).sum(-1)
            fdv=fd[idx,good];pv=pred[good]; rel=abs(pv-fdv)/np.maximum(np.maximum(abs(pv),abs(fdv)),1e-10)
            out[str(factor)+'_'+kind]={'n':len(rel.ravel()),'median_rel':float(np.median(rel)),'p95_rel':float(np.quantile(rel,.95)),'max_abs':float(abs(pv-fdv).max()),'max_rel':float(rel.max()),'median_eps':float(np.median(h[good])),'min_eps':float(h[good].min())}
    return out
def run(seed,source):
    net,_,_=net_setup();rng=np.random.default_rng(seed);L0=init_lengths(net,rng,24,lo=36.,hi=74.);records=[];arr={}
    with np.load(G7/'runs'/f'{seed}_{source}.npz') as data:
      assert np.array_equal(L0,data['L0'])
      for it in range(500):
        mist=.05*rng.normal(size=(24,net.n));u0=net.start(24,rng,EXAMPLES)
        if it not in CHECK:continue
        p=f'pre_update_{it}_';L=data[p+'L'];oldbase=data[p+'base'];oldal=data[p+'alone'];ta=data[p+'taught'];active=data[p+'active'];M=net.matrix(L,mist)
        base,al,nb,tr=trajectory(net,M,u0,save=True)
        base_err=float(abs(base-oldbase).max());al_err=float(abs(al-oldal).max());assert max(base_err,al_err)<1e-10,(seed,source,it,base_err,al_err)
        assert np.array_equal(active,~right(base[...,-1],ANS,35.))
        g=local_rules(net,al,ta,L);gerr=float(abs(g[source]-data[p+'g']).max());assert gerr<1e-10
        native=net.energy_and_grad(al,L)[1]-net.energy_and_grad(ta,L)[1];assert abs(g['F']-native.mean(1)).max()<1e-10
        neg={kind:negative_grad(net,M,L,tr,kind) for kind in ('phase','mse')}
        del tr
        assert all(np.isfinite(v).all() for v in neg.values())
        steps={r:1.5*np.tanh(10*g[r]) for r in RULES}
        loss=losses(al[...,-1]);asym,resid=jacobian_diagnostic(net,M,al)
        vals={'L':L,'u0':u0,'mist':mist,'active':active,'base':base,'alone':al,'taught':ta,'negative_phase':neg['phase'],'negative_mse':neg['mse'],'loss':loss,'J_asym':asym,'residual':resid,'base_steps':np.array(nb)}
        vals.update({'g_'+r:g[r] for r in RULES})
        candidates={'BPTT':neg['phase'].mean(1),**steps}
        for r,d in candidates.items():
            n=np.linalg.norm(d,axis=1,keepdims=True);delta=.01*np.sqrt(net.K)*np.divide(d,n,out=np.zeros_like(d),where=n>1e-12)
            Lp=np.clip(L+delta,14,178)
            zp=trajectory(net,net.matrix(Lp,mist),u0,nb)[1][...,-1]
            vals['loss_after_'+r]=losses(zp);vals['move_'+r]=Lp-L
        fd=fdcheck(net,L,u0,mist,nb,neg,seed+it) if seed==60413 and it in (0,199,499) else {}
        records.append(dict(step=it,base_steps=nb,base_err=base_err,alone_err=al_err,gerr=gerr,fd=fd))
        arr.update({f'{it}_{k}':v for k,v in vals.items()})
        print(f'{seed} {source} step={it} replay={al_err:.2g} steps={nb} fd={bool(fd)}',flush=True)
    np.savez_compressed(ROOT/'results'/f'{seed}_{source}.npz',**arr)
    (ROOT/'results'/f'{seed}_{source}.json').write_text(json.dumps(records,indent=2))
    return seed,source
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=5);ap.add_argument('--pilot',action='store_true');q=ap.parse_args()
    jobs=[(s,r) for s in SEEDS for r in SOURCES]
    if q.pilot:jobs=jobs[:1]
    with ProcessPoolExecutor(max_workers=q.workers) as pool:
        for future in as_completed([pool.submit(run,s,r) for s,r in jobs if not (ROOT/'results'/f'{s}_{r}.npz').exists()]):print('COMPLETE',future.result(),flush=True)
