"""Paired continuum vs original discrete IsoNet benchmark. Run from repository root:
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m experiments.continuum_comparison --seeds 42 43
No original module is modified; inherited integration and training are unchanged.
"""
import argparse
import json
import platform
import time
from pathlib import Path
from dataclasses import replace
import numpy as np

from isonet.params import Params
from isonet.network import IsoNet, N_FORCED
from isonet.theory import response, elastic_energy_terms, wavelength
from isonet.train import train, score, init_lengths


def wave_number(p):
    C = p.tension + 1j * p.omega * p.density * p.inner
    q = np.sqrt(p.density * (p.omega**2 - 1j*p.omega*p.air) / C)
    return q, C


def continuum_response(p, length):
    L = np.atleast_1d(np.asarray(length, float))
    q, C = wave_number(p)
    z = q*L
    return -C*q/np.tan(z), C*q/np.sin(z)


def sinhc(x):
    # Limit at zero (including lossless case).
    return np.divide(np.sinh(x), x, out=np.ones_like(x), where=x!=0)


def continuum_energy_terms(p, length):
    L = np.atleast_1d(np.asarray(length, float))
    q, _ = wave_number(p)
    a, b = q.real*L, q.imag*L
    # Integral |cos(q x)|^2 dx and integral cos(q(L-x))*cos(q*x)^* dx.
    I = L/2 * (sinhc(2*b) + np.sinc(2*a/np.pi))
    J = L/2 * (np.cos(a)*sinhc(b) + np.cosh(b)*np.sinc(a/np.pi))
    C = p.tension*p.amplitude**2/4 * abs(q/np.sin(q*L))**2
    return C*I, -C*J


class ContinuumIsoNet(IsoNet):
    """Only grid construction differs. All inherited methods are identical."""
    def __init__(self, hidden=16, p=None, L_min=12., L_max=180., n_grid=6000):
        self.p = p or Params()
        self.hidden = hidden
        o = N_FORCED + hidden
        self.links = np.array(
            [(i, N_FORCED+k) for i in range(N_FORCED) for k in range(hidden)]
            + [(N_FORCED+k, o) for k in range(hidden)] + [(2, o)], dtype=int)
        self.n, self.K = o+1, len(self.links)
        self.lam = wavelength(self.p)
        self.L_min, self.L_max = float(L_min), float(L_max)
        self.L_grid = np.linspace(self.L_min, self.L_max, n_grid)
        s, x = continuum_response(self.p, self.L_grid)
        self.self_grid, self.cross_grid = s*self.p.thickness, x*self.p.thickness
        P, R = continuum_energy_terms(self.p, self.L_grid)
        self.P_grid, self.R_grid = P, R.astype(complex)
        self.dP_grid = np.gradient(P, self.L_grid)
        self.dR_grid = np.gradient(R.real, self.L_grid) + 1j*np.gradient(R.imag, self.L_grid)


def median_time(fn, repeat=7):
    fn()
    times=[]
    for _ in range(repeat):
        t=time.perf_counter(); fn(); times.append(time.perf_counter()-t)
    return float(np.median(times))


def relative(a,b):
    x=np.abs(a-b)/np.maximum(np.abs(b),1e-15)
    return {'median':float(np.median(x)), 'max':float(np.max(x))}


def single_string(p):
    L=np.linspace(12,180,6000)
    sc,xc=continuum_response(p,L); Pc,Rc=continuum_energy_terms(p,L)
    # Independently verify closed form using high-order Gauss-Legendre integration.
    z,w=np.polynomial.legendre.leggauss(128)
    l=L[::61,None]; x=l*(z+1)/2
    q,_=wave_number(p)
    A=-q*np.cos(q*(l-x))/np.sin(q*l)
    B=q*np.cos(q*x)/np.sin(q*l)
    Pq=p.tension*p.amplitude**2/4*np.sum(abs(A)**2*w*l/2,axis=1)
    Rq=p.tension*p.amplitude**2/4*np.sum(A*B.conj()*w*l/2,axis=1)
    quad=dict(P=relative(Pc[::61],Pq),R=relative(Rc[::61],Rq))
    assert quad['P']['max']<1e-10 and quad['R']['max']<1e-9,quad
    out={'quadrature_check':quad,'convergence':{}}
    # Compare V and its frozen-end derivative for three endpoint phase differences.
    def grads(P,R):
        V=np.array([2*P+2*(R*np.exp(-1j*phi)).real for phi in (0,np.pi/2,np.pi)])
        g=np.gradient(V,L,axis=1)/V
        return V,g
    Vc,gc=grads(Pc,Rc)
    for N in (50,100,200,400):
        pn=replace(p,units=N)
        s,x=response(pn,L); P,R=elastic_energy_terms(pn,L)
        V,g=grads(P,R)
        mask=(abs(gc)>1e-5)
        out['convergence'][str(N)]={'self':relative(s,sc),'cross':relative(x,xc),
            'energy':relative(V,Vc),'slope_rmse':float(np.sqrt(np.mean((g-gc)**2))),
            'slope_sign_agreement':float(np.mean(np.sign(g[mask])==np.sign(gc[mask]))),
            'slope_cosine':float(np.sum(g*gc)/np.linalg.norm(g)/np.linalg.norm(gc))}
    out['timings_s']={
        'discrete_response': median_time(lambda:response(p,L)),
        'continuous_response':median_time(lambda:continuum_response(p,L)),
        'discrete_energy':median_time(lambda:elastic_energy_terms(p,L)),
        'continuous_energy':median_time(lambda:continuum_energy_terms(p,L)),
        'discrete_init':median_time(lambda:IsoNet(p=p)),
        'continuous_init':median_time(lambda:ContinuumIsoNet(p=p))}
    return out


def stats(net,L,hits):
    dist=np.abs(L/net.lam-np.round(2*L/net.lam)/2)
    return dict(perfect=int(np.sum(hits==1)),mean_accuracy=float(hits.mean()),
                mean_harmonic_distance_lambda=float(dist.mean()),
                fraction_within_0_01_lambda=float(np.mean(dist<.01)),
                hits=hits.tolist())


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--seeds',type=int,nargs='+',default=[42,43])
    ap.add_argument('--batch',type=int,default=24)
    ap.add_argument('--steps',type=int,default=500)
    ap.add_argument('--output',default='continuum_results.json')
    args=ap.parse_args()
    p=Params()
    out={'protocol':dict(vars(args),python=platform.python_version(),numpy=np.__version__,
                         platform=platform.platform(),grid=6000,starts=16,score_seed=99),
         'single_string':single_string(p),'paired':[]}
    print(json.dumps(out['single_string'],indent=2),flush=True)
    def save():
        Path(args.output).write_text(json.dumps(out,indent=2))
    save()
    for i,seed in enumerate(args.seeds):
        rng=np.random.default_rng(seed)
        L0=init_lengths(IsoNet(p=p),rng,args.batch)
        state=rng.bit_generator.state
        results={'seed':seed}
        # Alternate ordering to reduce warm-up/thermal bias.
        for name,cls in ([('discrete',IsoNet),('continuous',ContinuumIsoNet)] if i%2==0 else
                         [('continuous',ContinuumIsoNet),('discrete',IsoNet)]):
            t=time.perf_counter(); net=cls(p=p); setup=time.perf_counter()-t
            rng=np.random.default_rng(); rng.bit_generator.state=state
            def progress(it,L,curve):
                if (it+1)%100==0:
                    print(f'{seed} {name} step {it+1} train accuracy {curve[-1]:.3f}',flush=True)
            t=time.perf_counter()
            L,curve=train(net,'XOR',L0,steps=args.steps,rng=rng,progress=progress)
            duration=time.perf_counter()-t
            t=time.perf_counter(); hits=score(net,'XOR',L); eval_time=time.perf_counter()-t
            r=stats(net,L,hits)
            r.update(init_s=setup,train_s=duration,eval_s=eval_time,lengths=L.tolist(),
                     learning_curve=curve.tolist())
            results[name]=r
            print(seed,name,{k:v for k,v in r.items() if k not in ('lengths','learning_curve','hits')},flush=True)
        # Transfer trained solutions to the other backend, with same evaluation starts.
        for source,target,cls in [('discrete','continuous',ContinuumIsoNet),
                                  ('continuous','discrete',IsoNet)]:
            net=cls(p=p); L=np.array(results[source]['lengths'])
            results[source+'_on_'+target]=stats(net,L,score(net,'XOR',L))
        out['paired'].append(results); save()

if __name__=='__main__':
    main()
