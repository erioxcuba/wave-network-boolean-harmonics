"""Continuum-string IsoNet built independently of any other implementation: same IsoNet class, tables overwritten by
closed forms (damped continuum string, e^{+i w t}).  self=-Tc k cot kL, cross=Tc k/sin kL, P,R closed forms."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from isonet import IsoNet, Params
def kcont(p):
    Tc=p.tension+1j*p.omega*p.density*p.inner
    k=np.sqrt((p.omega**2-1j*p.omega*p.air)*p.density/Tc); k=-k if k.imag>0 else k
    return k,Tc
def tables(p,L):
    k,Tc=kcont(p); kr,ka=k.real,-k.imag
    s=-Tc*k/np.tan(k*L); x=Tc*k/np.sin(k*L)
    NP=.5*(np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr))
    NR=.5*(np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr)
    D=np.sin(kr*L)**2+np.sinh(ka*L)**2; C0=.25*p.tension*p.amplitude**2*abs(k)**2
    return s,x,C0*NP/D,-C0*NR/D
def make_continuum_net(hidden=16,p=None):
    p=p or Params(omega=3.0,thickness=0.020,motor=0.5)
    net=IsoNet(hidden=hidden,p=p); L=net.L_grid
    s,x,P,R=tables(p,L)
    net.self_grid=s*p.thickness; net.cross_grid=x*p.thickness
    net.P_grid=P; net.R_grid=R.astype(complex)
    net.dP_grid=np.gradient(P,L); net.dR_grid=np.gradient(R,L)+0j
    return net
if __name__=="__main__":
    p=Params(omega=3.0,thickness=0.020,motor=0.5); L=np.linspace(20,170,7)
    import dataclasses
    from isonet.theory import response,elastic_energy_terms
    for N in (100,400,2000):
        q=dataclasses.replace(p,units=N); sd,xd=response(q,L); Pd,Rd=elastic_energy_terms(q,L)
        sc,xc,Pc,Rc=tables(p,L)
        print(f"N={N:5d} rel.err self {np.max(abs(sd-sc)/abs(sc)):.2e} cross {np.max(abs(xd-xc)/abs(xc)):.2e} P {np.max(abs(Pd-Pc)/Pc):.2e} R {np.max(abs(Rd.real-Rc)/abs(Rc)):.2e}")
