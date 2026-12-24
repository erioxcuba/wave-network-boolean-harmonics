"""C8 paired-statistics helper (to be applied to the G7 bundle once complete). No dependence on G7 code.
Input: boolean arrays perfect[rule] with shape (n_seeds, n_nets) (paired by initial condition).
Provides: discordant counts, exact McNemar, CMH (stratified by seed), Newcombe paired CI, seed-wise differences, Holm."""
import numpy as np
from math import comb, sqrt
from itertools import combinations
def exact_mcnemar(b,c):
    n=b+c
    if n==0: return 1.0
    k=min(b,c); return min(1.0,2*sum(comb(n,i) for i in range(k+1))/2**n)
def wilson(k,n,z=1.959964):
    if n==0: return (0.0,1.0)
    p=k/n; den=1+z*z/n; c=(p+z*z/(2*n))/den; h=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den; return (c-h,c+h)
def newcombe_paired(a,b):
    """95% CI for p_a - p_b, paired (Newcombe method 10), a,b boolean arrays."""
    a=np.asarray(a,bool).ravel(); b=np.asarray(b,bool).ravel(); n=a.size
    n11=np.sum(a&b); n10=np.sum(a&~b); n01=np.sum(~a&b); n00=np.sum(~a&~b)
    p1,p2=(n11+n10)/n,(n11+n01)/n; l1,u1=wilson(n11+n10,n); l2,u2=wilson(n11+n01,n)
    den=(n11+n10)*(n01+n00)*(n11+n01)*(n10+n00)
    phi=0.0 if den==0 else (n11*n00-n10*n01)/sqrt(den)
    d=p1-p2; lo=d-sqrt((p1-l1)**2+(u2-p2)**2-2*phi*(p1-l1)*(u2-p2)); hi=d+sqrt((u1-p1)**2+(p2-l2)**2-2*phi*(u1-p1)*(p2-l2)); return d,lo,hi
def cmh(a,b):
    """Mantel-Haenszel (stratified by rows=seeds) for paired binary: uses discordant pairs b=n10,c=n01 per stratum; returns (sum b,sum c, chi2 no continuity, p)."""
    a=np.asarray(a,bool); b=np.asarray(b,bool); B=np.sum(a&~b); C=np.sum(~a&b); n=B+C
    chi=(B-C)**2/n if n else 0.0
    from math import erfc; return int(B),int(C),chi,erfc(sqrt(chi/2)) if n else 1.0
def holm(pvals):
    idx=np.argsort(pvals); m=len(pvals); out=np.empty(m); run=0.0
    for r,i in enumerate(idx): run=max(run,(m-r)*pvals[i]); out[i]=min(1.0,run)
    return out
def analyse(perfect,names=None,pairs=None):
    rules=list(perfect); pairs=pairs or list(combinations(rules,2)); rows=[]
    for x,y in pairs:
        a,b=np.asarray(perfect[x],bool),np.asarray(perfect[y],bool); B=int(np.sum(a&~b)); C=int(np.sum(~a&b))
        d,lo,hi=newcombe_paired(a,b); sw=(a.sum(1)-b.sum(1)).tolist() if a.ndim==2 else None
        rows.append(dict(pair=(x,y),n=a.size,perfect=(int(a.sum()),int(b.sum())),discordant=(B,C),p_exact=exact_mcnemar(B,C),diff=d,ci=(lo,hi),seedwise=sw))
    ph=holm([r['p_exact'] for r in rows])
    for r,p in zip(rows,ph): r['p_holm']=float(p)
    return rows
def equivalence_note(n,discordant,margin):
    """Half-width (95%) of the paired difference CI ~ 1.96*sqrt(discordant)/n; equivalence at +-margin needs it < margin."""
    return 1.959964*sqrt(discordant)/n, 1.959964*sqrt(discordant)/n<margin
if __name__=="__main__":   # self-test on G2 data: clamp vs beta_2.0 must give discordants (6,2), p=0.289
    import json,os
    f=os.path.join(os.path.dirname(os.path.abspath(__file__)),'experiments_g2','g2_results.json')
    c=json.load(open(f,encoding='utf8'))['conditions']
    P={k:np.array([r['perfect_xor'] for r in v['per_network']])[None,:] for k,v in c.items()}
    for r in analyse(P,pairs=[('clamp','beta_2.0'),('clamp','beta_5.0'),('beta_5.0','beta_0.5')]): print(r['pair'],r['perfect'],r['discordant'],round(r['p_exact'],4),'holm',round(r['p_holm'],3),'diff %.3f CI (%.3f,%.3f)'%(r['diff'],*r['ci']))
    print('equivalence: n=120, discordants 10 ->',equivalence_note(120,10,0.10),' discordants 20 ->',equivalence_note(120,20,0.10), ' margin 0.05 with 10 ->',equivalence_note(120,10,0.05))
