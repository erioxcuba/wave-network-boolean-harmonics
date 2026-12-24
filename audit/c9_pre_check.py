"""C9 pre-results audit: definitions of the 4 G8 cells, evaluated on STORED G7 states only (no training).
Usage: python -X utf8 c9_pre_check.py <path to g7_confirmation runs dir> """
import sys,os,numpy as np
RUNS=sys.argv[1]; SEEDS=(60413,60427,60443,60457,60493)
def d(g): return 1.5*np.tanh(10*g)
def cells(dL,dF):
    return {'LL':dL,'LF':np.sign(dL)*abs(dF),'FL':np.sign(dF)*abs(dL),'FF':dF}
# 1. algebraic properties on random and degenerate inputs
rng=np.random.default_rng(0); a=rng.normal(size=10**6)*.3; b=rng.normal(size=10**6)*.3
a[:1000]=0; b[1000:2000]=0; a[2000:3000]=1e-30; 
dL,dF=d(a),d(b); C=cells(dL,dF)
print("max|step|<=1.5:",{k:float(abs(v).max()) for k,v in C.items()})
nzb=(dL!=0)&(dF!=0)
print("exact sign match with sign donor where both donors nonzero:", np.all(np.sign(C['LF'][nzb])==np.sign(dL[nzb])) and np.all(np.sign(C['FL'][nzb])==np.sign(dF[nzb])))
print("exact magnitude match with magnitude donor where sign donor nonzero:", np.array_equal(abs(C['LF'])[dL!=0],abs(dF)[dL!=0]) and np.array_equal(abs(C['FL'])[dF!=0],abs(dL)[dF!=0]))
print("zero sign donor -> zero step:",np.all(C['LF'][dL==0]==0) and np.all(C['FL'][dF==0]==0),"; zero magnitude donor -> zero step:",np.all(C['LF'][dF==0]==0) and np.all(C['FL'][dL==0]==0))
print("note: tanh(10*1e-30)=",np.tanh(10*1e-30),"; underflow to exact 0 needs |g|<~1e-308 -> zero steps are measure-zero except exact-zero gradients (inactive nets)")
print("identity on both-nonzero entries: LF+FL = LL+FF if signs agree, -(LL+FF) if they disagree; max err:",
      float(np.max(abs((C['LF']+C['FL'])[nzb]-np.where(np.sign(dL)==np.sign(dF),dL+dF,-(dL+dF))[nzb]))))
# 2. empirical properties of the donor pair on G7 stored states (L run and F run share the step-0 state)
def load(seed,rule): return np.load(os.path.join(RUNS,f'{seed}_{rule}.npz'))
print("\nStep-0 donors on the common G7 initial states (5 seeds x 24 nets x 65 links = 7800):")
gL=np.concatenate([load(s,'L')['pre_update_0_g'].ravel() for s in SEEDS]); gF=np.concatenate([load(s,'F')['pre_update_0_g'].ravel() for s in SEEDS])
dL,dF=d(gL),d(gF); nz=(dL!=0)&(dF!=0); C=cells(dL,dF)
print(f" zero dL: {np.mean(dL==0):.3f}, zero dF: {np.mean(dF==0):.3f}, both nonzero {nz.mean():.3f}")
print(f" sign disagreement among both-nonzero: {np.mean(np.sign(dL[nz])!=np.sign(dF[nz])):.3f}")
print(f" mean|dL|={abs(dL).mean():.4f}, mean|dF|={abs(dF).mean():.4f}; saturated(|d|>=1.425): L {np.mean(abs(dL)>=1.425):.3f}, F {np.mean(abs(dF)>=1.425):.3f}")
print(f" mean|step|: "+", ".join(f"{k} {abs(v).mean():.4f}" for k,v in C.items()))
print(f" corr(|dL|,|dF|)={np.corrcoef(abs(dL),abs(dF))[0,1]:.3f}")
