"""C13 - frozen-state XOR evaluation of the stored G11 lengths: harmonic tuning vs basin structure (post hoc).

No training and no learning rule: lengths are read from the G11 files and only the network response is computed.
Own NumPy integrator (the same Euler scheme as the model, dt = 0.18, factor 0.09, 240 s, 16 seed-99 starts per batch,
no detuning, strict 45-degree criterion), with the model's interpolated self/cross tables. Nothing from the bundle runs.

1. Re-evaluates the 120 initial networks and the 4 x 120 final networks (step 200) and compares with the stored hits.
2. Projects every string onto the harmonic of its basin (m*pi/k between consecutive zeros of r), as in C10, for the initial
   state and for each rule's final state. A projected network is perfect or not depending only on its basin structure
   (which harmonic each string sits in), so "perfect after projection" = "this basin structure solves XOR when tuned".
3. Cross-tabulates each rule's final outcome against the projection of the initial state and against basin changes.
4. (optional, with the C10 bundle) the same split for G7 (L, F) and G8 (LL, FL, LF, FF), trained from random lengths.

Usage: python -I -X utf8 c13_eval.py <dir audit/g12a of the G12a branch> [<astra-g5-g8 compact.npz>] [<summary.json>]
"""
import sys, time, json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

T0 = time.time()
ROOT = Path(sys.argv[1]); G11 = ROOT/'reference'/'g11'
SEEDS = (60413, 60427, 60443, 60457, 60493); RULES = ('L', 'C', 'H', 'F')
def P(*a): print(*a, flush=True)
OM, TEN, RHO, ETA, GAM, HTH = 3.0, 30.65, 0.1, 25/16, 0.25, 0.02
CC = TEN + 1j*OM*RHO*ETA; q = np.sqrt(RHO*(OM**2 - 1j*OM*GAM)/CC); k = q.real; HALF = np.pi/k; LAMD = 2*np.pi/k
GRID = np.linspace(12., 180., 6000)
S_TAB, X_TAB = -CC*q/np.tan(q*GRID)*HTH, CC*q/np.sin(q*GRID)*HTH
def interp_c(L, tab): return np.interp(L, GRID, tab.real) + 1j*np.interp(L, GRID, tab.imag)
def imp(L): return (-1j/OM)*interp_c(L, S_TAB), (-1j/OM)*interp_c(L, X_TAB)
EX = np.array([[1, 1, 1], [1, -1, 1], [-1, 1, 1], [-1, -1, 1]], float); ANS = np.array([-1, 1, 1, -1.])
rng = np.random.default_rng(99); INI24 = (0.9*np.exp(2j*np.pi*rng.random((16, 24, 4, 17)))).transpose(1, 0, 2, 3).reshape(24, 64, 17)
def settle(L, steps=round(240/0.18)):
    """Star network: 16 hidden + 1 output oscillator, inputs and reference forced; explicit Euler with 0.5*dt = 0.09."""
    n = len(L); s, b = imp(L); ini = np.tile(INI24, (n//24, 1, 1))
    dh = s[:, :64].reshape(n, 4, 16).sum(1)[:, None, :]; do = s[:, 48:].sum(1)[:, None]
    drv = np.einsum('ei,nij->nej', EX, b[:, :48].reshape(n, 3, 16))[:, np.arange(64) % 4, :]
    dro = b[:, 64][:, None]; cc = b[:, 48:64][:, None, :]
    h = ini[:, :, :16].copy(); o = ini[:, :, 16].copy()
    for _ in range(steps):
        f = dro + (h*cc).sum(-1)
        h = h + 0.09*(drv + dh*h + cc*o[..., None] + (0.45 - 0.5*(h.real**2 + h.imag**2))*h)
        o = o + 0.09*(f + do*o + (0.45 - 0.5*(o.real**2 + o.imag**2))*o)
    return o*np.tile(ANS, 16)
def angles(z): return np.rad2deg(np.abs(np.angle(z)))
Z = {(s, r): np.load(G11/'runs'/f'{s}_{r}.npz', allow_pickle=False) for s in SEEDS for r in RULES}
def cat(rule, key): return np.concatenate([Z[s, rule][key] for s in SEEDS])
cuts = Z[SEEDS[0], 'L']['cuts']
def basin(L): return np.searchsorted(cuts, L) + 1
def snap(L): return np.minimum(178., HALF*basin(L))
def dist(L): return np.abs(L - LAMD/2*np.round(2*L/LAMD))/LAMD

# ---------------- 1. reproduction of the stored evaluations ----------------
P('== 1. Re-evaluation of stored G11 lengths (seed-99 starts, 16 x 4 trials per network) ==')
L0 = cat('L', 'L0'); z0 = settle(L0); a0 = angles(z0)
P(f' initial: perfect {int((a0 < 45).all(1).sum())} (stored {int(cat("L", "hits_0").all(1).sum())}); trial decisions different from stored hits_0: {int(((a0 < 45) != cat("L", "hits_0")).sum())}/{a0.size};'
  f' max |angle - stored angles_0| {np.abs(a0 - cat("L", "angles_0")).max():.1e} deg')
FIN = {}; PERF = {}
for rule in RULES:
    Lf = cat(rule, 'L_200'); z = settle(Lf); a = angles(z); FIN[rule] = Lf; PERF[rule] = (a < 45).all(1)
    P(f' {rule} step 200: perfect {int(PERF[rule].sum())} (stored {int(cat(rule, "hits_200").all(1).sum())}); trial decisions different: {int(((a < 45) != cat(rule, "hits_200")).sum())}/{a.size};'
      f' networks with a different verdict: {int((PERF[rule] != cat(rule, "hits_200").all(1)).sum())}; max |angle - stored| {np.abs(a - cat(rule, "angles_200")).max():.1e} deg')
PERF0 = (a0 < 45).all(1)

# ---------------- 2. projection onto basin harmonics ----------------
P('\n== 2. Projection of every string onto the harmonic of its basin (post hoc; a frozen counterfactual, not a rule) ==')
P(f' basin harmonics m*pi/k, pi/k = {HALF:.4f}; cuts (zeros of the tabulated R) = {np.round(cuts, 3).tolist()}')
zp0 = settle(snap(L0)); PROJ0 = (angles(zp0) < 45).all(1)
P(f' initial state projected: perfect {int(PROJ0.sum())}/120 (+{int((PROJ0 & ~PERF0).sum())} / -{int((~PROJ0 & PERF0).sum())} vs initial {int(PERF0.sum())})')
if len(sys.argv) > 2:
    cmp = np.load(sys.argv[2], allow_pickle=False); m = cmp['arm'] == 'L'; Lc = cmp['final_lengths'][m]
    order = [int(np.flatnonzero((Lc == l).all(1))[0]) for l in L0]
    proj_astra = (np.rad2deg(np.abs(np.angle(cmp['project'][m][order]))) < 45).all(1)
    P(f' same networks in the C10 bundle (G7-L final lengths, Astra\'s projected outputs): perfect {int(proj_astra.sum())}; per-network verdicts equal to mine: {int((proj_astra == PROJ0).sum())}/120')
PROJF = {}; BCH = {}
for rule in RULES:
    zpf = settle(snap(FIN[rule])); PROJF[rule] = (angles(zpf) < 45).all(1)
    BCH[rule] = (basin(FIN[rule]) != basin(L0)).sum(1)
P('\n rule  perfect  projected final  networks with >=1 basin change  links changed (total)')
for rule in RULES:
    P(f' {rule}     {int(PERF[rule].sum()):4d}      {int(PROJF[rule].sum()):4d}            {int((BCH[rule] > 0).sum()):4d}                       {int(BCH[rule].sum()):4d}')

# ---------------- 3. cross-tabulation ----------------
P('\n== 3. Final outcome by the tuned capacity of the initial basin structure ==')
P(' T = initial structure solves XOR when tuned (projected initial perfect, n=%d); N = it does not (n=%d)' % (PROJ0.sum(), (~PROJ0).sum()))
P(' rule | perfect in T | perfect in N | in T: perfect without / with basin change | in N: perfect without / with basin change | final structure solves XOR when tuned: in T, in N')
tab = {}
for rule in RULES:
    pf, ch, pj = PERF[rule], BCH[rule] > 0, PROJF[rule]
    tab[rule] = dict(T=int((pf & PROJ0).sum()), N=int((pf & ~PROJ0).sum()), T_nochange=int((pf & PROJ0 & ~ch).sum()), T_change=int((pf & PROJ0 & ch).sum()),
                     N_nochange=int((pf & ~PROJ0 & ~ch).sum()), N_change=int((pf & ~PROJ0 & ch).sum()), projT=int((pj & PROJ0).sum()), projN=int((pj & ~PROJ0).sum()))
    t_ = tab[rule]
    P(f'  {rule}   | {t_["T"]:3d}/{int(PROJ0.sum())}       | {t_["N"]:3d}/{int((~PROJ0).sum())}        | {t_["T_nochange"]:3d} / {t_["T_change"]:3d}                              | {t_["N_nochange"]:3d} / {t_["N_change"]:3d}                              | {t_["projT"]:3d}, {t_["projN"]:3d}')
P('\n failures at step 200 split by the final structure (projected final perfect = "only tuning missing"; not = "structure inadequate"):')
for rule in RULES:
    fail = ~PERF[rule]
    P(f'  {rule}: failures {int(fail.sum())}: only tuning missing {int((fail & PROJF[rule]).sum())}, structure inadequate {int((fail & ~PROJF[rule]).sum())};'
      f' perfect networks whose projection fails: {int((PERF[rule] & ~PROJF[rule]).sum())}')
P('\n pairwise, F against each rule (networks): F perfect & other not / other perfect & F not, split by T/N:')
for rule in ('L', 'C', 'H'):
    a_, b_ = PERF['F'] & ~PERF[rule], PERF[rule] & ~PERF['F']
    P(f'  F-{rule}: {int(a_.sum())}/{int(b_.sum())}; in T {int((a_ & PROJ0).sum())}/{int((b_ & PROJ0).sum())}; in N {int((a_ & ~PROJ0).sum())}/{int((b_ & ~PROJ0).sum())};'
      f' of F\'s extra networks, those whose {rule} final structure already solves XOR when tuned: {int((a_ & PROJF[rule]).sum())}')
P('\n distance to the harmonic at step 200 (mean over strings, lambda_d), by final verdict and final structure:')
for rule in RULES:
    d = dist(FIN[rule]).mean(1); pf, pj = PERF[rule], PROJF[rule]
    parts = [(nm, msk) for nm, msk in (('perfect', pf), ('failed, tuning missing', ~pf & pj), ('failed, structure', ~pf & ~pj)) if msk.any()]
    P(f'  {rule}: ' + '; '.join(f'{nm} n={int(msk.sum())} median {np.median(d[msk]):.2e}' for nm, msk in parts))
other = {}
if len(sys.argv) > 2:
    # ---------------- 4. same split for training from random lengths (G7 L, F; G8 LL, FL, LF, FF; C10 bundle) ----------------
    P('\n== 4. Same split for training from random lengths (final lengths of G7 and G8 from the C10 bundle; my integrator) ==')
    P(' arm | perfect | projected final (structure solves XOR when tuned) | failures with adequate structure | mean dist | within .01 lambda_d')
    for arm in ('LL', 'FL', 'LF', 'FF', 'L', 'F'):
        Lf = cmp['final_lengths'][cmp['arm'] == arm]; pf = (angles(settle(Lf)) < 45).all(1); pj = (angles(settle(snap(Lf))) < 45).all(1)
        other[arm] = dict(perfect=int(pf.sum()), projected=int(pj.sum()), fail_adequate=int((~pf & pj).sum()))
        P(f'  {arm:2s} | {int(pf.sum()):3d}     | {int(pj.sum()):3d}                                               | {int((~pf & pj).sum()):3d}                              | {dist(Lf).mean():.4f}    | {(dist(Lf) < .01).mean():.3f}')
    P(' (C10 printed, same networks: strict LL 41, LF 107, FL 67, FF 109, L 45, F 119; projected LL 99, LF 118, FL 115, FF 111, L 99, F 120)')
json.dump(dict(initial_perfect=int(PERF0.sum()), projected_initial=int(PROJ0.sum()), table=tab,
               perfect={r: int(PERF[r].sum()) for r in RULES}, projected_final={r: int(PROJF[r].sum()) for r in RULES}, from_scratch=other),
          open(Path(sys.argv[3]) if len(sys.argv) > 3 else Path('c13_eval_summary.json'), 'w'), indent=1)
P(f'\n total time {time.time() - T0:.0f}s')
