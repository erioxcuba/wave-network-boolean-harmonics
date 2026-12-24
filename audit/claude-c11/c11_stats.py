"""C11.4 - paired statistics, independent of CG's code. Two modes.
--g9 <dir>: the frozen G9 protocol. Unit of inference: the seed block (10 seeds). Per contrast X - Y: per-seed risk differences, exact
  two-sided sign-flip test over the 2^10 sign vectors with Holm within each family (primary and secondary kept apart), paired t 95% interval
  and seed-bootstrap percentile 95% interval (100000 resamples, default_rng(920401), one index matrix for all contrasts). Non-inferiority at
  -10 points needs BOTH lower limits above the margin; it is never reported as equivalence. Network-level exact McNemar and the Newcombe
  (1998) method-10 interval are descriptive only. Recomputed numbers are compared with CG's G9_results.json.
--selftest <G8 dir>: checks the Newcombe method-10 implementation against Newcombe (1998) Table III and the network-level McNemar/Holm
  numbers against G8_results.json.
Generic mode (network as unit, families from a JSON spec) is kept from the provisional version.
Input runs: runs/<seed>_<condition>.json with 'scores_hits' = per-network hits out of 64.
Usage: python -X utf8 c11_stats.py --g9 <unpacked G9_all_final_states dir> [out.json]
       python -X utf8 c11_stats.py --selftest <G8 dir experiments/g8_direction_size>
       python -X utf8 c11_stats.py <run dir> <spec.json> [out.json]"""
import sys, os, json, itertools, numpy as np
from math import comb, sqrt
Z = 1.959963984540054
def P(*a): print(*a); sys.stdout.flush()

def mcnemar_exact(f, g):
    n = f + g
    return 1.0 if n == 0 else min(1.0, 2*sum(comb(n, i) for i in range(min(f, g) + 1))/2**n)
def wilson(x, n, z=Z):
    p = x/n; den = 1 + z*z/n; c = (p + z*z/(2*n))/den; hw = z*sqrt(p*(1 - p)/n + z*z/(4*n*n))/den
    return c - hw, c + hw
def newcombe(e, f, g, h, method=10, z=Z):
    """CI for p1 - p2 = (f - g)/n; cells e (both), f (first only), g (second only), h (neither), as in Newcombe (1998)."""
    n = e + f + g + h; p1, p2 = (e + f)/n, (e + g)/n; l2, u2 = wilson(e + f, n, z); l3, u3 = wilson(e + g, n, z)
    den = (e + f)*(g + h)*(e + g)*(f + h); num = e*h - f*g
    if method == 10 and num > 0: num = max(num - n/2, 0.)
    phi = 0. if den == 0 else num/sqrt(den)
    dl2, du2, dl3, du3 = p1 - l2, u2 - p1, p2 - l3, u3 - p2
    d = sqrt(max(dl2**2 - 2*phi*dl2*du3 + du3**2, 0.)); u = sqrt(max(du2**2 - 2*phi*du2*dl3 + dl3**2, 0.))
    return p1 - p2 - d, p1 - p2 + u
def holm(ps):
    order = np.argsort(ps); m = len(ps); out = np.empty(m); run = 0.
    for i, j in enumerate(order): run = max(run, (m - i)*ps[j]); out[j] = min(1., run)
    return out
def signflip(dif):
    dif = np.asarray(dif, float); obs = abs(dif.mean()); S = len(dif)
    flips = np.array(list(itertools.product((1, -1), repeat=S)))
    return float(np.mean(np.abs((flips*dif).mean(1)) >= obs - 1e-12))

def load_runs(run_dir, seeds, conds):
    per = {}
    for c_ in conds:
        rows = []
        for s in seeds:
            rec = json.load(open(os.path.join(run_dir, 'runs', f'{s}_{c_}.json')))
            rows.append(np.array(rec['scores_hits']) == 64)
            assert rec.get('perfect', int(rows[-1].sum())) == int(rows[-1].sum())
        per[c_] = np.array(rows)                      # (n_seeds, nets per seed)
    return per

def contrast(per, x, y):
    a, b = per[x], per[y]; e, f, g, h = (int(v.sum()) for v in (a & b, a & ~b, ~a & b, ~a & ~b)); n = a.size
    lo, hi = newcombe(e, f, g, h, 10); lo8, hi8 = newcombe(e, f, g, h, 8)
    sd = (a.sum(1) - b.sum(1)).tolist()
    return dict(x=x, y=y, n=n, perfect=(int(a.sum()), int(b.sum())), both=e, x_only=f, y_only=g, neither=h, diff=(f - g)/n,
                ci10=(lo, hi), ci8=(lo8, hi8), p_exact=mcnemar_exact(f, g), seed_diff=sd,
                seeds_pos_neg_zero=(sum(v > 0 for v in sd), sum(v < 0 for v in sd), sum(v == 0 for v in sd)), p_signflip_seeds=signflip(sd))

def analyse(per, spec):
    out = {'conditions': {}, 'families': {}, 'noninferiority': []}
    for c_, v in per.items():
        k, n = int(v.sum()), v.size; lo, hi = wilson(k, n)
        out['conditions'][c_] = dict(perfect=k, n=n, wilson95=(lo, hi), by_seed=v.sum(1).tolist())
    for fam in ('primary', 'secondary'):
        rows = [contrast(per, x, y) for x, y in spec.get(fam, [])]
        for r_, ph in zip(rows, holm([r_['p_exact'] for r_ in rows]) if rows else []): r_['p_holm'] = float(ph)
        out['families'][fam] = rows
    M = spec.get('margin', -0.10)
    for x, y in spec.get('noninferiority', []):
        r_ = contrast(per, x, y); r_['margin'] = M; r_['noninferior'] = bool(r_['ci10'][0] > M); out['noninferiority'].append(r_)
    if all(c_ in per for c_ in spec.get('factorial', [])) and len(spec.get('factorial', [])) == 4:
        n0, nb, na, nab = (per[c_].mean() for c_ in spec['factorial'])        # order: none, factor B only, factor A only, both
        out['factorial'] = dict(main_A=((na - n0) + (nab - nb))/2, main_B=((nb - n0) + (nab - na))/2, interaction=(nab - nb) - (na - n0))
    return out

def report(res, spec):
    pts = lambda v: f"{100*v:+.1f}"
    P(" condition   perfect / n   Wilson 95%        by seed")
    for c_, v in res['conditions'].items():
        P(f"   {c_:6s}   {v['perfect']:4d} / {v['n']:3d}   [{100*v['wilson95'][0]:5.1f}, {100*v['wilson95'][1]:5.1f}]   {v['by_seed']}")
    for fam, rows in res['families'].items():
        if not rows: continue
        P(f" {fam} family (exact McNemar, Holm within this family only):")
        P("   contrast     X only/Y only  diff (pts)  Newcombe-10 95%     [method 8]          p exact    p Holm    seeds +/-/0  sign-flip p (descr.)")
        for r_ in rows:
            P(f"   {r_['x']:>5s}-{r_['y']:<5s}    {r_['x_only']:3d}/{r_['y_only']:<3d}     {pts(r_['diff']):>6s}    [{pts(r_['ci10'][0])}, {pts(r_['ci10'][1])}]"
              f"   [{pts(r_['ci8'][0])}, {pts(r_['ci8'][1])}]   {r_['p_exact']:.2e}   {r_['p_holm']:.2e}   {'/'.join(map(str, r_['seeds_pos_neg_zero']))}   {r_['p_signflip_seeds']:.4f}")
    if res['noninferiority']:
        P(f" non-inferiority (margin {100*spec.get('margin', -0.10):+.0f} points on p_X - p_ref; lower 95% limit must exceed it; NOT equivalence):")
        for r_ in res['noninferiority']:
            P(f"   {r_['x']:>5s} vs {r_['y']:<5s}  diff {pts(r_['diff'])}  Newcombe-10 [{pts(r_['ci10'][0])}, {pts(r_['ci10'][1])}]  -> "
              f"{'non-inferior' if r_['noninferior'] else 'non-inferiority NOT shown'}")
    if 'factorial' in res:
        f_ = res['factorial']; P(f" factorial {spec['factorial']} (descriptive, points): main A {pts(f_['main_A'])}, main B {pts(f_['main_B'])}, interaction {pts(f_['interaction'])}")

G9_PRIMARY = [('LT', 'LM'), ('LF', 'LS'), ('LS', 'LM'), ('LF', 'LT')]
G9_SECONDARY = [('LT', 'LSH'), ('LR', 'LM'), ('LM', 'LL'), ('T1', 'LL'), ('FF', 'T1')]
G9_NI = [('LT', 'LF'), ('T1', 'FF'), ('LM', 'LF')]
G9_SEEDS = (91009, 91019, 91033, 91079, 91081, 91097, 91099, 91121, 91127, 91129)
G9_CONDS = ('LL', 'LM', 'LS', 'LT', 'LF', 'LR', 'LSH', 'LI', 'T1', 'FF')

def seed_level(d, boot):
    """G9 frozen protocol, seed blocks as the unit: d = per-seed risk differences (10 values). Paired t 95% interval (df 9) and seed
    bootstrap percentile 95% interval over the given resample index matrix (shared by all contrasts, as frozen)."""
    from scipy.stats import t as student
    d = np.asarray(d, float); S = len(d); m = d.mean(); hw = student.ppf(.975, S - 1)*d.std(ddof=1)/sqrt(S)
    bm = d[boot].mean(1)
    return dict(mean=float(m), t95=(float(m - hw), float(m + hw)), boot95=tuple(float(v) for v in np.quantile(bm, [.025, .975])),
                p_signflip=signflip(d), seeds_pos_neg_zero=(int((d > 0).sum()), int((d < 0).sum()), int((d == 0).sum())), by_seed=d.tolist())

def analyse_g9(per):
    """Seed-level inference is primary (exact sign-flip over the 2^10 sign vectors, Holm within each family); network-level McNemar and the
    Newcombe-10 interval are descriptive only, because the 24 networks of a seed share one training stream and one settle criterion."""
    boot = np.random.default_rng(920401).integers(0, 10, (100000, 10))
    out = dict(conditions={}, families={}, noninferiority=[], descriptive=[], factorial={})
    for c_, v in per.items():
        k, n = int(v.sum()), v.size; lo, hi = wilson(k, n)
        out['conditions'][c_] = dict(perfect=k, n=n, wilson95=(lo, hi), by_seed=v.sum(1).tolist())
    def row(x, y):
        r_ = contrast(per, x, y); r_.update(seed_level((per[x].sum(1) - per[y].sum(1))/per[x].shape[1], boot)); return r_
    for fam, pairs in (('primary', G9_PRIMARY), ('secondary', G9_SECONDARY)):
        rows = [row(x, y) for x, y in pairs]
        for r_, ph, pm in zip(rows, holm([r_['p_signflip'] for r_ in rows]), holm([r_['p_exact'] for r_ in rows])):
            r_['p_signflip_holm'] = float(ph); r_['p_mcnemar_holm'] = float(pm)
        out['families'][fam] = rows
    for x, y in G9_NI:
        r_ = row(x, y); r_['margin'] = -0.10; r_['noninferior'] = bool(r_['t95'][0] > -0.10 and r_['boot95'][0] > -0.10)
        out['noninferiority'].append(r_)
    out['descriptive'].append(row('LI', 'LT'))
    sp = {c_: per[c_].mean(1) for c_ in ('LM', 'LS', 'LT', 'LF')}
    for name, d in (('taught_main', ((sp['LT'] - sp['LM']) + (sp['LF'] - sp['LS']))/2), ('free_main', ((sp['LS'] - sp['LM']) + (sp['LF'] - sp['LT']))/2),
                    ('interaction', (sp['LF'] - sp['LT']) - (sp['LS'] - sp['LM']))):
        out['factorial'][name] = seed_level(d, boot)
    return out

def report_g9(res):
    pts = lambda v: f"{100*v:+6.2f}"; iv = lambda a: f"[{100*a[0]:+6.2f}, {100*a[1]:+6.2f}]"
    P(" condition   perfect / n   Wilson 95%        perfect networks by seed")
    for c_, v in res['conditions'].items():
        P(f"   {c_:4s}   {v['perfect']:4d} / {v['n']:3d}   [{100*v['wilson95'][0]:5.1f}, {100*v['wilson95'][1]:5.1f}]   {v['by_seed']}")
    head = ("   contrast     mean diff   paired t 95%        seed bootstrap 95%   seeds +/-/0   sign-flip p   Holm      |  network level (descriptive):"
            " X only/Y only, McNemar p, Holm, Newcombe-10 95%")
    def line(r_, holm_=True):
        h_ = f"{r_['p_signflip_holm']:.4f}" if holm_ else "  --  "; hm = f"{r_['p_mcnemar_holm']:.2e}" if holm_ else "   --   "
        return (f"   {r_['x']:>4s}-{r_['y']:<4s}   {pts(r_['mean'])}     {iv(r_['t95'])}   {iv(r_['boot95'])}     {'/'.join(map(str, r_['seeds_pos_neg_zero'])):7s}"
                f"     {r_['p_signflip']:.4f}      {h_}    |  {r_['x_only']:3d}/{r_['y_only']:<3d}  {r_['p_exact']:.2e}  {hm}  {iv(r_['ci10'])}")
    for fam, rows in res['families'].items():
        P(f"\n {fam} family (seed blocks; exact sign-flip over 1024 sign vectors; Holm within this family only):"); P(head)
        for r_ in rows: P(line(r_))
    P("\n non-inferiority, margin -10 points on p_X - p_ref: BOTH the paired-t and the bootstrap lower limits must exceed -10 (never equivalence):")
    for r_ in res['noninferiority']:
        P(line(r_, False) + f"   -> {'non-inferior' if r_['noninferior'] else 'non-inferiority NOT shown'}")
    P("\n descriptive only (outside both families):")
    for r_ in res['descriptive']: P(line(r_, False))
    P("\n factorial over LM, LS, LT, LF (seed means of the per-seed contrasts; descriptive):")
    for k, v in res['factorial'].items():
        P(f"   {k:12s} {pts(v['mean'])}   t {iv(v['t95'])}   bootstrap {iv(v['boot95'])}   seeds +/-/0 {'/'.join(map(str, v['seeds_pos_neg_zero']))}")

def compare_g9(res, ref):
    """Compare every recomputed number with CG's G9_results.json; returns the largest absolute differences."""
    worst = dict(cells=True, p_mcnemar=0., p_seed=0., p_seed_holm=0., p_mcnemar_holm=0., t95=0., boot95=0., diff=0., ni_flags=True, factorial=0.)
    rows = res['families']['primary'] + res['families']['secondary'] + res['noninferiority'] + res['descriptive']
    for r_ in rows:
        g = ref['paired'][f"{r_['x']}-{r_['y']}"]
        worst['cells'] &= (r_['x_only'], r_['y_only'], r_['both'], r_['neither']) == (g['first_only'], g['second_only'], g['both'], g['neither'])
        worst['diff'] = max(worst['diff'], abs(r_['mean'] - g['difference']), max(abs(a - b) for a, b in zip(r_['by_seed'], g['seed_differences'])))
        worst['p_mcnemar'] = max(worst['p_mcnemar'], abs(r_['p_exact'] - g['p_exact_mcnemar'])/max(g['p_exact_mcnemar'], 1e-300))
        worst['p_seed'] = max(worst['p_seed'], abs(r_['p_signflip'] - g['p_seed_signflip']))
        worst['t95'] = max(worst['t95'], *(abs(a - b) for a, b in zip(r_['t95'], g['seed_t95'])))
        worst['boot95'] = max(worst['boot95'], *(abs(a - b) for a, b in zip(r_['boot95'], g['seed_boot95'])))
        if 'p_signflip_holm' in r_ and 'p_seed_holm' in g:
            worst['p_seed_holm'] = max(worst['p_seed_holm'], abs(r_['p_signflip_holm'] - g['p_seed_holm']))
            worst['p_mcnemar_holm'] = max(worst['p_mcnemar_holm'], abs(r_['p_mcnemar_holm'] - g['p_mcnemar_holm'])/max(g['p_mcnemar_holm'], 1e-300))
        if 'noninferior' in r_: worst['ni_flags'] &= r_['noninferior'] == g['noninferior_minus10']
    for k, v in res['factorial'].items():
        g = ref['factorial'][k]; worst['factorial'] = max(worst['factorial'], abs(v['mean'] - (g['mean'] if isinstance(g, dict) else g)))
        if isinstance(g, dict) and 'seed_t95' in g:
            worst['factorial'] = max(worst['factorial'], *(abs(a - b) for a, b in zip(v['t95'], g['seed_t95'])), *(abs(a - b) for a, b in zip(v['boot95'], g['seed_boot95'])))
    return worst

if __name__ == '__main__':
    if sys.argv[1] == '--g9':
        g9 = sys.argv[2]; per = load_runs(g9, G9_SEEDS, G9_CONDS); res = analyse_g9(per)
        P("== C11.4: G9 statistics recomputed from the 100 run files (frozen G9 protocol; my own code) =="); report_g9(res)
        ref = json.load(open(os.path.join(g9, 'G9_results.json')))
        P("\n== comparison with CG's G9_results.json (largest absolute differences; p_mcnemar relative) ==")
        P("  ", compare_g9(res, ref))
        if len(sys.argv) > 3: json.dump(res, open(sys.argv[3], 'w'), indent=1)
    elif sys.argv[1] == '--selftest':
        P("== self-test 1: Newcombe (1998) Table III, 95% intervals for p1 - p2 (cells e, f, g, h) ==")
        tab = [((36, 12, 2, 0), 8, (.0569, .3404)), ((36, 12, 2, 0), 10, (.0569, .3404)), ((20, 12, 2, 16), 8, (.0618, .3242)),
               ((20, 12, 2, 16), 10, (.0562, .3292)), ((18, 12, 2, 18), 10, (.0562, .3290)), ((36, 14, 0, 0), 10, (.1528, .4167)),
               ((35, 14, 0, 1), 8, (.1573, .4149)), ((35, 14, 0, 1), 10, (.1461, .4175)), ((18, 14, 0, 18), 10, (.1441, .3963)),
               ((2, 97, 1, 0), 10, (.8721, .9854)), ((1, 97, 1, 1), 8, (.8737, .9850)), ((1, 97, 1, 1), 10, (.8736, .9850))]
        worst = 0.
        for cells, mth, ref in tab:
            lo, hi = newcombe(*cells, method=mth); worst = max(worst, abs(lo - ref[0]), abs(hi - ref[1]))
            P(f"   {cells} method {mth:2d}: [{lo:.4f}, {hi:.4f}]  paper [{ref[0]:.4f}, {ref[1]:.4f}]")
        P(f"   max |difference| = {worst:.5f} -> {'OK' if worst <= 1e-4 else 'FAIL'} (paper prints 4 decimals; in row (1,97,1,1) eh < fg, so method 10 equals"
          " method 8 by definition, yet the paper prints 0.8737 for method 8 and 0.8736 for method 10: a last-digit difference inside the paper)")
        G8 = sys.argv[2]; seeds = (73129, 73139, 73141, 73156, 73167)
        per = load_runs(G8, seeds, ('LL', 'LF', 'FL', 'FF'))
        spec = dict(primary=[('FL', 'LL'), ('FF', 'LF'), ('LF', 'LL'), ('FF', 'FL')], secondary=[('FF', 'LL'), ('LF', 'FL')], factorial=('LL', 'FL', 'LF', 'FF'))
        res = analyse(per, spec)
        P("\n== self-test 2: G8 archive (4 conditions x 5 seeds x 24 networks), against G8_results.json ==")
        report(res, spec)
        ref = json.load(open(os.path.join(G8, 'G8_results.json')))['paired']; worst = 0.; okc = True
        for r_ in res['families']['primary'] + res['families']['secondary']:
            g8 = ref[f"{r_['x']}-{r_['y']}"]
            okc &= (r_['x_only'], r_['y_only'], r_['both'], r_['neither']) == (g8['first_only'], g8['second_only'], g8['both'], g8['neither'])
            worst = max(worst, abs(r_['p_exact'] - g8['p_exact'])/g8['p_exact'])
            if 'p_holm' in g8 and r_ in res['families']['primary']: worst = max(worst, abs(r_['p_holm'] - g8['p_holm'])/g8['p_holm'])
        P(f"   cells identical to G8_results.json: {okc}; max relative difference of exact and Holm p-values: {worst:.1e}")
    else:
        run_dir, spec_path = sys.argv[1:3]; spec = json.load(open(spec_path))
        per = load_runs(run_dir, spec['seeds'], spec['conditions']); res = analyse(per, spec); report(res, spec)
        if len(sys.argv) > 3: json.dump(res, open(sys.argv[3], 'w'), indent=1)
