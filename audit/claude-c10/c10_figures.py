"""C10 - figures for the audit (static PNG + SVG, each with the CSV of the plotted numbers).
Reads only the verification outputs and the archived G8 runs; no training, no network integration.
Usage: python -X utf8 c10_figures.py <G8 dir experiments/g8_direction_size> <outdir>
Inputs expected in the working directory: c10_controlA_summary.json, c10_taught_state_summary.json, c10_eval_check_output.txt
Palette and mark specs: categorical slots, ordinal blue ramp and inks of the reference palette (validated with its validator)."""
import sys, os, re, csv, json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.ticker import FuncFormatter
from scipy.optimize import brentq

G8, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID, AXIS, SURF = '#191919', '#666666', '#e7e7e7', '#c2c2c2', '#ffffff'
S1, S2, S3, S4 = '#257de0', '#f47230', '#00b894', '#f2a600'      # categorical slots 1-4
ORD = ['#0f4a96', '#257de0', '#84b9f3']                          # ordinal blue ramp (650, 450, 250)
MUTED = '#a8a8a8'                                                # de-emphasis gray
plt.rcParams.update({'font.family': ['Segoe UI', 'DejaVu Sans', 'Arial'], 'font.size': 9.5, 'axes.edgecolor': AXIS,
                     'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK,
                     'axes.linewidth': 0.8, 'svg.fonttype': 'none', 'figure.dpi': 100})
comma = lambda v, nd=2: f"{v:.{nd}f}".replace('.', ',')
fmt_axis = FuncFormatter(lambda v, _: (f"{v:g}").replace('.', ','))

def style(ax, grid_axis='x'):
    for side in ('top', 'right'): ax.spines[side].set_visible(False)
    ax.grid(True, axis=grid_axis, color=GRID, linewidth=0.8); ax.set_axisbelow(True)
    ax.tick_params(length=0)

def title(fig, t, sub):
    h = fig.get_size_inches()[1]
    fig.text(0.012, 1 - 0.12/h, t, ha='left', va='top', fontsize=12, fontweight='semibold', color=INK)
    fig.text(0.012, 1 - 0.40/h, sub, ha='left', va='top', fontsize=9, color=INK2)
def sci(v):
    m, e = f"{v:.1e}".split('e'); sup = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
    return f"{m.replace('.', ',')}·10{str(int(e)).translate(sup)}"

def note(fig, t):
    fig.text(0.012, 0.012, t, ha='left', va='bottom', fontsize=7.8, color=INK2)

def save(fig, name, rows, header):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=200, facecolor=SURF, metadata={'Software': None})
    fig.savefig(os.path.join(OUT, name + '.svg'), facecolor=SURF, metadata={'Date': None})
    with open(os.path.join(OUT, name + '.csv'), 'w', newline='', encoding='utf8') as f:
        w = csv.writer(f); w.writerow(header); w.writerows(rows)
    plt.close(fig)

def rounded_hbars(ax, ys, vals, h, colors, r_px=4):
    """Horizontal bars from 0: 4 px rounded data-end, square at the baseline (limits must already be set)."""
    ax.figure.canvas.draw(); bb = ax.get_window_extent()
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    rx, ry = r_px*(x1 - x0)/bb.width, r_px*abs(y1 - y0)/bb.height
    for y, v, c in zip(ys, vals, colors):
        if v == 0: continue
        left, w = min(0, v), abs(v)
        rr = min(rx, w/2)
        ax.add_patch(FancyBboxPatch((left, y - h/2), w, h, boxstyle=f"round,pad=0,rounding_size={rr}", mutation_aspect=ry/rx,
                                    facecolor=c, edgecolor='none', zorder=2))
        base = (0, y - h/2) if v > 0 else (v + w - rr, y - h/2)
        ax.add_patch(Rectangle(base if v > 0 else (-rr, y - h/2), rr, h, facecolor=c, edgecolor='none', zorder=2))

# ---------------------------------------------------------------- Fig 2: one-step weighting controls
cA = json.load(open('c10_controlA_summary.json')); ts = json.load(open('c10_taught_state_summary.json'))
def grid(tag, k): return ts[tag]['grid'][k]['A'][0]
def spec(tag, k): return ts[tag]['specificity'][k]['A'][0] if 'A' in ts[tag]['specificity'][k] else ts[tag]['specificity'][k]['A_mean']
rows1 = [  # label, G8 (LL states), G7 (L states), uses the taught factor with its original association
    ('ρ = D_s/D_t', grid('LL', '-1,1'), grid('L', '-1,1'), True),
    ('solo empujones que bajan D: 1[D_t < D_s]', spec('LL', '1[D_t<D_s] (inward pushes only)'), spec('L', '1[D_t<D_s] (inward pushes only)'), True),
    ('1/D_t: factor del estado con maestro', grid('LL', '0,1'), grid('L', '0,1'), True),
    ('1/D_t²: regla T (LTs de C10)', grid('LL', '0,2'), grid('L', '0,2'), True),
    ('1/(D_s·D_t): F (LF)', cA['LL']['LF'][0], cA['L']['LF'][0], True),
    ('1/(1−r²) por cuerda (LE)', cA['LL']['LE'][0], cA['L']['LE'][0], False),
    ('peso medio de F por cuerda (LW)', cA['LL']['LW'][0], cA['L']['LW'][0], False),
    ('1/D_t barajado entre los 4 ejemplos', spec('LL', '1/D_t permuted among the 4 examples'), spec('L', '1/D_t permuted among the 4 examples'), False),
    ('tamaños de F barajados (LFperm)', cA['LL']['LFperm'][0], cA['L']['LFperm'][0], False),
    ('peso 1: ganancia común (LM)', cA['LL']['LM'][0], cA['L']['LM'][0], False),
    ('1/D_s: factor del estado libre', grid('LL', '1,0'), grid('L', '1,0'), False),
    ('1/D_s²: parte P de G6', grid('LL', '2,0'), grid('L', '2,0'), False),
    ('L con su tamaño propio (LL)', cA['LL']['LL'][0], cA['L']['LL'][0], False),
    ('D_t: factor invertido', spec('LL', 'D_t (reversed taught factor, (0,-1))'), spec('L', 'D_t (reversed taught factor, (0,-1))'), False),
    ('D_t/D_s = 1/ρ', spec('LL', '1/rho = D_t/D_s, (1,-1)'), spec('L', '1/rho = D_t/D_s, (1,-1)'), False),
    ('solo empujones que suben D: 1[D_t > D_s]', spec('LL', '1[D_t>D_s] (outward pushes only)'), spec('L', '1[D_t>D_s] (outward pushes only)'), False),
]
rows1.sort(key=lambda r: -r[1])
n = len(rows1); ys = np.arange(n)[::-1]
fig = plt.figure(figsize=(8.6, 7.2)); ax = fig.add_axes([0.37, 0.10, 0.58, 0.80]); style(ax)
ax.set_xlim(-0.95, 1.62); ax.set_ylim(-0.7, n - 0.3)
rounded_hbars(ax, ys, [r[1] for r in rows1], 0.56, [S1 if r[3] else MUTED for r in rows1])
ax.scatter([r[2] for r in rows1], ys, s=34, color=INK, edgecolor=SURF, linewidth=1.6, zorder=4)
ax.axvline(0, color=AXIS, linewidth=1, zorder=1)
lm = cA['LL']['LM'][0]
ax.axvline(lm, color=INK2, linewidth=1.5, linestyle=(0, (6, 4)), zorder=3)
ax.text(lm + 0.02, n - 0.45, f"LM {comma(lm)}°", color=INK2, fontsize=8.5, va='center')
for y, r in zip(ys, rows1):
    v = r[1]; xt = v + (0.035 if v >= 0 else -0.035)
    xt = max(xt, r[2] + 0.06) if v >= 0 else min(xt, r[2] - 0.06)
    if v >= 0 and xt < lm + 0.02 and xt + 0.13 > lm: xt = lm + 0.03
    ax.text(xt, y, comma(v), va='center', ha='left' if v >= 0 else 'right', fontsize=8.5, color=INK)
ax.set_yticks(ys); ax.set_yticklabels([r[0] for r in rows1], fontsize=9, color=INK)
ax.xaxis.set_major_formatter(fmt_axis); ax.set_xlabel('caída media de la fase de transmisión en un paso (°)')
title(fig, 'Qué tamaño de paso afina: un paso con la dirección de L y el mismo movimiento total que F',
      'Barras: estados de G8 (rama LL) · puntos: estados de G7 (rama L) · azul: el peso usa el estado con maestro con su asociación original')
note(fig, 'Post hoc, un solo paso desde estados guardados (4 instantes × 120 redes), sin realimentación. La métrica mide afinado hacia el armónico, no avance en la tarea.\n'
          'Fuentes: c10_taught_state_summary.json y c10_controlA_summary.json.')
save(fig, 'fig2_un_paso_pesos', [(r[0], round(r[1], 4), round(r[2], 4), int(r[3])) for r in rows1],
     ['peso', 'caida_fase_G8_LL', 'caida_fase_G7_L', 'usa_factor_con_maestro'])

# ---------------------------------------------------------------- Fig 1: projection decomposition (final networks)
txt = open('c10_eval_check_output.txt', encoding='utf8').read().splitlines()
def counts(prefix):
    line = next(l for l in txt if l.strip().startswith(prefix))
    body = line.split(':', 1)[1]
    ll = int(re.search(r'\bLL (\d+)', body).group(1)); l_ = int(re.search(r'(?<![A-Z])L (\d+)', body).group(1))
    return ll, l_
rows2 = [('sin proyectar (longitudes finales)', 'strict networks:'), ('proyección completa al armónico', 'projected to the harmonic of each basin:'),
         ('todas menos la cuerda ref→salida', 'everything except ref->output'), ('solo la fase de s y de B', 'phase only, s and B'),
         ('solo las 48 cuerdas del lado de entrada', 'inputs (48'), ('solo las cuerdas de entrada m = 2', 'input-side m=2 only'),
         ('solo las cuerdas m = 2', 'm=2 strings only'), ('Re final + i·Im del armónico', 'project_im'), ('solo el término propio s', 'self only'),
         ('solo las cuerdas de entrada m ≥ 3', 'input-side m>=3 only'), ('todas a mitad de camino', 'halfdist'), ('solo las cuerdas m ≥ 3', 'm>=3 strings only'),
         ('solo la fase de s', 'phase of s only'), ('solo Im s', 'Im(s) only'), ('solo la cuerda ref→salida', 'ref->output string only'),
         ('solo las cuerdas oculta→salida', 'hidden->output strings only'), ('solo las 17 cuerdas de salida', 'output (17'),
         ('Re del armónico + i·Im final', 'project_re'), ('solo el módulo de s y de B', 'modulus only'), ('solo la fase de B', 'phase of B only'),
         ('solo el acoplamiento B', 'cross only'), ('longitudes iniciales proyectadas (sin entrenar)', 'projected initial lengths')]
data2 = [(lab, *counts(pre)) for lab, pre in rows2]
base_ll, base_l = data2[0][1], data2[0][2]
order = [0] + sorted(range(1, len(data2)), key=lambda i: -(data2[i][1] + data2[i][2]))
data2 = [data2[i] for i in order]
n = len(data2); ys = np.arange(n)[::-1]
fig = plt.figure(figsize=(8.6, 7.4)); ax = fig.add_axes([0.37, 0.09, 0.58, 0.82]); style(ax)
ax.set_xlim(-3, 123); ax.set_ylim(-0.7, n - 0.3)
for y, (lab, a, b) in zip(ys, data2):
    ax.plot([a, b], [y, y], color=AXIS, linewidth=2, solid_capstyle='round', zorder=2)
ax.scatter([d[1] for d in data2], ys, s=44, color=S1, edgecolor=SURF, linewidth=1.8, zorder=4, label='LL (G8): L con su tamaño propio')
ax.scatter([d[2] for d in data2], ys, s=95, facecolor='none', edgecolor=S2, linewidth=2, zorder=5, label='L (G7)')
for xv in (base_ll,):
    ax.axvline(xv, color=INK2, linewidth=1.5, linestyle=(0, (6, 4)), zorder=1)
ax.text(base_ll + 1.2, -0.55, f"sin proyectar, LL {base_ll}", color=INK2, fontsize=8.5, va='bottom')
for y, (lab, a, b) in zip(ys[:2], data2[:2]):
    lo, hi = sorted((a, b)); ax.text(hi + 2.5, y, f"{a} / {b}", va='center', fontsize=8.5, color=INK)
ax.set_yticks(ys); ax.set_yticklabels([d[0] for d in data2], fontsize=9, color=INK)
ax.set_xlabel('redes perfectas de 120 (criterio estricto de 45°, arranques de la semilla 99)')
ax.legend(loc='lower right', frameon=False, fontsize=8.5, handletextpad=0.3)
title(fig, 'Qué parte de la proyección al armónico rescata a L',
      'Redes finales de L proyectadas, total o parcialmente, al armónico de su cuenca (integrador propio con impedancias exactas)')
note(fig, 'Post hoc. s = término propio, B = acoplamiento de cada cuerda. Fuente: c10_eval_check_output.txt (§2.3 de C10).')
save(fig, 'fig1_proyeccion', [(d[0], d[1], d[2]) for d in data2], ['intervencion', 'perfectas_LL_G8', 'perfectas_L_G7'])

# ---------------------------------------------------------------- Fig 3: detuning of the input-side m=2 strings over training (G8)
T, rho_, w, eta, gam = 30.65, 0.1, 3.0, 25/16, 0.25
C = T + 1j*w*rho_*eta; q = np.sqrt(rho_*(w**2 - 1j*w*gam)/C); q = -q if q.imag > 0 else q
k, kap = q.real, -q.imag; half = np.pi/k; lam0 = 2*np.pi*np.sqrt(T/rho_)/w
def J(L): a, b = k*L, kap*L; return .5*(np.cos(a)*np.sinh(b)/kap + np.cosh(b)*np.sin(a)/k)
cuts = np.array([brentq(J, (m + .3)*half, (m + .7)*half, xtol=1e-13) for m in range(1, 10)]); cuts = cuts[(cuts > 14) & (cuts < 178)]
basin = lambda L: np.searchsorted(cuts, L) + 1
SEEDS8 = (73129, 73139, 73141, 73156, 73167); ITS = (0, 49, 99, 199, 499)
rows3 = []; series = {}
for rule in ('LL', 'FL', 'LF', 'FF'):
    med = []
    for it in ITS:
        eps = []
        for s in SEEDS8:
            z = np.load(os.path.join(G8, 'runs', f'{s}_{rule}.npz'))
            l = z['L_final'] if it == 'final' else z[f'pre_update_{it}_L']
            li = l[:, :48]; mk = basin(li) == 2
            eps.append((np.abs(li - half*basin(li))/lam0)[mk])
        med.append(float(np.median(np.concatenate(eps))))
    series[rule] = med
    rows3 += [(rule, x, m) for x, m in zip(ITS, med)]
xs = list(ITS)
fig = plt.figure(figsize=(8.6, 5.0)); ax = fig.add_axes([0.10, 0.14, 0.60, 0.72]); style(ax, 'y')
cols = {'LL': S1, 'FL': S2, 'LF': S3, 'FF': S4}
names = {'LL': 'LL (L)', 'FL': 'FL (dirección de F, tamaño de L)', 'LF': 'LF (dirección de L, tamaño de F)', 'FF': 'FF (F)'}
for rule in ('LL', 'FL', 'LF', 'FF'):
    ax.plot(xs, series[rule], color=cols[rule], linewidth=2, solid_capstyle='round', solid_joinstyle='round', zorder=3)
    ax.scatter(xs, series[rule], s=30, color=cols[rule], edgecolor=SURF, linewidth=1.5, zorder=4)
ax.set_yscale('log'); ax.set_xlim(-10, 510)
yl = {r: series[r][-1] for r in series}; yl['FF'] = yl['FF']*0.45; yl['LF'] = yl['LF']*2.2
for r in series:
    ax.annotate(f"{names[r]}  {sci(series[r][-1])}", xy=(499, series[r][-1]), xytext=(530, yl[r]),
                textcoords='data', fontsize=8.3, color=INK, va='center', annotation_clip=False,
                arrowprops=dict(arrowstyle='-', color=AXIS, linewidth=0.8, shrinkA=0, shrinkB=4))
ax.set_xticks(xs); ax.set_xticklabels(['0', '49', '99', '199', '499'])
ax.set_xlabel('actualizaciones de entrenamiento'); ax.set_ylabel('mediana de |ℓ − ℓ_m| / λ0 (escala log)')
title(fig, 'Las cuerdas de entrada del armónico 2 se afinan despacio con L y quedan desafinadas',
      'G8: cuerdas del lado de entrada en la cuenca m = 2, 5 semillas × 24 redes, instantes guardados antes de cada actualización')
note(fig, 'LF y FF llegan al punto fijo de las tablas interpoladas (≈ 9·10⁻⁷ λ0), no al armónico analítico. Fuente: runs/*.npz de G8 (a51e9ad).')
save(fig, 'fig3_desafinado_m2', rows3, ['rama', 'actualizacion', 'mediana_eps_lambda0'])

# ---------------------------------------------------------------- Fig 4: the (a,b) grid of per-example weights D_s^-a D_t^-b
fig = plt.figure(figsize=(8.6, 4.9)); ax = fig.add_axes([0.10, 0.14, 0.62, 0.70]); style(ax, 'y')
rows4 = []
for a, c in zip((0, 1, 2), ORD):
    v = [grid('LL', f'{a},{b}') for b in (0, 1, 2)]; v7 = [grid('L', f'{a},{b}') for b in (0, 1, 2)]
    ax.plot((0, 1, 2), v, color=c, linewidth=2, zorder=3, solid_capstyle='round')
    ax.scatter((0, 1, 2), v, s=34, color=c, edgecolor=SURF, linewidth=1.6, zorder=4)
    ax.text(2.06, v[-1], f"a = {a}" + ("  (sin factor libre)" if a == 0 else "  (1/D_s)" if a == 1 else "  (1/D_s²)"), va='center', fontsize=8.5, color=INK)
    rows4 += [(a, b, round(x, 4), round(y, 4)) for b, x, y in zip((0, 1, 2), v, v7)]
for (a, b, lab, dx, dy) in ((0, 0, 'L (LM)', -0.05, 0), (1, 1, 'F', 0.04, 0.05), (2, 0, 'P', -0.05, 0), (0, 2, 'T', -0.05, 0.07)):
    ax.text(b + dx, grid('LL', f'{a},{b}') + dy, lab, fontsize=8.8, fontweight='semibold', color=INK, ha='left' if dx > 0 else 'right', va='center' if dy == 0 else 'baseline')
ax.set_xticks((0, 1, 2)); ax.set_xticklabels(['b = 0\n(sin factor con maestro)', 'b = 1\n(1/D_t)', 'b = 2\n(1/D_t²)'])
ax.set_xlim(-0.42, 2.05); ax.set_ylim(0, 1.45); ax.yaxis.set_major_formatter(fmt_axis)
ax.set_ylabel('caída media de fase en un paso (°)')
title(fig, 'Peso por ejemplo D_s^−a · D_t^−b: subir b ayuda, subir a perjudica',
      'Dirección de L, tamaños igualados al movimiento total de F; estados de G8 (rama LL)')
note(fig, 'Post hoc, un paso. Fuera de la rejilla: ρ = D_s/D_t (a = −1, b = 1) da 1,35° y ρ² 1,16°. Fuente: c10_taught_state_summary.json.')
save(fig, 'fig4_rejilla_ab', rows4, ['a_exponente_libre', 'b_exponente_con_maestro', 'caida_fase_G8_LL', 'caida_fase_G7_L'])

# ---------------------------------------------------------------- Fig 5: relative-contrast family C_alpha
al = [1., .5, 0., -.5, -1., -1.5, -2.]
A = [ts['LL']['alpha_family'][str(x)][0] for x in al]; B = [ts['LL']['alpha_family'][str(x)][1] for x in al]
fig = plt.figure(figsize=(8.6, 4.9)); ax = fig.add_axes([0.10, 0.14, 0.66, 0.70]); style(ax, 'y')
for vals, c, lab in ((B, S2, 'dirección propia'), (A, S1, 'dirección de L')):
    ax.plot(al, vals, color=c, linewidth=2, zorder=3, solid_capstyle='round')
    ax.scatter(al, vals, s=34, color=c, edgecolor=SURF, linewidth=1.6, zorder=4)
    ax.text(-2.08, vals[-1], f"{lab}  {comma(vals[-1])}", va='center', fontsize=8.5, color=INK)
for x, lab in ((1., 'P'), (0., 'F'), (-1., 'T')):
    ax.axvline(x, color=GRID, linewidth=1, zorder=1); ax.text(x, 2.45, lab, ha='center', fontsize=9, fontweight='semibold', color=INK)
ax.axhline(0, color=AXIS, linewidth=1, zorder=1)
ax.set_xlim(1.1, -2.05); ax.set_ylim(-0.25, 2.55); ax.xaxis.set_major_formatter(fmt_axis); ax.yaxis.set_major_formatter(fmt_axis)
ax.set_xlabel('α en C_α = ⟨((D_t/D_s)^α − 1)/α⟩   (← más peso al estado libre · más peso al estado con maestro →)')
ax.set_ylabel('caída media de fase en un paso (°)')
title(fig, 'Familia de contrastes relativos: P (α = 1), F (α = 0), T (α = −1)',
      'Tamaños igualados al movimiento total de F; estados de G8 (rama LL)')
note(fig, 'Post hoc, un paso. Peso por ejemplo w_α = D_s^−(1+α) · D_t^−(1−α). Fuente: c10_taught_state_summary.json.')
save(fig, 'fig5_familia_alfa', [(x, round(a_, 4), round(b_, 4)) for x, a_, b_ in zip(al, A, B)], ['alpha', 'direccion_L', 'direccion_propia'])

# ---------------------------------------------------------------- Fig 6: where each weighting puts its weight (input-side m=2 strings, G8 LL states)
zb = ts['part3']['LL']['z_bins']; bins = ['z_s < 0,1', '0,1 ≤ z_s < 0,5', 'z_s ≥ 0,5']; rules = ['L', 'P', 'F', 'T']
share = np.array([[zb[i][5][r] for i in range(3)] for r in rules]); inward = np.array([[zb[i][6][r] for i in range(3)] for r in rules])
fig = plt.figure(figsize=(9.2, 4.9))
ax1 = fig.add_axes([0.11, 0.24, 0.35, 0.56]); ax2 = fig.add_axes([0.61, 0.24, 0.35, 0.56])
for ax in (ax1, ax2): style(ax)
yr = np.arange(4)[::-1]; gap = 0.004
for i, r in enumerate(rules):
    left = 0
    for j in range(3):
        wv = share[i, j]
        ax1.barh(yr[i], max(wv - gap, 0), left=left + (gap/2 if j else 0), height=0.56, color=ORD[j], edgecolor='none', zorder=2)
        if wv > 0.12: ax1.text(left + wv/2, yr[i], f"{100*wv:.0f} %", ha='center', va='center', fontsize=8, color='#ffffff' if j < 2 else INK)
        left += wv
ax1.set_yticks(yr); ax1.set_yticklabels(['L (peso 1)', 'P (1/D_s²)', 'F (1/(D_s·D_t))', 'T (1/D_t²)'], color=INK)
ax1.set_xlim(0, 1); ax1.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{100*v:.0f} %"))
ax1.set_title('Dónde cae el empujón pesado de cada regla,\nsegún la posición libre z_s', fontsize=9.5, color=INK, loc='left')
from matplotlib.patches import Patch
ax1.legend(handles=[Patch(facecolor=ORD[j], edgecolor='none', label=bins[j]) for j in range(3)], loc='upper left', bbox_to_anchor=(0, -0.10),
           ncol=3, frameon=False, fontsize=8.3, handlelength=1.0, handletextpad=0.4, columnspacing=1.2)
ax1.set_ylim(-0.6, 3.5)
cols6 = [S1, S2, S3, S4]; yb = np.arange(3)[::-1]
for i, r in enumerate(rules):
    if r == 'L': ax2.scatter(inward[i], yb, s=105, facecolor='none', edgecolor=cols6[i], linewidth=2, zorder=5, label='L (peso 1)')
    else: ax2.scatter(inward[i], yb, s=46, color=cols6[i], edgecolor=SURF, linewidth=1.8, zorder=4, label={'P': 'P (1/D_s²)', 'F': 'F', 'T': 'T (1/D_t²)'}[r])
ax2.axvline(0.5, color=INK2, linewidth=1.5, linestyle=(0, (6, 4)), zorder=1)
ax2.set_yticks(yb); ax2.set_yticklabels(bins, color=INK); ax2.set_xlim(0.2, 1.0); ax2.set_ylim(-0.6, 2.6)
ax2.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{100*v:.0f} %"))
ax2.set_title('Parte de ese empujón que va hacia el armónico,\ndentro de cada tramo', fontsize=9.5, color=INK, loc='left')
ax2.legend(loc='upper left', frameon=False, fontsize=8.3, ncol=4, handletextpad=0.2, columnspacing=1.0, bbox_to_anchor=(0, -0.10))
title(fig, 'Por qué el peso del estado libre no afina y el del estado con maestro sí',
      'Cuerdas de entrada m = 2, estados de G8 (rama LL), ejemplos con maestro activo; z = 0 es el modo poco tenso, z = 1 el tenso')
note(fig, 'Exacto: desde z_s, un empujón hacia el armónico mueve z como mucho z_s. P pone su peso donde z_s ≈ 0 y, dentro de cada tramo, apunta como L; F y T no.\n'
          'Post hoc. Fuente: c10_taught_state_summary.json (parte 3).')
save(fig, 'fig6_reparto_por_z', [(r, b, round(share[i, j], 4), round(inward[i, j], 4)) for i, r in enumerate(rules) for j, b in enumerate(bins)],
     ['regla', 'tramo_z_s', 'fraccion_del_empujon_pesado', 'fraccion_hacia_el_armonico_en_el_tramo'])
print('figures written to', OUT, sorted(os.listdir(OUT)))
