"""Build the HTML versions of the C10 documents from their Markdown (a small subset: headings, lists, tables, fenced code, images,
bold/italic/code). No external Markdown library. Usage: python -X utf8 c10_build_html.py <folder with the .md files>"""
import re, sys, os, html as H
ROOT = sys.argv[1] if len(sys.argv) > 1 else '.'
LI = re.compile(r'(\d+\.|-) ')
IMG = re.compile(r'!\[(.*)\]\(([^)\s]+)\)\s*$')

def inline(t):
    t = t.replace('\\|', '\x00P').replace('\\*', '\x00S')
    t = H.escape(t, quote=False)
    t = re.sub(r'`([^`]+)`', r'<code>\1</code>', t)
    t = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', t)
    t = re.sub(r'(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])', r'<em>\1</em>', t)
    return t.replace('\x00P', '|').replace('\x00S', '*')

def ind(s): return len(s) - len(s.lstrip(' '))

def blocks(lines):
    out, i, n = [], 0, len(lines)
    while i < n:
        l = lines[i]
        if not l.strip(): i += 1; continue
        if l.startswith('```'):
            j = i + 1
            while j < n and not lines[j].startswith('```'): j += 1
            out.append(('code', '\n'.join(lines[i + 1:j]))); i = j + 1; continue
        m = IMG.match(l.strip())
        if m: out.append(('img', m.group(1), m.group(2))); i += 1; continue
        m = re.match(r'(#{1,3}) (.*)', l)
        if m: out.append(('h', len(m.group(1)), m.group(2))); i += 1; continue
        if l.startswith('|'):
            j = i
            while j < n and lines[j].startswith('|'): j += 1
            out.append(('table', lines[i:j])); i = j; continue
        m = LI.match(l)
        if m:
            ordered = m.group(1) != '-'; start = int(m.group(1)[:-1]) if ordered else 1; items = []
            while i < n:
                m = LI.match(lines[i])
                if not m or (m.group(1) != '-') != ordered: break
                w = len(m.group(0)); body = [lines[i][w:]]; i += 1
                while i < n:
                    l2 = lines[i]
                    if not l2.strip():
                        k = i
                        while k < n and not lines[k].strip(): k += 1
                        if k < n and ind(lines[k]) >= w: body += [''] * (k - i); i = k; continue
                        break
                    if ind(l2) >= w: body.append(l2[w:]); i += 1; continue
                    break
                items.append(body)
                k = i
                while k < n and not lines[k].strip(): k += 1
                if k > i and k < n and LI.match(lines[k]) and (LI.match(lines[k]).group(1) != '-') == ordered: i = k
            out.append(('list', ordered, start, items)); continue
        para = []
        while i < n and lines[i].strip() and not re.match(r'#{1,3} |\||(\d+\.|-) |```', lines[i]) and not IMG.match(lines[i].strip()):
            para.append(lines[i].strip()); i += 1
        out.append(('p', ' '.join(para)))
    return out

def table(rows):
    cells = [[c.strip() for c in re.split(r'(?<!\\)\|', r.strip())[1:-1]] for r in rows]
    num = lambda j, c: ' class="num"' if j > 0 and re.match(r'^(\*\*)?[\d−+(—]', c) else (' class="name"' if j == 0 else '')
    th = ''.join(f'<th{" class=name" if j == 0 else ""}>{inline(c)}</th>' for j, c in enumerate(cells[0]))
    tb = ''.join('<tr>' + ''.join(f'<td{num(j, c)}>{inline(c)}</td>' for j, c in enumerate(r)) + '</tr>' for r in cells[2:])
    return f'<div class="scroll"><table><thead><tr>{th}</tr></thead><tbody>{tb}</tbody></table></div>'

def render(bs):
    out = []
    for b in bs:
        if b[0] == 'h':
            lvl, t = b[1], b[2]
            if lvl == 1: continue                        # the hero carries the title
            m = re.match(r'(\d)\. ', t)
            idattr = f' id="s{m.group(1)}"' if (lvl == 2 and m) else ''
            out.append(f'<h{lvl}{idattr}>{inline(t)}</h{lvl}>')
        elif b[0] == 'p': out.append(f'<p>{inline(b[1])}</p>')
        elif b[0] == 'table': out.append(table(b[1]))
        elif b[0] == 'code': out.append(f'<pre><code>{H.escape(b[1], quote=False)}</code></pre>')
        elif b[0] == 'img': out.append(f'<figure class="fig"><img src="{H.escape(b[2])}" alt="{H.escape(b[1])}" loading="lazy"><figcaption>{inline(b[1])}</figcaption></figure>')
        else:
            _, ordered, start, items = b; tag = 'ol' if ordered else 'ul'
            lis = []
            for body in items:
                sub = blocks(body)
                if sub and sub[0][0] == 'p': lis.append('<li>' + inline(sub[0][1]) + render(sub[1:]) + '</li>')
                else: lis.append('<li>' + render(sub) + '</li>')
            st = f' start="{start}"' if ordered and start != 1 else ''
            out.append(f'<{tag}{st}>' + ''.join(lis) + f'</{tag}>')
    return ''.join(out)

# hero of C10: one-step phase drop from L's states (G8), L direction, F's total motion (values from c10_data_check / c10_frame_check outputs)
BARS = [('LL', 'el paso propio de L, sin igualar', 0.123, 'ref'), ('LPs', 'peso según el estado libre (parte P)', 0.146, 'free'),
        ('LCfs', 'solo ejemplos con estado libre poco tenso', 0.363, 'free'), ('LM', 'ganancia común por red', 0.482, 'ref'),
        ('LFperm', 'tamaños de F barajados a igual distancia', 0.497, 'other'), ('LP', '× (φ′/k)², lado derecho de la identidad', 0.505, 'id'),
        ('LW', '× peso medio de F en la cuerda', 0.567, 'id'), ('LE', '× 1/(1−r²), lado izquierdo de la identidad', 0.572, 'id'),
        ('LF', 'tamaño de F', 0.921, 'f'), ('LTs', 'peso según el estado con maestro', 0.959, 'f')]
BARS_HTML = ('<figure><figcaption>Caída media de fase en un paso desde los estados de L (G8), con la dirección de L y el mismo movimiento total que F. '
             'La línea vertical marca la ganancia común (LM).</figcaption>'
             + ''.join(f'<div class="bar {k}"><span class="lab"><b>{n}</b> {d}</span><span class="trk"><i style="width:{v/1.0*100:.1f}%"></i></span>'
                       f'<span class="val">{v:.2f}°</span></div>' for n, d, v, k in BARS)
             + '<p class="note">Post hoc, un solo paso, 480 estados × 65 enlaces. En gris azulado, las variantes que aplican la identidad o el peso medio por cuerda; '
               'en azul, las que usan el peso por ejemplo de F.</p></figure>')
DOCS = {
 'C10_astra_audit_claude.md': dict(
    title='C10 — Auditoría de G5–G8',
    search='Informe técnico de auditoría, en español, sobre una red de osciladores unidos por cuerdas elásticas que aprende XOR. Comprueba una identidad matemática y varios experimentos y concluye que la explicación debe reformularse. Página de lectura larga con una gráfica de barras de controles, tablas de resultados y enlaces a secciones, al estilo de un informe de revisión científica.',
    kicker='C10 · Auditoría adversarial independiente de G5–G8 · explicación de Astra · 24 dic 2026',
    h1='Veredicto: <b>reformular</b>. La identidad es exacta, pero no explica cómo reparte F sus correcciones',
    lede='Las matemáticas y los números de Astra se reproducen. Lo que informa en los tamaños de F es el estado de los extremos con el maestro, no una ganancia por cuerda.',
    todo=['Mantener la identidad como propiedad exacta de la cuerda en sus armónicos.',
          'Quitar del manuscrito la afirmación de que la identidad explica la ventaja de F.',
          'Presentar el mecanismo como hipótesis apoyada en un paso. El diseño de G9 (no ejecutado, requiere permiso) está en <a href="G9_design_draft.html">G9_design_draft</a>; el fundamento matemático, en <a href="C10b_taught_state_math.html">C10b</a>.'],
    figure=BARS_HTML,
    nav=[('s0', 'Veredicto'), ('s1', 'Matemáticas'), ('s2', 'Experimentos'), ('s3', 'Refutación'), ('s4', 'Clasificación'),
         ('s5', 'Prueba'), ('s6', 'Negativos'), ('s7', 'Limitaciones'), ('s8', 'Archivos')]),
 'C10b_taught_state_math.md': dict(
    title='C10b — Fundamento de la ponderación por el estado con maestro',
    search='Nota matemática, en español, que complementa una auditoría sobre una red de osciladores con cuerdas que aprende XOR. Explica por qué pesar cada ejemplo según el estado con maestro afina las cuerdas y el peso del estado libre no, separando lo demostrado de lo observado. Página de lectura larga con fórmulas en texto, tablas y figuras.',
    kicker='C10b · Complemento de C10 · fundamento matemático · 24 dic 2026',
    h1='El estado con maestro informa por <b>un signo</b>: si el maestro baja o sube la energía de la cuerda',
    lede='P, F y T son una misma familia de contrastes que solo difiere en una potencia de ρ = D_s/D_t. Dentro de cada cuenca, ρ > 1 exactamente cuando el empujón afina la cuerda.',
    todo=['Demostrado: la familia C_α, las descomposiciones de Itakura–Saito y la equivalencia ρ > 1 ⟺ empujón hacia el armónico.',
          'Observado en un paso, post hoc: el factor con maestro mejora, el libre empeora; invertido o barajado no sirve.',
          'Sin demostrar: que esto cause la ventaja en entrenamiento. Eso es lo que debe decidir G9.'],
    figure='<figure><img src="figures/fig4_rejilla_ab.png" alt="Rejilla de pesos por ejemplo" loading="lazy"><figcaption>Un paso desde los estados de L (G8), con la dirección de L y el movimiento total de F. Subir el exponente del estado con maestro ayuda; subir el del estado libre perjudica.</figcaption></figure>',
    nav=[('s0', 'Resumen'), ('s1', 'La ponderación'), ('s2', 'Relación con F'), ('s3', 'Estado libre'), ('s4', 'Qué aporta'),
         ('s5', 'Física'), ('s6', 'Un paso'), ('s7', 'Demostrado y no')]),
 'G9_design_draft.md': dict(
    title='G9 — Diseño propuesto (borrador)',
    search='Borrador de protocolo experimental, en español, para probar en entrenamiento completo si un factor de la regla logarítmica explica su ventaja en una red de osciladores con cuerdas que aprende XOR. Incluye condiciones, reglas exactas, estadística, criterios de decisión y una tabla de localidad. Página de lectura larga con tablas y un bloque de código.',
    kicker='G9 · Diseño propuesto · borrador no congelado y no ejecutado · 24 dic 2026',
    h1='¿Causa el factor con maestro la ventaja de F <b>en entrenamiento</b>?',
    lede='Factorial 2×2 sobre los dos factores del peso de F, con la dirección de L y el movimiento total fijos, más controles de especificidad y una regla local. 10 semillas nuevas × 24 redes por rama.',
    todo=['No se ha ejecutado nada: el diseño es para evaluarlo juntos.',
          'Necesita permiso explícito: usa controles no locales y una regla nueva (T1).',
          'Contrastes principales: LT*−LM* y LF−LS*, con márgenes fijados de antemano.'],
    figure=None,
    nav=[('s0', 'Resumen'), ('s1', 'Hipótesis'), ('s2', 'Condiciones'), ('s3', 'Reglas'), ('s4', 'Protocolo'), ('s5', 'Estadística'),
         ('s6', 'Localidad'), ('s7', 'Decisión'), ('s8', 'Qué añade'), ('s9', 'Decisiones')]),
}
CSS = """:root{color-scheme:light dark;--bg:light-dark(#ffffff,#0d0e18);--ink:light-dark(#14110f,#ebebf2);--mut:light-dark(#596070,#a6abbb);--line:light-dark(#dde1e8,#2b2e40);--acc:light-dark(#1d2bd8,#9aa2ff);--soft:light-dark(#f1f3f8,#151829);--bar:light-dark(#c4c9d4,#454a5e);--idc:light-dark(#7f8aa3,#7d86a3)}
:root[data-theme=light]{color-scheme:light}:root[data-theme=dark]{color-scheme:dark}
*{box-sizing:border-box;min-width:0}
body{margin:0;background:var(--bg);color:var(--ink);font:16.5px/1.6 Inter,system-ui,sans-serif;overflow-x:clip}
pre,.scroll{overflow-x:auto}.scroll a{flex:none}code{overflow-wrap:anywhere;font-size:.9em;background:var(--soft);padding:0 .25em;border-radius:3px}html{scroll-padding-top:72px}
pre{background:var(--soft);padding:12px 14px;border-radius:6px;font-size:13.5px;line-height:1.45}pre code{background:none;padding:0;overflow-wrap:normal}
h1,h2,h3{font-family:Spectral,Georgia,serif;font-weight:500;line-height:1.1;margin:0}
a{color:var(--acc)}
header{background:var(--soft);border-bottom:1px solid var(--line)}
.hero{max-width:1240px;margin:0 auto;padding:40px 20px 32px;display:grid;grid-template-columns:minmax(0,5fr) minmax(0,6fr);gap:40px;align-items:center}
.hero.solo{grid-template-columns:minmax(0,1fr);max-width:880px}
.kick{color:var(--mut);font-size:14px;margin:0 0 14px}
.hero h1{font-size:clamp(32px,4.4vw,50px);line-height:1.05}
.hero h1 b{font-weight:500;color:var(--acc)}
.lede{font-size:17px;margin:18px 0 0;max-width:34em}
.todo{margin:18px 0 0;padding:0;list-style:none;font-size:15.5px}.todo li{padding:6px 0;border-top:1px solid var(--line)}
figure{margin:0}figcaption{font-size:14px;color:var(--mut);margin:8px 0 12px}
.hero figure img,figure.fig img{display:block;max-width:100%;height:auto;border:1px solid var(--line);border-radius:6px;background:#fff}
figure.fig{margin:22px 0}
.bar{display:grid;grid-template-columns:minmax(0,15em) minmax(0,1fr) 3.4em;gap:10px;align-items:center;padding:5px 0;font-size:14px}
.lab b{font-weight:600}.trk{height:14px;background:linear-gradient(to right,transparent calc(48.2% - 1px),var(--ink) calc(48.2% - 1px),var(--ink) 48.2%,transparent 48.2%)}
.trk i{display:block;height:100%;background:var(--bar)}.bar.id .trk i{background:var(--idc)}.bar.f .trk i{background:var(--acc)}.bar.f b,.bar.f .val{color:var(--acc)}
.val{text-align:end;font-variant-numeric:tabular-nums}.note{font-size:13px;color:var(--mut);margin-top:10px}
nav{position:sticky;top:0;z-index:2;background:var(--bg);border-bottom:1px solid var(--line)}
nav .scroll{display:flex;gap:4px;max-width:1240px;margin:0 auto;padding:6px 16px}
nav a{color:var(--ink);text-decoration:none;font-size:14px;padding:10px 10px;border-radius:6px;white-space:nowrap}nav a:hover,nav a:focus-visible{background:var(--soft);outline:2px solid var(--acc)}
main{max-width:880px;margin:0 auto;padding:12px 20px 80px}
main h2{font-size:30px;margin:52px 0 14px;padding-top:18px;border-top:2px solid var(--ink)}
main h3{font-size:22px;margin:30px 0 10px}
main p,main li{max-width:46em}main ul,main ol{padding-inline-start:1.3em}main li{margin:4px 0}
strong{font-weight:600}
table{border-collapse:collapse;font-size:14.5px;margin:14px 0;min-width:100%}
th,td{text-align:start;vertical-align:top;padding:7px 10px;border-bottom:1px solid var(--line)}th{font-weight:600;border-bottom:2px solid var(--ink)}
td.num{text-align:end;font-variant-numeric:tabular-nums;white-space:nowrap}
@media(max-width:900px){nav{position:static}.hero{grid-template-columns:minmax(0,1fr);gap:28px;padding-top:28px}}
@media(max-width:600px){table{font-size:13px}.bar{grid-template-columns:minmax(0,1fr) 3.4em}.bar .trk{grid-column:1/-1;grid-row:2}.scroll .name{position:sticky;inset-inline-start:0;width:36vw;background:var(--bg)}main h2{font-size:26px}}"""

for src, cfg in DOCS.items():
    L = open(os.path.join(ROOT, src), encoding='utf8').read().split('\n')
    bs = blocks(L); body = render(bs)
    nav = cfg['nav'] or [(f"s{m.group(1)}", ' '.join(m.group(2).split()[:3]).rstrip(',:.'))
                         for b in bs if b[0] == 'h' and b[1] == 2 for m in [re.match(r'(\d)\. (.*)', b[2])] if m]
    navh = ''.join(f'<a href="#{a}">§{a[1]} {H.escape(t)}</a>' for a, t in nav)
    todo = ''.join(f'<li>{t}</li>' for t in cfg['todo'])
    fig = cfg['figure'] or ''
    page = f'''<!DOCTYPE html>
<html lang="es"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{H.escape(cfg['title'])}</title>
<meta name="claude:search" content="{H.escape(cfg['search'])}">
<link rel="preconnect" href="https://fonts.googleapis.com"><link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;600&family=Spectral:wght@500&display=swap" rel="stylesheet">
<style>
{CSS}
</style></head><body>
<header><div class="hero{'' if fig else ' solo'}">
<div>
<p class="kick">{cfg['kicker']}</p>
<h1>{cfg['h1']}</h1>
<p class="lede">{cfg['lede']}</p>
<ul class="todo">{todo}</ul>
</div>
{fig}
</div></header>
<nav><div class="scroll">{navh}</div></nav>
<main>{body}</main>
</body></html>'''
    dst = os.path.join(ROOT, src[:-3] + '.html')
    open(dst, 'w', encoding='utf8', newline='\n').write(page)
    print(f"{dst}: {len(page.encode('utf8'))} bytes; {body.count('<table>')} tables; {body.count('<h2')} h2; {body.count('<figure')} figures; {body.count('<pre>')} code")
