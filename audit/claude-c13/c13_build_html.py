"""Build the HTML version of the C13 report from their Markdown (a small subset: headings, lists, tables, fenced code, images,
bold/italic/code). No external Markdown library. Usage: python -X utf8 c13_build_html.py <folder with the .md files>"""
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
    # numeric cells are right-aligned and do not wrap; long text that happens to start with a digit must wrap
    num = lambda j, c: ' class="num"' if j > 0 and re.match(r'^(\*\*)?[\d−+(—]', c) and len(c) <= 64 else (' class="name"' if j == 0 else '')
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

# hero of C13: G11 networks (120) by outcome; "structure suffices" = perfect after projecting every string onto the harmonic of
# its basin (frozen counterfactual). Values from c13_eval_output.txt, sections 2-3 (start: 45 perfect, 99 projected, 6 perfect but not projected).
ROWS = [('Inicio (G7-L)', 45, 60, 15), ('L', 59, 51, 10), ('C', 68, 45, 7), ('H', 80, 34, 6), ('F', 110, 6, 4)]
LEG = ('<p class="leg"><span><i class="s1"></i>perfectas</span><span><i class="s2"></i>fallan, pero su estructura basta con afinar</span>'
       '<span><i class="s3"></i>fallan por estructura</span></p>')
BARS_HTML = ('<figure><figcaption>Las 120 redes de G11 al inicio y tras 200 pasos de cada regla. «La estructura basta»: si cada cuerda se lleva al armónico '
             'de su cuenca, la red resuelve XOR (contrafactual congelado, sin regla de aprendizaje).</figcaption>' + LEG
             + ''.join(f'<div class="bar"><span class="lab"><b>{n}</b></span><span class="stk">'
                       + ''.join(f'<i class="s{k + 1}" style="flex:{v} 0 0"></i>' for k, v in enumerate((a, b, c)) if v)
                       + f'</span><span class="val">{a} · {b} · {c}</span></div>' for n, a, b, c in ROWS)
             + '<p class="note">Casi todos los fallos de L, C y H están en redes cuya estructura bastaría con afinar. De las 35 redes que F resuelve y H no, '
               '30 son así. Recalculado por mí desde las longitudes guardadas de G11.</p></figure>')
DOCS = {
 'C13_g12a_audit_claude.md': dict(
    title='C13 — Auditoría independiente de G12a y evaluación del cierre',
    search='Informe técnico de auditoría, en español, sobre la descomposición exacta de una regla local de aprendizaje logarítmica en una red de osciladores unidos por cuerdas que aprende XOR. Verifica la derivación, reproduce los resultados sobre estados guardados, analiza una comparación geométrica a igual movimiento y separa la afinación a los armónicos de la capacidad de aprender XOR; recomienda cerrar la investigación y reformular el manuscrito. Página de lectura larga con barras apiladas por regla, tablas y enlaces a secciones, al estilo de un informe de revisión científica.',
    kicker='C13 · Auditoría independiente de G12a · 24 dic 2026',
    h1='Decisión: <b>cerrar y reformular.</b> F afina mejor; no está demostrado que aprenda XOR mejor',
    lede='La descomposición de G12a es exacta y todo se reproduce. Pero lo que mide es afinación dentro de cada cuenca, y en G11 casi toda la ventaja de F es terminar de afinar redes cuya estructura ya bastaba.',
    todo=['Derivación correcta: F = A + B con solo los ejemplos activos; toda inversión de signo respecto de L exige conflicto. Promediar los cuatro ejemplos infla B sin cambiar F.',
          'Señales, pasos y evaluaciones de G11 y todas las cifras de G12a reproducidos con código propio (0 decisiones distintas en 5 × 7680 ensayos).',
          'A igual movimiento, en un paso la ventaja de F es sobre todo de dirección; en el entrenamiento de G8 la dirección de L con los tamaños de F logra casi lo mismo.',
          'Una comparación A frente a F desde G11-L mediría otra vez afinación: no es indispensable.'],
    figure=BARS_HTML,
    nav=[('s0', 'Decisión'), ('s1', 'Derivación'), ('s2', 'Reproducción'), ('s3', 'Geometría'), ('s4', 'Afinación y XOR'),
         ('s5', '¿A frente a F?'), ('s6', 'Demostrado'), ('s7', 'Observaciones'), ('s8', 'Límites'), ('s9', 'Archivos')]),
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
.bar{display:grid;grid-template-columns:minmax(0,8.5em) minmax(0,1fr) 7.2em;gap:10px;align-items:center;padding:5px 0;font-size:14px}
.lab b{font-weight:600}.trk{height:14px;position:relative}.trk::after{content:"";position:absolute;inset-block:-4px;inset-inline-start:calc(var(--m) - 1px);width:2px;background:var(--ink);box-shadow:0 0 0 2px var(--soft)}
.trk i{display:block;height:100%;background:var(--bar)}.bar.id .trk i{background:var(--idc)}.bar.f .trk i{background:var(--acc)}.bar.other .trk i{background:var(--idc);opacity:.6}
.val{text-align:end;font-variant-numeric:tabular-nums}.stk{display:flex;gap:2px;height:14px}.stk i{display:block;height:100%;min-width:2px}.s1{background:var(--acc)}.s2{background:var(--bar)}.s3{background:repeating-linear-gradient(135deg,var(--ink) 0 2px,var(--bg) 2px 5px)}.leg{display:flex;flex-wrap:wrap;gap:6px 16px;font-size:13.5px;margin:0 0 8px}.leg span{display:inline-flex;align-items:center;gap:6px}.leg i{display:inline-block;width:14px;height:14px}.note{font-size:13px;color:var(--mut);margin-top:10px}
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
@media(max-width:600px){table{font-size:13px}.bar{grid-template-columns:minmax(0,1fr) 7.2em}.bar .trk,.bar .stk{grid-column:1/-1;grid-row:2}.scroll .name{position:sticky;inset-inline-start:0;width:36vw;background:var(--bg)}main h2{font-size:26px}}"""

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
