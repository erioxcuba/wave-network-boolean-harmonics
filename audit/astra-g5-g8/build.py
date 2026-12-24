from pathlib import Path
import numpy as np,json
a=np.load('compact.npz')
g={r:a['archive_angles'][a['arm']==r].max(1).tolist() for r in ('LL','LF','FL','FF')}
bars=''
for r,w in g.items():
 n=sum(z<45 for z in w)
 bars+=f'<b>{r}</b><div class="track"><div class="bar {r.lower()}" id="b{r}" style="width:{100*n/120}%"></div></div><b id="n{r}">{n} / 120</b>'
Path('Astra_G5_G8.html').write_text(Path('report.html.in').read_text().replace('__ANGLES__',json.dumps(g)).replace('__BARS__',bars))
print('initial positive',((((-1)**np.searchsorted([28.68003288,46.57590796,64.7127328,82.9366924],a['initial_lengths'][:120,:64])).reshape(-1,4,16).prod(1))>0).sum())
