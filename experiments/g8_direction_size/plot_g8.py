from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
d=json.loads((p/'G8_results.json').read_text());a=d['summary'];rr=['LL','LF','FL','FF'];x=np.arange(4);colors=['#56916b','#e3a155','#b98a48','#3479bb']
fig,ax=plt.subplots(1,3,figsize=(12,4.3),layout='constrained')
y=np.array([a[r]['perfect'] for r in rr])*100/120
ax[0].bar(x,y,color=colors,width=.65)
for i,r in enumerate(rr):
    ax[0].text(i,y[i]+3,f"{a[r]['perfect']}/120",ha='center',fontsize=9)
    ax[0].scatter(i+np.linspace(-.14,.14,5),np.array(a[r]['by_seed'])*100/24,s=17,c='black',alpha=.7)
ax[0].set(ylim=(0,114),ylabel='Perfect networks (%)',title='XOR outcome')
ax[1].plot([0,1],[y[0],y[1]],'o-',label='L direction',color='#56916b')
ax[1].plot([0,1],[y[2],y[3]],'o-',label='F direction',color='#3479bb')
ax[1].set(ylim=(0,105),ylabel='Perfect networks (%)',title='Factorial comparison',xticks=[0,1],xticklabels=['L magnitude','F magnitude']);ax[1].legend(frameon=False,fontsize=9,loc='lower right')
ax[2].bar(x,[a[r]['damped_d'] for r in rr],color=colors,width=.65);ax[2].axhline(.01,color='gray',ls='--',lw=1)
ax[2].set(yscale='log',ylabel='Mean distance / nominal λ',title='Harmonic concentration')
for i in (0,2):ax[i].set_xticks(x,rr)
for aa in ax:aa.spines[['top','right']].set_visible(False);aa.grid(axis='y',alpha=.18)
fig.suptitle('G8 — direction × magnitude exchange, five fresh paired seeds',fontsize=13)
fig.savefig(p/'G8_summary.png',dpi=180)
