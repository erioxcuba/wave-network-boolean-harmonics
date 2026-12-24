from pathlib import Path
import numpy as np,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
d=json.loads((root/'G7_results.json').read_text())
rules=d['rules']; a=d['summary']; colors=['#45926b','#dc8537','#8469bd','#2e77aa','#437b80']
fig,ax=plt.subplots(1,3,figsize=(12,4.1),layout='constrained')
xx=np.arange(len(rules))
y=[a[r]['perfect'] for r in rules]
ax[0].bar(xx,np.array(y)/120*100,color=colors,width=.67)
for i,v in enumerate(y):ax[0].text(i,v/120*100+3,f'{v}/120',ha='center',fontsize=9)
for i,r in enumerate(rules):
    ax[0].scatter(i+np.linspace(-.16,.16,5),np.array(a[r]['by_seed'])/24*100,s=17,c='black',alpha=.7,zorder=3)
ax[0].set(ylim=(0,116),ylabel='Perfect networks (%)',title='Functional XOR learning')
ax[0].text(.04,.99,'Dots: individual seeds',transform=ax[0].transAxes,fontsize=8,va='top')
y=[a[r]['damped_d'] for r in rules]
ax[1].bar(xx,y,color=colors,width=.67)
ax[1].axhline(.01,color='gray',ls='--',lw=1)
ax[1].set(yscale='log',ylabel='Mean distance / nominal λ',title='Harmonic organization')
y=[a[r]['changed_basins']/7800*100 for r in rules]
ax[2].bar(xx,y,color=colors,width=.67)
for i,v in enumerate(y):ax[2].text(i,v+1,f'{v:.1f}%',ha='center',fontsize=9)
ax[2].set(ylim=(0,max(y)+10),ylabel='Links in a different basin (%)',title='Final basin membership')
for aa in ax:aa.set_xticks(xx,rules);aa.spines[['top','right']].set_visible(False);aa.grid(axis='y',alpha=.18)
fig.suptitle('G7: five fresh paired seeds, fixed native update gains',fontsize=13)
fig.savefig(root/'G7_summary.png',dpi=180)
