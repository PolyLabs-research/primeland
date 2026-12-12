"""Display each speed comparison against its own reference implementation."""
import csv
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
ink,muted,light='#15384b','#465f70','#d7e0e4'
rust,teal='#b74821','#00736c'
with (HERE/'scores.csv').open() as f:
    scored=list(csv.DictReader(f))
with (HERE/'legacy.csv').open() as f:
    old=list(csv.DictReader(f))


def current(key,bits,mode):
    r,=[r for r in scored if r['bits']==str(bits) and r['mode']==mode and
            r['reference']=='fixed' and r['measure']=='complete_ns' and r['run']==key]
    return float(r['saved_pct'])


def archived(bits):
    def total(name):
        return sum(int(r['complete_ns']) for r in old if r['bits']==str(bits) and r['mode']==name)
    return 100*(1-total('retain143')/total('archive'))


fig=plt.figure(figsize=(12,5.6))
fig.text(.037,.90,'Which change saves time on an unseen product?',size=19,color=ink,weight='bold')
fig.text(.038,.832,'Complete CPU time saved against the fixed filters in each comparison, including the work after the first window.',size=10.4,color=muted)
ax=fig.add_axes([.306,.199,.63,.557])
ax.spines[:].set_visible(False)
ax.set_xlim(-7.3,18.5)
ax.set_ylim(-.6,3.62)
ax.set_yticks(range(4),['Shift masks in the earlier solver','Shift masks in the first window',
                      'Choose by density and interaction','Choose by density alone'])
ax.set_xticks([-5,0,5,10,15],['−5%','0','5%','10%','15%'])
ax.tick_params(length=0,labelsize=10,pad=8,colors=ink)
ax.set_axisbelow(True)
ax.grid(axis='x',color=light,lw=.8)
ax.axvline(0,c=muted,lw=1)
ax.axhline(1.5,c=light,lw=.9)
for bits,d,color in [(40,.17,teal),(48,-.17,rust)]:
    values=[archived(bits),current('follow',bits,'shift'),current('main',bits,'ratio'),current('main',bits,'density')]
    y=np.arange(4)+d
    ax.barh(y,values,height=.242,color=color,label=f'{bits} bits')
    for v,i in zip(values,y):
        ax.text(v+(.18 if v>0 else -.18),i,f'{v:+.2f}%'.replace('-','−'),ha='left' if v>0 else 'right',
                va='center',color=color,weight='bold',fontsize=9.6)
ax.legend(frameon=False,loc='upper right',ncol=2,fontsize=10,labelcolor=ink)
fig.text(.039,.067,'Each new trial used 65,536 products per width. The earlier multi-window solver was checked separately on 12,288 per width.',size=9.3,color=muted)
fig.savefig(HERE/'decision.png',dpi=180,facecolor='white')
