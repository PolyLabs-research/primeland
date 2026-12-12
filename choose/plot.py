"""Width choices and a comparison charging identical times for identical widths."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

root=Path(__file__).resolve().parent
with (root/'choices.csv').open() as f:
    rows=list(csv.DictReader(f))
with (root/'summary.csv').open() as f:
    pooled=list(csv.DictReader(f))[-1]
ink,teal,grey,slate,red='#153d54','#00786d','#536873','#7497ad','#b94b34'
fig,(left,right)=plt.subplots(1,2,figsize=(12.7,5.95),gridspec_kw={'width_ratios':[1,1.06]})
fig.subplots_adjust(left=.069,right=.965,top=.72,bottom=.224,wspace=.42)
fig.text(.04,.902,'The selector usually picks the fastest width. The time saving is small.',color=ink,fontsize=17.5,weight='bold')
fig.text(.04,.816,'All methods counted the same extreme windows on 75 fresh grids. Each outer block can be split into pieces of 64.',
         color=grey,fontsize=11.7)
for ax,title in [(left,'Which width won on each grid?'),(right,'Total time with a shared cost per width')]:
    ax.set_title(title,loc='left',color=ink,fontsize=12,weight='bold',pad=14)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=grey,labelsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color='#e1e9eb')
widths=[256,512,1024,2048]
y=np.arange(4)
for key,dx,color,label in [('fastest',-.18,slate,'Measured fastest'),('cycle_width',.18,teal,'Selected')]:
    v=[sum(int(r[key])==w for r in rows) for w in widths]
    bars=left.barh(y+dx,v,height=.31,color=color,label=label)
    left.bar_label(bars,padding=4,color=ink,fontsize=10)
left.set_yticks(y,[f'{w:,}' for w in widths])
left.set_ylim(3.55,-.55)
left.set_xlim(0,48)
left.legend(loc='upper center',bbox_to_anchor=(.48,-.112),frameon=False,ncol=2,fontsize=9.4)
labels=['Always 512','Always 1,024','By size band','Automatic','Best in hindsight']
names=['512','1024','band','replay_cycle','best']
values=[float(pooled['s_'+k]) for k in names]
bars=right.barh(np.arange(5),values,height=.61,color=[slate,slate,slate,teal,ink])
right.invert_yaxis()
right.set_xlim(0,11.75)
right.set_yticks(np.arange(5),labels)
right.set_xlabel('Seconds across all 75 grids',color=grey,labelpad=9,fontsize=10)
right.bar_label(bars,labels=[f'{v:.3f}' for v in values],padding=4,color=ink,fontsize=10)
fig.text(.04,.034,'The selector chose the fastest width on 68 grids. The right panel uses the same measured cost for each use of a width on a grid, plus selection time.',
         fontsize=9.6,color=grey)
fig.savefig(root/'choices.png',dpi=165)
