"""Elapsed time in the primary panel and the marginal gain at each scale."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np

root=Path(__file__).resolve().parent
def read(prefix):
    with (root/(prefix+'summary.csv')).open() as file:
        return {(r['band'],r['method']):r for r in csv.DictReader(file)}

a,b=read(''),read('repeat-')
ink,teal,grey,slate,red='#153d54','#00786d','#536873','#7497ad','#b94b34'
fig,(left,right)=plt.subplots(1,2,figsize=(12.7,5.8),gridspec_kw={'width_ratios':[1,1.1]})
fig.subplots_adjust(left=.15,right=.963,top=.71,bottom=.226,wspace=.27)
fig.text(.041,.90,'Reflection accounts for most of the time saved',color=ink,fontsize=20,weight='bold')
fig.text(.041,.815,'Testing two blocks together helped at a trillion positions in both experiments. At smaller scales the benefit was less clear.',
         color=grey,fontsize=11.5)
for ax,title in [(left,'Seconds across the first 45 grids'),(right,'Extra time saved by pairing blocks')]:
    ax.set_title(title,loc='left',color=ink,fontsize=12,weight='bold',pad=14)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=grey,labelsize=10)
    ax.set_axisbelow(True)
left.grid(axis='x',color='#e1e9eb')
methods=['fixed','selector','fold','two','map2']
labels=['Fixed width','Prior selector','Reflection','+ two blocks','+ signed map']
bars=left.barh(np.arange(5),[float(a['all',m]['seconds']) for m in methods],
               height=.63,color=[slate,slate,ink,teal,slate])
left.invert_yaxis()
left.set_yticks(np.arange(5),labels)
left.set_xlim(0,10.4)
left.bar_label(bars,fmt='%.2f',padding=4,color=ink,fontsize=10)
left.set_xlabel('Lower is faster',color=grey,labelpad=9,fontsize=10)
right.grid(axis='y',color='#e1e9eb')
right.axhline(0,color=ink,lw=.9)
for panel,dx,col,lab in [(a,-.182,slate,'First 45 grids'),(b,.182,teal,'Next 27 grids')]:
    values=[float(panel[str(k),'two']['saving_vs_fold_pct']) for k in (10,11,12)]
    bars=right.bar(np.arange(3)+dx,values,width=.34,color=col,label=lab)
    right.bar_label(bars,labels=[f'{v:+.2f}%' for v in values],color=ink,padding=3,fontsize=9.5)
right.set_ylim(-7.3,8)
right.set_yticks([-6,-3,0,3,6])
right.yaxis.set_major_formatter(StrMethodFormatter('{x:g}%'))
right.set_xticks(np.arange(3),['10 billion','100 billion','1 trillion'])
right.legend(loc='upper center',bbox_to_anchor=(.47,-.105),ncol=2,frameon=False,fontsize=9.4)
fig.text(.041,.043,'Both additions on the left include reflection. On the right, a positive value means the two-block test beat reflection alone.',
         color=grey,fontsize=10)
fig.savefig(root/'stretches.png',dpi=165)
