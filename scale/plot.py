"""Generate the scale comparison from the saved per-pair summaries."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

root=Path(__file__).resolve().parent
with (root/'summary.csv').open() as file:
    pairs=[row for row in csv.DictReader(file) if row['ratio']!='all']
ink,teal,grey,slate='#153d54','#00786d','#536873','#7497ad'
fig,(left,right)=plt.subplots(1,2,figsize=(12.4,5.85))
fig.subplots_adjust(left=.091,right=.97,top=.713,bottom=.25,wspace=.35)
fig.text(.04,.9,'Counting extremes is fastest when the primes are close',color=ink,fontsize=19,weight='bold')
fig.text(.04,.818,'The refined method checks fewer than two starts in a thousand individually in every group of three grids.',
         color=grey,fontsize=12)
x=np.arange(3)
for ax,title in [(left,'Starts checked individually per million'),(right,'Speed relative to the faster full scan')]:
    ax.set_title(title,loc='left',color=ink,fontsize=12,weight='bold',pad=12)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=grey,labelsize=10)
    ax.set_xticks(x,[f"{float(r['ratio']):.2f}" for r in pairs[:3]])
    ax.set_xlabel('Ratio of the larger prime to the smaller prime',color=grey,labelpad=9,fontsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e1e9eb')
for i,(label,col) in enumerate([('100 billion',slate),('1 trillion',teal)]):
    part=pairs[i*3:i*3+3]
    single=[1e6*int(r['individual'])/int(r['starts']) for r in part]
    speed=[float(r['best_scan_over_refine']) for r in part]
    for ax,values,fmt in [(left,single,'{:,.0f}'),(right,speed,'{:.2f}×')]:
        bars=ax.bar(x+(i-.5)*.39,values,width=.36,color=col,label=label)
        ax.bar_label(bars,labels=[fmt.format(v) for v in values],padding=4,fontsize=9.5,color=ink)
left.set_ylim(0,1210)
left.yaxis.set_major_formatter(mpl.ticker.StrMethodFormatter('{x:,.0f}'))
right.set_ylim(0,14.5)
right.yaxis.set_major_formatter(mpl.ticker.StrMethodFormatter('{x:g}×'))
right.axhline(1,color=ink,zorder=.5,ls='--',lw=1.2)
fig.legend(*left.get_legend_handles_labels(),loc='lower left',bbox_to_anchor=(.032,.008),
           frameon=False,ncol=2,fontsize=10)
fig.text(.353,.044,'Each bar pools three products for a single prime pair. All counts matched both full scans.',
         fontsize=10,color=grey)
fig.savefig(root/'scale.png',dpi=165)
