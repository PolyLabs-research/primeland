"""Observed rates and model predictions for the fresh fixed-p check."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from run import ROOT,fixed,records,read

rows=records(fixed(),ROOT/'fixed-times.csv','fixed-')
pairs=read(ROOT/'fixed-pairs.csv')
averages=read(ROOT/'fixed-summary.csv')[:5]
ink,teal,grey,slate,red='#153d54','#00786d','#536873','#7497ad','#b94b34'
fig,(a,b)=plt.subplots(1,2,figsize=(12.6,6))
fig.subplots_adjust(left=.083,right=.961,top=.717,bottom=.238,wspace=.29)
fig.text(.043,.902,'The ratio gives a trend. The longer cycle predicts the exceptions.',color=ink,fontsize=18,weight='bold')
fig.text(.043,.825,'Checks per million starts on 120 new grids, holding the smaller prime and its pattern fixed within each series.',
         fontsize=11.8,color=grey)
for ax,title in [(a,'Eight sets of five prime pairs'),(b,'How close were the predictions?')]:
    ax.set_title(title,loc='left',color=ink,fontsize=12,weight='bold',pad=12)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=grey,labelsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e1e9eb')
x=np.arange(5)
for j in range(8):
    line=pairs[j*5:j*5+5]
    a.plot(x,[float(r['ppm']) for r in line],marker='o',markersize=3,lw=1.2,color=slate,alpha=.54)
a.plot(x,[float(r['avg_ppm']) for r in averages],marker='o',lw=2.8,color=ink,label='Average over the eight sets')
a.set_xticks(x,['1.11','1.56','2.52','4.00','6.25'])
a.yaxis.set_major_formatter(mpl.ticker.StrMethodFormatter('{x:,.0f}'))
a.set_ylim(bottom=0)
a.set_xlabel('Ratio of larger prime to smaller prime',color=grey,labelpad=8,fontsize=10)
for ax in [b.xaxis,b.yaxis]:
    ax.set_major_formatter(mpl.ticker.StrMethodFormatter('{x:,.0f}'))
b.set_xscale('log')
b.set_yscale('log')
b.set_xlim(36,7200)
b.set_ylim(36,7200)
b.plot([36,7200],[36,7200],ls='--',lw=1.1,color=ink,zorder=1)
b.minorticks_off()
ticks=[50,100,250,500,1000,2500,5000]
for ax in [b.xaxis,b.yaxis]:
    ax.set_ticks(ticks)
    ax.set_major_formatter(mpl.ticker.StrMethodFormatter('{x:,.0f}'))
for k,label,c,mark in [('both','Shuffle both',red,'o'),('keep','Keep the longer cycle',teal,'o')]:
    b.scatter([r['ppm'] for r in rows],[r[k] for r in rows],s=18,alpha=.73,
              linewidths=0,color=c,marker=mark,label=label,zorder=2)
b.set_xlabel('Observed checks per million',color=grey,labelpad=8,fontsize=10)
b.set_ylabel('Predicted checks per million',color=grey,labelpad=8,fontsize=10)
for ax in [a,b]:
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.202),frameon=False,ncol=2,fontsize=9.8)
fig.text(.043,.025,'Each pale line averages three products per prime pair. The right panel shows individual grids on logarithmic axes. The diagonal is perfect agreement.',
         fontsize=9.6,color=grey)
fig.savefig(ROOT/'ratio.png',dpi=165)
