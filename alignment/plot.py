"""One row of the first grid and pooled capture across the study."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np

root=Path(__file__).resolve().parent
with (root/'summary.csv').open() as file:
    capture={(r['rule'],r['tail']):float(r['capture_pct']) for r in csv.DictReader(file) if r['band']=='all'}

_,_,p,q,_,n,_,high=(root/'inputs.txt').read_text().splitlines()[0].split()
p,q,n,high=map(int,(p,q,n,high))
def mask(r):
    x=np.arange(r)
    return np.isin((x*x-n)%r,x*x%r)
a,b=mask(p),mask(q)
for t in range(p):
    pos=t*q+np.arange(p+q-1)
    prefix=np.r_[0,np.cumsum(a[pos%p]&b[pos%q])]
    counts=prefix[p:]-prefix[:-p]
    if counts.max()>=high:
        break
edges=np.arange(33)*q//32
average=[counts[l:r].mean() for l,r in zip(edges,edges[1:])]

ink,teal,red,grey='#153d54','#00786d','#b94b34','#536873'
fig,(left,right)=plt.subplots(1,2,figsize=(12.4,5.9),gridspec_kw={'width_ratios':[1.12,1]})
fig.subplots_adjust(left=.076,right=.975,top=.72,bottom=.226,wspace=.39)
fig.text(.04,.90,'Neighbouring windows share the same peaks',color=ink,fontsize=20,weight='bold')
fig.text(.04,.826,'Averaging short runs of starts reveals where to look for unusually high or low counts.',color=grey,fontsize=13)
for ax,title in [(left,'One row of 16,649 consecutive starts'),(right,'Share found with 1% of starts per side')]:
    ax.set_title(title,loc='left',color=ink,fontsize=12,weight='bold',pad=12)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=grey,labelsize=10)
    ax.set_axisbelow(True)
left.grid(axis='y',color='#e1e9eb')
left.plot(counts,color='#8cabb9',lw=.85,label='Survivors')
left.stairs(average,edges,color=ink,lw=1.75,baseline=None,label='Group mean')
left.axhline(high,color=red,ls='--',lw=1.4,label='Dense cutoff')
left.set_xlim(0,q)
left.set_xticks([0,4000,8000,12000,16000])
for axis in (left.xaxis,left.yaxis):
    axis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
left.legend(ncol=3,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.115),fontsize=9.5,columnspacing=1.3)
names=['q','shift','eight','centre','both']
y=np.arange(len(names))
right.set_yticks(y,['Longer cycle','Shifted, 32','8 means','32 centres','32 means'])
for side,c,offset in [('sparse',teal,-.17),('dense',red,.17)]:
    sizes=[capture[name,side] for name in names]
    right.barh(y+offset,sizes,height=.296,color=c,label=side.capitalize())
    for j,pct in enumerate(sizes):
        right.text(pct+1.4,j+offset,f'{pct:.2f}%',va='center',color=c,fontsize=9.5)
right.set_ylim(4.56,-.56)
right.set_xlim(0,120)
right.set_xticks([])
right.legend(ncol=2,loc='upper center',bbox_to_anchor=(.42,-.115),frameon=False,fontsize=9.5)
fig.text(.04,.044,f'Left shows the first row reaching the dense cutoff on grid 0 (row {t}, counting from zero). Right pools all 72 grids. The groups use both cycles.',
         color=grey,fontsize=10)
fig.savefig(root/'alignment.png',dpi=165)

from statistics import median
with (root/'bound.csv').open() as file:
    certificates=[{k:int(v) for k,v in row.items()} for row in csv.DictReader(file)]
with (root/'bound_times.csv').open() as file:
    times=list(csv.DictReader(file))
fig,(left,right)=plt.subplots(1,2,figsize=(12.4,5.7))
fig.subplots_adjust(left=.074,right=.97,top=.699,bottom=.25,wspace=.24)
fig.text(.04,.9,'Shorter groups keep the bound useful as the grid grows',color=ink,fontsize=19,weight='bold')
fig.text(.04,.816,'Both methods count every extreme. The extra work of calculating bounds pays off on the largest timed pair.',color=grey,fontsize=12)
x=np.arange(3)
for ax,title in [(left,'Starts certified clear of both extremes'),(right,'Speed relative to a complete scan')]:
    ax.set_title(title,loc='left',color=ink,fontsize=12,weight='bold',pad=12)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=grey,labelsize=10)
    ax.set_xticks(x,['100 million','1 billion','10 billion'])
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e1e9eb')
for k,label,col in [(0,'32 groups per row','#91a9b4'),(1,'Up to √p starts per group',teal)]:
    shares=[]
    for band in range(3):
        rows=certificates[48*band+k:48*(band+1):2]
        shares.append(100*sum(r['safe_both'] for r in rows)/sum(r['starts'] for r in rows))
    bars=left.bar(x+(k-.5)*.38,shares,width=.36,color=col,label=label)
    left.bar_label(bars,labels=[f'{s:.2f}%' for s in shares],padding=4,fontsize=9.4,color=ink)
left.legend(loc='upper center',bbox_to_anchor=(.48,-.13),frameon=False,ncol=2,fontsize=9.6)
left.set_ylim(0,114)
left.set_yticks([0,25,50,75,100])
left.yaxis.set_major_formatter(StrMethodFormatter('{x:.0f}%'))
ratios=[]
for start in (0,24,48):
    def seconds(k):
        return median(median(float(r['total_s']) for r in times if int(r['id'])==i and int(r['adaptive'])==k)
                      for i in range(start,start+3))
    ratios.append(seconds(0)/seconds(1))
bars=right.bar(x,ratios,width=.56,color=[red if r<1 else teal for r in ratios])
right.set_ylim(0,2.14)
right.set_yticks([0,.5,1,1.5,2])
right.yaxis.set_major_formatter(StrMethodFormatter('{x:g}×'))
right.axhline(1,color=ink,ls='--',lw=1.4,zorder=0.5)
right.bar_label(bars,labels=[f'{s:.2f}×' for s in ratios],label_type='center',fontsize=11,color='white',weight='bold')
right.text(.5,-.21,'Above 1× means the shorter groups saved time.',ha='center',transform=right.transAxes,color=grey,fontsize=10)
fig.text(.04,.045,'Each size band has 24 grids. Times use the first prime pair in each band, including setup and verification on one CPU core.',
         fontsize=10,color=grey)
fig.savefig(root/'bound.png',dpi=165)
