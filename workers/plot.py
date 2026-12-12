"""Compare medians and show how work was distributed in the timed probes."""
import csv
from pathlib import Path
from statistics import median
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
ink,muted,teal,blue,orange='#103b56','#516b7a','#00766d','#7899b1','#c26a2c'
def read(file):
    with (root/file).open() as f:
        return list(csv.DictReader(f))

rows=read('comparison.csv')
probes=read('probe.csv')
fig=plt.figure(figsize=(12.0,5.6),facecolor='white')
fig.text(.053,.91,'Letting workers take the next available chunk',size=17,color=ink,weight='bold')
fig.text(.053,.85,'The independent version divides the starting phases into chunks of 1,024. Each worker merges its histogram once.',size=10.5,color=muted)
left=fig.add_axes([.073,.245,.392,.476])
right=fig.add_axes([.568,.245,.395,.476])
for j,(name,label,col) in enumerate([('prior','Full table',blue),('bounded','Shared batches',orange),('1024','Independent',teal)]):
    for k,ident in enumerate(['20','3','25']):
        x=k+(j-1)*.26
        data=[float(r['seconds']) for r in rows if r['id']==ident and r['method']==name]
        mid=median(data)
        left.bar(x,mid,width=.237,color=col,label=label if k==0 else None)
        left.text(x,mid+.13,f'{mid:.2f}',ha='center',color=ink,size=8.7)
left.set_ylim(0,max(float(r['seconds']) for r in rows)*1.14)
left.set_xticks(range(3),['1.18×','2.23×','5.41×'])
left.set_xlabel('Ratio of the two grid primes',color=muted,labelpad=7)
left.set_title('Median seconds per trillion-position grid',color=ink,size=11.5,weight='bold',pad=16)
left.legend(loc='lower center',bbox_to_anchor=(.5,-.39),frameon=False,labelcolor=ink,ncol=3,fontsize=9,columnspacing=1.0,handlelength=1.1)
for name,col,shape,label in [('static',blue,'s','Assigned in advance'),('dynamic',teal,'o','Next available')]:
    data=[(int(r['thread']),int(r['phases'])) for r in probes if r['method']==name]
    right.scatter([i+1 for i,v in data],[v/1000 for i,v in data],s=36,marker=shape,color=col,label=label)
right.set_xlim(.3,16.7)
right.set_xticks([1,4,8,12,16])
right.set_ylim(bottom=0)
right.set_xlabel('Worker number',color=muted,labelpad=7)
right.set_title('Thousands of phases per worker, 2.23× grid',size=11.5,color=ink,weight='bold',pad=16)
right.legend(loc='lower center',bbox_to_anchor=(.5,-.39),frameon=False,labelcolor=ink,ncol=2,fontsize=9)
for ax in (left,right):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e1eaee')
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,colors=muted,pad=5)
fig.text(.055,.024,'Left, three complete trials per method and grid. Right, one separate instrumented run per schedule. Every histogram agreed.',size=9,color=muted)
fig.savefig(root/'workers.png',dpi=175)
