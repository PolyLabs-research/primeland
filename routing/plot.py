"""A group frequency, an individual ranking and the corresponding CPU differences."""
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
ink,muted,line='#15384b','#506676','#d7e0e4'
teal,rust='#00736c','#b74821'
mpl.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':muted,
                     'xtick.color':muted,'ytick.color':muted,'font.family':'DejaVu Sans'})


def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


def col(rows,name):
    return np.array([float(r[name]) for r in rows])


def style(ax):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=5)
    ax.grid(axis='y',color=line,lw=.8)
    ax.set_axisbelow(True)


study=read('comparisons.csv')
repeat=read('confirmation.csv')[0]
initial=read('complete.csv')[0]
focus=next(r for r in study if r['bits']==repeat['bits'])
fig=plt.figure(figsize=(11.5,8.2))
fig.text(.075,.942,'Predicting how often a window succeeds',size=21,weight='bold')
fig.text(.075,.9,'3,670,016 ordinary products across seven widths. Each width has the same sample size.',color=muted,size=12)
ax=fig.add_axes([.082,.555,.385,.25])
style(ax)
ax.set_title('Hits per 524,288 products',loc='left',pad=12,weight='bold',size=13)
x=col(study,'bits')
y=col(study,'hits')
ax.plot(x,col(study,'predicted'),lw=2,color=rust,label='Forecast')
ax.scatter(x,y,s=50,edgecolor='white',color=teal,label='Observed',zorder=4)
ax.set(yscale='log',xlim=(71,97),ylim=(95,13700),xticks=[72,76,80,84,88,92,96])
ticks=[125,250,500,1000,2000,4000,8000]
ax.set_yticks(ticks,[f'{v:,}' for v in ticks])
ax.minorticks_off()
ax.legend(loc='upper right',frameon=False,fontsize=10)
ax.set_xlabel('Product width in bits')
ax=fig.add_axes([.574,.555,.38,.25])
style(ax)
ax.set_title('What can size alone recover at 86 bits?',loc='left',pad=12,weight='bold',size=13)
rows=[r for r in read('bins.csv') if r['bits']==focus['bits']][::-1]
x=np.cumsum(col(rows,'products'))*100/float(focus['products'])
y=np.cumsum(col(rows,'hits'))*100/float(focus['hits'])
ax.plot([0,100],[0,100],color=muted,lw=1,ls='--')
ax.plot(x,y,lw=2,color=teal)
u,v=float(focus['scanned_pct']),float(focus['kept_pct'])
ax.scatter([u],[v],marker='D',s=50,facecolor=rust,edgecolor='white',zorder=4)
ax.annotate(f'Table choice\n{u:.0f}% searched\n{v:.0f}% of hits kept',xy=(u,v),xytext=(1,68),
            arrowprops=dict(arrowstyle='-',color=rust),fontsize=10,color=rust)
ax.text(51,27,'Random choice',color=muted,size=10,rotation=24)
ax.text(53,82,'Largest first',color=teal,size=10,rotation=15)
ax.set(xlim=(0,100),ylim=(0,102),xticks=range(0,101,20),yticks=range(0,101,20))
ax.set_xlabel('Share searched (%)')
ax.set_ylabel('Share of hits kept (%)')
fig.text(.075,.423,'CPU saved by choosing when to search at 86 bits',weight='bold',size=14)
fig.text(.075,.382,'Positive favours the table. The bars show uncertainty in microseconds per product.',color=muted)
for i,(key,name) in enumerate([('direct','Against direct FLINT'),('all','Against always scanning')]):
    ax=fig.add_axes([.24+.386*i,.142,.325,.164])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,labelsize=10)
    ax.grid(axis='x',color=line,lw=.8)
    ax.axvline(0,color=ink,lw=1.2,alpha=.52)
    for j,row in enumerate([focus,initial,repeat]):
        field='vs_'+key+'_ns'
        x,l,h=[float(row[field+k])/1000 for k in ('','_low','_high')]
        color=teal if j==0 else rust
        ax.plot([l,h],[2-j]*2,color=color,lw=2)
        ax.scatter([x],[2-j],color=color,s=36,zorder=4)
        ax.annotate(f'{x:+.2f}',xy=(x,2-j),xytext=(10 if j==0 else 0,8),textcoords='offset points',
                    fontsize=10,ha='center',color=ink)
    ax.set(xlim=(-28,6),ylim=(-.4,2.7),xticks=[-25,-20,-15,-10,-5,0,5])
    ax.set_yticks([2,1,0],['Shared work cancelled','First complete run','Larger complete run'] if i==0 else ['','',''])
    ax.set_title(name,size=12,weight='bold',loc='left',pad=4)
fig.text(.075,.048,'Intervals are adjusted within each study except for the first complete run, which uses descriptive 95% intervals.',size=10,color=muted)
fig.text(.075,.022,'Same-width prime factors, generated for the experiment. The timing comparison used one Ryzen AI Max+ 395.',size=10,color=muted)
fig.savefig(HERE/'routing.png',dpi=165)
