"""Plot individual timings so median comparisons show the underlying scatter."""
import csv
from pathlib import Path
from statistics import median
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
ink,muted,teal,blue='#113b54','#516b7a','#00766d','#799aae'
def read(file):
    with (root/file).open() as f:
        return list(csv.DictReader(f))

data=read('follow.csv')+read('extra.csv')
cases=[('20','1.18'),('3','2.23'),('25','5.41')]
fig=plt.figure(figsize=(11.8,5.5),facecolor='white')
fig.text(.052,.91,'Peak memory and elapsed time on three trillion-position grids',
         color=ink,weight='bold',size=16)
fig.text(.052,.855,'Each grid has about one trillion starts. The labels show the larger prime divided by the smaller one.',
         color=muted,size=10.5)
left=fig.add_axes([.085,.235,.36,.49])
right=fig.add_axes([.57,.235,.38,.49])
for j,(key,name,col) in enumerate([('prior','Published jump table',blue),('narrow','Batches with bounded histograms',teal)]):
    for k,(ident,label) in enumerate(cases):
        x=k+(j-.5)*.36
        sample=[r for r in data if r['band']=='12' and r['id']==ident and r['method']==key]
        rss=median(int(r['peak_kib']) for r in sample)/1024
        time=[float(r['seconds']) for r in sample]
        left.bar(x,rss,color=col,width=.33,label=name if not k else None)
        left.text(x,rss+9,f'{rss:.1f}',ha='center',color=ink,size=9.5)
        right.scatter([x+.045*(i-(len(time)-1)/2) for i in range(len(time))],time,
                      color=col,edgecolors='white',linewidth=.6,s=45,zorder=3)
        mid=median(time)
        right.plot([x-.145,x+.145],[mid,mid],color=ink,lw=1.4,zorder=4)
for ax,title in [(left,'Median peak resident memory (MiB)'),(right,'All measured times (seconds)')]:
    ax.set_title(title,color=ink,size=12,weight='bold',pad=16)
    ax.spines[:].set_visible(False)
    ax.grid(axis='y',color='#e1eaee')
    ax.set_axisbelow(True)
    ax.set_xlim(-.52,2.52)
    ax.set_xticks(range(3),[v+'×' for _,v in cases])
    ax.tick_params(length=0,colors=muted,pad=6)
left.set_ylim(0,1.17*max(b.get_height() for b in left.patches))
right.set_ylim(bottom=0)
fig.legend(loc='lower center',bbox_to_anchor=(.5,.088),ncol=2,frameon=False,labelcolor=ink)
fig.text(.5,.05,'Each dot is one run. The dark lines mark medians. All methods returned identical histograms on each grid.',
         color=muted,size=9.5,ha='center')
fig.savefig(root/'memory.png',dpi=170)
