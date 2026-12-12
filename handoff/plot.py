"""Plot complete timings against the prediction fixed before sparse replacements."""
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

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
    ax.tick_params(length=0,pad=6)
    ax.grid(axis='y',color=line,lw=.8)
    ax.yaxis.set_major_formatter(PercentFormatter(100,decimals=0))
    ax.set_axisbelow(True)


def measured(ax,x,rows):
    y=col(rows,'total_pct')
    lo=col(rows,'total_pct_low')
    hi=col(rows,'total_pct_high')
    ax.errorbar(x,y,yerr=[y-lo,hi-y],fmt='o',ms=6,ecolor=ink,elinewidth=1.5,
                mfc=teal,mec='white',mew=.8,capsize=3,zorder=5)
    return y


def predict(b,w):
    def costs(source):
        r,=[r for r in study if r['source']==source and int(r['bits'])==b]
        a,f,o,t=[float(r[k]) for k in ('scan_ns','shift_scan_ns','total_ns','shift_total_ns')]
        return a+(o+t-a-f)/2,a-f
    (p,d),(q,e)=costs('close'),costs('ordinary')
    return 100*((1-w)*d+w*e)/((1-w)*p+w*q)


study=read('summary.csv')
sparse=read('sparse-results.csv')
fig=plt.figure(figsize=(11,8.3))
fig.text(.075,.952,'How much time do faster masks save?',size=21,weight='bold')
fig.text(.075,.913,'CPU time saved by shifting short masks, compared with looking them up again.',color=muted,size=12)
ax=fig.add_axes([.081,.575,.876,.26])
style(ax)
ax.set_title('Ordinary prime pairs',loc='left',pad=10,weight='bold',size=14)
r=[row for row in study if row['source']=='ordinary']
x=col(r,'bits')
ax.plot(x,col(r,'scan_pct'),color=rust,marker='.',lw=1.9)
y=measured(ax,x,r)
ax.plot(x,y,lw=1.8,color=teal)
ax.text(99,32,'Scan only',weight='bold',color=rust)
ax.text(73,8.5,'Complete answer',weight='bold',color=teal)
peak=np.argmax(y)
ax.annotate(f'{y[peak]:.2f}% at {x[peak]:.0f} bits',xy=(x[peak],y[peak]),xytext=(50,21.5),
            color=teal,weight='bold',arrowprops=dict(arrowstyle='-',color=teal))
ax.set(xlim=(22,130),ylim=(-3,43),yticks=range(0,41,10),xticks=[24,32,40,48,56,64,72,80,96,112,128])
ax.set_xlabel('Product width in bits',labelpad=7)
fig.text(.075,.443,'Replacing a few close pairs with ordinary pairs',size=14,weight='bold')
fig.text(.075,.41,'The curve predicts the complete saving from the first trial. The dots are new timings.',color=muted)
for i,b in enumerate([80,128]):
    ax=fig.add_axes([.081+i*.47,.163,.405,.176])
    style(ax)
    rows=[r for r in sparse if int(r['bits'])==b]
    n=int(rows[0]['block_size'])
    xx=col(rows,'ordinary')
    assert np.allclose(predict(b,xx/n),col(rows,'predicted_pct'))
    grid=np.linspace(0,4,301)
    ax.axhline(1,color=muted,lw=1,ls=(0,(3,3)))
    ax.plot(grid,predict(b,grid/n),color=rust,lw=2)
    y=measured(ax,xx,rows)
    for k,v in zip(xx,y):
        dx,dy=(7,0) if k==0 else ((0,13) if k<4 else (-8,12))
        ax.annotate(f'{v:.2f}%',xy=(k,v),xytext=(dx,dy),textcoords='offset points',
                    color=teal,weight='bold',size=10,ha='left' if k==0 else 'center')
    ax.set_title(f'{b} bits',loc='left',size=12,pad=7,weight='bold')
    ax.set(xlim=(-.11,4.16),ylim=(-.15,10),yticks=[0,2,4,6,8,10],xticks=[0,1,2,3,4])
    ax.set_xlabel(f'Ordinary pairs per {n:,} products',labelpad=6)
fig.text(.075,.056,'Whiskers show adjusted 95% intervals for complete timings. Dashed lines mark 1% savings.',size=10,color=muted)
fig.text(.075,.03,'Synthetic products on one Ryzen AI Max+ 395. Close pairs were selected to finish in the first window.',size=10,color=muted)
fig.savefig(HERE/'handoff.png',dpi=165)
