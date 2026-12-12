"""Two independent panels, using saved rates and capture counts."""
import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.ticker import PercentFormatter

root=Path(__file__).resolve().parent
def read(name):
    with (root/name).open() as f:
        return list(csv.DictReader(f))

summary=read('summary.csv')
locations=read('location_summary.csv')
ink,teal,red,grey='#153d54','#00786d','#b94b34','#536873'
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.7))
fig.subplots_adjust(left=.082,right=.97,top=.695,bottom=.23,wspace=.265)
fig.text(.045,.902,'Extreme windows are rare, but some starts favour them',color=ink,size=19,weight='bold')
fig.text(.045,.822,'The window spans one full cycle of the smaller prime p. The longer cycle has length q.',
         color=grey,size=12)
for ax,title in [(a,'Frequency of extreme windows'),(b,'Extremes found by selecting 1% of starts')]:
    ax.set_title(title,loc='left',fontsize=12,color=ink,weight='bold',pad=12)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=7,colors=grey,labelsize=10)
    ax.grid(axis='y',color='#e1e9eb',zorder=0)
    ax.set_axisbelow(True)
for name,c,dx in [('sparse',teal,-.165),('dense',red,.165)]:
    panel=[r for r in summary if r['shape']=='balanced' and r['width']=='p' and r['tail']==name]
    ref=[r for r in locations if r['exponent']!='all' and r['tail']==name]
    y=[float(r['observed'])/float(r['global_shuffle']) for r in panel]
    a.plot(range(7),y,marker='o',lw=2.1,color=c,label=name.capitalize())
    z=[float(r['recall']) for r in ref]
    x=[i+dx for i in range(3)]
    b.bar(x,z,width=.305,color=c)
    for i,j in zip(x,z):
        b.text(i,j+.004,f'{j:.1%}',color=c,fontsize=10,weight='bold',ha='center')
a.set_ylim(0,.085)
a.yaxis.set_major_formatter(PercentFormatter(1,0))
a.set_xticks(range(7),['100k','1m','10m','100m','1bn','10bn','1tn'])
a.set_ylabel('Share of the shuffled frequency',color=grey,size=10)
a.legend(loc='upper left',ncol=2,frameon=False,labelcolor=ink)
b.set_xticks(range(3),['100 million','1 billion','10 billion'])
b.set_ylim(0,.14)
b.yaxis.set_major_formatter(PercentFormatter(1,0))
b.axhline(.01,ls='--',color=ink,lw=1.5)
b.text(1,.015,'Random selection ≈ 1%',ha='center',color=ink,fontsize=10,
       bbox=dict(facecolor='white',edgecolor='none',pad=1.7))
for ax in (a,b):
    ax.set_xlabel('Approximate modulus',fontsize=10,color=grey,labelpad=9)
fig.text(.046,.04,'Left uses 84 patterns and compares each size band with a global shuffle. Right uses 72 new patterns and separate selections for each tail.',
         fontsize=9.6,color=grey)
fig.savefig(root/'tails.png',dpi=160)
