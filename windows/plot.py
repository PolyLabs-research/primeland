"""Plot timings and an exact aggregate over all starts, using saved results."""
import csv
from statistics import mean
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

root=Path(__file__).resolve().parent
ink,teal,red,grey='#153d54','#007a72','#ba492d','#506b79'
def records(name):
    with (root/name).open() as f:
        return [r for r in csv.DictReader(f) if r['shape']=='balanced']
times=records('summary.csv')
moments=records('moments.csv')
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.9))
fig.subplots_adjust(left=.072,right=.97,wspace=.31,bottom=.21,top=.69)
fig.text(.043,.895,'What changes when we skip empty positions?',color=ink,weight='bold',size=20)
fig.text(.043,.807,'Two comparable primes per modulus. Each size uses four pairs of primes and three product remainders per pair.',
         color=grey,size=11)
labels=['100k','1m','10m','100m','1bn','10bn','1tn']
for ax,title,ticks,text in [(a,'Scan time divided by index time',[.25,.5,1,2,4,8,16,32,64],['¼×','½×','1×','2×','4×','8×','16×','32×','64×']),
                            (b,'Variation in the weight of 64 raw positions',[.02,.05,.1,.2,.5,1,2,5,10,20],['0.02%','0.05%','0.1%','0.2%','0.5%','1%','2%','5%','10%','20%'])]:
    ax.set_title(title,loc='left',size=12,pad=16,weight='bold',color=ink)
    ax.set_yscale('log')
    ax.set_yticks(ticks,text)
    ax.yaxis.set_minor_locator(NullLocator())
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=grey,labelsize=9)
    ax.grid(axis='y',color='#dfe8e8')
    ax.set_xlabel('Approximate modulus',color=grey,size=10,labelpad=9)
a.set_xticks(range(5,10),labels[:5])
a.set_ylim(.21,75)
a.axhline(1,color=grey,ls='--',lw=1)
for mode,col in [('rank',teal),('raw',red)]:
    vals=[float(r['cold_ratio']) for r in times if r['mode']==mode and r['size']=='64' and int(r['exponent'])<=9]
    a.plot(range(5,10),vals,color=col,marker='o',lw=2.2)
a.text(5.03,10,'64 survivors',color=teal,weight='bold')
a.text(7.19,.54,'64 raw positions',color=red,weight='bold')
a.text(8.42,42,'42×',weight='bold',color=teal)
b.set_xticks([5,6,7,8,9,10,12],labels)
b.set_ylim(.019,32)
for key,col in [('mass_cv',ink),('relative_rms_error',teal)]:
    v=[100*mean(float(r[key]) for r in moments if int(r['exponent'])==e) for e in [5,6,7,8,9,10,12]]
    b.plot([5,6,7,8,9,10,12],v,color=col,marker='o',lw=2.2)
b.text(5.13,8,'Total spread',color=ink,weight='bold')
b.text(6.34,1.45,'Error using survivor count',color=teal,weight='bold')
fig.text(.043,.025,'Left includes setup. Above 1× the index wins. Right shows root mean square deviations relative to mean mass, over every start.',
         color=grey,size=10)
fig.savefig(root/'windows.png',dpi=160)
