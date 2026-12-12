"""Wall-time ratios from the primary comparison and the follow-up pairs."""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FixedFormatter,NullLocator

root = Path(__file__).resolve().parent
with (root/'summary.csv').open() as f:
    rows = [r for r in csv.DictReader(f) if r['class']=='all' and r['rank_ratio']]
ink, grey, teal, red = '#133e53', '#496271', '#08786e', '#bd462b'
fig,ax=plt.subplots(figsize=(10,5.8))
fig.subplots_adjust(left=.10,right=.955,top=.765,bottom=.22)
fig.text(.05,.90,'When is it quicker to look up ranks?',weight='bold',color=ink,size=20)
fig.text(.05,.825,'Time for the scan with early stopping divided by time for the rank test. Higher favours ranks.',
         color=grey,size=11)
ax.set_yscale('log',base=2)
ticks=[.5,1,2,4,8,16,32,64]
ax.yaxis.set_major_locator(FixedLocator(ticks))
ax.yaxis.set_major_formatter(FixedFormatter([f'{y}×' for y in ticks]))
ax.yaxis.set_minor_locator(NullLocator())
ax.set(xlim=(2.85,10.4),ylim=(.36,100))
ax.set_xticks(range(3,11),['1k','10k','100k','1m','10m','100m','1bn','10bn'])
ax.tick_params(length=0,pad=8,labelsize=10,colors=grey)
ax.set_xlabel('Approximate modulus',color=grey,labelpad=10)
ax.spines[:].set_visible(False)
ax.grid(axis='y',color='#e4ebec',lw=.9)
ax.axhline(1,color=grey,lw=1,ls='--')
for shape,col,txt in [('balanced',teal,'Comparable primes'),('fixed11',red,'One prime fixed at 11')]:
    for panel in ['main','extra']:
        pairs=[(int(r['exponent']),float(r['rank_ratio'])) for r in rows
               if r['shape']==shape and r['panel']==panel]
        x,y=zip(*pairs)
        if panel=='main':
            ax.plot(x,y,'o-',c=col,lw=2.4,ms=6,zorder=3)
        else:
            ax.scatter(x,y,s=108,facecolors='none',edgecolors=col,linewidths=1.8,zorder=4)
    if shape=='balanced':
        ax.text(6.40,8.5,txt,weight='bold',color=col)
        ax.text(9.73,61,'64.1×',ha='right',va='center',color=col,weight='bold')
    else:
        ax.text(6.3,.5,txt+'   0.50×',va='center',weight='bold',color=col)
fig.text(.05,.042,'Filled points show the initial panel. Open circles show fresh pairs. Each call includes setup.',
         color=grey,size=10)
fig.savefig(root/'comparison.png',dpi=160)
