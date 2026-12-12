from periods import ROOT,word,primitive
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
import numpy as np
ink='#142f40'; grey='#496271'
palette=['#dadfdc','#5da79f','#133e53']
mpl.rcParams.update({'font.size':11,'text.color':ink,'xtick.color':grey,'ytick.color':grey,'axes.labelcolor':grey})
fig,axes=plt.subplots(3,1,figsize=(11,7.8))
fig.subplots_adjust(left=.08,right=.958,top=.785,bottom=.14,hspace=.85)
fig.text(.045,.93,'When does a row of 144 repeat?',size=20,weight='bold')
fig.text(.045,.878,'Each row continues the list of surviving positions. Darker cells have more compatible remainder pairs.',color=grey,size=11)
for ax,(m,n,d,caption) in zip(axes,[(105,1,144,'A 24-position pattern fits six times in each row'),
                       (1155,211,144,'A 120-position pattern shifts by 24 places per row'),
                       (1155,211,120,'The same pattern lines up at width 120')]):
    weights=word(m,n)
    k=primitive(weights)
    seq=np.array(list(weights))
    assert k in (24,120)
    grid=np.resize(seq,(6,d))
    assert len(np.unique(grid,axis=0))==(5 if d%k else 1)
    vals=np.searchsorted(np.unique(grid),grid)
    ax.imshow(vals,aspect='auto',interpolation='nearest',cmap=ListedColormap(palette))
    ax.set_xticks([-.5]+[i-.5 for i in range(24,d+1,24)],['0']+[str(i) for i in range(24,d+1,24)])
    ax.set_yticks(range(6),[str(i) for i in range(1,7)])
    ax.set_ylabel('Row',labelpad=9)
    ax.set_title(caption,loc='left',size=12,weight='bold',pad=8)
    ax.set_title(f'M = {m:,}    ·    N mod M = {n}',loc='right',size=10,color=grey,pad=8)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=5)
    for x in range(24,d,24):ax.axvline(x-.5,color='white',lw=.6)
    for y in range(1,6):ax.axhline(y-.5,color='white',lw=1)
axes[-1].set_xlabel('Surviving positions from the start of each row',labelpad=7)
fig.legend(handles=[Patch(facecolor=c,label=v) for c,v in zip(palette,['Lowest weight','Twice the lowest','Four times the lowest'])],
           loc='lower center',bbox_to_anchor=(.5,.007),ncol=3,frameon=False,fontsize=10)
fig.savefig(ROOT/'rows.png',dpi=148)
