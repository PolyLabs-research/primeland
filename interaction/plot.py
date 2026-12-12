"""Matched interaction maps and out-of-sample error by ratio count."""
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.ticker import NullLocator
import numpy as np
from design import CUTS,HERE
from model import series,score,phi

ink,muted,light='#15384b','#47606c','#dce4e4'
rust,teal='#b74b24','#00716a'
cmap=LinearSegmentedColormap.from_list('sign',['#ad4020','#fbf8ee','#006b65'])
fig=plt.figure(figsize=(12.4,7.2))
fig.text(.042,.915,'How much of the interaction do simple ratios recover?',color=ink,
         size=19,weight='bold')
fig.text(.043,.856,'Each cell is one prime pair. The colour measures how much the two square classes interact, after adjusting for grid size.',
         color=muted,size=10.4)
test=list(series('test'))
scale=list(series('scale'))
counts=[sum(phi[1:k+1]) for k in CUTS]
def measures(rows):
    y=np.array([r[4] for r in rows])
    z=np.array([r[5:] for r in rows])
    return [score(y,t) for t in z.T]
y=np.array([r[4] for r in test]).reshape(24,64)
z=np.array([r[11] for r in test]).reshape(24,64)
norm=Normalize(-12,12)
for j,(title,m) in enumerate([('Measured on 1,536 fresh pairs',y),('Predicted with 1,260 ratios',z),('Remaining difference',y-z)]):
    a=fig.add_axes([.079,.636-.244*j,.384,.172])
    a.imshow(m,aspect='auto',interpolation='nearest',norm=norm,cmap=cmap)
    a.spines[:].set_visible(False)
    a.set_title(title,loc='left',size=10.8,weight='bold',color=ink,pad=6)
    a.set_yticks([0,23],['3,221','3,407'])
    a.set_ylabel('p',rotation=0,labelpad=6,color=muted)
    a.set_xticks([] if j<2 else [0,20,42,63])
    if j==2: a.set_xticklabels([f'{test[c][1]:,}' for c in (0,20,42,63)])
    a.tick_params(length=0,pad=5,labelsize=8.6,colors=muted)
fig.text(.08,.072,'Larger prime q increases across each row',color=muted,fontsize=9)
k=fig.add_axes([.341,.066,.122,.013])
k.imshow(np.linspace(-12,12,121).reshape(1,-1),aspect='auto',norm=norm,cmap=cmap)
k.spines[:].set_visible(False)
k.set_yticks([])
k.set_xticks([0,60,120],['−12','0','+12'])
k.tick_params(length=0,colors=muted,labelsize=8,pad=3)
ax=fig.add_axes([.564,.252,.397,.507])
ax.set_title('Squared error removed versus predicting zero',loc='left',size=11,weight='bold',color=ink,pad=31)
ax.set_xscale('log')
ax.set_yticks(np.arange(0,1.01,.2),[f'{20*j}%' for j in range(6)])
ax.set_xlim(.87,1.08e5)
ax.set_ylim(0,1.04)
ax.set_xticks([1,10,100,1000,10000,80000],['1','10','100','1k','10k','80k'])
ax.xaxis.set_minor_locator(NullLocator())
ax.tick_params(length=0,pad=6,labelsize=9.5,colors=muted)
ax.set_xlabel('Reduced ratios used per pair',color=muted,size=10,labelpad=9)
ax.grid(color=light,axis='y')
ax.spines[:].set_visible(False)
ax.set_axisbelow(True)
ax.axvline(1260,color=ink,lw=1,ls=(0,(2,2)))
ax.text(1260,1.045,'1,260 ratios',ha='center',va='bottom',color=ink,size=9)
for rows,color,name in [(test,teal,'Fresh rectangle'),(scale[-192:],rust,'Two largest scale bands')]:
    scores=measures(rows)
    ax.plot(counts,scores,lw=2,color=color,marker='o',ms=6,mec='white',label=name)
    up=0.07 if color==teal else -.10
    ax.text(1260,scores[6]+up,f'{100*scores[6]:.1f}%',ha='center',color=color,weight='bold',fontsize=10,
            bbox=dict(fc='white',ec='white',pad=1.5))
ax.legend(frameon=False,loc='upper left',labelcolor=ink,fontsize=9.5)
fig.text(.542,.100,'The same budget recovers less on larger grids.',size=10.5,color=ink,weight='bold')
fig.text(.542,.060,'The orange series uses 192 pairs with smaller prime p from 16,411 to 39,079.',size=9,color=muted)
fig.savefig(HERE/'interaction.png',dpi=180,facecolor='white')
