"""Show the exact run compression, including the fixed start."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from check import ROOT, mask, rows

p,q,n = 7,11,8
h = p*q
a,b = mask(p,n),mask(q,n)
def at(x):
    return sum(a[i%p]*b[i%q] for i in range(x,x+p))
c = (1-p)//2
right = [at(c+i) for i in range(h//2+1)]
assert right == [at(c-i) for i in range(h//2+1)]
starts = [j for j,v in enumerate(right) if j==0 or right[j-1]!=v]
assert len(starts)==13
ink,muted,teal,blue = '#113b54','#516b7a','#00766d','#799aae'
fig = plt.figure(figsize=(11,6.5),facecolor='white')
fig.text(.066,.922,'How 13 runs describe 77 window counts',size=20,color=ink,weight='bold')
fig.text(.066,.863,'On the 7 × 11 grid with product remainder 8, each window covers seven positions. The mirror is at start 74.',size=10.6,color=muted)
ax = fig.add_axes([.095,.565,.84,.226])
for sign,col in [(-1,blue),(1,teal)]:
    ax.step([sign*i for i in range(len(right))],right,where='mid',lw=2.2,color=col)
ax.scatter(starts,[right[i] for i in starts],s=33,color=teal,zorder=4)
ax.axvline(0,ls=':',lw=1,color=ink)
ax.set(xlim=(-39,39),ylim=(-.35,4.35),xticks=range(-36,37,12),yticks=[0,1,2,3,4])
ax.set_xlabel('Distance from the mirror in steps',color=muted)
ax.set_ylabel('Survivors',color=muted)
ax.text(-23,3.95,'Reflected counts',ha='center',color=muted,weight='bold')
ax.text(22,3.95,'One dot per run',ha='center',color=teal,weight='bold')
ax.grid(axis='y',color='#e1eaee')
ax.set_axisbelow(True)
fig.text(.066,.39,'Share of positions represented explicitly across 72 large grids',size=14,color=ink,weight='bold')
records = rows('profiles.csv') + rows('repeat.csv')
total = sum(r['starts'] for r in records)
def share(field):
    return sum(r[field] for r in records)/total
vals = [1,(total+len(records))/(2*total),share('profile_entries'),share('run_representatives')]
ax2 = fig.add_axes([.262,.136,.58,.218])
ax2.barh([3,2,1,0],vals,color=[blue,blue,blue,teal],height=.64)
ax2.set(yticks=[3,2,1,0],yticklabels=['Every start','Reflection alone','Column matches','Runs + reflection'],xticks=[],xlim=(0,1))
for i,v in enumerate(vals):
    ax2.text(v+.018,3-i,f'{v:.2%}',va='center',color=ink,weight='bold')
for area in [ax,ax2]:
    area.spines[:].set_visible(False)
    area.tick_params(length=0,colors=muted,pad=6)
fig.text(.066,.055,'Each bar uses all starts as its denominator. Reconstructing the counts also requires run lengths or column alignments.',size=9.7,color=muted)
fig.savefig(ROOT/'runs.png',dpi=165)
