"""Separate arithmetic deviations from interval guarantees and class averages."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from study import HERE,read,parse
from inputs import RATIOS

ink,muted,light='#103850','#456477','#dbe6e9'
teal,rust='#007667','#b94921'
cases=[parse(row) for row in read(HERE/'population.csv')]
limits=[parse(row) for row in read(HERE/'large.csv')]
fig,(left,right)=plt.subplots(1,2,figsize=(12.4,6.2),gridspec_kw={'width_ratios':[1.16,1]})
fig.subplots_adjust(left=.085,right=.966,bottom=.237,top=.735,wspace=.33)
fig.text(.044,.905,'Why the average is so close to the formula',size=19,weight='bold',color=ink)
fig.text(.045,.847,'Each comparison uses the mean squared error in predicted variance. The formula is p² / (192q), where p is the smaller prime.',size=10,color=muted)
left.set_title('Distance from the formula, in parts per million',loc='left',pad=16,color=ink,size=11.4,weight='bold')
right.set_title('A trillion starts, split four ways',loc='left',pad=16,color=ink,size=11.4,weight='bold')
for ax in (left,right):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,labelsize=9.5,colors=muted)
    ax.set_axisbelow(True)
left.set_xscale('log')
left.set_yscale('log')
left.set_xlim(29,6e7)
left.set_ylim(.46,3.3e5)
left.set_xticks([100,1000,10000,100000,1e6,1e7],['100','1k','10k','100k','1m','10m'])
left.set_yticks([1,10,100,1e3,1e4,1e5],['1','10','100','1,000','10,000','100,000'])
left.xaxis.set_minor_locator(NullLocator())
left.yaxis.set_minor_locator(NullLocator())
left.grid(axis='y',color=light,lw=.8)
left.set_xlabel('Smaller prime p',labelpad=10,color=muted,size=9.8)
left.scatter([p for p,q,u,v in cases],[1e6*abs(u-1) for p,q,u,v in cases],
             c=teal,edgecolors='white',linewidths=.7,s=42,zorder=4,label='32 exact averages')
left.scatter([p for p,q,u,v in limits],[1e6*max(abs(u-1),abs(v-1)) for p,q,u,v in limits],
             marker='v',c=rust,edgecolors='white',lw=.6,s=66,zorder=4,label='3 upper bounds')
x=[1e4,5e7]
left.plot(x,[48e6/t for t in x],lw=1.4,ls=(0,(4,2)),color=ink,label='General bound of 48 / p')
left.legend(loc='lower left',labelcolor=ink,frameon=False,fontsize=8.7,handlelength=1.9)
p,q,all_units,classes=cases[-len(RATIOS)]
right.set_xlim(-2110,2110)
right.set_ylim(-.68,4.75)
right.set_xticks([-1500,0,1500],['−1,500','0','+1,500'])
right.set_yticks([4,3,2,1,0],['S, S','S, N','N, S','N, N','All four'])
right.set_xlabel('Signed difference in parts per million',labelpad=10,color=muted,size=9.8)
right.axvline(0,c=muted,lw=.85,zorder=0)
right.axhspan(-.47,.47,color='#edf6f4',zorder=-1)
for i,t in enumerate([*classes,all_units]):
    y=4-i
    v=float(1e6*(t-1))
    color=teal if not y else rust
    right.plot([0,v],[y,y],color=color,lw=3)
    right.scatter([v],[y],s=60,color=color,edgecolors='white',lw=.8,zorder=3)
    s=1 if v>=0 or y==0 else -1
    right.text(v+s*90,y,f'{v:+,.0f}' if y else f'{v:+.2f}',ha='left' if s>0 else 'right',
               va='center',size=9.5,color=color,weight='bold')
fig.text(.045,.071,'Both axes on the left are logarithmic. Triangles mark limits on the difference.',size=9.1,color=muted)
fig.text(.567,.096,f'p = {p:,}   ·   q = {q:,}',size=9.2,color=ink,weight='bold')
fig.text(.567,.052,'S means square and N means nonsquare, first at p and then at q.',size=9.1,color=muted)
fig.savefig(HERE/'constant.png',dpi=180,facecolor='white')
