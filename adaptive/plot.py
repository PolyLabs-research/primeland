"""Compare the two main grids and the separate check of fixed widths."""
from study import HERE,read
from statistics import median
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

ink,muted,teal,blue,gold='#103b56','#506b79','#00766d','#7899b1','#c46929'
test=read(HERE/'test.csv')
widths=read(HERE/'widths.csv')
fig=plt.figure(figsize=(12,5.6),facecolor='white')
fig.text(.042,.912,'How much does choosing chunk sizes during the run help?',weight='bold',size=17,color=ink)
fig.text(.042,.851,'Left, combined times on two trillion-position grids. Right, the same queue with four size rules on a third grid.',size=10.4,color=muted)
left=fig.add_axes([.16,.21,.30,.535])
right=fig.add_axes([.632,.21,.332,.535])
labels=['Round-robin','Next available','Shorter final chunks','Learn size']
controls=['static','dynamic','taper','learn']
for n,y in [('8',1),('16',0)]:
    for j,key in enumerate(controls):
        rows=[r for r in test if r['policy']==key and r['threads']==n]
        t=sum(median(float(r['seconds']) for r in rows if r['case']==i) for i in ('3','41'))
        pos=5*y+3-j
        left.barh(pos,t,height=.72,color=[blue,blue,gold,teal][j])
        left.text(t+.15,pos,f'{t:.2f}',va='center',size=9,color=ink)
    ref=median(float(r['seconds']) for r in widths if r['threads']==n and r['policy']=='3072')
    for j,key in enumerate(['1024','2048','3072','learn']):
        t=[1000*(float(r['seconds'])-ref) for r in widths if r['policy']==key and r['threads']==n]
        mid=median(t)
        pos=5*y+3-j
        col=teal if key=='learn' else blue
        right.scatter(t,[pos+x for x in (-.21,-.07,.07,.21)],s=26,edgecolor='white',lw=.5,color=col,zorder=3)
        right.plot([mid,mid],[pos-.33,pos+.33],lw=1.4,color=ink,zorder=4)
        right.text(.99,pos,f'{mid:+.0f}' if round(mid) else '0',transform=right.get_yaxis_transform(),ha='right',va='center',color=ink,size=9)
for ax,title,names in [(left,'Sum of median times (seconds)',labels),
                       (right,'Time relative to the 3,072 median (ms)',['1,024','2,048','3,072','Learn size'])]:
    ax.set_title(title,fontsize=11,color=ink,weight='bold',pad=15)
    ax.set_yticks([8,7,6,5,3,2,1,0],names*2)
    ax.set_ylim(-.6,8.6)
    ax.tick_params(length=0,labelsize=9,pad=5,colors=muted)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color='#e1eaee')
    ax.axhline(4,color='#dce4ea',lw=.8)
    for y,label in [(6.5,'8 CPUs'),(1.5,'16 CPUs')]:
        ax.text(-.45 if ax==left else -.30,y,label,transform=ax.get_yaxis_transform(),rotation=90,
                va='center',ha='center',size=9.5,color=ink,weight='bold')
left.set_xlim(0,max(b.get_width() for b in left.patches)*1.16)
right.set_xlim(-70,350)
right.set_xticks([-50,0,50,100,150,200,250])
right.axvline(0,color=muted,lw=.8)
fig.text(.045,.073,'The two published methods use 1,024 phases per chunk. The other rules let chunks shrink near the end of the run.',size=9.4,color=muted)
fig.text(.045,.035,'On the right, each dot is one run. Marks and values show medians. Negative values mean a faster run. All histograms matched.',size=9.4,color=muted)
fig.savefig(HERE/'adaptive.png',dpi=175)
