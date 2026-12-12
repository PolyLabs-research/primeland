"""Gap frequencies and end-to-end timings at three sizes."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from run import ROOT,records,audit,fresh,larger

grids=audit(fresh(),ROOT/'times.csv',ROOT/'bins.csv')
grids+=audit(larger(),ROOT/'large-times.csv',ROOT/'large-bins.csv')
panels=records(ROOT/'patterns.csv')+records(ROOT/'repeat.csv')
events=sum(int(r['events']) for r in panels)
measured=[]
model=[]
for d in range(1,16):
    measured.append(100*sum(int(r['gap'+str(d)]) for r in panels)/events)
    prob=0
    for r in panels:
        n=int(r['events'])
        freq=n/int(r['starts'])
        prob+=n*freq*(1-freq)**(d-1)
    model.append(100*prob/events)

ink,muted,teal,blue='#113b54','#516b7a','#00766d','#799aae'
fig=plt.figure(figsize=(11.4,5.35),facecolor='white')
fig.text(.054,.904,'Short gaps look almost independent. Exact jumps still save time.',weight='bold',color=ink,size=16)
left=fig.add_axes([.082,.235,.37,.51])
right=fig.add_axes([.578,.235,.385,.51])
left.bar(range(1,16),measured,color=blue,width=.7,label='Measured')
left.plot(range(1,16),model,'o',color=teal,ms=4,label='Independent model')
left.set_xticks(range(1,16,2))
left.set_yticks(range(0,26,5),[f'{i}%' for i in range(0,26,5)])
left.set_xlabel('Steps to the next change',color=muted,labelpad=8)
left.set_title('Share of gaps across 72 grids',size=12,weight='bold',color=ink,pad=16)
left.legend(loc='upper right',frameon=False,labelcolor=ink,fontsize=9)
for index,(method,name,col) in enumerate([('eight','Eight positions',blue),('jumps','Up to eight possible changes',teal)]):
    values=[]
    for e in (10,11,12):
        rows=[g for g in grids if g['band']==e]
        values.append(sum(g['runs'] for g in rows)/sum(g[method] for g in rows))
    positions=[j+(.18 if index else -.18) for j in range(3)]
    right.bar(positions,values,width=.33,color=col,label=name)
    for x,y in zip(positions,values):
        right.text(x,y+.06,f'{y:.2f}×',ha='center',fontsize=9,color=ink)
right.axhline(1,color=muted,lw=1,ls='--')
right.set_ylim(0,4.3)
right.set_yticks(range(5),[str(i)+'×' for i in range(5)])
right.set_xticks(range(3),['10 billion\n9 grids','100 billion\n3 grids','1 trillion\n1 grid'])
right.set_title('Speed relative to the earlier run walk',size=12,color=ink,weight='bold',pad=16)
right.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.16),ncol=2,fontsize=8.5,labelcolor=ink)
for ax in (left,right):
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e1eaee')
    ax.tick_params(length=0,colors=muted,pad=5)
fig.text(.054,.034,'The left panel omits gaps longer than 15 steps. The right panel measures full histograms, including setup, on 16 CPU workers.',color=muted,size=9.5)
fig.savefig(ROOT/'gaps.png',dpi=160)
