"""Compare the actual largest chunk, work saved and elapsed time."""
from sweep import HERE, read, median, math
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter,NullLocator

ink,muted,light,blue,red='#11364b','#526b79','#dbe6ea','#047970','#c05b24'
rows=read(HERE/'large.csv')
fig,ax=plt.subplots(2,2,figsize=(11,7.4),height_ratios=[1.55,1],sharex='col',sharey='row')
fig.subplots_adjust(left=.11,right=.96,bottom=.205,top=.769,wspace=.126,hspace=.13)
fig.text(.055,.926,'Larger chunks save many table builds. How much time do they save?',size=15.5,weight='bold',color=ink)
fig.text(.055,.872,'Two grids of about a trillion positions each. The reference is 3,072 phases per chunk in the same worker pool.',size=10,color=muted)
fig.text(.68,.818,'●  8 workers',size=10,color=blue,weight='bold')
fig.text(.81,.818,'◆  16 workers',size=10,color=red,weight='bold')
for j,(grid,label) in enumerate([('20','Close primes   ·   q/p = 1.18'),('25','Wider gap   ·   q/p = 5.41')]):
    top,bottom=ax[:,j]
    top.set_title(label,fontsize=11,weight='bold',color=ink,pad=9,loc='left')
    for n,col,mark in [('8',blue,'o'),('16',red,'D')]:
        subset=[r for r in rows if r['case']==grid and r['workers']==n]
        x=sorted(set(int(r['widest']) for r in subset))
        times=[[float(r['seconds']) for r in subset if int(r['widest'])==w] for w in x]
        counts=[next(int(r['chunks']) for r in subset if int(r['widest'])==w) for w in x]
        assert x[0]==3072 and all(len(t)==3 for t in times)
        base=median(times[0])
        savings=[[100*(1-t/base) for t in sample] for sample in times]
        y=[median(v) for v in savings]
        for xx,bars in zip(x,savings):
            top.vlines(xx,min(bars),max(bars),lw=2.8,color=col,alpha=.24)
        for a,yy in [(top,y),(bottom,[100*(1-c/counts[0]) for c in counts])]:
            a.plot(x,yy,color=col,lw=1.7,marker=mark,ms=6,mec='white',mew=.6)
            a.plot(x[-1],yy[-1],marker='o',markersize=10,mfc='none',mec=col,mew=1)
    for a in [top,bottom]:
        a.set_xscale('log',base=2)
        a.set_xlim(2530,69800)
        a.set_xticks([3072,6144,12288,24576,49152],['3,072','6,144','12,288','24,576','49,152'])
        a.xaxis.set_minor_locator(NullLocator())
        a.spines[:].set_visible(False)
        a.set_axisbelow(True)
        a.tick_params(length=0,colors=muted,pad=5,labelsize=9)
        a.grid(axis='y',color=light)
        a.axhline(0,color='#92a9b0',lw=.9)
        a.yaxis.set_major_formatter(FuncFormatter(lambda x,i:f'{x:g}%'))
    bottom.set_ylim(-6,78)
    bottom.set_yticks([0,20,40,60])
ax[0,0].set_ylabel('Elapsed time saved',color=ink,fontsize=10,labelpad=9)
ax[1,0].set_ylabel('Table builds saved',color=ink,fontsize=10,labelpad=9)
fig.text(.53,.128,'Largest chunk actually assigned (phases, doubling scale)',ha='center',fontsize=10,color=ink)
fig.text(.055,.071,'Points are medians of three runs. Pale lines span the runs. Negative savings mean a slower calculation.',fontsize=9.5,color=muted)
fig.text(.055,.036,'Rings mark the queue limit. A larger request there gives exactly the same chunks. Every frequency matched.',fontsize=9.5,color=muted)
fig.savefig(HERE/'limits.png',dpi=175)
