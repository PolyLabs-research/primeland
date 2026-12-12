"""Compare the two variance estimates to the exact, unrounded variance."""
from moment import HERE, read, stats
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

ink,muted,light,blue,red='#11364b','#526b79','#dbe6ea','#047970','#c05b24'
rows=read(HERE/'moments.csv')
fig,axes=plt.subplots(1,2,figsize=(11,6.5),sharey=True)
fig.subplots_adjust(left=.245,right=.947,bottom=.215,top=.748,wspace=.13)
fig.text(.05,.903,'How much of the spread does the longer cycle explain?',size=17,weight='bold',color=ink)
fig.text(.05,.842,'Each point shows the percentage error in predicted variance. Both panels use the same nine grids.',size=10,color=muted)
names=['100 billion    ·    grid '+r['grid'] for r in rows[:3]]
names+=['1 trillion    ·    grid '+r['grid'] for r in rows[3:6]]
names+=['10 trillion','100 trillion','1 quadrillion']
for j,(axis,col,label) in enumerate(zip(axes,[red,blue],['Shuffle both cycles','Keep the longer cycle intact'])):
    vals=[]
    for row in rows:
        mu,var,both,short=stats(row)
        vals.append(float(100*((both,short)[j]/var-1)))
    print(label,'relative errors (%)', [round(v,6) for v in vals])
    print('mean absolute and max',sum(map(abs,vals))/len(vals),max(map(abs,vals)))
    limit=max(map(abs,vals))*1.27
    axis.set_title(label,size=11.5,color=col,pad=13,weight='bold')
    axis.set_xlim(-limit,limit)
    axis.set_ylim(8.6,-.6)
    axis.axvline(0,color=ink,lw=.95)
    axis.set_axisbelow(True)
    axis.grid(axis='x',color=light,lw=.65)
    for y in (2.5,5.5):
        axis.axhline(y,color=light,lw=.9)
    for y,v in enumerate(vals):
        axis.plot([0,v],[y,y],solid_capstyle='round',lw=2.1,color=col,alpha=.63)
        axis.scatter(v,y,color=col,s=42,edgecolors='white',lw=.6,zorder=4)
    axis.set_yticks(range(9),names)
    axis.xaxis.set_major_formatter(FuncFormatter(lambda v,i:f'{v:g}%'))
    axis.spines[:].set_visible(False)
    axis.tick_params(axis='both',colors=muted,length=0,pad=9,labelsize=9)
fig.text(.05,.09,'Read the scales separately. Zero is an exact prediction. Negative values mean the model predicted too little spread.',fontsize=9.6,color=muted)
fig.text(.05,.047,'The first seven exact variances also agree with full histograms. The largest two grids use cycle calculations only.',fontsize=9.6,color=muted)
fig.savefig(HERE/'spread.png',dpi=175)
