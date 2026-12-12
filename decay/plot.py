"""Show the absolute errors and how the shape of each grid affects them."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from report import load,groups,mean,HERE,RATIOS,read

ink,muted,light='#103850','#4c6573','#dce6e9'
teal,rust='#007667','#b94921'
rows=load()
byband=groups(rows,lambda t:t.e)
forecasts=read(HERE/'forecasts.csv')
fig,(left,right)=plt.subplots(1,2,figsize=(12,6.35))
fig.subplots_adjust(left=.082,right=.937,bottom=.235,top=.715,wspace=.30)
fig.text(.047,.914,'How fast does the variance prediction improve?',size=19,weight='bold',color=ink)
fig.text(.048,.855,'20,992 cases across 336 prime pairs. Each point averages the absolute percentage error in predicted variance.',size=10.3,color=muted)
left.set_title('The last two scales were held back',loc='left',color=ink,weight='bold',size=11.8,pad=16)
right.set_title('Four prime ratios follow similar slopes',loc='left',color=ink,weight='bold',size=11.8,pad=16)
ticks=[.01,.02,.04,.08,.16,.32]
for a in (left,right):
    a.spines[:].set_visible(False)
    a.tick_params(length=0,pad=7,labelsize=9.2,colors=muted)
    a.set_axisbelow(True)
    a.set_yscale('log',base=2)
    a.set_yticks(ticks,[f'{v:g}%' for v in ticks])
    a.set_ylim(.009,.55)
    a.yaxis.set_minor_locator(NullLocator())
    a.grid(axis='y',color=light,lw=.85)
    a.set_xlabel('Window starts per grid',labelpad=11,color=muted,size=9.6)
left.set_xlim(8.78,14.45)
left.set_xticks(range(9,15),['1bn','10bn','100bn','1tn','10tn','100tn'])
left.axvspan(12.5,14.45,color='#f9eee6',zorder=-2)
left.text(13.46,.397,'Reserved',ha='center',va='center',size=9,color=rust,weight='bold')
x=list(range(9,15))
y=[mean(t.err for t in byband[e]) for e in x]
left.plot(x[:4],y[:4],lw=2.2,c=teal,marker='o',ms=7,mec='white',mew=.8,zorder=3)
for i,v in enumerate(y):
    left.text(x[i]+(.08 if i<4 else .04),v*1.2,f'{v:.4f}%',fontsize=9,color=teal if i<4 else rust,
              ha='left' if i<4 else ('center' if i==4 else 'right'))
for row in forecasts:
    left.scatter(int(row['target']),float(row['fourth_root']),facecolors='none',edgecolors=ink,s=120,linewidths=1.3,zorder=4)
left.scatter(x[-2:],y[-2:],s=42,color=rust,zorder=5)
left.text(8.94,.018,'●   Measured mean',fontsize=9,color=teal)
left.text(8.94,.012,'○   Fourth-root forecast',fontsize=9,color=ink)
right.set_xlim(8.78,13.96)
right.set_xticks(x[:5],['1bn','10bn','100bn','1tn','10tn'])
right.text(13.4,.3,'q / p',color=muted,ha='center',size=9.6)
for r,col,mark in zip(RATIOS,[rust,'#8d609e','#2f669c',teal],['s','D','^','o']):
    yy=[mean(t.err for t in byband[e] if t.r==r) for e in x[:5]]
    right.plot(x[:5],yy,color=col,lw=2,marker=mark,ms=6,mec='white',mew=.6)
    right.text(13.16,yy[4],f'{r/100:.2f}',va='center',color=col,weight='bold',size=9.5)
fig.text(.046,.092,'Vertical ticks double. The first five scales use 4,096 cases each. The 100 trillion extension uses a matched subset of 512.',size=9.5,color=muted)
fig.text(.046,.045,'The right panel uses the fully balanced sample. The error falls by about 44% for each tenfold increase in grid size.',size=9.5,color=muted)
fig.savefig(HERE/'decay.png',dpi=180)
