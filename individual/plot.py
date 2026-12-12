"""Compare the actual weights in the two halves, using the original direct scan."""
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent))
from periods import word, primitive

ink, grey, teal, red = '#133e53', '#496271', '#08786e', '#bd462b'
fig, axes = plt.subplots(3, 1, figsize=(10.6, 6.3))
fig.subplots_adjust(left=.045, right=.96, top=.80, bottom=.075, hspace=.45)
fig.text(.045,.91,'When two halves look alike',color=ink,weight='bold',size=20)
fig.text(.045,.845,'Modulus 77. The numbers count ordered pairs. Outlines mark disagreements between halves.',
         color=grey,size=11)
for ax, n in zip(axes,(45,1,26)):
    seq = word(77,n)
    half = len(seq)//2
    period = primitive(seq)
    ax.set(xlim=(-2.7,12.5), ylim=(-.1,2.8))
    ax.axis('off')
    ax.text(-2.65,2.18,f'Product {n}',size=12,color=ink,weight='bold')
    verdict = {45:'All weights agree',1:'The 1s align, but the 2s and 4s move',
               26:'Even the lightest weights move'}[n]
    ax.text(-.42,2.18,verdict,size=12,color=teal if period==half else ink)
    ax.text(12.35,2.18,f'Period {period} of {len(seq)}',size=12,ha='right',color=ink,weight='bold')
    for j, row in enumerate((seq[:half],seq[half:])):
        ax.text(-2.65,1.46-j,['First half','Second half'][j],va='center',color=grey,size=11)
        for i, w in enumerate(row):
            mismatch = seq[i] != seq[i+half]
            ax.add_patch(FancyBboxPatch((i-.405,1.09-j),.81,.74,boxstyle='round,pad=0.02,rounding_size=.09',
                         facecolor={1:ink,2:teal,4:'#dfebec'}[w],
                         edgecolor=red if mismatch else 'none',linewidth=1.9))
            ax.text(i,1.46-j,str(w),ha='center',va='center',color=ink if w==4 else 'white',weight='bold')
fig.savefig(root/'halves.png',dpi=160)
