"""Plot first harmonics of the marker positions and verify cancellation exactly."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from periods import ROOT, primitive, word


def marker_remainder(seq):
    # For these lengths n = 2^a 3^b (a,b >= 1), Phi_n = X^(n/3)-X^(n/6)+1.
    n = len(seq)
    assert n in (12, 36, 216)
    k = n//6
    a = [int(x == min(seq)) for x in seq]
    for i in range(n-1, 2*k-1, -1):
        a[i-k] += a[i]
        a[i-2*k] -= a[i]
    return a[:2*k]


ink, grey, teal = '#133e53', '#496271', '#08786e'
fig, axes = plt.subplots(1, 3, figsize=(11, 4.6))
fig.subplots_adjust(left=.025, right=.975, top=.72, bottom=.18, wspace=.05)
fig.text(.045, .89, 'When do the markers cancel?', color=ink, size=20, weight='bold')
fig.text(.045, .80, 'Product 278. Each tick is a surviving position. The longer teal ticks mark the lower weight.',
         color=grey, size=11)
for ax, m in zip(axes, (55,385,5005)):
    seq = word(m, 278 % m)
    full = primitive(seq) == len(seq)
    zero = not any(marker_remainder(seq))
    assert zero == (m==385) and full != zero
    angles = np.pi/2 - 2*np.pi*np.arange(len(seq))/len(seq)
    markers = np.array(list(seq)) == min(seq)
    strength = abs(np.mean(np.exp(1j*angles[markers])))
    ax.add_patch(Circle((0,0), .87, fill=False, ec='#d9e2e4', lw=1))
    for angle, mark in zip(angles, markers):
        radius = np.array([.72 if mark else .87, 1 if mark else .96])
        ax.plot(radius*np.cos(angle), radius*np.sin(angle),
                color=teal if mark else '#adbdc4',
                lw=(3 if mark else 1.8) if len(seq)<100 else (1.3 if mark else .7))
    ax.set_title(f'M = {m:,}', color=ink, weight='bold', pad=3, size=12)
    ax.text(0,.13, 'Wave size', ha='center', va='center', color=grey, size=10)
    ax.text(0,-.13, '0 exactly' if zero else f'{strength:.5f}', weight='bold',
            color=ink, ha='center', va='center', size=13)
    ax.text(0,-1.22,f'Period {primitive(seq)} of {len(seq)}',ha='center',color=ink,size=11)
    ax.set(xlim=(-1.1,1.1),ylim=(-1.08,1.08),aspect='equal')
    ax.axis('off')
fig.text(.5,.032,'The middle list repeats twice. The small wave on the right survives an exact check.',
         ha='center',color=grey,size=10)
fig.savefig(ROOT/'rank.png',dpi=135)
