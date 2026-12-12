"""Compare thirds of three complete lists related by reduction modulo 1,155."""
from periods import ROOT, word, primitive
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

ink, grey = '#142f40', '#496271'
colours = ['#dbe2dd', '#52a398', '#143e53']
mpl.rcParams.update({'font.size': 11, 'text.color': ink, 'xtick.color': grey,
                     'ytick.color': grey, 'axes.labelcolor': grey})
fig, axes = plt.subplots(3, 1, figsize=(11, 7.2))
fig.subplots_adjust(left=.09, right=.96, top=.78, bottom=.16, hspace=1.15)
fig.text(.045, .915, 'Adding 13 breaks a threefold repeat', size=20, weight='bold')
fig.text(.045, .86, 'Each panel splits one list into three equal rows. The two new remainders both reduce to 1,112 modulo 1,155.',
         color=grey, size=10.5)
for ax, (m, n, period, caption) in zip(axes, [
        (1155, 1112, 12, 'Original list'),
        (15015, 1112, 216, 'Nonsquare modulo 13'),
        (15015, 3422, 252, 'Square modulo 13')]):
    seq = word(m, n)
    assert n % 1155 == 1112 and primitive(seq) == period
    assert set(seq) <= {8, 16, 32}
    grid = np.array(list(seq)).reshape(3, -1)
    d = grid.shape[1]
    ax.imshow(np.searchsorted([8, 16, 32], grid), aspect='auto', interpolation='nearest',
              cmap=ListedColormap(colours), vmin=0, vmax=2)
    ax.set_title(f'{caption}   ·   period {period}', loc='left', size=12, weight='bold', pad=9)
    ax.set_title(f'M = {m:,}     N = {n:,}', loc='right', size=10, color=grey, pad=9)
    ticks = range(0, d+1, 2 if d == 12 else 12)
    ax.set_xticks([x-.5 for x in ticks], [str(x) for x in ticks])
    ax.set_yticks(range(3), ['1', '2', '3'])
    ax.set_ylabel('Third', labelpad=8)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=5)
    for x in range(1, d):
        ax.axvline(x-.5, color='white', lw=.5, alpha=.65)
    for y in [.5, 1.5]:
        ax.axhline(y, color='white', lw=1.4)
axes[-1].set_xlabel('Surviving positions from the start of each third', labelpad=7)
fig.legend(handles=[Patch(facecolor=c, label=f'Weight {w}') for c, w in zip(colours, [8, 16, 32])],
           loc='lower center', bbox_to_anchor=(.53, .01), ncol=3, frameon=False, fontsize=10)
fig.savefig(ROOT/'overlap.png', dpi=130)
