"""Plot the same product at three related odd moduli."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
from periods import ROOT, word, primitive

ink, grey = '#142f40', '#496271'
colours = ['#c5deda', '#133e53']
mpl.rcParams.update({'font.size': 11, 'text.color': ink, 'xtick.color': grey,
                     'ytick.color': grey, 'axes.labelcolor': grey})
fig, axes = plt.subplots(3, 1, figsize=(11, 7.2))
fig.subplots_adjust(left=.10, right=.955, top=.78, bottom=.16, hspace=1.2)
fig.text(.045, .916, 'A repeat appears, then disappears', size=20, weight='bold')
fig.text(.046, .858, 'Keep the product at 278 and split each list into equal halves. Only the middle pair of rows matches.',
         color=grey, size=11)
for ax, (m, expected, title) in zip(axes, [
        (55, 12, 'Start with 5 × 11'),
        (385, 18, 'Include 7'),
        (5005, 216, 'Include 7 and 13')]):
    seq = word(m, 278 % m)
    d = len(seq)//2
    assert set(seq) == {min(seq), 2*min(seq)} and primitive(seq) == expected
    grid = np.array(list(seq)).reshape(2, d)
    assert np.array_equal(*grid) == (m == 385)
    ax.imshow(grid, cmap=ListedColormap(colours), interpolation='nearest', aspect='auto')
    ax.set_title(f'{title}   ·   M = {m:,}', loc='left', size=12, weight='bold', pad=9)
    ax.set_title(f'{2*d} positions    /    shortest repeat {expected}', loc='right',
                 size=11, color=grey, pad=9)
    ticks = range(0, d+1, {6: 1, 18: 3, 108: 12}[d])
    ax.set_xticks([x-.5 for x in ticks], [str(x) for x in ticks])
    ax.set_yticks([0, 1], ['First', 'Second'])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6)
    for x in range(1, d):
        ax.axvline(x-.5, color='white', lw=.55, alpha=.7)
    ax.axhline(.5, color='white', lw=1.6)
axes[-1].set_xlabel('Positions from the start of each half', labelpad=7)
fig.legend(handles=[Patch(facecolor=c, label=l) for c, l in zip(colours,
            ['Lower weight in this list', 'Twice the lower weight'])],
           loc='lower center', bbox_to_anchor=(.53, .01), ncol=2, frameon=False, fontsize=10)
fig.savefig(ROOT/'symmetry.png', dpi=125)
