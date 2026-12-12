"""Show the finite cases by size and their relative scan volumes."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
with (root/'map.csv').open() as f:
    data = list(csv.DictReader(f))
cases = [int(b['square']) + int(b['mixed']) for b in data]
volume = [int(b['sum_H']) for b in data]
labels = ['1', '10', '100', '1,000', '10,000', '100,000', '1 million',
          '10 million', '100 million', '1 billion']
ink, grey, teal = '#133e53', '#496271', '#08786e'
fig, axes = plt.subplots(1, 2, figsize=(11, 5.7))
fig.subplots_adjust(left=.16, right=.96, top=.69, bottom=.14, wspace=.17)
fig.text(.04, .9, 'Where the direct checks fell', weight='bold', color=ink, size=20)
fig.text(.04, .825, f'{sum(cases):,} choices needed examples. Larger moduli mean longer scans.',
         color=grey, size=12)
for ax, values, title, colour in zip(axes, (cases, volume),
        ('Choices checked', 'Share of raw positions'), (teal, ink)):
    ax.barh(range(len(values)), values, height=.62, color=colour)
    ax.set(xlim=(0, max(values)*1.27), ylim=(len(values)-.5, -.5), xticks=[])
    ax.set_yticks(range(len(values)), labels if values is cases else [])
    ax.tick_params(length=0, pad=10, labelcolor=grey, labelsize=11)
    ax.spines[:].set_visible(False)
    ax.set_title(title, loc='left', color=colour, weight='bold', size=12, pad=10)
    for i, v in enumerate(values):
        share = 100*v/sum(values)
        label = f'{v:,}' if values is cases else ('0%' if not v else
                 '<0.1%' if share<.1 else f'{share:.1f}%')
        ax.text(v+.02*max(values), i, label, va='center', color=colour, size=10)
fig.text(.04, .048, 'Each row starts at the size shown and ends just before ten times that size. '
         'Each choice contributes H positions.', size=10, color=grey)
fig.savefig(root/'map.png', dpi=155)
