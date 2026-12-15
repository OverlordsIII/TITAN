"""Plot our static vs incarceration results from output/monthly.csv."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

folder = Path(__file__).parent / 'output'
df = pd.read_csv(folder / 'monthly.csv')
for metric, label in [('infections','Cumulative HIV infections'),
                      ('active_edges','Active network edges'),
                      ('transitivity','Transitivity'),
                      ('largest_component','Largest connected component')]:
    fig, ax = plt.subplots(figsize=(7, 4))
    for name, group in df.groupby('scenario'):
        values = group.groupby('month')[metric]
        median, lo, hi = values.median(), values.quantile(.25), values.quantile(.75)
        ax.plot(median.index, median.values, label=name)
        ax.fill_between(median.index, lo.values, hi.values, alpha=.15)
    ax.set(xlabel='Month', ylabel=label)
    ax.legend()
    fig.tight_layout()
    fig.savefig(folder / f'{metric}.png', dpi=160)
    plt.close(fig)
final = df[df.month == 60]
print(final.groupby('scenario')[['infections','active_edges','transitivity','largest_component']].agg(['mean','median']).round(3))
