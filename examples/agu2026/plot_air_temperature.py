"""Mean snow depth response to an air temperature shift, split into its
energy-balance and precipitation-phase parts. One panel per site-year.

    python examples/agu2026/plot_air_temperature.py output/agu2026/air_temperature.csv out.png
"""

import sys

import numpy as np
import pandas as pd

SERIES = [('both', 'air temperature (all)', '#257de0', '-', 'o'),
          ('energy', 'energy balance only', '#f47230', '--', 's'),
          ('phase', 'phase and density only', '#00b894', ':', '^')]


def plot(csv, png, metric='depth_mean_m_change_pct'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    df = pd.read_csv(csv)
    df = df[df['scenario'] != 'baseline'].copy()
    df['kind'] = df['scenario'].str.split().str[0]
    df['dT'] = df['scenario'].str.split().str[1].str.rstrip('C').astype(float)
    runs = list(dict.fromkeys(df['run']))
    n = len(runs)
    cols = min(n, 4)
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(3.2 * cols, 2.9 * rows),
                             sharex=True, sharey=True, squeeze=False)
    for ax, run in zip(axes.flat, runs):
        d = df[df['run'] == run]
        ax.axhline(0, color='#9c9c9c', lw=0.8)
        ax.axvline(0, color='#9c9c9c', lw=0.8)
        for kind, label, color, ls, mk in SERIES:
            s = d[d['kind'] == kind].sort_values('dT')
            x = np.r_[s['dT'].values, 0.0]
            y = np.r_[s[metric].values, 0.0]
            o = np.argsort(x)
            ax.plot(x[o], y[o], ls, color=color, lw=2, marker=mk, ms=6,
                    label=label)
        both2 = d[(d['kind'] == 'both') & (d['dT'] == 2)][metric]
        if len(both2):
            ax.annotate(f'{both2.iloc[0]:+.0f}%', (2, both2.iloc[0]),
                        xytext=(4, -2), textcoords='offset points',
                        fontsize=8, color='#333333', va='center')
        ax.set_title(run.replace(' in situ', ''), fontsize=9, loc='left')
        ax.set_xticks([-2, -1, 0, 1, 2])
        ax.grid(axis='y', color='#e6e6e6', lw=0.6)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    for ax in axes[:, 0]:
        ax.set_ylabel('mean snow depth change (%)', fontsize=8)
    for ax in axes[-1, :]:
        ax.set_xlabel('air temperature shift (°C)', fontsize=8)
    axes.flat[0].legend(fontsize=7, frameon=False, loc='lower left')
    fig.tight_layout()
    fig.savefig(png, dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    plot(sys.argv[1], sys.argv[2])
