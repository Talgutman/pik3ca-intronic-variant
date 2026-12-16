import csv, json
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
def n(row, key):
    return float(row[key])
COLORS = {'WT20': '#6f90a1', 'Mut61': '#c86648'}

def draw(ax, clone, g, rows, effects, design):
    color = COLORS[clone]
    d = next((r for r in design if r['study'] == 'efficacy_' + clone and int(r['group']) == g))
    offset = int(d['PG_D0_days_after_inoculation_by_date'])
    ax.set_title('WT' if clone == 'WT20' else 'Mut', fontsize=9, color=color, pad=23)
    ax.text(0.5, 1.025, f'Grouped {offset} days after inoculation', ha='center', va='bottom', transform=ax.transAxes, fontsize=7, color='#66717d')
    for group in [1, g]:
        xs = sorted([r for r in rows if r['clone'] == clone and int(r['group']) == group], key=lambda r: n(r, 'day'))
        x = np.array([n(r, 'day') for r in xs])
        y = np.array([n(r, 'volume_mm3_mean') for r in xs])
        se = np.array([n(r, 'volume_mm3_sem') for r in xs])
        ax.fill_between(x, y - se, y + se, color=color, alpha=0.1, lw=0)
        ax.plot(x, y, color=color, ls='-' if group == 1 else (0, (4, 2)), marker='o', ms=2.8, lw=1.3)
    e = next((r for r in effects if r['clone'] == clone and int(r['group']) == g))
    ax.text(0.04, 0.94, f"Day-21 TGI: {n(e, 'tgi_paired_baseline_pct'):.1f}%", ha='left', va='top', transform=ax.transAxes, fontsize=7.4, fontweight='bold', color=color)
    ax.axvline(int(e['day']), ls=':', lw=0.7, color='#9AA1A7')
    ax.set(xlim=(-0.5, 28.5), ylim=(0, 950), xticks=[0, 7, 14, 21, 28], yticks=[0, 200, 400, 600, 800], xlabel='Days after treatment grouping', ylabel='Tumor volume (mm³)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(length=2.5, width=0.6)

def legend_handles():
    return [Line2D([0], [0], color='#66717d', ls=ls, lw=1.3, label=label) for ls, label in [('-', 'Vehicle'), ((0, (4, 2)), 'Inhibitor')]]
