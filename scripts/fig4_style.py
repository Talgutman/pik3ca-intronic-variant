from __future__ import annotations
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
PAPER_BG = '#fbfaf7'
INK = '#26313d'
MUTED = '#66717d'
GRID = '#e4ded5'
WT_COLOR = '#6f90a1'
MUT_COLOR = '#c86648'
MUT61_COLOR = '#c86648'

def set_style() -> None:
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 9.1, 'axes.labelsize': 10.4, 'xtick.labelsize': 9.1, 'ytick.labelsize': 9.1, 'legend.fontsize': 9.1, 'figure.facecolor': PAPER_BG, 'axes.facecolor': PAPER_BG, 'savefig.facecolor': PAPER_BG, 'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'text.color': INK, 'pdf.fonttype': 42, 'ps.fonttype': 42})

def clean_axis(ax: plt.Axes, grid_axis: str='y') -> None:
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.45)
    ax.set_axisbelow(True)
    for spine in ['top', 'right']:
        ax.spines[spine].set_visible(False)
    for spine in ['left', 'bottom']:
        ax.spines[spine].set_linewidth(0.7)
        ax.spines[spine].set_color(GRID)
    ax.tick_params(axis='both', width=0.6, length=2.5, colors=MUTED)

def plot_qpcr_panel(ax: plt.Axes, direct: pd.DataFrame) -> None:
    order = ['Non Mutated', 'Mutated']
    color_map = {'Non Mutated': WT_COLOR, 'Mutated': MUT_COLOR}
    plot_df = direct.copy()
    plot_df['x'] = plot_df['Sample'].map({name: idx for idx, name in enumerate(order)})
    ax.bar(plot_df['x'], plot_df['Expression'], color=[color_map[s] for s in plot_df['Sample']], width=0.56, alpha=0.9, edgecolor='none', zorder=2)
    for _, row in plot_df.iterrows():
        x = float(row['x'])
        y = float(row['Expression'])
        err = float(row['Expression SEM'])
        ax.errorbar(x, y, yerr=err, fmt='none', ecolor=INK, elinewidth=0.9, capsize=2.2, capthick=0.9, zorder=3)
        ax.scatter([x], [y], s=22, color=INK, zorder=4)
        ax.text(x, y + err + 0.08, f'{y:.2f}', ha='center', va='bottom', fontsize=8.8, color=INK)
    ax.set_xlim(-0.35, 1.35)
    ax.set_ylim(0, 1.38)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['WT', 'Mut'])
    ax.set_ylabel('Normalized PIK3CA\nexpression')
    ax.set_xlabel('Clone')
    clean_axis(ax, grid_axis='y')

def plot_ctg_panel(ax: plt.Axes, ctg: pd.DataFrame) -> None:
    color_map = {'WT 20': WT_COLOR, 'H61': MUT61_COLOR}
    label_map = {'WT 20': 'WT', 'H61': 'Mut'}
    day_order = ['D0', 'D1', 'D2', 'D3', 'D4']
    x = np.arange(len(day_order))
    for series in ['WT 20', 'H61']:
        subset = ctg.loc[ctg['series'] == series].copy()
        y = subset['value'].to_numpy(dtype=float)
        s = subset['sd'].to_numpy(dtype=float)
        color = color_map[series]
        ax.fill_between(x, y - s, y + s, color=color, alpha=0.12, linewidth=0)
        ax.plot(x, y, color=color, linewidth=1.35, marker='o', markersize=3.7, label=label_map[series])
    ax.set_xticks(x)
    ax.set_xticklabels(day_order)
    ax.set_xlim(-0.15, len(day_order) - 0.85)
    ax.set_ylim(0.75, 24.6)
    ax.set_ylabel('D0-normalized CTG')
    ax.set_xlabel('Day')
    ax.legend(frameon=True, framealpha=1, edgecolor=GRID, facecolor=PAPER_BG, loc='upper left', bbox_to_anchor=(0.02, 0.62), ncol=1, borderpad=0.35, handlelength=1.7, labelspacing=0.45)
    clean_axis(ax, grid_axis='y')
