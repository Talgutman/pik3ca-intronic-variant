from __future__ import annotations
import csv
import json
import math
import os
from pathlib import Path
from xml.etree import ElementTree as ET
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import numpy as np
PAPER_BG = '#fbfaf7'
INK = '#26313d'
GRID = '#e4ded5'
SPINE = '#bdb5aa'
CONTROL = '#748895'
KNOCKDOWN = '#2f8f83'
WT_COLOR = '#6f90a1'
MUT_COLOR = '#c86648'

def clean_axis(ax: plt.Axes, grid_axis: str='y') -> None:
    ax.set_facecolor(PAPER_BG)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color(SPINE)
    ax.spines['bottom'].set_color(SPINE)
    ax.tick_params(colors=INK, labelsize=10)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.8, alpha=0.8)
    ax.set_axisbelow(True)

def panel_letter(ax: plt.Axes, letter: str) -> None:
    ax.text(-0.12, 1.12, letter, transform=ax.transAxes, ha='left', va='top', fontsize=16, fontweight='bold', color=INK, clip_on=False)

def plot_knockdown_rna(ax: plt.Axes, replicates: list[dict[str, object]], summary: list[dict[str, object]]) -> None:
    clean_axis(ax)
    panel_letter(ax, 'A')
    conditions = ['Control siRNA', 'PIK3CA DsiRNA']
    colors = [CONTROL, KNOCKDOWN]
    x = np.arange(len(conditions))
    means = [float(next((row['mean'] for row in summary if row['condition'] == cond))) for cond in conditions]
    sems = [float(next((row['sem'] for row in summary if row['condition'] == cond))) for cond in conditions]
    ax.bar(x, means, yerr=sems, color=colors, edgecolor='none', width=0.58, capsize=4, alpha=0.92)
    ax.set_xticks(x)
    ax.set_xticklabels(['Control DsiRNA', 'PIK3CA DsiRNA'])
    ax.set_ylabel('Relative PIK3CA mRNA')
    ax.set_ylim(0, 15.5)

def plot_knockdown_ctg(ax: plt.Axes, summary: list[dict[str, object]]) -> None:
    clean_axis(ax)
    panel_letter(ax, 'B')
    specs = [('Control siRNA', CONTROL, 'o', '-'), ('PIK3CA DsiRNA', KNOCKDOWN, 's', '-')]
    for condition, color, marker, linestyle in specs:
        rows = sorted([row for row in summary if row['condition'] == condition], key=lambda row: int(row['day']))
        ax.errorbar([int(row['day']) for row in rows], [float(row['mean']) for row in rows], yerr=[float(row['sem']) for row in rows], color=color, marker=marker, linestyle=linestyle, linewidth=2.0, markersize=5.8, capsize=3, capthick=0.9, elinewidth=0.9, label=('Control DsiRNA' if condition == 'Control siRNA' else condition))
    ax.set_xlabel('Day')
    ax.set_ylabel('D0-normalized CTG [fold]')
    ax.set_xticks([0, 3, 4, 5])
    ax.set_xlim(-0.25, 5.25)
    ax.set_ylim(0, 11.3)
    ax.legend(frameon=False, fontsize=9, loc='upper left')

def plot_drug_ctg(ax: plt.Axes, summary: list[dict[str, object]], title: str, letter: str, ymax: float) -> None:
    clean_axis(ax)
    panel_letter(ax, letter)
    specs = [('WT', 'no drug', WT_COLOR, 'o', '-'), ('WT', 'drug', WT_COLOR, 'o', '--'), ('Mut', 'no drug', MUT_COLOR, 'o', '-'), ('Mut', 'drug', MUT_COLOR, 'o', '--')]
    for clone, treatment, color, marker, linestyle in specs:
        rows = sorted([row for row in summary if row['clone'] == clone and row['treatment'] == treatment], key=lambda row: int(row['day']))
        ax.errorbar([int(row['day']) for row in rows], [float(row['mean']) for row in rows], yerr=[float(row['sem']) for row in rows], color=color, marker=marker, linestyle=linestyle, linewidth=2.0, markersize=4.4, capsize=3, capthick=0.9, elinewidth=0.9)
    days = sorted({int(row['day']) for row in summary})
    ax.set_xlabel('Day')
    ax.set_ylabel('D0-normalized CTG [fold]')
    ax.set_xticks(days)
    ax.set_xlim(min(days) - 0.2, max(days) + 0.2)
    ax.set_ylim(0, ymax)
    ax.set_title(title, fontsize=12, color=INK, pad=8)
