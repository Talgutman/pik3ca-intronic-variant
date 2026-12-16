from __future__ import annotations
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Patch, Rectangle
from matplotlib.lines import Line2D
PAPER_BG = '#fbfaf7'
INK = '#26313d'
MUTED = '#66717d'
GRID = '#e4ded5'
CCRE = '#c766c8'
A549 = '#2f7871'
MCF7 = '#b95f3a'
LOOP_GREY = '#cfd4d8'
PROMOTER_EDGE = '#5272d9'
SNV_RED = '#cf2f2f'
TSS = 179148357
FOCAL = 179203524
CCRE_START = 179203436
CCRE_END = 179203598

def clean_axis(ax: plt.Axes, grid_axis: str='y') -> None:
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.45)
    ax.set_axisbelow(True)
    for spine in ['top', 'right']:
        ax.spines[spine].set_visible(False)
    for spine in ['left', 'bottom']:
        ax.spines[spine].set_linewidth(0.7)
        ax.spines[spine].set_color(GRID)
    ax.tick_params(axis='both', width=0.6, length=2.5, colors=MUTED)

def kb_from_tss(pos: float) -> float:
    return (pos - TSS) / 1000.0

def draw_hic(ax: plt.Axes, hic: pd.DataFrame) -> None:
    hic = hic.copy()
    colors = {'A549': A549, 'MCF-7': MCF7}
    x = np.arange(len(hic))
    ax.axhline(1, color=MUTED, linestyle=(0, (3, 3)), linewidth=0.85)
    for i, (_, row) in enumerate(hic.iterrows()):
        ratio = float(row['observed_over_background_mean'])
        color = colors[row['dataset']]
        ax.bar(i, ratio, color=color, width=0.58, edgecolor='none')
        ax.text(i, ratio + 0.18, f"{ratio:.2f}x\n{float(row['percentile_vs_background']):.1f}th pct.", ha='center', va='bottom', fontsize=6.7, color=INK, linespacing=1.05)
    ax.set_xticks(x)
    ax.set_xticklabels(['A549\nlung', 'MCF-7\nbreast'])
    ax.set_xlim(-0.55, len(hic) - 0.45)
    ax.set_ylim(0, 6.2)
    ax.set_ylabel('Promoter contact /\nsame-distance background')
    clean_axis(ax, grid_axis='y')

def arc_between(ax: plt.Axes, x1: float, x2: float, y: float, height: float, color: str, lw: float, alpha: float=1.0) -> None:
    center = (x1 + x2) / 2
    width = abs(x2 - x1)
    ax.add_patch(Arc((center, y), width=width, height=height, theta1=0, theta2=180, color=color, linewidth=lw, alpha=alpha))

def draw_arc_row(ax: plt.Axes, row: pd.Series, context: pd.DataFrame, y_base: float, color: str, label: str) -> None:
    promoter_start = kb_from_tss(float(row['promoter_start']))
    promoter_end = kb_from_tss(float(row['promoter_end']))
    ccre_start = kb_from_tss(CCRE_START)
    ccre_end = kb_from_tss(CCRE_END)
    anchor1_start = kb_from_tss(float(row['start1']))
    anchor1_end = kb_from_tss(float(row['end1']))
    anchor2_start = kb_from_tss(float(row['start2']))
    anchor2_end = kb_from_tss(float(row['end2']))
    loop_left = (anchor1_start + anchor1_end) / 2
    loop_right = (anchor2_start + anchor2_end) / 2
    focal_x = kb_from_tss(FOCAL)
    ax.plot([-2, 61], [y_base, y_base], color=GRID, linewidth=1.0)
    range_y = y_base - 0.07
    range_h = 0.14
    ax.add_patch(Rectangle((anchor1_start, range_y), anchor1_end - anchor1_start, range_h, facecolor=color, edgecolor=color, linewidth=0.8, alpha=0.3, zorder=3))
    ax.add_patch(Rectangle((anchor2_start, range_y), anchor2_end - anchor2_start, range_h, facecolor=color, edgecolor=color, linewidth=0.8, alpha=0.3, zorder=3))
    ax.add_patch(Rectangle((promoter_start, range_y), promoter_end - promoter_start, range_h, facecolor=PROMOTER_EDGE, edgecolor=PROMOTER_EDGE, linewidth=0.8, alpha=0.34, zorder=4))
    ax.add_patch(Rectangle((ccre_start, range_y), ccre_end - ccre_start, range_h, facecolor=CCRE, edgecolor=CCRE, linewidth=0.9, alpha=0.4, zorder=5))
    ax.scatter([focal_x], [y_base], color=SNV_RED, s=5, zorder=7)
    for _, ctx in context.iterrows():
        ctx_left = kb_from_tss((float(ctx['start1']) + float(ctx['end1'])) / 2)
        ctx_right = kb_from_tss((float(ctx['start2']) + float(ctx['end2'])) / 2)
        if -2 <= min(ctx_left, ctx_right) and max(ctx_left, ctx_right) <= 60:
            arc_between(ax, ctx_left, ctx_right, y_base + 0.02, 0.42, LOOP_GREY, 0.55, alpha=0.48)
    arc_between(ax, loop_left, loop_right, y_base + 0.02, 1.1, color, 1.2, alpha=0.92)
    ax.text(-3.3, y_base + 0.32, label, ha='right', va='center', fontsize=7.3, fontweight='bold', color=color)

def draw_chiapet(ax: plt.Axes, loops: pd.DataFrame, context_loops: pd.DataFrame) -> None:
    ax.set_xlim(-5, 64)
    ax.set_ylim(-0.2, 2.65)
    ax.set_yticks([])
    for spine in ['top', 'right', 'left']:
        ax.spines[spine].set_visible(False)
    ax.spines['bottom'].set_linewidth(0.7)
    ax.spines['bottom'].set_color(GRID)
    ax.tick_params(axis='x', width=0.6, length=2.5, colors=MUTED)
    ax.set_xlabel('Position relative to PIK3CA TSS (kb)')
    ax.set_xticks([0, 20, 40, 60])
    row_a = loops.loc[loops['dataset'] == 'A549'].iloc[0]
    row_m = loops.loc[loops['dataset'] == 'MCF-7'].iloc[0]
    ctx_a = context_loops.loc[context_loops['dataset'] == 'A549']
    ctx_m = context_loops.loc[context_loops['dataset'] == 'MCF-7']
    draw_arc_row(ax, row_a, ctx_a, 1.85, A549, 'A549 lung')
    draw_arc_row(ax, row_m, ctx_m, 0.55, MCF7, 'MCF-7 breast')
    handles = [Line2D([0], [0], marker='o', color='none', markerfacecolor=SNV_RED, markeredgecolor=SNV_RED, markersize=3.6, label='Focal mutation'), Patch(facecolor=PROMOTER_EDGE, edgecolor=PROMOTER_EDGE, alpha=0.34, label='PIK3CA promoter'), Patch(facecolor=CCRE, edgecolor=CCRE, alpha=0.4, label='CTCF cCRE'), Patch(facecolor=A549, edgecolor=A549, alpha=0.3, label='A549 contact anchor'), Patch(facecolor=MCF7, edgecolor=MCF7, alpha=0.3, label='MCF-7 contact anchor')]
    ax.legend(handles=handles, frameon=True, fancybox=False, framealpha=0.92, facecolor=PAPER_BG, edgecolor=GRID, loc='upper center', bbox_to_anchor=(0.5, -0.25), ncol=2, handlelength=1.0, labelspacing=0.28, columnspacing=0.75, borderpad=0.35, fontsize=6.0)
