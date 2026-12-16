from __future__ import annotations
import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import fig3_loops as original
PAPER_BG = '#fbfaf7'
INK = '#26313d'
MUTED = '#66717d'
GRID = '#e3ddd4'
FOCAL = '#b8403a'
PROMOTER_COLOR = '#5272d9'
MUTATION_COLOR = '#cf2f2f'
PROMOTER_BIN = 179145000
MUTATION_BIN = 179200000
TSS = 179148357
SPECTRAL_MUTED = LinearSegmentedColormap.from_list('spectral_muted', [(0.0, '#fbfaf7'), (0.14, '#d9e5e8'), (0.3, '#82b0b7'), (0.47, '#3d8b82'), (0.64, '#9aa55b'), (0.8, '#d7a950'), (1.0, '#b95f3a')])
TISSUE_ORDER = ['Lung', 'Breast / mammary', 'Kidney', 'Brain / neural', 'Liver', 'Intestine / colon', 'Pancreas', 'Reproductive', 'Heart / vascular', 'Hematopoietic', 'Skin', 'Musculoskeletal', 'Embryonic', 'Other / unassigned']
TISSUE_COLORS = {'Lung': '#2f7871', 'Breast / mammary': '#b95f3a', 'Kidney': '#7d6899', 'Brain / neural': '#568a9b', 'Liver': '#d19a38', 'Intestine / colon': '#8f6c46', 'Pancreas': '#cf7f54', 'Reproductive': '#a35f82', 'Heart / vascular': '#48788f', 'Hematopoietic': '#5c72a5', 'Skin': '#9a7c5a', 'Musculoskeletal': '#6f8662', 'Embryonic': '#8b8f96', 'Other / unassigned': '#a5a8aa'}

def set_style() -> None:
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 7.2, 'axes.labelsize': 7.8, 'axes.titlesize': 8.3, 'xtick.labelsize': 6.8, 'ytick.labelsize': 6.8, 'legend.fontsize': 6.7, 'figure.facecolor': PAPER_BG, 'axes.facecolor': PAPER_BG, 'savefig.facecolor': PAPER_BG, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'pdf.fonttype': 42, 'ps.fonttype': 42})

def symmetric_matrix(frame: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    bins = np.sort(np.unique(np.concatenate([frame['bin_x'], frame['bin_y']])))
    index = {value: i for i, value in enumerate(bins)}
    matrix = np.full((len(bins), len(bins)), np.nan)
    for row in frame.itertuples(index=False):
        i = index[row.bin_x]
        j = index[row.bin_y]
        matrix[i, j] = row.observed_over_expected
        matrix[j, i] = row.observed_over_expected
    matrix[np.triu_indices_from(matrix, k=0)] = np.nan
    return (bins, matrix)

def draw_local_map(ax: plt.Axes, frame: pd.DataFrame, dataset: str):
    bins, matrix = symmetric_matrix(frame)
    cmap = SPECTRAL_MUTED.copy()
    cmap.set_bad(PAPER_BG)
    vmax = float(np.nanmax(matrix))
    image = ax.imshow(matrix, cmap=cmap, vmin=0, vmax=vmax, interpolation='nearest', aspect='equal')
    promoter_i = int(np.where(bins == PROMOTER_BIN)[0][0])
    mutation_i = int(np.where(bins == MUTATION_BIN)[0][0])
    ax.add_patch(Rectangle((promoter_i - 0.5, mutation_i - 0.5), 1, 1, fill=False, edgecolor=MUTATION_COLOR, linewidth=1.15, zorder=5))
    ax.axvline(promoter_i, color=PROMOTER_COLOR, linewidth=0.65, alpha=0.85)
    ax.axhline(promoter_i, color=PROMOTER_COLOR, linewidth=0.65, alpha=0.85)
    ax.axvline(mutation_i, color=MUTATION_COLOR, linewidth=0.65, alpha=0.85, linestyle=(0, (3, 2)))
    ax.axhline(mutation_i, color=MUTATION_COLOR, linewidth=0.65, alpha=0.85, linestyle=(0, (3, 2)))
    tick_indices = np.arange(0, len(bins), 5)
    tick_labels = [f'{(bins[i] - TSS) / 1000:.0f}' for i in tick_indices]
    ax.set_xticks(tick_indices)
    ax.set_yticks(tick_indices)
    ax.set_xticklabels(tick_labels)
    ax.set_yticklabels(tick_labels)
    ax.set_xlabel('Position relative to PIK3CA TSS [kb]')
    ax.set_ylabel('Position relative to PIK3CA TSS [kb]')
    ax.set_xlim(-0.5, len(bins) - 0.5)
    ax.set_ylim(len(bins) - 0.5, -0.5)
    ax.tick_params(length=2, width=0.55)
    tissue = 'lung' if dataset == 'A549' else 'breast'
    ax.set_title(f'{dataset} {tissue}', fontweight='normal', pad=5)
    return image

def draw_contexts(ax: plt.Axes, context: pd.DataFrame) -> None:
    present = [x for x in TISSUE_ORDER if x in set(context['broad_tissue'])]
    rng = np.random.default_rng(194)
    for y, tissue in enumerate(present):
        values = context.loc[context['broad_tissue'].eq(tissue), 'focal_over_same_distance_mean'].astype(float)
        jitter = rng.uniform(-0.24, 0.24, len(values))
        ax.scatter(values, y + jitter, s=13, color=TISSUE_COLORS[tissue], alpha=0.72, edgecolor=PAPER_BG, linewidth=0.3)
        median = float(values.median())
        ax.plot([median, median], [y - 0.31, y + 0.31], color=INK, linewidth=1.25)
        ax.text(8.92, y, f'{int((values > 1).sum())}/{len(values)}', ha='right', va='center', fontsize=6.1, color=MUTED)
    ax.axvline(1, color=FOCAL, linestyle=(0, (4, 3)), linewidth=0.95)
    ax.set_yticks(range(len(present)))
    ax.set_yticklabels([f"{('Other' if x == 'Other / unassigned' else x)} (n={int(context['broad_tissue'].eq(x).sum())})" for x in present])
    ax.invert_yaxis()
    ax.set_xlim(0, 9.1)
    ax.set_xlabel('Promoter to mutation contact enrichment')
    ax.text(8.92, -0.67, 'Above 1', ha='right', va='center', fontsize=6.1, color=MUTED)
    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)
    for spine in ('left', 'bottom'):
        ax.spines[spine].set_color(GRID)
        ax.spines[spine].set_linewidth(0.7)
    ax.grid(axis='x', color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
