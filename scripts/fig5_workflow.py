from __future__ import annotations
import json
import os
from pathlib import Path
import numpy as np
ICON_DIR = Path(__file__).resolve().parents[1] / 'assets/bioicons'
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from PIL import Image
PAPER_BG = '#fbfaf7'
INK = '#26313d'
MUTED = '#68737d'
LINE = '#9ca3a7'
WT_COLOR = '#6f90a1'
WT_FILL = '#e9f0f3'
MUT_COLOR = '#c86648'
MUT_FILL = '#f6e9e3'
GENETIC = '#2f8f83'
GENETIC_FILL = '#e7f2ef'
DRUG = '#8a7148'
DRUG_FILL = '#f4efe5'
MODEL_EDGE = '#61717a'

def add_box(ax: plt.Axes, x: float, y: float, width: float, height: float, *, facecolor: str, edgecolor: str, linewidth: float=1.0, radius: float=0.01, linestyle: str='-') -> None:
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle=f'round,pad=0,rounding_size={radius}', facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth, linestyle=linestyle))

def add_arrow(ax: plt.Axes, start: tuple[float, float], end: tuple[float, float], *, linewidth: float=0.9) -> None:
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle='-|>', mutation_scale=8, linewidth=linewidth, color=LINE, shrinkA=1, shrinkB=2, connectionstyle='arc3,rad=0'))

def add_text(ax: plt.Axes, x: float, y: float, text: str, *, size: float, weight: str='normal', color: str=INK, ha: str='center') -> None:
    ax.text(x, y, text, ha=ha, va='center', fontsize=max(size, 6.4), fontweight=weight, color=color, linespacing=1.02)

def load_tinted_icon(path: Path, color: str, crop: tuple[float, float, float, float] | None=None) -> np.ndarray:
    image = np.asarray(Image.open(path).convert('RGBA'), dtype=float) / 255.0
    if crop is not None:
        height, width = image.shape[:2]
        left, top, right, bottom = crop
        image = image[int(top * height):int(bottom * height), int(left * width):int(right * width)]
    rgb = image[..., :3]
    opacity = np.clip(np.max(1.0 - rgb, axis=2) * 1.45, 0.0, 1.0)
    rows, columns = np.where(opacity > 0.025)
    if rows.size == 0:
        raise ValueError(f'Icon appears empty after background removal: {path}')
    row_slice = slice(rows.min(), rows.max() + 1)
    column_slice = slice(columns.min(), columns.max() + 1)
    image = image[row_slice, column_slice]
    opacity = opacity[row_slice, column_slice]
    tint = np.array([int(color[index:index + 2], 16) for index in (1, 3, 5)]) / 255.0
    image[..., :3] = tint
    image[..., 3] = opacity
    return image

def add_icon(ax: plt.Axes, filename: str, x: float, y: float, *, zoom: float, color: str, crop: tuple[float, float, float, float] | None=None) -> None:
    icon = load_tinted_icon(ICON_DIR / filename, color, crop=crop)
    ax.add_artist(AnnotationBbox(OffsetImage(icon, zoom=zoom, interpolation='lanczos'), (x, y), xycoords='data', frameon=False, box_alignment=(0.5, 0.5), zorder=5))

def add_small_card(ax: plt.Axes, x: float, y: float, width: float, height: float, *, text: str, edgecolor: str, facecolor: str, icon: str | None=None, icon_zoom: float=0.02, icon_crop: tuple[float, float, float, float] | None=None, fontsize: float=5.9, weight: str | None=None) -> None:
    add_box(ax, x, y, width, height, facecolor=facecolor, edgecolor=edgecolor, linewidth=0.95, radius=0.008)
    if icon:
        add_icon(ax, icon, x + width * 0.5, y + height * 0.69, zoom=icon_zoom, color=edgecolor, crop=icon_crop)
        text_y = y + height * 0.29
    else:
        text_y = y + height * 0.5
    text_weight = weight if weight is not None else 'bold' if '\n' not in text else 'normal'
    add_text(ax, x + width / 2, text_y, text, size=fontsize, weight=text_weight)

def draw_workflow(ax):
    # Shared experimental material.
    add_box(ax, 0.355, 0.835, 0.290, 0.140, facecolor=PAPER_BG, edgecolor=MODEL_EDGE, linewidth=1.05)
    add_text(ax, 0.500, 0.950, "A549-derived clones", size=7.6, weight="bold")
    add_box(ax, 0.380, 0.852, 0.110, 0.066, facecolor=WT_FILL, edgecolor=WT_COLOR, linewidth=0.95, radius=0.007)
    add_text(ax, 0.435, 0.885, "WT", size=7.5, weight="bold", color=WT_COLOR)
    add_box(ax, 0.510, 0.852, 0.110, 0.066, facecolor=MUT_FILL, edgecolor=MUT_COLOR, linewidth=0.95, radius=0.007)
    add_text(ax, 0.565, 0.885, "Mut", size=7.5, weight="bold", color=MUT_COLOR)

    ax.plot([0.500, 0.500], [0.835, 0.790], color=LINE, linewidth=0.95)
    ax.plot([0.250, 0.750], [0.790, 0.790], color=LINE, linewidth=0.95)
    add_arrow(ax, (0.250, 0.790), (0.250, 0.742))
    add_arrow(ax, (0.750, 0.790), (0.750, 0.742))

    # Major branches.
    add_box(ax, 0.025, 0.045, 0.455, 0.675, facecolor="#f8fbfa", edgecolor=GENETIC, linewidth=1.0, radius=0.012)
    add_box(ax, 0.520, 0.045, 0.455, 0.675, facecolor="#fcfaf5", edgecolor=DRUG, linewidth=1.0, radius=0.012)
    add_text(ax, 0.2525, 0.675, "RNA-mediated knockdown", size=7.8, weight="bold", color=GENETIC)
    add_text(ax, 0.7475, 0.675, "Pharmacologic inhibition", size=7.8, weight="bold", color=DRUG)

    # Genetic arm: only the mutation-bearing clone was used.
    add_small_card(
        ax,
        0.052,
        0.500,
        0.105,
        0.105,
        text="Mut cells",
        edgecolor=MODEL_EDGE,
        facecolor=PAPER_BG,
        fontsize=5.6,
        weight="normal",
    )
    add_arrow(ax, (0.159, 0.5525), (0.205, 0.5525))
    add_small_card(
        ax,
        0.208,
        0.455,
        0.225,
        0.195,
        text="Non-targeting control vs\n$\\it{PIK3CA}$-targeting DsiRNA",
        edgecolor=GENETIC,
        facecolor=GENETIC_FILL,
        icon="rnai.rendered.png",
        icon_zoom=0.060,
        icon_crop=(0.02, 0.215, 0.305, 0.300),
        fontsize=5.8,
    )
    ax.plot([0.3205, 0.3205], [0.455, 0.390], color=LINE, linewidth=0.9)
    ax.plot([0.144, 0.368], [0.390, 0.390], color=LINE, linewidth=0.9)
    add_arrow(ax, (0.144, 0.390), (0.144, 0.342))
    add_arrow(ax, (0.368, 0.390), (0.368, 0.342))
    add_small_card(
        ax,
        0.052,
        0.115,
        0.184,
        0.215,
        text="$\\it{PIK3CA}$ mRNA\nexpression",
        edgecolor=GENETIC,
        facecolor=GENETIC_FILL,
        icon="microtube-closed-blue-empty.rendered.png",
        icon_zoom=0.041,
        fontsize=5.7,
    )
    add_small_card(
        ax,
        0.276,
        0.115,
        0.184,
        0.215,
        text="Cell growth\nover time",
        edgecolor=GENETIC,
        facecolor=GENETIC_FILL,
        icon="96_well_plate_cells.rendered.png",
        icon_zoom=0.018,
        fontsize=5.7,
    )

    # Pharmacologic arm: in-vitro and in-vivo inhibitor tests.
    add_text(ax, 0.548, 0.602, "In vitro", size=6.4, weight="bold", color=INK, ha="left")
    add_small_card(ax, 0.548, 0.445, 0.115, 0.115, text="WT and\nMut cells", edgecolor=MODEL_EDGE, facecolor=PAPER_BG, fontsize=5.6)
    add_arrow(ax, (0.665, 0.5025), (0.696, 0.5025))
    add_small_card(
        ax,
        0.699,
        0.415,
        0.126,
        0.175,
        text="Untreated vs\nalpelisib or\ncopanlisib",
        edgecolor=DRUG,
        facecolor=DRUG_FILL,
        icon="pill_blue.rendered.png",
        icon_zoom=0.020,
        fontsize=5.1,
    )
    add_arrow(ax, (0.827, 0.5025), (0.854, 0.5025))
    add_small_card(
        ax,
        0.857,
        0.415,
        0.092,
        0.175,
        text="Cell\ngrowth",
        edgecolor=DRUG,
        facecolor=DRUG_FILL,
        icon="96_well_plate_cells.rendered.png",
        icon_zoom=0.014,
        fontsize=5.2,
    )

    ax.plot([0.548, 0.949], [0.375, 0.375], color=DRUG, linewidth=0.7, alpha=0.45)
    add_text(ax, 0.548, 0.340, "In vivo", size=6.4, weight="bold", color=INK, ha="left")
    add_small_card(
        ax,
        0.548,
        0.125,
        0.115,
        0.175,
        text="WT and Mut\nxenografts",
        edgecolor=MODEL_EDGE,
        facecolor=PAPER_BG,
        icon="Mouse.rendered.png",
        icon_zoom=0.018,
        fontsize=5.1,
    )
    add_arrow(ax, (0.665, 0.2125), (0.696, 0.2125))
    add_small_card(
        ax,
        0.699,
        0.125,
        0.126,
        0.175,
        text="Vehicle vs\nalpelisib or\ncopanlisib",
        edgecolor=DRUG,
        facecolor=DRUG_FILL,
        icon="pill_blue.rendered.png",
        icon_zoom=0.020,
        fontsize=5.2,
    )
    add_arrow(ax, (0.827, 0.2125), (0.854, 0.2125))
    add_small_card(
        ax,
        0.857,
        0.125,
        0.092,
        0.175,
        text="Tumor\ngrowth",
        edgecolor=DRUG,
        facecolor=DRUG_FILL,
        icon="cancerous-cell-1.rendered.png",
        icon_zoom=0.013,
        fontsize=5.2,
    )

