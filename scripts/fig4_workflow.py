from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import Arc, Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle
from PIL import Image
PAPER_BG = '#fbfaf7'
INK = '#26313d'
MUTED = '#68737d'
LINE = '#9ca3a7'
WT_COLOR = '#6f90a1'
WT_FILL = '#e9f0f3'
MUT_COLOR = '#c86648'
MUT_FILL = '#f6e9e3'
MODEL_EDGE = '#61717a'
MODEL_FILL = '#f0f3f3'
ASSAY_EDGE = '#8a7148'
ASSAY_FILL = '#f4efe5'
ICON_DIR = Path(__file__).resolve().parents[1] / 'assets/bioicons'

def add_box(ax: plt.Axes, x: float, y: float, width: float, height: float, *, facecolor: str, edgecolor: str, linewidth: float=1.0, radius: float=0.012) -> FancyBboxPatch:
    patch = FancyBboxPatch((x, y), width, height, boxstyle=f'round,pad=0,rounding_size={radius}', facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth)
    ax.add_patch(patch)
    return patch

def add_arrow(ax: plt.Axes, start: tuple[float, float], end: tuple[float, float], *, linewidth: float=0.9, arrow: bool=True) -> None:
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle='-|>' if arrow else '-', mutation_scale=8, linewidth=linewidth, color=LINE, shrinkA=1, shrinkB=2 if arrow else 0, connectionstyle='arc3,rad=0'))

def add_centered_text(ax: plt.Axes, x: float, y: float, text: str, *, size: float, weight: str='normal', color: str=INK, linespacing: float=1.08) -> None:
    ax.text(x, y, text, ha='center', va='center', fontsize=max(size, 6.2), fontweight=weight, color=color, linespacing=linespacing)

def load_tinted_icon(path: Path, color: str) -> np.ndarray:
    """Load a rendered Bioicons asset, remove its white field, and tint it."""
    image = np.asarray(Image.open(path).convert('RGBA'), dtype=float) / 255.0
    rgb = image[..., :3]
    opacity = np.clip(np.max(1.0 - rgb, axis=2) * 1.45, 0.0, 1.0)
    occupied = opacity > 0.025
    rows, columns = np.where(occupied)
    if rows.size == 0:
        raise ValueError(f'Icon appears empty after background removal: {path}')
    image = image[rows.min():rows.max() + 1, columns.min():columns.max() + 1]
    opacity = opacity[rows.min():rows.max() + 1, columns.min():columns.max() + 1]
    tint = np.array([int(color[index:index + 2], 16) for index in (1, 3, 5)]) / 255.0
    image[..., :3] = tint
    image[..., 3] = opacity
    return image

def add_bioicon(ax: plt.Axes, filename: str, x: float, y: float, *, zoom: float, color: str=ASSAY_EDGE) -> None:
    icon = load_tinted_icon(ICON_DIR / filename, color)
    artist = AnnotationBbox(OffsetImage(icon, zoom=zoom, interpolation='lanczos'), (x, y), xycoords='data', frameon=False, box_alignment=(0.5, 0.5), zorder=5)
    ax.add_artist(artist)

def add_method_card(ax: plt.Axes, x: float, y: float, width: float, height: float, *, icon: str, title: str, subtitle: str, icon_zoom: float) -> None:
    add_box(ax, x, y, width, height, facecolor=ASSAY_FILL, edgecolor=ASSAY_EDGE, linewidth=1.05, radius=0.01)
    center_x = x + width / 2
    add_bioicon(ax, icon, center_x, y + height * 0.76, zoom=icon_zoom)
    ax.text(center_x, y + height * 0.38, title, ha='center', va='center', fontsize=6.8, fontweight='bold', color=INK)
    ax.text(center_x, y + height * 0.17, subtitle, ha='center', va='center', fontsize=6.2, color=MUTED, linespacing=1.0)

def draw_bioicons_workflow(ax: plt.Axes) -> list[dict[str, str]]:
    """Draw the experiment-specific workflow requested for Figure 4."""
    add_box(ax, 0.105, 0.715, 0.185, 0.205, facecolor=MODEL_FILL, edgecolor=MODEL_EDGE, linewidth=1.05)
    add_centered_text(ax, 0.1975, 0.85, 'A549', size=9.4, weight='bold')
    add_centered_text(ax, 0.1975, 0.778, 'lung\nadenocarcinoma\ncell line', size=5.8, color=MUTED)
    add_arrow(ax, (0.292, 0.8175), (0.435, 0.8175), linewidth=1.0)
    add_bioicon(ax, 'CRISPR_Cas9.rendered.png', 0.363, 0.865, zoom=0.026, color=MODEL_EDGE)
    add_centered_text(ax, 0.363, 0.752, 'CRISPR editing\nand clonal\nisolation', size=5.2, color=MUTED, linespacing=1.0)
    add_box(ax, 0.438, 0.682, 0.255, 0.27, facecolor=PAPER_BG, edgecolor=MODEL_EDGE, linewidth=1.0)
    add_centered_text(ax, 0.5655, 0.918, 'A549-derived clones', size=7.3, weight='bold')
    add_box(ax, 0.458, 0.715, 0.099, 0.155, facecolor=WT_FILL, edgecolor=WT_COLOR, linewidth=1.05, radius=0.008)
    add_centered_text(ax, 0.5075, 0.7925, 'WT', size=8.8, weight='bold', color=WT_COLOR)
    add_box(ax, 0.574, 0.715, 0.099, 0.155, facecolor=MUT_FILL, edgecolor=MUT_COLOR, linewidth=1.05, radius=0.008)
    add_centered_text(ax, 0.6235, 0.7925, 'Mut', size=8.8, weight='bold', color=MUT_COLOR)
    ax.plot([0.5655, 0.5655], [0.682, 0.635], color=LINE, linewidth=0.95)
    ax.plot([0.255, 0.745], [0.635, 0.635], color=LINE, linewidth=0.95)
    add_arrow(ax, (0.255, 0.635), (0.255, 0.58), linewidth=0.95)
    add_arrow(ax, (0.745, 0.635), (0.745, 0.58), linewidth=0.95)
    add_centered_text(ax, 0.255, 0.556, 'In vitro', size=7.5, weight='bold', color=INK)
    add_centered_text(ax, 0.745, 0.556, 'In vivo', size=7.5, weight='bold', color=INK)
    ax.plot([0.055, 0.455], [0.523, 0.523], color=ASSAY_EDGE, linewidth=0.85, alpha=0.75)
    ax.plot([0.545, 0.945], [0.523, 0.523], color=ASSAY_EDGE, linewidth=0.85, alpha=0.75)
    card_y = 0.185
    card_h = 0.275
    add_method_card(ax, 0.055, card_y, 0.19, card_h, icon='microtube-closed-blue-empty.rendered.png', title='RT-qPCR', subtitle='$\\it{PIK3CA}$ mRNA\nexpression', icon_zoom=0.05)
    add_method_card(ax, 0.265, card_y, 0.19, card_h, icon='96_well_plate_cells.rendered.png', title='CellTiter-Glo', subtitle='Cell growth\nover time', icon_zoom=0.023)
    add_method_card(ax, 0.545, card_y, 0.175, card_h, icon='simple-syringe-cartoon.rendered.png', title='Cell inoculation', subtitle='Subcutaneous\ninjection of\nWT or Mut cells', icon_zoom=0.02)
    add_arrow(ax, (0.722, card_y + card_h / 2), (0.765, card_y + card_h / 2), linewidth=0.95)
    add_method_card(ax, 0.768, card_y, 0.177, card_h, icon='Mouse.rendered.png', title='Xenografts', subtitle='Tumor growth in\nBALB/c nude mice', icon_zoom=0.027)
    return [{'branch': 'In vitro', 'assay': 'RT-qPCR', 'outcome': 'PIK3CA mRNA expression'}, {'branch': 'In vitro', 'assay': 'CellTiter-Glo', 'outcome': 'Cell growth over time'}, {'branch': 'In vivo', 'assay': 'Cell inoculation followed by xenograft monitoring', 'outcome': 'Tumor growth in BALB/c nude mice'}]
