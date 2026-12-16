from __future__ import annotations
import json
import csv
import os
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
INK = '#26313d'
MUT = '#c84b3a'
COMP = '#3f7f93'
EXP = '#8f6a3f'
SOFT_RED = '#f5e8e4'
SOFT_COMP = '#f3f8fc'
SOFT_EXP = '#fbf7ef'
COMP_CARD = '#deebf4'
EXP_CARD = '#eee5d3'
MUTED = '#64717c'
LINE = '#9a9993'

def c_round_box(ax, x, y, w, h, text, *, facecolor, edgecolor, fontsize=8, weight='normal', lw=0.9, radius=0.01, linestyle='-'):
    box = FancyBboxPatch((x, y), w, h, boxstyle=f'round,pad=0.000,rounding_size={radius}', linewidth=lw, linestyle=linestyle, edgecolor=edgecolor, facecolor=facecolor)
    ax.add_patch(box)
    if text:
        ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=fontsize, fontweight=weight, color=INK, linespacing=1.16)
    return box

def c_arrow(ax, xy1, xy2, *, color=LINE, lw=1.0, rad=0.0):
    ax.add_patch(FancyArrowPatch(xy1, xy2, arrowstyle='-|>', mutation_scale=9, linewidth=lw, color=color, shrinkA=2, shrinkB=3, connectionstyle=f'arc3,rad={rad}'))
