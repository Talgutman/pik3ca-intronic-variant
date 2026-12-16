#!/usr/bin/env python3
"""Plot the reported TCGA expression and Enformer comparisons."""

from pathlib import Path
import json
import os
import shutil

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "outputs/single_variant_runs/pik3ca_tcga_20260421"
SOURCE_DIR = ROOT / "data/figures/fig2"
OUT_DIR = ROOT / "results/figure2"

os.environ.setdefault("MPLCONFIGDIR", str(OUT_DIR / ".matplotlib_cache"))
os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Copy style settings from original script
PAPER_BG = "#ffffff"
INK = "#26313d"
MUTED = "#66717d"
GRID = "#e2e2e2"
NULL_GREY = "#aab0b5"
CAGE = "#c86648"
PROMOTER = "#4f8f8a"
NONCARRIER = "#7895a3"
CARRIER = "#c86648"


def set_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "figure.facecolor": PAPER_BG,
        "axes.facecolor": PAPER_BG,
        "savefig.facecolor": PAPER_BG,
        "axes.edgecolor": GRID,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "text.color": INK,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def panel_letter(ax, letter: str) -> None:
    ax.text(-0.10, 1.06, letter, transform=ax.transAxes, fontsize=12,
            fontweight="bold", ha="left", va="bottom", color=INK)


def clean_axis(ax, grid_axis: str = "y") -> None:
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.45)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_linewidth(0.7)
        ax.spines[spine].set_color(GRID)
    ax.tick_params(axis="both", width=0.6, length=2.5, colors=MUTED)


def q_label(value: float) -> str:
    """Format q-value with 3 decimal places."""
    return f"q = {value:.3f}"  # FIXED: .3f instead of .3g


def p_label(value: float) -> str:
    if value < 0.001:
        return "P < 0.001"
    return f"P = {value:.3f}"


def plot_carrier_frequency_panel(ax, data: pd.DataFrame) -> None:
    y = np.arange(len(data))
    ax.barh(y, data["carrier_percent"], color=NONCARRIER, alpha=0.85, height=0.68)
    ax.set_yticks(y)
    ax.set_yticklabels(data["cohort_label_with_n"])
    ax.set_xlabel("Carrier frequency [%]")
    ax.set_ylabel("TCGA cohort")
    ax.set_title("Focal mutation carriers across TCGA cohorts", loc="center",
                 fontsize=9, fontweight="normal", color=INK, pad=8)
    xmax = float(data["carrier_percent"].max())
    ax.set_xlim(0, xmax * 1.18)
    for yi, row in enumerate(data.itertuples(index=False)):
        ax.text(float(row.carrier_percent) + xmax * 0.025, yi,
                f"{row.carrier_percent:.1f}", ha="left", va="center",
                fontsize=8, color=MUTED)
    clean_axis(ax, grid_axis="x")


def plot_expression_panel(ax, data: pd.DataFrame, stats: dict) -> None:
    non = data.loc[~data["is_carrier"], "pik3ca_hiseqv2"].astype(float).to_numpy()
    car = data.loc[data["is_carrier"], "pik3ca_hiseqv2"].astype(float).to_numpy()
    groups = [non, car]
    colors = [NONCARRIER, CARRIER]
    rng = np.random.default_rng(20260712)

    parts = ax.violinplot(groups, positions=[0, 1], widths=0.68, showextrema=False)
    for body, color in zip(parts["bodies"], colors):
        body.set_facecolor(color)
        body.set_edgecolor("none")
        body.set_alpha(0.16)

    box = ax.boxplot(groups, positions=[0, 1], widths=0.30, patch_artist=True,
                     showfliers=False,
                     medianprops={"color": INK, "linewidth": 1.0},
                     whiskerprops={"color": MUTED, "linewidth": 0.75},
                     capprops={"color": MUTED, "linewidth": 0.75},
                     boxprops={"color": MUTED, "linewidth": 0.75})
    for patch, color in zip(box["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.34)

    for pos, values, color in zip([0, 1], groups, colors):
        alpha = 0.72 if len(values) <= 80 else 0.14
        size = 9 if len(values) <= 80 else 5
        jitter = rng.uniform(-0.10, 0.10, len(values))
        ax.scatter(pos + jitter, values, s=size, color=color, alpha=alpha,
                   linewidths=0, zorder=3)

    ax.scatter([0, 1], [stats["noncarrier_median"], stats["carrier_median"]],
               s=24, color=INK, zorder=4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"Non-carriers\nn={stats['n_noncarrier']}",
                        f"Carriers\nn={stats['n_carrier']}"])
    ax.set_title(
        f"{stats['cohort_label']}: median difference {stats['delta_median']:+.2f}\n{q_label(stats['q_one_sided'])}",
        loc="center", fontsize=9, fontweight="normal", color=INK, pad=8)
    ax.set_ylabel("PIK3CA expression\n[log2(normalized count + 1)]")
    clean_axis(ax)


def plot_null_distribution_panel(ax, null_df: pd.DataFrame, summary_row: dict, claim: dict) -> None:
    values = null_df["median_delta"].astype(float)
    focal = float(summary_row["focal_value"])
    pval = float(summary_row["p_high_plus1"])
    n_pos = int(summary_row["n_positive"])
    n_tracks = int(summary_row["n_tracks"])

    lo = values.quantile(0.005)
    hi = values.quantile(0.995)
    plot_values = values[(values >= lo) & (values <= hi)]

    ax.hist(plot_values, bins=46, color=NULL_GREY, alpha=0.75, edgecolor=PAPER_BG,
            linewidth=0.30, zorder=2)
    ax.set_xlim(lo, hi)
    raw_ymax = ax.get_ylim()[1]
    ax.set_ylim(0, raw_ymax * 1.16)
    ax.axvline(focal, color=claim["color"], linewidth=1.45, zorder=4)
    ax.scatter([focal], [raw_ymax * 0.93], s=34, color=claim["color"],
               edgecolor=PAPER_BG, linewidth=0.7, zorder=5)
    ax.set_title(f"{claim['family']}\n{n_pos}/{n_tracks} positive; {p_label(pval)}",
                 loc="center", fontsize=9, fontweight="normal", color=INK, pad=9)
    ax.annotate("focal", xy=(focal, raw_ymax * 1.055), xytext=(7, 0),
                textcoords="offset points", ha="left", va="bottom", fontsize=8,
                color=claim["color"], fontweight="bold", clip_on=False)
    ax.set_xlabel("Median Δ [log$_{10}$(1 + prediction)]" if claim["family"] == "CAGE" else "Median Δ [raw prediction]")
    ax.set_ylabel("Null variants")
    clean_axis(ax, grid_axis="y")
    from matplotlib.ticker import MaxNLocator
    ax.yaxis.set_major_locator(MaxNLocator(3, integer=True))


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    set_style()

    # Load data from existing artifacts
    carrier_freq = pd.read_csv(SOURCE_DIR / "fig2_expression_enformer_carrier_frequency.tsv", sep="\t")
    expr = pd.read_csv(SOURCE_DIR / "fig2_expression_enformer_expression_data.tsv", sep="\t")
    expr_summary = pd.read_csv(SOURCE_DIR / "fig2_expression_enformer_expression_summary.tsv", sep="\t")
    null_df = pd.read_csv(SOURCE_DIR / "fig2_expression_enformer_null_distributions.tsv", sep="\t")
    null_summary = pd.read_csv(SOURCE_DIR / "fig2_expression_enformer_null_summary.tsv", sep="\t")

    # Match by cohort identity; reject ambiguous/missing summaries.
    from figure2_summary import cohort_summary

    # Build null summary dicts
    cage_summary = {
        "focal_value": null_summary.loc[null_summary["family"] == "CAGE", "focal_value"].iloc[0],
        "p_high_plus1": null_summary.loc[null_summary["family"] == "CAGE", "empirical_p_high_plus1"].iloc[0],
        "n_positive": int(null_summary.loc[null_summary["family"] == "CAGE", "focal_n_positive"].iloc[0]),
        "n_tracks": int(null_summary.loc[null_summary["family"] == "CAGE", "focal_n_tracks"].iloc[0]),
    }
    prom_summary = {
        "focal_value": null_summary.loc[null_summary["family"] == "Promoter histone", "focal_value"].iloc[0],
        "p_high_plus1": null_summary.loc[null_summary["family"] == "Promoter histone", "empirical_p_high_plus1"].iloc[0],
        "n_positive": int(null_summary.loc[null_summary["family"] == "Promoter histone", "focal_n_positive"].iloc[0]),
        "n_tracks": int(null_summary.loc[null_summary["family"] == "Promoter histone", "focal_n_tracks"].iloc[0]),
    }

    claims = [
        {"family": "CAGE", "color": CAGE},
        {"family": "Promoter histone", "color": PROMOTER},
    ]

    # Create figure
    fig = plt.figure(figsize=(6.5,8.5), facecolor=PAPER_BG)
    ax_a = fig.add_axes([.225,.62,.745,.34])
    ax_b1 = fig.add_axes([.14,.31,.355,.20])
    ax_b2 = fig.add_axes([.615,.31,.355,.20],sharey=ax_b1)
    ax_c = fig.add_axes([.14,.075,.355,.145])
    ax_d = fig.add_axes([.615,.075,.355,.145])

    plot_carrier_frequency_panel(ax_a, carrier_freq)

    projects = [("TCGA_LUSC", "LUSC"), ("TCGA_BRCA", "BRCA")]
    for ax, (project, _label) in zip([ax_b1, ax_b2], projects):
        stats = cohort_summary(expr_summary, project)
        plot_expression_panel(ax, expr.loc[expr["Proj_name"] == project].copy(), stats)

    plot_null_distribution_panel(ax_c, null_df.loc[null_df["family"] == "CAGE"], cage_summary, claims[0])
    plot_null_distribution_panel(ax_d, null_df.loc[null_df["family"] == "Promoter histone"], prom_summary, claims[1])

    panel_letter(ax_a, "A")
    panel_letter(ax_b1, "B")
    panel_letter(ax_c, "C")
    panel_letter(ax_d, "D")

    ax_b2.set_ylabel("")
    ax_b2.tick_params(axis="y", labelleft=False)
    ax_b1.set_ylabel("PIK3CA expression\n[log2(normalized count + 1)]")

    from matplotlib.text import Text
    from matplotlib.ticker import MaxNLocator
    for ax in [ax_c,ax_d]:ax.xaxis.set_major_locator(MaxNLocator(4))
    # Align panel letters at fixed left edges independently of label width.
    for ax in [ax_a,ax_b1,ax_c,ax_d]:
        for t in list(ax.texts):
            if t.get_text() in ['A','B','C','D']:t.remove()
    for x,y,label in [(.02,.98,'A'),(.02,.565,'B'),(.02,.275,'C'),(.525,.275,'D')]:
        fig.text(x,y,label,fontsize=12,weight='bold',va='top')
    __import__('gene_labels').italicize_genes(fig);fig.canvas.draw()
    text=[t for t in fig.findobj(Text) if t.get_visible() and t.get_text()]
    assert min(t.get_fontsize() for t in text)>=8
    bounds=fig.bbox
    excluded=set()
    for ax in fig.axes:
        for t in ax.get_xticklabels():
            if not ax.get_xlim()[0]<=t.get_position()[0]<=ax.get_xlim()[1]:excluded.add(t)
        for t in ax.get_yticklabels():
            if not ax.get_ylim()[0]<=t.get_position()[1]<=ax.get_ylim()[1]:excluded.add(t)
    for t in text:
        if t in excluded:continue
        bb=t.get_window_extent(fig.canvas.get_renderer())
        assert bb.x0>=0 and bb.y0>=0 and bb.x1<=bounds.x1 and bb.y1<=bounds.y1,(t.get_text(),bb)
    (OUT_DIR/'text_audit.json').write_text(json.dumps([{'text':t.get_text(),'font_pt':t.get_fontsize()} for t in text],indent=2))
    # Save at exact final dimensions; no tight-bbox scaling.

    fig.savefig(OUT_DIR / "fig2_expression_enformer.png", dpi=300)
    fig.savefig(OUT_DIR / "fig2_expression_enformer.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
