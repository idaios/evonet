"""Shared style for the second-paper figures (vector output: SVG + PDF, text kept as text).

Palette: the dataviz reference categorical slots 1-3 (validated all-pairs, light mode:
worst CVD dE 12.6, normal-vision dE 23.0). Orange and aqua are below 3:1 contrast on white,
so every coloured series is also direct-labelled and/or has its own marker shape.
Gray is reserved for nulls, baselines and predictions-free references.
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
GRAY, GRAY_LIGHT = "#8c8c8c", "#c2c2c2"
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
MARKERS = {BLUE: "o", ORANGE: "s", AQUA: "^"}

MM = 1 / 25.4
WIDTH_FULL = 180 * MM  # double column
WIDTH_HALF = 88 * MM   # single column

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
    "font.size": 7,
    "axes.titlesize": 7.5,
    "axes.labelsize": 7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": GRAY_LIGHT,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.5,
    "axes.axisbelow": True,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "lines.linewidth": 1.4,
    "lines.markersize": 4,
    "legend.frameon": False,
    "svg.fonttype": "none",  # keep text editable in SVG
    "pdf.fonttype": 42,      # embed TrueType in PDF
    "figure.dpi": 150,
})


def panel_label(ax, letter, x=-0.16, y=1.04):
    """Bold panel letter at the axes' top-left."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold",
            va="bottom", ha="left", color=INK)


def save(fig, name, outdir=None):
    """Write <name>.svg and <name>.pdf next to this file (or into outdir)."""
    outdir = outdir or os.path.dirname(os.path.abspath(__file__))
    for ext in ("svg", "pdf"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"), bbox_inches="tight")
    plt.close(fig)
