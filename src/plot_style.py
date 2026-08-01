"""Shared plotting style for all figures.

Self-contained: implements the publication-figure conventions used in the
manuscript (three-size font ladder, minimal frame, consistent group palette)
without depending on any external style package.
"""

import matplotlib as mpl
import matplotlib.pyplot as plt

# Group colour palette, threaded consistently across every figure.
#   NT = drug-naive control (neutral grey)   DM = DMSO vehicle (blue)
#   SG = resistant / focal condition (red)   RY = recovered (green)
GROUP_COLORS = {
    "NT": "#7f7f7f",
    "DM": "#4C72B0",
    "SG": "#C44E52",
    "RY": "#55A868",
}

UP_COLOR = "#C44E52"    # up-regulated
DOWN_COLOR = "#4C72B0"  # down-regulated
META_GREY = "#999999"

GROUP_ORDER = ["NT", "DM", "SG", "RY"]


def apply_figure_style(sizes=(8, 7, 6)):
    """Apply a three-step font ladder: (base, annotation, tick).

    base       -> titles, axis labels
    annotation -> legend and in-panel annotation text
    tick       -> tick labels
    """
    base, annot, tick = sizes
    mpl.rcParams.update({
        "figure.dpi": 110,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "font.family": "sans-serif",
        "font.size": base,
        "axes.titlesize": base,
        "axes.labelsize": base,
        "legend.fontsize": annot,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "axes.grid": False,
        "legend.frameon": False,
    })


def set_frame(ax, keep=("left", "bottom")):
    """Hide all spines except those named in `keep`."""
    for name, spine in ax.spines.items():
        spine.set_visible(name in keep)
    ax.tick_params(direction="out", length=3)


def panel_letter(ax, letter, case="upper", dx=-0.14, dy=1.06):
    """Stamp a bold panel letter outside the top-left of the axes."""
    text = letter.upper() if case == "upper" else letter.lower()
    ax.text(dx, dy, text, transform=ax.transAxes,
            fontsize=mpl.rcParams["font.size"] + 2, fontweight="bold",
            va="top", ha="left")


def style_group_ticks(ax, groups=None, axis="x"):
    """Colour and bold the categorical group tick labels."""
    groups = groups or GROUP_ORDER
    labels = ax.get_xticklabels() if axis == "x" else ax.get_yticklabels()
    for label, group in zip(labels, groups):
        if group in GROUP_COLORS:
            label.set_color(GROUP_COLORS[group])
            label.set_fontweight("bold")
