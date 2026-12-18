"""Shared matplotlib style for paper figures (static PNG/PDF).

Categorical slots follow the validated reference palette order (blue, orange,
aqua) and are never cycled past three on one axes; text stays in neutral inks.
"""
import matplotlib as mpl

SERIES = ["#257de0", "#f47230", "#00b894"]
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"


def apply():
    mpl.rcParams.update({
        "figure.dpi": 120, "savefig.dpi": 300, "savefig.bbox": "tight",
        "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
        "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2, "ytick.color": TEXT2,
        "text.color": TEXT, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False,
        "lines.linewidth": 2.0, "lines.markersize": 6,
        "axes.prop_cycle": mpl.cycler(color=SERIES),
        "legend.frameon": False,
    })
