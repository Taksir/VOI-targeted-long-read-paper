"""Shared style for the paper figures. No data values live here, only names, colours and layout."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = Path(__file__).resolve().parent
CM = 1 / 2.54
W1, W2 = 12 * CM, 17 * CM  # single and full width

# policy name in result files -> (label, colour, marker, linestyle, hatch)
# Colour-blind safe (Okabe-Ito) plus marker, line style and hatch, so each policy also reads in greyscale.
POLICY = {
    "none":         ("No panel",                "#555555", "x", (0, (4, 2)),   "oo"),
    "uniform":      ("Random genes",            "#9a9a9a", "+", (0, (1, 1)),   ".."),
    "expr":         ("Expression only",         "#CC79A7", "v", (0, (3, 1, 1, 1)), "xx"),
    "K":            ("K-value",                 "#E69F00", "s", "-",           "//"),
    "K_expr50":     ("K-value, top half by expression", "#D55E00", "D", "-",  "\\\\"),
    "invvar":       ("Posterior variance",      "#56B4E9", "^", "-",           "--"),
    "invvar_gridsize": ("Posterior variance, size of value panel", "#56B4E9", ">", (0, (2, 1)), "-|"),
    "lowdepth":     ("Fewest short reads",      "#A6761D", "<", (0, (5, 1, 1, 1)), "x-"),
    "voi_first":    ("Value, first read",       "#009E73", "o", "-",           "||"),
    "voi_capacity": ("Value, capacity grid",    "#0072B2", "P", "-",           ""),
    "oracle":       ("Fisher form at long-read truth usage",     "#000000", "*", (0, (5, 1)),   "++"),
}
MAIN_POLICIES = ["none", "K", "K_expr50", "invvar", "voi_first", "voi_capacity"]


def setup():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "lines.linewidth": 1.2, "lines.markersize": 4,
        "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "hatch.linewidth": 0.5, "axes.grid": False,
    })


def panel_letter(ax, letter, dx=-0.16, dy=1.04):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=200, bbox_inches="tight")
