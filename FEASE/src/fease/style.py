import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fease.common import FIGURES

COLORS = {"raw": "#9A9A9A", "oracle": "#272727", "pca_internal": "#0F4D92", "loo_internal": "#B64342",
          "pca_external": "#42949E", "reference": "#767676", "accent": "#9A4D8E"}
MARKERS = {"raw": "v", "oracle": "D", "pca_internal": "o", "loo_internal": "s", "pca_external": "^"}
LABELS = {"raw": "No removal", "oracle": "True factor", "pca_internal": "Internal PCA", "loo_internal": "Internal LOO",
          "pca_external": "External PCA"}
SEQUENCE = ("#A9CBE8", "#7FB0DB", "#5594CA", "#3775BA", "#1F5DA3", "#0B3566")
WIDTH = 6.55


def apply_style():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9,
        "axes.titlesize": 9.5, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 1.0, "legend.frameon": False,
        "lines.linewidth": 1.5, "lines.markersize": 4.5, "svg.fonttype": "none", "pdf.fonttype": 42,
        "axes.titlelocation": "left", "mathtext.default": "regular", "figure.dpi": 110})


def letter(axes):
    for index, ax in enumerate(axes):
        ax.set_title(f"({chr(97 + index)}) {ax.get_title(loc='left')}", loc="left")


def reference_line(ax, value, text=None, position=0.99, above=True):
    ax.axhline(value, color=COLORS["reference"], lw=0.9, zorder=0)
    if text:
        ax.annotate(text, (position, value), xycoords=("axes fraction", "data"), ha="right" if position > 0.5 else "left",
                    va="bottom" if above else "top", xytext=(0, 2 if above else -2), textcoords="offset points",
                    fontsize=7.5, color=COLORS["reference"])


def finish(fig, name, rect=None):
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=0.8, rect=rect)
    for extension in ("pdf", "png"):
        fig.savefig(FIGURES / f"{name}.{extension}", dpi=300, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
