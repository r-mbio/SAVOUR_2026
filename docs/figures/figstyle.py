"""Shared figure style for both papers and the architecture figure: Nature-style sizes, Arial, one muted colour-blind-safe palette, a second encoding
(hatch, marker, line style) so that colour is never the only cue, and exact-size vector output.

    import sys; sys.path.insert(0, "<repo>/docs/figures"); import figstyle as fs
    fs.apply()
    fig, axs = fs.new(183, 70, 1, 2)          # width and height in mm
    ...
    fs.save(fig, outdir, "fig2_name")         # writes <stem>.pdf (vector) and <stem>.png (600 dpi)

Palette (validated with the data-viz palette checker, fixed order, 2026-11-17): lightness band, chroma floor and contrast against white pass; the adjacent-pair
colour-blind separation of ochre and green is a WARN (about 7 under protan simulation), which is legal only with a second encoding, so every series also carries a hatch or a
marker. All five hues together do NOT pass an all-pairs separation test (blue and purple are close), so never separate two series by colour alone and keep direct labels.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                       # noqa: E402
import numpy as np                                                    # noqa: E402
from matplotlib import font_manager as fm                             # noqa: E402

MM = 1 / 25.4
W1, W2 = 89.0, 183.0                                                  # Nature single and double column, mm

PAL = {"blue": "#3A6EA5", "ochre": "#C8832B", "green": "#32936A", "purple": "#8F6AA8", "red": "#BF4B38",
       "grey": "#8C8C8C", "ink": "#1F1F1F", "muted": "#5A5A5A", "rule": "#BDBDBD"}
ORDER = [PAL["blue"], PAL["ochre"], PAL["green"], PAL["purple"], PAL["red"]]
HATCH = ["", "////", "\\\\\\\\", "xxxx", "...."]
MARK = ["o", "s", "^", "D", "v"]
LSTYLE = ["-", (0, (4, 1.5)), (0, (1, 1.2)), (0, (5, 1.5, 1, 1.5)), "-"]
TINT = {"blue": "#E6EDF5", "ochre": "#F6EBDD", "green": "#E1EFE8", "purple": "#EEE8F2", "grey": "#F2F2F2"}

FONT = "DejaVu Sans"
for _f in ("Arial", "Liberation Sans"):
    try:
        fm.findfont(_f, fallback_to_default=False); FONT = _f; break
    except Exception:
        continue

T_LABEL, T_TICK, T_LEG, T_ANNOT, T_PANEL = 6.5, 6.0, 6.0, 5.8, 8.0


def apply() -> None:
    plt.rcParams.update({
        "font.family": FONT, "font.size": T_LABEL, "axes.labelsize": T_LABEL, "axes.titlesize": T_LABEL + 0.5, "xtick.labelsize": T_TICK, "ytick.labelsize": T_TICK,
        "legend.fontsize": T_LEG, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.0, "lines.markersize": 3.6, "hatch.linewidth": 0.5,
        "axes.edgecolor": PAL["ink"], "axes.labelcolor": PAL["ink"], "xtick.color": PAL["ink"], "ytick.color": PAL["ink"], "text.color": PAL["ink"],
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "figure.dpi": 150, "savefig.dpi": 600, "axes.grid": False,
        "legend.frameon": False, "legend.handlelength": 1.6, "legend.handletextpad": 0.5, "legend.columnspacing": 1.2,
    })


def new(w_mm: float, h_mm: float, nrows: int = 1, ncols: int = 1, **kw):
    """Figure of an exact size in mm with constrained layout."""
    fig, axs = plt.subplots(nrows, ncols, figsize=(w_mm * MM, h_mm * MM), layout="constrained", **kw)
    fig.get_layout_engine().set(w_pad=2.5 * MM, h_pad=2.5 * MM, wspace=0.04, hspace=0.04)
    return fig, axs


def panel(ax, letter: str, dx: float = -0.2, dy: float = 1.04) -> None:
    """Bold lowercase panel letter, 8 pt, above the top-left corner of the axes."""
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=T_PANEL, fontweight="bold", ha="left", va="bottom")


def wilson(k, n, z: float = 1.96):
    """95 % Wilson score interval for a proportion k/n (arrays allowed); returns (lo, hi)."""
    k = np.asarray(k, float); n = np.asarray(n, float)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return np.clip(c - h, 0, 1), np.clip(c + h, 0, 1)


def prop_err(p, n):
    """Asymmetric error (2 x len) for matplotlib from proportions p (0-1) and counts n."""
    p = np.asarray(p, float); n = np.asarray(n, float)
    lo, hi = wilson(np.round(p * n), n)
    return np.vstack([p - lo, hi - p])


def gbars(ax, x, series, colors, hatches=None, width=0.8, labels=None, err=None, edge="white"):
    """Grouped bars: series is a list of value lists (one per series); err an optional list of 2 x n arrays."""
    ns = len(series); w = width / ns
    out = []
    for i, vals in enumerate(series):
        pos = np.asarray(x) + (i - (ns - 1) / 2) * w
        b = ax.bar(pos, vals, w * 0.94, color=colors[i], hatch=(hatches[i] if hatches else ""), edgecolor=edge, linewidth=0.4, label=(labels[i] if labels else None), zorder=2)
        if err is not None and err[i] is not None:
            ax.errorbar(pos, vals, yerr=err[i], fmt="none", ecolor=PAL["ink"], elinewidth=0.6, capsize=1.2, capthick=0.6, zorder=3)
        out.append(b)
    return out


def ref_line(ax, y, text=None, x_text=None, ha="left", va="center", **kw):
    """Dashed reference line; its label goes in free space beside the bars (extend the x limits for it), never on top of them."""
    ax.axhline(y, color=PAL["ink"], lw=0.6, ls=(0, (3, 2)), zorder=1, **kw)
    if text:
        ax.text(x_text if x_text is not None else ax.get_xlim()[1], y, text, fontsize=T_ANNOT, ha=ha, va=va, color=PAL["muted"], zorder=5,
                bbox=dict(fc="white", ec="none", pad=0.6))


def legend_outside(fig, ax, loc="outside upper center", ncol=4, **kw):
    h, l = ax.get_legend_handles_labels()
    return fig.legend(h, l, loc=loc, ncol=ncol, **kw)


def save(fig, outdir, stem: str) -> None:
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(outdir / f"{stem}.pdf")
    fig.savefig(outdir / f"{stem}.png", dpi=600)
    plt.close(fig)
