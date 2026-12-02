"""Draw the SAVOUR architecture figure as vector art (SVG, PDF) plus a 600 dpi PNG.

    python docs/figures/make_architecture.py            # writes docs/figures/architecture.{svg,pdf,png}

183 mm wide (Nature double column), Arial (Liberation Sans if Arial is missing), text 6 to 7.5 pt, muted colour-blind-safe palette. Every block also
carries a label and a different outline or position, so meaning never rests on colour alone. All wording was checked against the repository
(docs/ARCHITECTURE.md and the module code on 2026-11-17). Counts that change with the code are left out of the figure, except the 53 receptor targets (data/receptors/registry.json): re-check that number
if the registry changes.

Solid arrows are flows implemented and tested in silico. Dashed arrows need future measured batches, which do not exist yet."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                       # noqa: E402
from matplotlib import font_manager as fm                             # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch        # noqa: E402

OUT = Path(__file__).resolve().parent
MM = 1 / 25.4
W, H = 183.0, 200.0                                                    # mm

for fam in ("Arial", "Liberation Sans", "DejaVu Sans"):
    try:
        fm.findfont(fam, fallback_to_default=False); FONT = fam; break
    except Exception:
        continue
plt.rcParams.update({"font.family": FONT, "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})

INK, MUTED, ARROW = "#1F1F1F", "#5A5A5A", "#3A3A3A"
BLUE, BLUE_F = "#3A6EA5", "#E6EDF5"
OCHRE, OCHRE_F = "#C8832B", "#F6EBDD"
GREEN, GREEN_F = "#32936A", "#E1EFE8"
PURPLE, PURPLE_F = "#8F6AA8", "#EEE8F2"
GREY, GREY_F = "#8A8A8A", "#F2F2F2"
OUT_E = "#6B6B6B"
T_BODY, T_TITLE, T_SMALL = 6.2, 6.9, 6.0
LH = 2.75                                                              # line height, mm

fig = plt.figure(figsize=(W * MM, H * MM), dpi=600)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
R = fig.canvas.get_renderer()


def box(x, y, w, h, edge, fill, lw=0.8, dashed=False, r=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fill, ec=edge, lw=lw, ls=(0, (3, 2)) if dashed else "-", zorder=2))


def text(x, y, s, size=T_BODY, weight="normal", color=INK, ha="left", va="top", style="normal", z=5):
    return ax.text(x, y, s, fontsize=size, fontweight=weight, color=color, ha=ha, va=va, fontstyle=style, zorder=z)


def rich(x, y, parts, size=T_BODY):
    """One line made of (text, bold) parts, left aligned at x."""
    cx = x
    for s, bold in parts:
        t = text(cx, y, s, size=size, weight="bold" if bold else "normal")
        bb = t.get_window_extent(renderer=R).transformed(ax.transData.inverted())
        cx += abs(bb.width)
    return cx


def steps(x, y, items, size=T_BODY, indent=3.4):
    """items: list of (number, bold_name, [detail lines]): the name is bold on its own line, the details follow indented."""
    for num, name, lines in items:
        text(x, y, f"{num}.", size=size)
        text(x + indent, y, name, size=size, weight="bold"); y += LH
        for ln in lines:
            text(x + indent, y, ln, size=size); y += LH
        y += 0.5
    return y


def arrow(p0, p1, dashed=False, rad=0.0, color=ARROW, lw=0.7, head=5.5, z=3):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>,head_length=0.9,head_width=0.45", mutation_scale=6.0,
                                 lw=lw, color=color, ls=(0, (3, 2)) if dashed else "-", connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0, zorder=z))


def line(pts, dashed=False, color=ARROW, lw=0.7, z=3):
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=color, lw=lw, ls=(0, (3, 2)) if dashed else "-", solid_capstyle="butt", zorder=z)


# ---------- layout (mm) ----------
LX, CX0, CX1 = 3.0, 25.0, 175.5                                        # label column x, content left, content right
CW = CX1 - CX0
# top badge
box(W - 3 - 64, 2.0, 64, 5.6, GREY, GREY_F, lw=0.6, r=2.8)
text(W - 3 - 32, 4.8, "All in silico: no wet-lab or sensory data", size=T_SMALL, ha="center", va="center", style="italic")

rows = {"Inputs": (11.0, 16.0), "Computation": (36.0, 60.0), "Integration": (105.0, 25.0), "Outputs": (137.0, 15.0), "Platform and evidence": (159.5, 22.5)}
for name, (y0, h) in rows.items():
    ax.add_patch(FancyBboxPatch((LX - 1, y0 - 2.0), W - 2 * (LX - 1), h + 4.0, boxstyle="round,pad=0,rounding_size=1.2", fc="#F7F7F7", ec="none", zorder=0))
    lab = name.replace("Platform and evidence", "Platform and\nevidence")
    text(LX + 1.0, y0 + h / 2, lab, size=T_BODY, weight="bold", color=MUTED, va="center")

# ---------- row 1: inputs (ordered so each sits above the block it feeds) ----------
y0, h = rows["Inputs"]
gap = 3.0; iw = (CW - 4 * gap) / 5
inputs = [("Protein sequences", ["curated sets or", "your own FASTA"]), ("Source profile", ["composition,", "derived properties"]),
          ("Raw materials", ["shiitake, spent yeast,", "spent grain, okara"]), ("Process conditions", ["enzyme, pH, temperature,", "time, heat step"]),
          ("Your measured batches", ["lab sheet:", "future data"])]
ix = []
for i, (t, sub) in enumerate(inputs):
    x = CX0 + i * (iw + gap); ix.append(x)
    last = i == 4
    box(x, y0, iw, h, GREY, "#FFFFFF" if last else "#E9E9E9", dashed=last)
    text(x + iw / 2, y0 + 2.0, t, size=T_BODY, weight="bold", ha="center")
    for k, s_ in enumerate(sub):
        text(x + iw / 2, y0 + 6.2 + k * LH, s_, size=T_SMALL, ha="center", color=INK)
icx = [x + iw / 2 for x in ix]
in_bot = y0 + h

# ---------- row 2: computation ----------
y0, h = rows["Computation"]
bw, ow, gw = 49.0, 42.0, 40.0
g1 = (CW - bw - ow - gw) / 2
bx, ox = CX0, CX0 + bw + g1
gx = ox + ow + g1
comp_top, comp_bot = y0, y0 + h
box(bx, y0, bw, h, BLUE, BLUE_F, lw=1.0)
text(bx + 2.2, y0 + 1.8, "Peptide discovery and process design", size=T_TITLE, weight="bold")
text(bx + 2.2, y0 + 5.8, "benchmarked on held-out peptides", size=T_SMALL, style="italic", color=MUTED)
steps(bx + 2.2, y0 + 10.6, [
    (1, "In-silico digestion", ["enzyme specificity, kinetic", "hydrolysis, release"]),
    (2, "Candidate peptides", ["all windows or enzyme digests"]),
    (3, "Two-tier taste scoring", ["rule tier, then ESM-2 deep tier", "on a shortlist"]),
    (4, "Hard constraints", ["bitterness, off-flavour, toxicity,", "allergen, releasability"]),
    (5, "Receptor evidence", ["53 targets, pocket transfer,", "optional docking"]),
    (6, "Process search and verification", ["enzymes, pH, temperature,", "heat step, safety gate"]),
])
box(ox, y0, ow, h, OCHRE, OCHRE_F, lw=1.0)
text(ox + 2.2, y0 + 1.8, "Nucleotide pathway", size=T_TITLE, weight="bold")
text(ox + 2.2, y0 + 5.8, "exploratory, uncalibrated", size=T_SMALL, style="italic", color=MUTED)
steps(ox + 2.2, y0 + 10.6, [
    (1, "RNA to 5'-nucleotides", ["GMP, IMP, AMP: nuclease P1,", "AMP deaminase, phosphatase loss"]),
    (2, "Dried-shiitake model", ["the mushroom's own enzymes"]),
    (3, "Plan search", ["regulatory limits"]),
    (4, "Side streams as feedstock", ["cost, safety, flavour"]),
])
box(gx, y0, gw, h, GREEN, GREEN_F, lw=1.0)
text(gx + 2.2, y0 + 1.8, "Calibratable process model", size=T_TITLE, weight="bold")
text(gx + 2.2, y0 + 5.8, "simulation and published data only", size=T_SMALL, style="italic", color=MUTED)
steps(gx + 2.2, y0 + 10.6, [
    (1, "Sequential Bayesian update", ["batch records, lots,", "hierarchical lots"]),
    (2, "Forecast ledger", ["forecasts committed and", "hash-chained before each batch"]),
    (3, "Diagnostics", ["model-error alarm,", "mechanism discovery,", "next-experiment recommendation"]),
])

# ---------- row 3: integration ----------
y0, h = rows["Integration"]
bh = 11.0
box(CX0, y0, CW, bh, PURPLE, PURPLE_F, lw=1.0)
text(CX0 + CW / 2, y0 + 1.8, "Whole-product taste", size=T_TITLE, weight="bold", ha="center")
text(CX0 + CW / 2, y0 + 6.0, "release, thresholds, interactions, psychophysics, end-to-end chains with one uncertainty budget", size=T_BODY, ha="center")
y1 = y0 + bh + 3.0
box(CX0, y1, CW, bh, PURPLE, PURPLE_F, lw=1.0)
text(CX0 + CW / 2, y1 + 1.8, "Optimisation and design", size=T_TITLE, weight="bold", ha="center")
text(CX0 + CW / 2, y1 + 6.0, "grid and Bayesian optimisation, design of experiments, Pareto ranking, recipes, use-case presets, fractionation", size=T_BODY, ha="center")
wp_top, wp_bot, op_top, op_bot = y0, y0 + bh, y1, y1 + bh

# ---------- row 4: outputs ----------
y0, h = rows["Outputs"]
outs = [("Ranked peptides", ["de-duplicated,", "with reasoning"]), ("Taste profile", ["kokumi, umami,", "bitter, off-notes"]),
        ("Process and recipe", ["recommendations:", "enzymes, conditions"]), ("Reports and sheets", ["HTML, PDF, CSV,", "order sheets"]),
        ("Committed forecasts", ["auditable, with", "model-error reports"])]
out_x = []
for i, (t, sub) in enumerate(outs):
    x = CX0 + i * (iw + gap); out_x.append(x)
    box(x, y0, iw, h, OUT_E, "#FFFFFF", lw=0.8)
    text(x + iw / 2, y0 + 2.0, t, size=T_BODY, weight="bold", ha="center")
    for k, s_ in enumerate(sub):
        text(x + iw / 2, y0 + 2.0 + LH + k * LH, s_, size=T_SMALL, ha="center")
ocx = [x + iw / 2 for x in out_x]
out_top, out_mid = y0, y0 + h / 2

# ---------- row 5: platform ----------
y0, h = rows["Platform and evidence"]
sh = 10.4
for k, (t, body) in enumerate([("Interfaces", "FastAPI backend, Next.js web app, command-line scripts, natural-language layer, background jobs, optional API key"),
                               ("Evidence and reproducibility", "held-out benchmarks, leakage audit, calibration, pre-registration with hashes, automated tests")]):
    yy = y0 + k * (sh + 1.7)
    box(CX0, yy, CW, sh, GREY, "#E4E4E4", lw=0.8)
    text(CX0 + CW / 2, yy + 1.7, t, size=T_TITLE, weight="bold", ha="center")
    text(CX0 + CW / 2, yy + 5.9, body, size=T_BODY, ha="center")

# ---------- arrows ----------
def hline_gap(y, x0, x1, gaps, **kw):
    """Horizontal line from x0 to x1 that skips the given (xa, xb) intervals, so crossings read as a jump."""
    xs = sorted([x0, x1]); a, b = xs
    cur = a
    for ga, gb in sorted(gaps):
        if ga > cur:
            line([(cur, y), (ga, y)], **kw)
        cur = max(cur, gb)
    if cur < b:
        line([(cur, y), (b, y)], **kw)


ARR = comp_top                                                         # arrows end on the top edge of the blocks
bus = in_bot + 3.0
# protein sequences and source profile -> peptide block
arrow((icx[0], in_bot), (icx[0], ARR))
arrow((icx[1], in_bot), (icx[1], ARR))
# raw materials -> nucleotide pathway
arrow((icx[2], in_bot), (icx[2], ARR))
# process conditions -> nucleotide pathway, process model, and (round the bus) the peptide block
pc0 = ix[3] + 4.0
arrow((pc0, in_bot), (pc0, ARR))
pc1 = ix[3] + iw - 4.0
arrow((pc1, in_bot), (pc1, ARR))
line([(ix[3] + 11.0, in_bot), (ix[3] + 11.0, bus)])
px = bx + bw - 14.0
hline_gap(bus, px, ix[3] + 11.0, [(icx[1] - 1.0, icx[1] + 1.0), (icx[2] - 1.0, icx[2] + 1.0), (pc0 - 1.0, pc0 + 1.0)])
arrow((px, bus), (px, ARR))

# between blocks
mid = comp_top + 30.0
arrow((ox, mid), (bx + bw, mid)); text((bx + bw + ox) / 2, mid - 1.0, "umami\nsynergy", size=T_SMALL, ha="center", va="bottom")
arrow((ox + ow, mid), (gx, mid)); text((ox + ow + gx) / 2, mid - 1.0, "process\nmodel", size=T_SMALL, ha="center", va="bottom")

# closed loop (dashed: needs future measured batches)
ax_down, ax_up = ix[4] + 6.5, ix[4] + iw - 4.0
arrow((ax_down, in_bot), (ax_down, ARR), dashed=True)
arrow((ax_up, ARR), (ax_up, in_bot), dashed=True)
text(ax_down - 1.6, (in_bot + ARR) / 2, "new\ndata", size=T_SMALL, ha="right", va="center", color=MUTED)
text((ax_down + ax_up) / 2, (in_bot + ARR) / 2, "next\nexperiment", size=T_SMALL, ha="center", va="center", color=MUTED)

# computation -> whole-product taste (peptides, nucleotides)
arrow((bx + bw * 0.5, comp_bot), (bx + bw * 0.5, wp_top)); arrow((ox + ow * 0.5, comp_bot), (ox + ow * 0.5, wp_top))
arrow((CX0 + CW * 0.5, wp_bot), (CX0 + CW * 0.5, op_top))
for i in range(4):
    arrow((ocx[i], op_bot), (ocx[i], out_top))
# process model -> committed forecasts, routed round the right edge of the purple bands
rx = CX1 + 2.4
yy = comp_top + 52.0
line([(gx + gw, yy), (rx, yy), (rx, out_mid)])
arrow((rx, out_mid), (CX1, out_mid))

# ---------- legend ----------
ly = rows["Platform and evidence"][0] + rows["Platform and evidence"][1] + 5.5
box(CX0, ly, 51, 6.0, GREY, "#FFFFFF", lw=0.6)
arrow((CX0 + 2.0, ly + 3.0), (CX0 + 10.0, ly + 3.0))
text(CX0 + 12.0, ly + 3.0, "implemented and tested in silico", size=T_SMALL, va="center")
box(CX0 + 55, ly, 42, 6.0, GREY, "#FFFFFF", lw=0.6)
arrow((CX0 + 57.0, ly + 3.0), (CX0 + 65.0, ly + 3.0), dashed=True)
text(CX0 + 67.0, ly + 3.0, "needs future measurements", size=T_SMALL, va="center")

for ext in ("svg", "pdf"):
    fig.savefig(OUT / f"architecture.{ext}", dpi=600)
fig.savefig(OUT / "architecture.png", dpi=600)
print("wrote", OUT / "architecture.pdf", "|", W, "x", H, "mm | font", FONT)
