#!/usr/bin/env python
"""Draw the peptide paper's figures from backend/results in the shared journal style (docs/figures/figstyle.py). Every number plotted is read from a result file.

    python paper_peptides/make_figures.py        # writes paper_peptides/figures/fig*.pdf (vector) and fig*.png (600 dpi)

183 mm double column, Arial, muted colour-blind-safe palette with a marker, hatch or line style on every series, no title inside the image (legends are in the manifest and the
Word draft). Dot-and-interval plots are used wherever the axis does not start at zero; bars always start at zero. Axis limits are computed from the data and the intervals, so no
interval is ever clipped.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "docs" / "figures"))

import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import figstyle as fs
from peptide_common import FIG, load

# Journal-scale type for this paper's figures (the shared style, used by Paper 1, is left as it is): 8 pt labels, 7.5 pt ticks and legends, 7 pt annotations, nothing below 6 pt
fs.T_LABEL, fs.T_TICK, fs.T_LEG, fs.T_ANNOT, fs.T_PANEL = 8.0, 7.5, 7.5, 7.0, 10.0
fs.apply()
import matplotlib.pyplot as _plt
_plt.rcParams.update({"axes.spines.top": True, "axes.spines.right": True, "axes.linewidth": 0.9, "xtick.direction": "out", "ytick.direction": "out",   # boxed panels
                      "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.facecolor": "#FAFBFD", "axes.grid": True, "axes.axisbelow": True,                  # tinted panels, light grid
                      "grid.color": "#E3E8EF", "grid.linewidth": 0.5, "xtick.major.size": 3.0, "ytick.major.size": 3.0, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
                      "lines.markersize": 4.6, "legend.handlelength": 1.4, "font.size": 7.5})

SHORT = {"casr|kokumi|random": "CaSR\nkokumi\nvs random", "t1r1_t1r3|umami|verified": "T1R1/T1R3\numami vs\nbitter peptides", "t1r1_t1r3|umami|random": "T1R1/T1R3\numami\nvs random", "t2r|bitter|verified": "TAS2R14\nbitter vs\nnon-bitter"}
NICE = {"casr|kokumi|random": "CaSR\nkokumi vs random", "t1r1_t1r3|umami|verified": "T1R1/T1R3\numami vs bitter peptides", "t1r1_t1r3|umami|random": "T1R1/T1R3\numami vs random", "t2r|bitter|verified": "TAS2R14\nbitter vs non-bitter"}
PAL = fs.PAL

METHODS = [("taste_v2", "SAVOUR model"), ("esm_lit_lr", "ESM-2 + features (retrained)"), ("esm_lr", "ESM-2 embedding only"), ("physchem_lr", "15 physicochemical features"),
           ("single_feature", "best single feature"), ("scm", "dipeptide propensity (SCM-style)"), ("aac_dpc_rf", "AAC+DPC random forest"), ("aac_dpc_svm", "AAC+DPC SVM"),
           ("abl_no_background", "ablation: no random-fragment negatives"), ("abl_no_verified_negatives_weight", "ablation: benchmark negatives down-weighted")]
TASKS = ["kokumi", "umami", "bitter", "sweet"]


def _save(fig, outdir, stem):
    """All text in black (titles, axis labels, tick labels, legends, annotations); data colours are untouched."""
    from matplotlib.text import Text
    fig.canvas.draw()
    for t in fig.findobj(Text):
        t.set_color("black")
    for ax in fig.axes:
        ax.tick_params(colors="black", which="both"); ax.xaxis.label.set_color("black"); ax.yaxis.label.set_color("black")
    fs.save(fig, outdir, stem)


def foot(fig, text):
    """Journal convention: no legend text inside the image. The text is kept in the figure legends (manifest.json, the Word draft); this is a deliberate no-op."""
    return None


def stripes(ax, n, fc="#F4F4F4"):
    """Light alternating row bands so the eye can follow a long label across a wide panel."""
    for i in range(n):
        if i % 2 == 1:
            ax.axhspan(i - 0.5, i + 0.5, fc=fc, ec="none", zorder=0)


def floor_to(v, step=0.05, pad=0.02):
    return float(np.floor((v - pad) / step) * step)


def dist(ax, data, pos, colors, width=0.7, jitter=0.09, seed=0, min_violin=5):
    """Violin (shape), box (median and quartiles) and every point, for each group of raw values. Only real per-item values are passed in."""
    rng = np.random.default_rng(seed)
    for d, x, c in zip(data, pos, colors):
        d = np.asarray(d, float)
        if len(d) >= min_violin:
            vp = ax.violinplot([d], positions=[x], widths=width, showextrema=False)
            for b in vp["bodies"]:
                b.set_facecolor(c); b.set_alpha(0.22); b.set_edgecolor(c); b.set_linewidth(0.6)
                for path in b.get_paths():      # the density must not extend past the real data: clip the shape to [min, max]
                    path.vertices[:, 1] = np.clip(path.vertices[:, 1], d.min(), d.max())
        if len(d):
            bp = ax.boxplot([d], positions=[x], widths=width * 0.3, showfliers=False, patch_artist=True, manage_ticks=False,
                            medianprops=dict(color=PAL["ink"], lw=1.1), boxprops=dict(facecolor="white", edgecolor=c, lw=0.8),
                            whiskerprops=dict(color=c, lw=0.8), capprops=dict(color=c, lw=0.8))
            ax.plot(x + rng.uniform(-jitter, jitter, len(d)), d, "o", ms=2.3, color=c, mec="white", mew=0.25, alpha=0.9, zorder=4)


def fig1():
    """Figure 1 is the architecture diagram drawn in BioRender (figures_src/fig1_architecture.png); it is placed, not redrawn."""
    from PIL import Image
    im = Image.open(Path(__file__).resolve().parent / "figures_src" / "fig1_architecture.png").convert("RGB")
    w_mm = 183.0
    fig = _plt.figure(figsize=(w_mm / 25.4, w_mm / 25.4 * im.height / im.width))
    ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(im, interpolation="lanczos"); ax.axis("off")
    _save(fig, FIG, "fig1_pipeline")


def fig2():
    b = load("bench")
    fig, axes = fs.new(fs.W2, 86.0, 1, 4, sharey=True)
    los = [b["tasks"][t]["ci"][k]["auc_bg"][0] for t in TASKS for k, _ in METHODS]
    xmin = floor_to(min(los), 0.1, 0.0)
    for ax, t, letter in zip(axes, TASKS, "abcd"):
        m, ci = b["tasks"][t]["metrics"], b["tasks"][t]["ci"]
        stripes(ax, len(METHODS))
        plo, phi = ci["taste_v2"]["auc_bg"]
        ax.axvspan(plo, phi, fc=fs.TINT["blue"], ec="none", zorder=0.5)                     # band: the production model's own interval
        ax.axvline(m["taste_v2"]["auc_bg"], color=PAL["ink"], lw=0.5, ls=(0, (2, 2)), zorder=1)
        for i, (k, lab) in enumerate(METHODS):
            y = len(METHODS) - 1 - i
            v, (lo, hi) = m[k]["auc_bg"], ci[k]["auc_bg"]
            abl = k.startswith("abl"); prod = k == "taste_v2"
            col = PAL["ink"] if prod else (PAL["red"] if abl else PAL["blue"])
            ax.plot([lo, hi], [y, y], color=col, lw=1.1, solid_capstyle="butt", zorder=2)
            ax.plot(v, y, "s" if abl else ("D" if prod else "o"), color=col, ms=3.9, mfc="white" if abl else col, mew=0.9, zorder=3)
        ax.set_xlim(xmin, 1.0); ax.set_title(f"{t}  (n+ = {b['tasks'][t]['n_test_pos']})", fontsize=fs.T_LABEL, fontweight="bold")
        ax.set_xticks(np.arange(np.ceil(xmin * 5) / 5, 1.01, 0.2)); ax.set_ylim(-0.6, len(METHODS) - 0.4)
        fs.panel(ax, letter, -0.05 if letter != "a" else -0.02, 1.07)
        ax.spines["left"].set_visible(letter == "a"); ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(range(len(METHODS))); axes[0].set_yticklabels([lab for _, lab in METHODS][::-1])
    fig.supxlabel("AUC against random protein fragments (held-out, similarity-grouped test split)", fontsize=fs.T_LABEL)
    _save(fig, FIG, "fig2_internal_benchmark")


def fig3():
    o, fu = load("official"), load("fusion")
    fig, axes = fs.new(fs.W2, 70.0, 1, 2, sharey=False)
    for ax, t, letter in zip(axes, ("umami", "bitter"), "ab"):
        ms = o["tasks"][t]["methods"]; names = list(ms); n = len(names) + 1
        stripes(ax, n)
        for i, k in enumerate(names):
            y = len(names) - 1 - i
            lo, hi = ms[k]["ci"]["mcc"]
            prod = k.startswith("taste_v2"); col = PAL["ink"] if prod else PAL["blue"]
            ax.plot([lo, hi], [y, y], color=col, lw=1.1, solid_capstyle="butt", zorder=2); ax.plot(ms[k]["mcc"], y, "D" if prod else "o", color=col, ms=3.9, zorder=3)
        fm = [m for k, m in fu["tasks"][t]["models"].items() if k.startswith("fused")][0]["mcc"]
        ax.plot(fm, len(names), "D", color=PAL["green"], ms=4.8, zorder=3)
        for nm, v in [(nm, v["mcc"]) for nm, v, _ in o["published"][t] if v.get("mcc") is not None]:
            ax.axvline(v, color=PAL["red"], lw=0.9, ls=(0, (3, 2)), zorder=1)
            ax.text(v, len(names) + 0.62, nm.split(" (")[0] + " (published)", color=PAL["red"], fontsize=fs.T_ANNOT, ha="center", va="bottom", bbox=dict(fc="white", ec="none", pad=0.8), zorder=5)
        labs = [k.replace("taste_v2 recipe (ESM-2 + features, LR)", "SAVOUR sequence model") for k in names][::-1] + ["SAVOUR fused model (no interval)"]
        ax.set_yticks(range(n)); ax.set_yticklabels(labs, fontsize=fs.T_TICK - 0.1); ax.set_ylim(-0.6, n + 0.2); ax.tick_params(axis="y", length=0)
        los = [ms[k]["ci"]["mcc"][0] for k in names]
        ax.set_xlim(floor_to(min(los), 0.1, 0.0), 1.0); ax.set_xlabel("MCC, official independent test set")
        ax.set_title(f"{t}  (train {o['tasks'][t]['n_train'][0]}+/{o['tasks'][t]['n_train'][1]}−, test {o['tasks'][t]['n_test'][0]}+/{o['tasks'][t]['n_test'][1]}−)", fontsize=fs.T_LABEL, fontweight="bold", pad=10)
        fs.panel(ax, letter, -0.52, 1.12)
    _save(fig, FIG, "fig3_official_splits")


def fig4():
    lk = load("leak")
    names = {"esm2_lit": "ESM-2 + features", "rf": "random forest", "stack": "stacked ensemble"}
    cols = {"no shared 5-mer (grouped-split-like)": (PAL["green"], "^", "no shared 5-mer (like a grouped split)"), "all": (PAL["blue"], "o", "all test peptides"),
            "shared a 5-mer with training": (PAL["ochre"], "s", "share a 5-mer with a training peptide")}
    fig, axes = fs.new(fs.W2, 62.0, 1, 3, gridspec_kw={"width_ratios": [0.62, 1, 1]})
    # a: how many test peptides leak
    ts = ("umami", "bitter"); p = np.array([lk[t]["share_shared_5mer"] for t in ts]); nn = np.array([lk[t]["n_test"] for t in ts])
    axes[0].bar(range(2), 100 * p, 0.56, color=[PAL["blue"], PAL["ochre"]], hatch=["", "////"], edgecolor="white", linewidth=0.4, zorder=2)
    axes[0].errorbar(range(2), 100 * p, yerr=100 * fs.prop_err(p, nn), fmt="none", ecolor=PAL["ink"], elinewidth=0.7, capsize=1.6, capthick=0.7, zorder=3)
    for i in range(2):
        axes[0].text(i, 100 * p[i] + 100 * fs.prop_err(p, nn)[1][i] + 1.5, f"{100 * p[i]:.0f} %", ha="center", va="bottom", fontsize=fs.T_LEG, fontweight="bold")
    axes[0].set_xticks(range(2)); axes[0].set_xticklabels([f"{t}\n(n = {n})" for t, n in zip(ts, nn)]); axes[0].set_ylim(0, 60); axes[0].set_ylabel("test peptides sharing a 5-mer\nwith a training peptide (%)")
    axes[0].set_title("test peptides with\na shared 5-mer", fontsize=fs.T_LABEL - 0.5, fontweight="bold", linespacing=1.25); fs.panel(axes[0], "a", -0.42, 1.09)
    allv = [lk[t]["methods"][m][s]["auc"] for t in ts for m in lk[t]["methods"] for s in lk[t]["methods"][m]]
    for ax, t, letter in zip(axes[1:], ts, "bc"):
        meths = list(lk[t]["methods"]); stripes(ax, len(meths))
        for i, m in enumerate(meths):
            y = len(meths) - 1 - i
            vals = {s: lk[t]["methods"][m][s]["auc"] for s in cols if s in lk[t]["methods"][m]}
            ax.plot([min(vals.values()), max(vals.values())], [y, y], color=PAL["rule"], lw=2.2, solid_capstyle="round", zorder=1)
            for s, v in vals.items():
                ax.plot(v, y, cols[s][1], color=cols[s][0], ms=5.0, mec="white", mew=0.5, zorder=3)
        ax.set_yticks(range(len(meths))); ax.set_yticklabels([names.get(m, m) for m in meths][::-1]); ax.tick_params(axis="y", length=0); ax.set_ylim(-0.6, len(meths) - 0.4)
        ax.set_xlim(floor_to(min(allv), 0.01, 0.004), 1.0); ax.set_xlabel("AUC on the official test set")
        sub = lk[t]["methods"][meths[0]]
        ax.set_title(f"{t}\nall {sub['all']['n']}; no shared 5-mer {sub['no shared 5-mer (grouped-split-like)']['n']}" + (f"; shared {sub['shared a 5-mer with training']['n']}" if "shared a 5-mer with training" in sub else ""), fontsize=fs.T_LABEL - 0.5, fontweight="bold", linespacing=1.25)
        fs.panel(ax, letter, -0.34, 1.09)
    h = [plt_line(cols[s]) for s in cols]
    fig.legend(h, [cols[s][2] for s in cols], loc="outside lower center", ncol=3, columnspacing=1.6)
    _save(fig, FIG, "fig4_leakage")


def plt_line(c):
    from matplotlib.lines import Line2D
    return Line2D([], [], marker=c[1], color=c[0], ls="", ms=5.0, mec="white", mew=0.5)


def fig5():
    b, a = load("bench"), load("app")
    fig, axes = fs.new(fs.W2, 64.0, 1, 4, gridspec_kw={"width_ratios": [1, 1, 1.0, 1.15]})
    sty = [(PAL["blue"], "o", "-"), (PAL["ochre"], "s", (0, (4, 1.5))), (PAL["green"], "^", (0, (1, 1.2))), (PAL["purple"], "D", (0, (5, 1.5, 1, 1.5)))]
    for ax, keys, ttl, letter in ((axes[0], [k for k in b["calibration"] if "random" in k], "against\nrandom fragments", "a"), (axes[1], [k for k in b["calibration"] if "verified" in k], "against\nbenchmark negatives", "b")):
        ax.fill_between([0, 1], [0, 1], 0, color="#F4F4F4", zorder=0, lw=0)
        for i, k in enumerate(keys):
            pts = np.array(b["calibration"][k]["points"]); c, mk, ls = sty[i % 4]
            ax.plot(pts[:, 0], pts[:, 1], marker=mk, ls=ls, ms=3.6, lw=1.1, color=c, mec="white", mew=0.4, label=f"{k.split('|')[0]}  {b['calibration'][k]['ece']:.2f}", zorder=3)
        ax.plot([0, 1], [0, 1], color=PAL["ink"], lw=0.7, ls=(0, (3, 2)), zorder=1)
        ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("mean predicted score"); ax.set_ylabel("fraction positive"); ax.set_title(ttl, fontsize=fs.T_LABEL - 0.5, fontweight="bold", linespacing=1.2); ax.legend(title="ECE", title_fontsize=fs.T_ANNOT - 0.9, loc="upper left", borderaxespad=0.1, frameon=False, fontsize=fs.T_ANNOT - 0.9, handlelength=1.1, labelspacing=0.25, handletextpad=0.3)
        fs.panel(ax, letter, -0.3, 1.07)
    t = a["tasks"]; names = list(t); nom = t[names[0]]["nominal_coverage"]
    ax = axes[2]; stripes(ax, len(names))
    ax.axvline(nom, color=PAL["ink"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.text(nom, len(names) - 0.42, "nominal 0.90", fontsize=fs.T_ANNOT, ha="center", va="bottom", color=PAL["muted"], bbox=dict(fc="white", ec="none", pad=0.8), zorder=5)
    for i, nme in enumerate(names):
        y = len(names) - 1 - i; pv, nv = t[nme]["coverage_test_positives"], t[nme]["coverage_test_negatives"]
        ax.plot([pv, nv], [y, y], color=PAL["rule"], lw=2.2, solid_capstyle="round", zorder=1)
        ax.plot(pv, y, "o", color=PAL["blue"], ms=5.0, mec="white", mew=0.5, zorder=3, label="test positives" if i == 0 else None)
        ax.plot(nv, y, "s", color=PAL["ochre"], ms=5.0, mec="white", mew=0.5, zorder=3, label="test negatives" if i == 0 else None)
    ax.set_yticks(range(len(names))); ax.set_yticklabels(names[::-1]); ax.tick_params(axis="y", length=0); ax.set_ylim(-0.6, len(names) - 0.1)
    ax.set_xlim(0.84, 0.97); ax.set_xlabel("coverage of the prediction set"); ax.set_title("conformal coverage", fontsize=fs.T_LABEL, fontweight="bold")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, borderaxespad=0.0, columnspacing=1.0, handletextpad=0.2); fs.panel(ax, "c", -0.3, 1.07)
    import csv as _csv
    from peptide_common import RES, CSV_SOURCES
    ad = list(_csv.DictReader(open(RES / CSV_SOURCES["ad_pp"]))); ax = axes[3]; tk = ["kokumi", "umami", "bitter"]; tc = [PAL["blue"], PAL["ochre"], PAL["green"]]
    dist(ax, [[float(r[f"{t}_score"]) for r in ad] for t in tk], range(3), tc, width=0.8, jitter=0.12)
    ax.set_xticks(range(3)); ax.set_xticklabels(tk, fontsize=fs.T_TICK - 0.8); ax.set_xlim(-0.6, 2.6); ax.set_ylabel("predicted score"); ax.set_title(f"shortlist scores (n = {len(ad)})", fontsize=fs.T_LABEL, fontweight="bold"); fs.panel(ax, "d", -0.3, 1.07)
    _save(fig, FIG, "fig5_calibration_applicability")


def fig6():
    n = load("nov")
    fig, axes = fs.new(fs.W2, 62.0, 1, 4, gridspec_kw={"width_ratios": [1.2, 0.95, 0.95, 1.1]})
    cls = n["classes"]; total = n["n_peptides"]
    short = {"known (exact literature match)": "known (exact match)", "sub/superstring of a known peptide": "sub/superstring", "novel (similarity within chance)": "novel (within chance)",
             "scramble of a known peptide": "scramble", "close to a known peptide (beyond chance)": "close (beyond chance)"}
    order = sorted(cls, key=lambda k: -cls[k]); hat = ["", "////", "\\\\\\\\", "xxxx", ""]; col = [PAL["blue"], PAL["ochre"], PAL["green"], PAL["purple"], PAL["red"]]
    stripes(axes[0], len(order))
    for i, k in enumerate(order):
        y = len(order) - 1 - i
        axes[0].barh(y, cls[k], 0.62, color=col[i], hatch=hat[i], edgecolor="white", linewidth=0.4, zorder=2)
        axes[0].text(cls[k] + 4, y, f"{cls[k]}  ({100 * cls[k] / total:.1f} %)", va="center", fontsize=fs.T_ANNOT)
    axes[0].set_yticks(range(len(order))); axes[0].set_yticklabels([short[k] for k in order][::-1]); axes[0].tick_params(axis="y", length=0); axes[0].set_ylim(-0.6, len(order) - 0.4)
    axes[0].set_xlim(0, 420); axes[0].set_xlabel("shortlisted peptides"); axes[0].set_title(f"{total} shortlisted peptides", fontsize=fs.T_LABEL, fontweight="bold"); fs.panel(axes[0], "a", -0.62, 1.07)
    for ax, key, ttl, letter in ((axes[1], "substring", "sub/superstring", "b"), (axes[2], "scramble", "scramble", "c")):
        ch, ob = n[f"chance_rate_{key}_of_known_by_length"], n[f"observed_rate_{key}_by_length"]
        L = sorted(ch, key=int); x = np.array([int(l) for l in L]); c = np.array([ch[l] for l in L]); o = np.array([ob[l] for l in L])
        ax.fill_between(x, c, o, where=o >= c, color=fs.TINT["blue"], zorder=0, lw=0, interpolate=True)
        ax.fill_between(x, c, o, where=o < c, color="#EDEDED", zorder=0, lw=0, interpolate=True)
        ax.plot(x, c, marker="s", ls=(0, (4, 1.5)), color=PAL["grey"], ms=3.6, label="chance (random protein fragments)", zorder=2)
        ax.plot(x, o, marker="o", ls="-", color=PAL["blue"], ms=3.8, label="observed", zorder=3)
        ax.set_xlabel("peptide length (residues)"); ax.set_ylabel("share of peptides"); ax.set_title(ttl, fontsize=fs.T_LABEL, fontweight="bold"); ax.set_xticks(range(2, 9)); fs.panel(ax, letter, -0.27, 1.07)
    import csv as _csv
    from peptide_common import RES, CSV_SOURCES
    pp = list(_csv.DictReader(open(RES / CSV_SOURCES["nov_pp"]))); ax = axes[3]; lens = list(range(2, 9))
    dist(ax, [[float(r["nearest_similarity"]) for r in pp if int(r["length"]) == L] for L in lens], lens, [PAL["blue"]] * len(lens), width=0.8)
    med = n["median_chance_similarity_by_length"]
    ax.plot([L for L in lens if str(L) in med], [med[str(L)] for L in lens if str(L) in med], "s", color=PAL["grey"], ms=3.8, mec="white", mew=0.4, zorder=6, label="chance (median, random fragments)")
    ax.set_xticks(lens); ax.set_xlabel("peptide length"); ax.set_ylabel("similarity to nearest\nknown peptide"); ax.set_ylim(0, 1.05)
    ax.set_title("nearest known peptide", fontsize=fs.T_LABEL - 0.4, fontweight="bold"); fs.panel(ax, "d", -0.27, 1.07)
    fs.legend_outside(fig, axes[1], "outside lower center", 2)
    _save(fig, FIG, "fig6_novelty")


def fig7():
    """Use case: protein sets of soy, pea, wheat and rice through the whole pipeline (umami + kokumi target). Every point is one peptide that passed the filters."""
    from peptide_common import rows
    from matplotlib.lines import Line2D
    seeds = [("soy", PAL["green"]), ("pea", PAL["blue"]), ("wheat", PAL["ochre"]), ("rice", PAL["purple"])]
    tastes = [("umami", "umami", PAL["green"], "o"), ("kokumi", "kokumi", PAL["blue"], "s"), ("bitter", "bitterness", PAL["red"], "^")]
    pep = {s_: rows("sd_" + s_) for s_, _ in seeds}
    summ = rows("seed"); picks = rows("picks")
    fig = _plt.figure(figsize=(fs.W2 / 25.4, 132.0 / 25.4))
    gs = fig.add_gridspec(2, 6, left=0.095, right=0.985, bottom=0.1, top=0.93, wspace=1.35, hspace=0.5)
    T = fs.T_ANNOT + 0.4
    # a: peptides passing the filters, with and without storage-protein weighting
    ax = fig.add_subplot(gs[0, 0:2])
    for i, (s_, c) in enumerate(seeds):
        for mode, mk, dx in (("flat", "o", -0.14), ("seed", "s", 0.14)):
            r = [x for x in summ if x["seed"] == s_ and x["mode"] == mode][0]
            ax.plot(i + dx, int(r["passing"]), mk, color=c, ms=6, mec="white", mew=0.5, zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels([f"{s_}\n(n = {[x for x in summ if x['seed'] == s_][0]['proteins']})" for s_, _ in seeds], fontsize=fs.T_TICK - 0.5)
    ax.set_ylim(0, 270); ax.set_xlim(-0.6, 3.6); ax.set_yticks([0, 50, 100, 150, 200]); ax.set_ylabel("peptides passing the filters"); ax.set_title("Peptides per protein set (n = proteins)", fontsize=T - 0.5, loc="left")
    ax.legend([Line2D([], [], marker="o", color=PAL["grey"], ls="", ms=5), Line2D([], [], marker="s", color=PAL["grey"], ls="", ms=5)], ["flat", "seed-weighted"], loc="upper center", ncol=2, fontsize=fs.T_ANNOT - 0.8, columnspacing=0.8, handletextpad=0.2, borderaxespad=0.3)
    fs.panel(ax, "a", -0.4, 1.12)
    # b: the three predicted scores of every passing peptide, side by side within each protein set
    ax = fig.add_subplot(gs[0, 2:6])
    for i, (s_, _) in enumerate(seeds):
        for j, (key, _, c, _) in enumerate(tastes):
            dist(ax, [[float(r[key]) for r in pep[s_]]], [i * 4 + j], [c], width=0.85, jitter=0.1, seed=i * 3 + j)
    for xv in (3, 7, 11):                                       # mild dividers between the protein sets
        ax.axvline(xv, color=PAL["rule"], lw=0.8, ls=(0, (4, 3)), zorder=0)
    ax.set_xticks([i * 4 + 1 for i in range(4)]); ax.set_xticklabels([s_ for s_, _ in seeds]); ax.set_xlim(-0.8, 14.8); ax.set_ylim(0, 1.0)
    ax.set_ylabel("predicted score (0 to 1)"); ax.set_title("Umami, kokumi and bitterness of the passing peptides", fontsize=T, loc="left")
    ax.legend([Line2D([], [], marker=m, color=c, ls="", ms=5) for _, _, c, m in tastes], [n for _, n, _, _ in tastes], loc="upper right", ncol=3, fontsize=fs.T_ANNOT - 0.8, columnspacing=0.9, handletextpad=0.2)
    fs.panel(ax, "b", -0.1, 1.12)
    # c: umami against bitterness of every passing peptide: the wanted corner is high umami and low bitterness
    ax = fig.add_subplot(gs[1, 0:2])
    for s_, c in seeds:
        ax.plot([float(r["bitter"]) for r in pep[s_]], [float(r["umami"]) for r in pep[s_]], "o", ms=3.2, color=c, mec="white", mew=0.25, alpha=0.9, label=s_, zorder=3)
    ax.set_xlim(0, 0.35); ax.set_ylim(0, 1.0); ax.set_xlabel("predicted bitterness"); ax.set_ylabel("predicted umami")
    ax.set_title("Umami against bitterness", fontsize=T, loc="left"); ax.legend(loc="lower right", fontsize=fs.T_ANNOT - 0.8, handletextpad=0.1, borderaxespad=0.2)
    fs.panel(ax, "c", -0.4, 1.12)
    # d: the ten best-ranked peptides of soy and pea with their three predicted scores
    sub = gs[1, 2:4].subgridspec(1, 2, wspace=1.05)
    for q, (s_, c) in enumerate(seeds[:2]):
        ax = fig.add_subplot(sub[0, q])
        best = sorted(pep[s_], key=lambda r: -float(r["rank_score"]))[:10]
        for key, nm, cc, mk in tastes:
            ax.plot([float(r[key]) for r in best], list(range(len(best)))[::-1], mk, color=cc, ms=3.6, mec="white", mew=0.3, zorder=3)
        ax.set_yticks(list(range(len(best)))[::-1]); ax.set_yticklabels([r["sequence"] for r in best], fontsize=fs.T_ANNOT - 1.0); ax.tick_params(axis="y", length=2)
        ax.set_xlim(0, 1.0); ax.set_xticks([0, 0.5, 1.0]); ax.set_ylim(-0.7, 10.9); ax.set_xlabel("predicted score", fontsize=fs.T_ANNOT - 0.6)
        ax.text(0.04, 0.985, s_, transform=ax.transAxes, fontsize=fs.T_ANNOT + 0.4, fontweight="bold", color=c, va="top"); ax.grid(axis="y", color=PAL["rule"], lw=0.3, zorder=0)
        if q == 0:
            ax0 = ax
    p0 = ax0.get_position(); ty = p0.y1 + 0.0105
    fig.text(p0.x0 - 0.034, ty, "Ten best-ranked peptides", fontsize=T, va="bottom", fontweight="bold")
    fig.text(p0.x0 - 0.064, ty + 0.0095, "d", fontsize=fs.T_PANEL, fontweight="bold", va="bottom")
    # e: best enzyme set per protein set from the process search (model output; no yield was measured)
    ax = fig.add_subplot(gs[1, 4:6])
    fl = [[x for x in summ if x["seed"] == s_ and x["mode"] == "flat"][0] for s_, _ in seeds]
    for k_, ((s_, c), r) in enumerate(zip(seeds, fl)):
        yy = len(seeds) - 1 - k_
        ax.plot(int(r["process_released"]), yy, "o", color=c, ms=6.5, mec="white", mew=0.5, zorder=3)
        ax.text(0.02, yy + 0.3, r["best_process"].replace("_", " ").replace("aspergillus oryzae", "Aspergillus oryzae").replace(" + ", "\n+ ", 1) if len(r["best_process"]) > 26 else r["best_process"].replace("_", " "), transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=fs.T_ANNOT - 0.6, linespacing=1.1)
    ax.set_yticks(range(len(seeds))); ax.set_yticklabels([s_ for s_, _ in seeds][::-1]); ax.set_ylim(-0.6, len(seeds) - 0.2)
    ax.set_xlim(0, 14); ax.set_xticks([0, 5, 10]); ax.set_xlabel("passing peptides released")
    ax.set_title("Best enzyme set per protein set", fontsize=T, loc="left"); fs.panel(ax, "e", -0.32, 1.12); ax.grid(axis="y", color=PAL["rule"], lw=0.3, zorder=0)
    _save(fig, FIG, "fig7_seed_application")


def figS2():
    d, rd, pt = load("dock"), load("redock"), load("pocket")
    fig, axes = fs.new(fs.W2, 150.0, 2, 3, gridspec_kw={"width_ratios": [1.5, 1.0, 0.8], "height_ratios": [88.0, 54.0]}); bottom = axes[1]; axes = axes[0]
    comps = [("GNINA affinity", PAL["grey"], "o", True), ("structural (decoy-calibrated)", PAL["green"], "^", True), ("pharmacophore", PAL["ochre"], "s", True),
             ("final (pharmacophore + structural)", PAL["blue"], "D", True), ("length (control)", PAL["ink"], "v", False)]
    keys = list(d); nc = len(comps); ax = axes[0]
    for g in range(len(keys)):
        if g % 2:
            ax.axhspan((len(keys) - 1 - g) * (nc + 1) - 0.6, (len(keys) - 1 - g) * (nc + 1) + nc - 0.4, fc="#F4F4F4", ec="none", zorder=0)
    ax.axvline(0.5, color=PAL["ink"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    for g, k in enumerate(keys):
        base = (len(keys) - 1 - g) * (nc + 1)
        for j, (c, col, mk, filled) in enumerate(comps):
            y = base + (nc - 1 - j); v = d[k]["components"][c]["auc"]; lo, hi = d[k]["components"][c]["ci"]
            ax.plot([lo, hi], [y, y], color=col, lw=1.0, solid_capstyle="butt", zorder=2)
            ax.plot(v, y, mk, color=col, mfc=col if filled else "white", ms=3.9, mew=0.8, zorder=3, label=c if g == 0 else None)
    ax.set_yticks([(len(keys) - 1 - g) * (nc + 1) + (nc - 1) / 2 for g in range(len(keys))]); ax.set_yticklabels([NICE.get(k, k.replace("|", "\n")) for k in keys], fontsize=fs.T_TICK - 0.2); ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.8, len(keys) * (nc + 1) - 1.4); ax.set_xlim(0.25, 1.0); ax.set_xlabel("AUC, actives vs inactives")
    ax.set_title("docking enrichment", fontsize=fs.T_LABEL, fontweight="bold"); fs.panel(ax, "a", -0.34, 1.07)
    rows = sorted([r for r in rd["rows"] if r.get("docked")], key=lambda r: r["rmsd_top1"]); y = np.arange(len(rows)); ax = axes[1]
    ax.axvspan(0, 2.0, fc=fs.TINT["green"], ec="none", zorder=0)
    for yy, r in zip(y, rows):
        ax.plot([r["rmsd_best"], r["rmsd_top1"]], [yy, yy], color=PAL["rule"], lw=2.0, solid_capstyle="round", zorder=1)
    ax.plot([r["rmsd_top1"] for r in rows], y, "s", color=PAL["ochre"], ms=4.2, mec="white", mew=0.4, zorder=3, label="top-ranked pose")
    ax.plot([r["rmsd_best"] for r in rows], y, "o", color=PAL["blue"], ms=4.2, mec="white", mew=0.4, zorder=3, label="closest pose")
    ax.set_yticks(y); ax.set_yticklabels([r["gene"] for r in rows], fontsize=fs.T_TICK - 0.2); ax.tick_params(axis="y", length=0); ax.invert_yaxis(); ax.set_xlim(0, 10)
    ax.set_xlabel("RMSD to the crystal pose (Å)"); ax.set_title("redocking", fontsize=fs.T_LABEL, fontweight="bold"); ax.legend(loc="upper right", borderaxespad=0.2); fs.panel(ax, "b", -0.3, 1.07)
    fam = {}
    for p in pt["pairs"]:
        fam.setdefault(p["family"], []).append(p["distance_A"])
    rng = np.random.default_rng(0); ax = axes[2]
    ax.axhspan(0, 4.0, fc=fs.TINT["green"], ec="none", zorder=0)
    for i, (f, v) in enumerate(sorted(fam.items())):
        ax.plot(np.full(len(v), i) + rng.uniform(-0.14, 0.14, len(v)), v, "o", ms=3.6, color=PAL["blue"], mec="white", mew=0.4, zorder=3)
    ax.text(len(fam) - 0.45, 4.25, "shaded: within 4 Å", fontsize=fs.T_ANNOT, ha="right", va="bottom", color=PAL["muted"])
    ax.set_xticks(range(len(fam))); ax.set_xticklabels([{"bitter": "bitter\n(TAS2R)", "classC_VFT": "class C\nVFT domain"}.get(f, f) for f in sorted(fam)], fontsize=fs.T_TICK - 1.0); ax.set_xlim(-0.6, len(fam) - 0.4); ax.set_ylim(0, None)
    ax.set_ylabel("site-centre error (Å)"); ax.set_title("pocket transfer", fontsize=fs.T_LABEL, fontweight="bold"); fs.panel(ax, "c", -0.34, 1.07)
    h, l = axes[0].get_legend_handles_labels()
    import csv as _csv, json as _json
    from peptide_common import RES, CSV_SOURCES
    pp = list(_csv.DictReader(open(RES / CSV_SOURCES["dock_pp"])))
    ax = bottom[0]; data, pos, cols, ticks = [], [], [], []
    for i, k in enumerate(keys):
        rec, taste, ref = k.split("|")
        for j, act in enumerate(("1", "0")):
            v = [float(r["affinity"]) for r in pp if r["receptor"] == rec and r["taste"] == taste and r["reference"] == ref and r["active"] == act and r["ok"] == "True"]
            data.append(v); pos.append(i * 3 + j * 1.0); cols.append(PAL["blue"] if act == "1" else PAL["grey"])
        ticks.append(i * 3 + 0.5)
    dist(ax, data, pos, cols, width=0.9)
    ax.set_xticks(ticks); ax.set_xticklabels([SHORT[k] for k in keys], fontsize=fs.T_TICK - 1.3); ax.set_xlim(-0.8, len(keys) * 3 - 1.2)
    ax.set_ylabel("GNINA binding energy (kcal/mol)"); ax.set_title("docking score, actives vs inactives", fontsize=fs.T_LABEL, fontweight="bold"); fs.panel(ax, "d", -0.2, 1.1)
    from matplotlib.lines import Line2D
    ax.set_ylim(None, -3.6); ax.legend([Line2D([], [], marker="o", color=PAL["blue"], ls="", ms=3.6), Line2D([], [], marker="o", color=PAL["grey"], ls="", ms=3.6)], ["actives", "inactives"], loc="upper left", ncol=2, borderaxespad=0.2)
    gsp = bottom[1].get_subplotspec().get_gridspec(); bottom[1].remove(); bottom[2].remove(); ax = fig.add_subplot(gsp[1, 1:])
    cr = _json.loads((RES / CSV_SOURCES["casr_pp"]).read_text())["rows"]; cm = load("casr")
    groups = [("potent\n(10 µM or less)", [r["affinity"] for r in cr if r["ok"] and r["uM"] <= 10], PAL["green"]),
              ("intermediate\n(30 to 100 µM)", [r["affinity"] for r in cr if r["ok"] and 10 < r["uM"] < 300], PAL["ochre"]),
              ("weak\n(300 µM or more)", [r["affinity"] for r in cr if r["ok"] and r["uM"] >= 300], PAL["purple"])]
    dist(ax, [g[1] for g in groups], range(3), [g[2] for g in groups], width=0.8, min_violin=6)
    ax.set_xticks(range(3)); ax.set_xticklabels([f"{g[0]}\nn = {len(g[1])}" for g in groups], fontsize=fs.T_TICK - 0.2); ax.set_xlim(-0.6, 2.6)
    ax.set_ylabel("GNINA binding energy (kcal/mol)"); ax.set_title("published human CaSR potency, gamma-glutamyl peptides", fontsize=fs.T_LABEL, fontweight="bold"); fs.panel(ax, "e", -0.12, 1.1)
    ax.set_xlabel(f"Spearman, score vs potency: {cm['spearman_score_vs_pActivity']:+.2f} [{cm['ci95'][0]:+.2f}, {cm['ci95'][1]:+.2f}]\n(positive = docking tracks potency)", fontsize=fs.T_TICK)
    fig.legend(h, l, loc="outside lower center", ncol=5, columnspacing=1.0)
    _save(fig, FIG, "figS2_receptor_evidence")


def figS3():
    bl, al = load("blg"), load("aroma")
    fig, axes = fs.new(fs.W2, 60.0, 1, 2, gridspec_kw={"width_ratios": [1.15, 1.0]})
    ms = bl["models"]; names = list(ms)
    short = {"release model with AlphaFold accessibility (native)": "release model,\nAlphaFold accessibility", "release model, structure ignored": "release model,\nstructure ignored",
             "release model with AlphaFold accessibility, 50 % denatured": "release model,\naccessibility, 50 % denatured", "trivial rule: both ends at a trypsin site": "rule: both ends\nat a trypsin site",
             "trivial rule: longer peptide wins": "rule: longer\npeptide wins"}
    stripes(axes[0], len(names))
    for i, k in enumerate(names):
        y = len(names) - 1 - i; triv = "trivial" in k
        axes[0].plot([0, ms[k]["auc"]], [y, y], color=PAL["grey"] if triv else PAL["blue"], lw=1.4, solid_capstyle="butt", zorder=2)
        axes[0].plot(ms[k]["auc"], y, "s" if triv else "o", color=PAL["grey"] if triv else PAL["blue"], ms=5.2, mec="white", mew=0.5, zorder=3)
        axes[0].text(ms[k]["auc"] + 0.025, y, f"{ms[k]['auc']:.2f}", va="center", fontsize=fs.T_LEG, fontweight="bold")
    axes[0].axvline(0.5, color=PAL["ink"], lw=0.6, ls=(0, (3, 2)), zorder=1); axes[0].text(0.5, len(names) - 0.4, "chance", fontsize=fs.T_ANNOT, ha="center", va="bottom", color=PAL["muted"], bbox=dict(fc="white", ec="none", pad=0.8), zorder=5)
    axes[0].set_yticks(range(len(names))); axes[0].set_yticklabels([short[k] for k in names][::-1]); axes[0].tick_params(axis="y", length=0); axes[0].set_ylim(-0.6, len(names) - 0.1)
    axes[0].set_xlim(0, 1.0); axes[0].set_xlabel(f"AUC, {bl['n_observed_unique']} observed tryptic peptides vs {bl['n_candidates']} candidates")
    axes[0].set_title("release model vs a real digest", fontsize=fs.T_LABEL, fontweight="bold")
    ex, ing = al["external_goodscents"], al["internal_cluster_grouped_cv"]
    items = [("internal CV\n(3,400 compounds)", ing["random_forest"], ing["contains_sulfur_baseline"]), ("external\n(1,723)", ex["all_not_in_training"]["random_forest"], ex["all_not_in_training"]["contains_sulfur_baseline"]),
             ("external, dissimilar\n(Tanimoto < 0.5, 785)", ex["dissimilar_max_tanimoto_below_0.5"]["random_forest"], ex["dissimilar_max_tanimoto_below_0.5"]["contains_sulfur_baseline"])]
    los = []
    for i, (lab, rf, sb) in enumerate(items):
        for j, (r, col, mk, nm) in enumerate(((rf, PAL["blue"], "o", "fingerprint random forest"), (sb, PAL["grey"], "s", "'contains sulfur' rule"))):
            x = i + (j - 0.5) * 0.34; los.append(r["auc_ci95"][0])
            axes[1].plot([x, x], r["auc_ci95"], color=col, lw=1.2, solid_capstyle="butt", zorder=2)
            axes[1].plot(x, r["auc"], mk, color=col, ms=4.6, mec="white", mew=0.5, label=nm if i == 0 else None, zorder=3)
    axes[1].set_xticks(range(3)); axes[1].set_xticklabels([i[0].replace("external, dissimilar\n(Tanimoto < 0.5, 785)", "external,\ndissimilar\n(Tanimoto < 0.5, 785)") for i in items], fontsize=fs.T_TICK - 0.8); axes[1].set_xlim(-0.6, 2.6)
    axes[1].set_ylim(floor_to(min(los), 0.05, 0.01), 1.0); axes[1].set_ylabel("AUC for meat-like odour"); axes[1].legend(loc="lower left", borderaxespad=0.2)
    axes[1].set_title("meat-like odour, small molecules", fontsize=fs.T_LABEL, fontweight="bold")
    fs.panel(axes[0], "a", -0.5, 1.07); fs.panel(axes[1], "b", -0.2, 1.07)
    _save(fig, FIG, "figS3_digest_and_odorants")


def figS1():
    from matplotlib.patches import Rectangle
    e = load("esmabl")["tasks"]
    sizes = ["8M", "35M", "650M", "3B"]
    fig, axes = fs.new(fs.W2, 112.0, 2, 4, gridspec_kw={"height_ratios": [1.0, 1.35]})
    for j, t in enumerate(TASKS):
        cf = e[t]["configs"]; A = [c for c in cf if c["group"].startswith("A")]
        M = np.full((4, 5), np.nan)
        for i, z in enumerate(sizes):
            for k, c in enumerate([c for c in A if c["size"] == z]):
                M[i, k] = c["test"]["auc_bg"]
        ax = axes[0, j]
        lo, hi = np.nanmin(M), np.nanmax(M)
        ax.imshow(M, cmap="Blues", vmin=lo - 0.6 * (hi - lo), vmax=hi + 0.15 * (hi - lo), aspect="auto"); ax.grid(False)
        for i in range(4):
            for k in range(5):
                ax.text(k, i, f"{M[i, k]:.2f}".lstrip("0"), ha="center", va="center", fontsize=fs.T_ANNOT, color="white" if M[i, k] > lo + 0.62 * (hi - lo) else fs.PAL["ink"])
        ri = sizes.index("650M"); rk = [c["layer"] for c in A if c["size"] == "650M"].index(e[t]["layer_production"])
        ax.add_patch(Rectangle((rk - 0.5, ri - 0.5), 1, 1, fill=False, ec=fs.PAL["red"], lw=1.4))
        ax.set_xticks(range(5)); ax.set_xticklabels(["early", "", "mid", "", "last"]); ax.set_yticks(range(4)); ax.set_yticklabels([f"ESM-2 {z}" for z in sizes] if j == 0 else [])
        ax.tick_params(length=0); ax.set_xlabel("layer depth"); ax.set_title(f"{t}  (n+ = {e[t]['n_test_pos']})", fontsize=fs.T_LABEL, fontweight="bold")
        for sp in ax.spines.values():
            sp.set_visible(False)
        fs.panel(ax, "ab"[0] if False else "abcd"[j], -0.12 if j else -0.5, 1.12)
    items = [("pooling: max", "max pooling"), ("pooling: mean+max", "mean + max pooling"), ("pooling: bos", "BOS-token pooling"), ("pooling: mean, no literature features", "no literature features"),
             ("head: svm_rbf", "RBF SVM head"), ("head: mlp", "MLP head"), ("head: random_forest", "random-forest head"), ("head: knn", "k-nearest-neighbour head")]
    for j, t in enumerate(TASKS):
        ax = axes[1, j]; cf = {c["label"]: c for c in e[t]["configs"]}
        for i, (key, lab) in enumerate(items):
            y = len(items) - 1 - i; d = cf[key]["diff_ref_minus_this"]
            m, lo, hi = -d["mean"], -d["ci"][1], -d["ci"][0]
            col = fs.PAL["red"] if hi < 0 else (fs.PAL["green"] if lo > 0 else fs.PAL["blue"])
            ax.plot([lo, hi], [y, y], color=col, lw=1.1, solid_capstyle="butt", zorder=2)
            sig = hi < 0 or lo > 0
            ax.plot(m, y, "o" if "pooling" in key or "literature" in key else "s", color=col, ms=4.0, mfc=col if sig else "white", mec=col if not sig else "white", mew=0.8 if not sig else 0.4, zorder=3)
        stripes(ax, len(items)); ax.axvline(0, color=fs.PAL["ink"], lw=0.7, ls=(0, (3, 2)), zorder=1)
        ax.set_yticks(range(len(items))); ax.set_yticklabels([lab for _, lab in items][::-1] if j == 0 else []); ax.tick_params(axis="y", length=0); ax.set_ylim(-0.6, len(items) - 0.4)
        ax.set_xlabel("AUC difference"); fs.panel(ax, "efgh"[j], -0.12 if j else -0.62, 1.05)
    _save(fig, FIG, "figS1_esm_ablation")


def main():
    for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, figS1, figS2, figS3):
        f()
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
