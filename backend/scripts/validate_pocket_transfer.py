"""Leave-one-out validation of template-based pocket transfer (and of the geometric finder) on structures where the true ligand site is known.

    python -I scripts/validate_pocket_transfer.py     # writes results/validation/pocket_transfer/{result.json,report.md}

For every ligand-bound reference structure in data/receptors/pockets/pockets.json (extracellular-site ligands only), transfer the site from each OTHER reference of the same family onto the held-out
EXPERIMENTAL structure and measure the distance between the transferred centre and the real ligand centroid (success: <= 4 A, a typical docking-box criterion). The same is done with the geometric finder
(top extracellular pocket within 8 A counts as a hit)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np                                                # noqa: E402
import biotite.structure.io.pdbx as pdbx                         # noqa: E402

from modules.receptors.transfer import ca_trace, transfer_site     # noqa: E402
from modules.receptors.pocket_finder import find_pockets, extracellular_side   # noqa: E402

CACHE = ROOT / "data/receptors/cache"
FAMILY = lambda g: "bitter" if g.startswith("TAS2R") else ("classC_VFT" if g in ("TAS1R1", "TAS1R2", "TAS1R3", "CASR", "GPRC6A", "GRM1", "GRM4") else "other")


def load(pj_entry):
    cif = pdbx.CIFFile.read(str(CACHE / f"{pj_entry['pdb']}.cif"))
    at = pdbx.get_structure(cif, model=1, use_author_fields=True)
    ca, sq, _ = ca_trace(at, pj_entry["chains"])
    return at, ca, sq, np.array(pj_entry["center"])


def main():
    pj = json.loads((ROOT / "data/receptors/pockets/pockets.json").read_text())
    refs = {k[3:].upper(): v for k, v in pj.items() if k.startswith("rx_") and not v.get("pseudo_ligand") and v.get("site") in ("extracellular", "unknown", None) and v.get("ligand") not in (None, "predicted pocket (P2Rank)")}
    loaded = {g: load(v) for g, v in refs.items() if (CACHE / f"{v['pdb']}.cif").exists()}
    rows = []
    for tgt, (at, ca, sq, true_c) in loaded.items():
        for src, (_, ca_s, sq_s, c_s) in loaded.items():
            if src == tgt or FAMILY(src) != FAMILY(tgt) or FAMILY(src) == "other":
                continue
            r = transfer_site(ca_s, sq_s, c_s, ca, sq)
            if r is None:
                continue
            rows.append({"target": tgt, "template": src, "family": FAMILY(tgt), "distance_A": float(np.linalg.norm(np.array(r["center"]) - true_c)), **{k: r[k] for k in ("identity", "rmsd", "kept")}})
    summ = {}
    for fam in sorted({r["family"] for r in rows}):
        d = np.array([r["distance_A"] for r in rows if r["family"] == fam])
        summ[fam] = {"n_pairs": int(len(d)), "median_distance_A": float(np.median(d)), "share_within_4A": float((d <= 4).mean()), "share_within_6A": float((d <= 6).mean())}
    # best template per target (the one with the highest pocket identity) is what the pipeline uses
    best = {}
    for r in rows:
        if r["target"] not in best or r["identity"] > best[r["target"]]["identity"]:
            best[r["target"]] = r
    bd = np.array([b["distance_A"] for b in best.values()]) if best else np.array([])
    # geometric finder, on the same held-out structures
    fin = []
    for g, (at, ca, sq, true_c) in loaded.items():
        v = refs[g]
        prot = at[(~at.hetero) & np.isin(at.chain_id, v["chains"])]
        cat = prot[prot.atom_name == "CA"].coord
        ax, c = extracellular_side(cat, cat[:10], cat[-10:]) if FAMILY(g) != "classC_VFT" else (None, None)
        ps = find_pockets(prot.coord, min_enclosed=7, max_scan=8.0, top=40)
        if ax is not None:
            ps = [p for p in ps if np.dot(np.array(p["center"]) - c, ax) > -2.0]
        d = [float(np.linalg.norm(np.array(p["center"]) - true_c)) for p in ps[:3]]
        fin.append({"target": g, "top1_distance_A": d[0] if d else None, "best_of_top3_A": min(d) if d else None})
    out = {"pairs": rows, "by_family": summ, "best_template_per_target": best,
           "best_template_overall": {"n": int(len(bd)), "median_distance_A": float(np.median(bd)) if len(bd) else None, "share_within_4A": float((bd <= 4).mean()) if len(bd) else None},
           "geometric_finder": {"targets": fin, "share_top1_within_8A": float(np.mean([f["top1_distance_A"] is not None and f["top1_distance_A"] <= 8 for f in fin])) if fin else None,
                                "share_top3_within_8A": float(np.mean([f["best_of_top3_A"] is not None and f["best_of_top3_A"] <= 8 for f in fin])) if fin else None}}
    d = ROOT / "results/validation/pocket_transfer"; d.mkdir(parents=True, exist_ok=True)
    (d / "result.json").write_text(json.dumps(out, indent=1))
    md = ["# Pocket transfer and pocket finding: leave-one-out validation", "",
          "Error = distance between the predicted site centre and the real ligand centroid on a structure where the answer is known. Success is <= 4 A for template transfer (docking-box scale).", "",
          "| family | template-target pairs | median error (A) | within 4 A | within 6 A |", "|---|---|---|---|---|"]
    md += [f"| {f} | {s['n_pairs']} | {s['median_distance_A']:.1f} | {s['share_within_4A']:.0%} | {s['share_within_6A']:.0%} |" for f, s in summ.items()]
    if len(bd):
        md += ["", f"Using the single best template per target (highest pocket identity), as the pipeline does: median error {np.median(bd):.1f} A, {np.mean(bd <= 4):.0%} within 4 A (n = {len(bd)} targets).", ""]
    md += ["", f"Geometric finder (no template): top-1 pocket within 8 A of the true site for {out['geometric_finder']['share_top1_within_8A']:.0%} of {len(fin)} structures; one of the top 3 for {out['geometric_finder']['share_top3_within_8A']:.0%}.", ""]
    (d / "report.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
