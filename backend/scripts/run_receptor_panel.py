"""Dock every known control ligand into every receptor of its family and ask whether the cognate receptor stands out.

    python scripts/run_receptor_panel.py [--workers 6] [--exhaustiveness 8]

Groups: bitter (TAS2Rs), classC (sweet/umami/kokumi/mGlu), fat, oral sensation (TRPs). For each receptor with a pocket, each control ligand of the group is docked; for receptors that have controls of their own
(cognate ligands) we compute the AUC of the CNN affinity (cognate ligands vs the group's other ligands). With only one to three cognate ligands per receptor and promiscuous bitter receptors this is a low-power
test: it is reported to show what docking can and cannot do here, not to claim selectivity prediction.
Writes results/receptor_panel/{result.json,report.md}."""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np                                                    # noqa: E402

from modules.receptors.panel import PanelDocker, ligands, tiers        # noqa: E402
from modules.receptors.targets import TARGETS                         # noqa: E402

GROUP = lambda t: "bitter" if t.gene.startswith("TAS2R") else ("classC" if t.mechanism == "gpcr_vft" else ("fat" if t.modality == "fat" else ("oral" if t.modality in ("pungent", "cooling") else None)))


def auc(pos, neg):
    if not pos or not neg:
        return None
    return float(np.mean([(p > n) + 0.5 * (p == n) for p in pos for n in neg]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    a = ap.parse_args()
    L = ligands()["controls"]; T = tiers()
    groups = {}
    for t in TARGETS:
        g = GROUP(t)
        if g and T.get(t.gene, {}).get("docking"):
            groups.setdefault(g, []).append(t)
    d = PanelDocker()
    jobs = []
    for g, ts in groups.items():
        names = sorted({n for t in TARGETS if GROUP(t) == g for n in t.controls if L.get(n, {}).get("smiles")})
        for t in ts:
            for n in names:
                jobs.append((g, t.gene, n))
    print(len(jobs), "dockings", flush=True)

    def run(job):
        g, gene, n = job
        r = d.dock_smiles(n, L[n]["smiles"], f"rx_{gene.lower()}", exhaustiveness=a.exhaustiveness, timeout=300)
        return {"group": g, "receptor": gene, "ligand": n, "tier": T[gene]["tier"], "ok": bool(r and r.success), "affinity": r.affinity_score if r and r.success else None, "cnn_score": r.cnn_score if r and r.success else None,
                "cnn_affinity": r.cnn_affinity if r and r.success else None, "heavy_atoms": r.heavy_atoms if r else None, "failure": (r.failure_reason if r and not r.success else None)}
    rows = []
    with ThreadPoolExecutor(a.workers) as ex:
        for i, row in enumerate(ex.map(run, jobs), 1):
            rows.append(row)
            if i % 25 == 0:
                print(i, "done", flush=True)
    cognate = {t.gene: set(t.controls) for t in TARGETS}
    per = []
    for g, ts in groups.items():
        for t in ts:
            if not t.controls:
                continue
            mine = [r for r in rows if r["receptor"] == t.gene and r["ok"] and r["cnn_affinity"] is not None]
            pos = [r["cnn_affinity"] for r in mine if r["ligand"] in cognate[t.gene]]
            neg = [r["cnn_affinity"] for r in mine if r["ligand"] not in cognate[t.gene]]
            per.append({"receptor": t.gene, "group": g, "tier": T[t.gene]["tier"], "n_cognate": len(pos), "n_other": len(neg), "auc_cnn_affinity": auc(pos, neg)})
    valid = [p["auc_cnn_affinity"] for p in per if p["auc_cnn_affinity"] is not None]
    summ = {"n_dockings": len(rows), "n_success": int(sum(r["ok"] for r in rows)), "n_receptors_with_cognate_test": len(valid), "median_auc": float(np.median(valid)) if valid else None,
            "share_auc_above_0.5": float(np.mean([v > 0.5 for v in valid])) if valid else None, "share_auc_above_0.7": float(np.mean([v > 0.7 for v in valid])) if valid else None}
    out = {"summary": summ, "per_receptor": per, "rows": rows}
    dd = ROOT / "results/receptor_panel"; dd.mkdir(parents=True, exist_ok=True)
    (dd / "result.json").write_text(json.dumps(out, indent=1))
    md = ["# Receptor panel: known ligands docked into every receptor of their family", "", f"{summ['n_success']} of {summ['n_dockings']} dockings produced an in-pocket pose. Cognate-vs-other AUC (CNN affinity) for {summ['n_receptors_with_cognate_test']} receptors with known ligands: "
          f"median {summ['median_auc']:.2f}; above 0.5 for {summ['share_auc_above_0.5']:.0%}; above 0.7 for {summ['share_auc_above_0.7']:.0%}." if valid else "No cognate test possible.", "",
          "| receptor | tier | cognate ligands | other ligands | AUC |", "|---|---|---|---|---|"]
    md += [f"| {p['receptor']} | {p['tier']} | {p['n_cognate']} | {p['n_other']} | {p['auc_cnn_affinity']:.2f} |" for p in per if p["auc_cnn_affinity"] is not None]
    md += ["", "Low power by design: one to three cognate ligands per receptor, promiscuous bitter receptors, docking scores that scale with ligand size. An AUC near 0.5 means docking does not separate cognate from other ligands here; "
           "that is the honest reading, and it is why receptor assays are the validation, not docking."]
    (dd / "report.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
