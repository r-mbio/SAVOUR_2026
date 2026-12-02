"""Does Boltz-2 co-folding separate known taste-active from inactive peptides? Same peptides and AUC protocol as docking_enrichment.py.

Each peptide is co-folded with the ligand-binding domain of its receptor (CaSR ECD, T1R1 and T1R3 venus-flytrap domains, TAS2R14 full length;
UniProt sequences) in single-sequence mode (no MSA, so no sequence leaves the machine) and scored with Boltz's interface confidence (peptide-receptor
pair ipTM). Not a binding energy: a confidence that the predicted complex is correct. Run with the boltz2 environment's python for --stage run.

  python scripts/boltz_enrichment.py --stage prepare --n 40 --work DIR
  boltz predict DIR/inputs --out_dir DIR/out --accelerator gpu --devices 1 --output_format pdb --diffusion_samples 1 --recycling_steps 3 --num_workers 2 --no_kernels
  python scripts/boltz_enrichment.py --stage score --work DIR
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

B = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(B))
sys.path.insert(0, str(B / "scripts"))

UNIPROT = {"Q7RTX1": "TAS1R1", "Q7RTX0": "TAS1R3", "P41180": "CASR", "Q9NYV8": "TAS2R14"}
# (chain id, UniProt accession, first residue, last residue)
RECS = {"casr": [("A", "P41180", 20, 610)], "t1r1_t1r3": [("A", "Q7RTX1", 1, 500), ("B", "Q7RTX0", 1, 500)], "t2r": [("A", "Q9NYV8", 1, 317)]}


def fasta(acc, fa_dir):
    return "".join(l.strip() for l in (Path(fa_dir) / f"{acc}.fasta").read_text().splitlines() if not l.startswith(">"))


def prepare(a):
    from docking_enrichment import build_jobs
    jobs = build_jobs(a.n)
    work = Path(a.work)
    (work / "inputs").mkdir(parents=True, exist_ok=True)
    uniq = sorted({(j[0], j[3]) for j in jobs})
    for rec, seq in uniq:
        lines = ["version: 1", "sequences:"]
        for ch, acc, lo, hi in RECS[rec]:
            lines += ["  - protein:", f"      id: {ch}", f"      sequence: {fasta(acc, a.fasta)[lo - 1:hi]}", "      msa: empty"]
        lines += ["  - protein:", "      id: P", f"      sequence: {seq}", "      msa: empty"]
        (work / "inputs" / f"{rec}__{seq}.yaml").write_text("\n".join(lines) + "\n")
    json.dump([list(j) for j in jobs], open(work / "jobs.json", "w"))
    print(len(uniq), "inputs written to", work / "inputs")


def read_conf(work, name):
    for p in (work / "out").glob(f"boltz_results_*/predictions/{name}/confidence_{name}_model_0.json"):
        c = json.loads(p.read_text())
        pc = c.get("pair_chains_iptm") or {}
        last = str(max(int(k) for k in pc)) if pc else None
        vals = []
        for i, row in pc.items():
            if i != last and last in row:
                vals.append(row[last])
            if i == last:
                vals += [v for j, v in row.items() if j != last]
        return {"pair_iptm": float(np.mean(vals)) if vals else None, "iptm": c.get("iptm"), "ligand_iptm": c.get("ligand_iptm"),
                "protein_iptm": c.get("protein_iptm"), "complex_plddt": c.get("complex_plddt"), "ptm": c.get("ptm")}
    return None


def score(a):
    from docking_enrichment import auc_ci
    work = Path(a.work)
    jobs = [tuple(j) for j in json.load(open(work / "jobs.json"))]
    res = {(r, s): read_conf(work, f"{r}__{s}") for r, s in {(j[0], j[3]) for j in jobs}}
    out = {"n_missing": sum(1 for v in res.values() if v is None), "sets": {}}
    for rec, taste, ref in sorted({(j[0], j[1], j[2]) for j in jobs}):
        sub = [j for j in jobs if j[0] == rec and j[1] == taste and j[2] == ref]
        y = [j[4] for j in sub]
        comps = {}
        for name in ("pair_iptm", "iptm", "ligand_iptm", "complex_plddt"):
            sc = [(res[(j[0], j[3])] or {}).get(name) if (res[(j[0], j[3])] or {}).get(name) is not None else np.nan for j in sub]
            r = auc_ci(y, sc)
            comps[name] = None if r is None else {"auc": round(r[0], 3), "ci": [round(r[1][0], 3), round(r[1][1], 3)], "n": r[2]}
        r = auc_ci(y, [len(j[3]) for j in sub])
        comps["length (control)"] = None if r is None else {"auc": round(r[0], 3), "ci": [round(r[1][0], 3), round(r[1][1], 3)], "n": r[2]}
        out["sets"][f"{rec}|{taste}|{ref}"] = {"n_pos": sum(y), "n_neg": len(y) - sum(y), "components": comps}
    out["per_peptide"] = {f"{r}|{s}": v for (r, s), v in res.items()}
    (B / "results" / "analysis" / "boltz_enrichment.json").write_text(json.dumps(out, indent=1))
    L = ["# Boltz-2 co-folding enrichment", "", "AUC [95 % CI] for separating known actives from length-matched inactives (0.5 = no discrimination); single-sequence mode.", "",
         "| set | n (+/-) | pair ipTM | ipTM | ligand ipTM | complex pLDDT | length (control) |", "|---|---|---|---|---|---|---|"]
    for k, v in out["sets"].items():
        cells = ["n/a" if c is None else f"{c['auc']:.2f} [{c['ci'][0]:.2f}, {c['ci'][1]:.2f}]" for c in v["components"].values()]
        L.append(f"| {k} | {v['n_pos']}/{v['n_neg']} | " + " | ".join(cells) + " |")
    (B / "results" / "analysis" / "boltz_enrichment.md").write_text("\n".join(L))
    print("\n".join(L), "\nmissing:", out["n_missing"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["prepare", "score"])
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--work", required=True)
    ap.add_argument("--fasta", default=".")
    a = ap.parse_args()
    {"prepare": prepare, "score": score}[a.stage](a)
