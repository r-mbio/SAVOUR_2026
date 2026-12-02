"""Build data/docking/active_reference.json: GNINA affinities of known taste-active peptides docked into each pocket.

Source: results/analysis/docking_enrichment.csv (scripts/docking_enrichment.py), the actives of the enrichment run. The table
is used by modules/docking/pocket_support.py to say whether a shortlisted peptide's docking affinity lies within the range of
known actives of the same length class. It is a reference range, not a classifier: GNINA affinity did not separate actives from
length-matched controls (Table 7, Table S14), and the report states the share of random fragments that reach the same range.
"""
import csv
import json
from pathlib import Path

B = Path(__file__).resolve().parent.parent
rows = list(csv.DictReader(open(B / "results" / "analysis" / "docking_enrichment.csv")))
out = {"meta": {"source": "results/analysis/docking_enrichment.csv", "note": "known actives docked with GNINA (default scoring), pockets as in modules/docking/gnina_wrapper.py"}, "receptors": {}}
for r in rows:
    if r["active"] != "1" or r["ok"] != "True":
        continue
    rec = out["receptors"].setdefault(r["receptor"], {})
    rec.setdefault(r["sequence"], {"taste": r["taste"], "length": len(r["sequence"]), "affinity": float(r["affinity"]), "cnn_affinity": float(r["cnn_affinity"])})
for rec, d in out["receptors"].items():
    out["receptors"][rec] = {"n": len(d), "peptides": d}
    print(rec, len(d))
(B / "data" / "docking" / "active_reference.json").write_text(json.dumps(out, indent=1))
