"""Write docs/RECEPTORS_TABLE.md: every receptor target with accession, structures available, our model's tier, pocket origin and controls, generated from the registry and tiers (never typed).

    python -I scripts/make_receptor_table.py"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
reg = json.loads((ROOT / "data/receptors/registry.json").read_text())
tiers = json.loads((ROOT / "data/receptors/pockets/tiers.json").read_text())
pj = json.loads((ROOT / "data/receptors/pockets/pockets.json").read_text())
order = ["umami", "sweet", "kokumi", "bitter", "salty", "sour", "fat", "pungent", "cooling", "signalling"]
rows = sorted(reg["targets"], key=lambda t: (order.index(t["modality"]), t["gene"]))
L = ["# Receptor targets and our structural model of each", "",
     f"Generated from `backend/data/receptors/registry.json` (UniProt, RCSB PDB and AlphaFold DB, retrieved {reg['retrieved']}) and `backend/data/receptors/pockets/tiers.json`. {len(rows)} human targets.", "",
     "Tiers: **T1** pocket defined by a ligand in an experimental structure of the human receptor; **T2** experimental structure, ligand outside the tastant site; **T3** AlphaFold model with a site transferred from a ligand-bound homologue (leave-one-out validated) or a geometric candidate (weak); **T4** no pocket to dock into (the tastant is an ion, or the protein is downstream signalling).", "",
     "| taste | gene | UniProt | experimental structures | model structure | tier | pocket | template identity | controls |", "|---|---|---|---|---|---|---|---|---|"]
for t in rows:
    r = tiers[t["gene"]]; p = pj.get(f"rx_{t['gene'].lower()}", {})
    st = r.get("structure") or {}
    tid = f"{p['identity']:.0%} from {p['template']}" if p.get("template") else ""
    pocket = r.get("ligand") or ""
    L.append(f"| {t['modality']} | {t['gene']} | {t['uniprot']['accession']} | {t.get('n_experimental', 0)} | {st.get('source', '')} {st.get('id', '') or ''} | {r['tier']} | {pocket} | {tid} | {', '.join(t.get('controls', []))} |")
cnt = {}
for t in rows:
    cnt[tiers[t["gene"]]["tier"]] = cnt.get(tiers[t["gene"]]["tier"], 0) + 1
L += ["", "Counts by tier: " + ", ".join(f"{k} {v}" for k, v in sorted(cnt.items())) + "."]
(ROOT.parent / "docs/RECEPTORS_TABLE.md").write_text("\n".join(L) + "\n")
print("\n".join(L[-3:]))
