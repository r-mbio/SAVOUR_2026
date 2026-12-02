"""Build data/receptors/registry.json: for every in-scope human taste / oral receptor target, the UniProt accession, every experimental structure RCSB holds for it, and the AlphaFold DB model.

    python -I scripts/build_receptor_registry.py          # needs network; downloads nothing but metadata

Everything is fetched, not typed: UniProt REST (accession, length, protein name), RCSB search + GraphQL (entries, method, resolution, bound non-polymer components), AlphaFold DB API
(model id, mean pLDDT). The evidence tier is assigned later by scripts/build_receptor_pockets.py once pockets exist.
"""
from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from modules.receptors.targets import TARGETS            # noqa: E402

UA = "SAVOUR-research/1.0 (academic)"


def get(url, data=None, headers=None, timeout=60, tries=5):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": UA, **(headers or {})})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                body = r.read().decode()
            return json.loads(body) if body.strip() else {}               # RCSB answers 204 with an empty body when nothing matches
        except urllib.error.HTTPError as e:
            if e.code in (400, 404) or k == tries - 1:
                raise
            time.sleep(2 * (k + 1))
        except (urllib.error.URLError, TimeoutError):
            if k == tries - 1:
                raise
            time.sleep(2 * (k + 1))


def uniprot(gene):
    q = urllib.parse.quote(f"(gene:{gene}) AND (organism_id:9606) AND (reviewed:true)")
    d = get(f"https://rest.uniprot.org/uniprotkb/search?query={q}&fields=accession,gene_names,protein_name,length&format=json&size=3")
    res = d.get("results", [])
    if not res:
        return None
    r = res[0]
    return {"accession": r["primaryAccession"], "length": r["sequence"]["length"] if "sequence" in r else None,
            "protein_name": (r.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}) or {}).get("value", ""),
            "genes": [g.get("geneName", {}).get("value") for g in r.get("genes", [])]}


def rcsb_entries(acc):
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession", "operator": "exact_match", "value": acc}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name", "operator": "exact_match", "value": "UniProt"}}]},
        "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 100}}}
    try:
        d = get("https://search.rcsb.org/rcsbsearch/v2/query", json.dumps(q).encode(), {"Content-Type": "application/json"})
    except urllib.error.HTTPError as e:
        if e.code in (204, 404):
            return []
        raise
    return [x["identifier"] for x in d.get("result_set", [])]


def rcsb_info(ids):
    if not ids:
        return []
    q = "query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id struct{title} exptl{method} rcsb_entry_info{resolution_combined nonpolymer_bound_components polymer_entity_count_protein} rcsb_accession_info{initial_release_date}}}"
    d = get("https://data.rcsb.org/graphql", json.dumps({"query": q, "variables": {"ids": ids}}).encode(), {"Content-Type": "application/json"})
    out = []
    for e in d["data"]["entries"] or []:
        info = e.get("rcsb_entry_info") or {}
        out.append({"id": e["rcsb_id"], "title": (e.get("struct") or {}).get("title", ""), "method": ((e.get("exptl") or [{}])[0]).get("method", ""),
                    "resolution": (info.get("resolution_combined") or [None])[0], "bound_components": info.get("nonpolymer_bound_components") or [],
                    "released": (e.get("rcsb_accession_info") or {}).get("initial_release_date", "")[:10]})
    return sorted(out, key=lambda x: (x["resolution"] is None, x["resolution"] or 99))


def alphafold(acc):
    try:
        d = get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    except Exception:
        return None
    if not d:
        return None
    m = d[0]
    return {"id": m.get("modelEntityId"), "mean_plddt": m.get("globalMetricValue"), "pdb_url": m.get("pdbUrl"), "version": m.get("latestVersion"),
            "fraction_plddt_very_low": m.get("fractionPlddtVeryLow")}


def main():
    out = []
    for t in TARGETS:
        u = uniprot(t.gene)
        time.sleep(0.15)
        row = {"gene": t.gene, "name": t.name, "modality": t.modality, "mechanism": t.mechanism, "note": t.note, "controls": list(t.controls), "uniprot": u}
        if u:
            ids = rcsb_entries(u["accession"]); time.sleep(0.15)
            row["experimental"] = rcsb_info(ids[:60])
            row["n_experimental"] = len(ids)
            row["alphafold"] = alphafold(u["accession"]); time.sleep(0.15)
        out.append(row)
        print(f"{t.gene:8s} {u['accession'] if u else 'NOT FOUND':8s} exp={row.get('n_experimental', 0):3d} af={'yes' if row.get('alphafold') else 'no'}", flush=True)
    (ROOT / "data/receptors").mkdir(parents=True, exist_ok=True)
    (ROOT / "data/receptors/registry.json").write_text(json.dumps({"retrieved": time.strftime("%Y-%m-%d"), "sources": ["UniProt REST", "RCSB PDB search and GraphQL", "AlphaFold DB API"], "targets": out}, indent=1))


if __name__ == "__main__":
    main()
