"""Choose the best structure per receptor target and build its docking pocket.

    python -I scripts/build_receptor_pockets.py [--only TAS2R14 CASR ...]

Per target (from data/receptors/registry.json):
  1. look through the experimental entries (best resolution first) for one holding a drug-like, non-junk ligand that touches the target's own chain; its centroid defines the pocket (tier T1);
  2. otherwise run P2Rank on the best experimental structure (tier T2) or, if there is none, on the AlphaFold model (tier T3) and take the top pocket;
  3. ion channels that pass the tastant itself (Na+, H+) and signalling proteins get tier T4: structure registered, no docking (the event is permeation or downstream signalling).
Writes data/receptors/pockets/<gene>_pocket.pdb, <gene>_ref_ligand.pdb (a pseudo-ligand of dummy atoms when the pocket is predicted), data/receptors/pockets/pockets.json (merged with the existing
entries) and data/receptors/pockets/tiers.json. Downloads go to data/receptors/cache/ (not versioned) and are only parsed, never executed.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np                                           # noqa: E402
import biotite.structure as struc                            # noqa: E402
import biotite.structure.io as strucio                       # noqa: E402
import biotite.structure.io.pdbx as pdbx                     # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_receptor_registry import get                     # noqa: E402

REG = ROOT / "data/receptors/registry.json"
POCKETS = ROOT / "data/receptors/pockets"
CACHE = ROOT / "data/receptors/cache"
UA = "SAVOUR-research/1.0 (academic)"
RADIUS = 20.0
JUNK = {"HOH", "NAG", "NDG", "BMA", "MAN", "FUC", "GAL", "BGC", "NA", "K", "CL", "CA", "MG", "ZN", "MN", "FE", "CU", "CD", "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "1PE", "P6G", "ACT", "TRS", "EPE", "MES",
        "DMS", "FMT", "IMD", "BME", "MPD", "PG4", "PGO", "LMT", "DDM", "OLC", "OLA", "OLB", "PLM", "MYR", "STE", "LNK", "GDN", "LMN", "OCT", "BOG", "C8E", "CLR", "Y01", "PC1", "POV", "PCW", "PEE",
        "GDP", "GTP", "GNP", "GSP", "ATP", "ADP", "AMP", "NAD", "FAD", "HEM", "SF4", "CYS", "UNL", "UNX", "SEP", "TPO", "PTR", "MSE", "NO3", "SCN", "AZI", "BCT", "CO3", "OGA", "NOG", "6OU", "HP6", "D10", "LPE", "LHG", "UND", "DEC", "HEX", "OCT", "NON", "D12", "TDE"}


def download(pdb_id: str) -> Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    dest = CACHE / f"{pdb_id}.cif"
    if not dest.exists():
        req = urllib.request.Request(f"https://files.rcsb.org/download/{pdb_id}.cif", headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=180) as r:
            dest.write_bytes(r.read())
    return dest


def entry_detail(pdb_id: str, acc: str):
    """Auth chain ids of the polymer entities that map to `acc`, and the non-polymer components (id, name, weight) of the entry."""
    q = ("query($id:String!){entry(entry_id:$id){polymer_entities{rcsb_polymer_entity{pdbx_description} rcsb_polymer_entity_container_identifiers{auth_asym_ids reference_sequence_identifiers{database_accession database_name}}} "
         "nonpolymer_entities{nonpolymer_comp{chem_comp{id name formula_weight}}}}}")
    d = get("https://data.rcsb.org/graphql", json.dumps({"query": q, "variables": {"id": pdb_id}}).encode(), {"Content-Type": "application/json"})
    e = d["data"]["entry"] or {}
    chains, gchains = [], []
    for pe in e.get("polymer_entities") or []:
        ci = pe["rcsb_polymer_entity_container_identifiers"]
        if any(r["database_accession"] == acc for r in ci.get("reference_sequence_identifiers") or []):
            chains += ci.get("auth_asym_ids") or []
        elif "guanine nucleotide-binding protein" in ((pe.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "").lower():
            gchains += ci.get("auth_asym_ids") or []
    comps = [(x["nonpolymer_comp"]["chem_comp"]["id"], x["nonpolymer_comp"]["chem_comp"]["name"], x["nonpolymer_comp"]["chem_comp"]["formula_weight"]) for x in e.get("nonpolymer_entities") or []]
    return chains, comps, gchains


def load(path: Path):
    if str(path).endswith(".pdb"):                                # AlphaFold models come as PDB, RCSB entries as mmCIF
        a = strucio.load_structure(str(path), model=1)
        return a[a.element != "H"]
    cif = pdbx.CIFFile.read(str(path))
    return pdbx.get_structure(cif, model=1, use_author_fields=True)


def best_ligand(atoms, chains, allowed=None):
    """Drug-like non-junk ligand instance touching the target chains, by size then contact count; returns (mask, comp_id, n_contact_residues)."""
    het = atoms[atoms.hetero]
    prot = atoms[(~atoms.hetero) & np.isin(atoms.chain_id, chains)]
    if len(prot) == 0 or len(het) == 0:
        return None
    cell = struc.CellList(prot, cell_size=5.0)
    best = None
    seen = set()
    for res_start in struc.get_residue_starts(het):
        pass
    for r in struc.residue_iter(het):
        comp = r.res_name[0]
        if comp in JUNK or (allowed is not None and comp not in allowed):
            continue
        heavy = r[r.element != "H"]
        if len(heavy) < 6:
            continue
        key = (r.chain_id[0], r.res_id[0], comp)
        if key in seen:
            continue
        seen.add(key)
        idx = cell.get_atoms(heavy.coord, radius=4.5, as_mask=True)
        contact = prot[np.any(idx, axis=0)]
        nres = len(set(zip(contact.chain_id, contact.res_id)))
        if nres < 8:
            continue
        score = (len(heavy), nres)
        if best is None or score > best[0]:
            best = (score, heavy, comp, nres, contact)
    return best


def site_label(atoms, chains, gchains, lig_atoms) -> str:
    """Side of the receptor the ligand sits on, from the direction to the bound G protein: extracellular, intracellular or midmembrane; 'unknown' without a G protein."""
    if not gchains:
        return "unknown"
    rec = atoms[(~atoms.hetero) & np.isin(atoms.chain_id, chains)].coord
    g = atoms[(~atoms.hetero) & np.isin(atoms.chain_id, gchains)].coord
    if len(rec) == 0 or len(g) == 0:
        return "unknown"
    d = g.mean(axis=0) - rec.mean(axis=0)
    proj = float(np.dot(lig_atoms.coord.mean(axis=0) - rec.mean(axis=0), d / np.linalg.norm(d)))
    return "intracellular" if proj > 6.0 else ("extracellular" if proj < -2.0 else "midmembrane")


NEG_TITLE = ("antagonist", "inhibitor", "intracellular", "nanobody", "antibody", "peptide inhibitor")


def write_pocket(gene: str, atoms, chains, lig_atoms, tier: str, meta: dict, pseudo: bool):
    POCKETS.mkdir(parents=True, exist_ok=True)
    key = f"rx_{gene.lower()}"                                   # own namespace: never overwrite the curated pockets (casr, t1r1_t1r3, t2r, t2r46)
    lig_atoms = lig_atoms.copy()
    lig_atoms.res_name[:] = "LIG"                                 # newer chemical-component ids can exceed the 3 characters the PDB format allows
    centre = lig_atoms.coord.mean(axis=0)
    prot = atoms[(~atoms.hetero) & np.isin(atoms.chain_id, chains)].copy()
    prot.res_name[:] = np.array([n[:3] for n in prot.res_name])
    d = np.linalg.norm(prot.coord - centre, axis=1)
    keep_res = set()
    for i in np.where(d <= RADIUS)[0]:
        keep_res.add((prot.chain_id[i], prot.res_id[i]))
    sel = np.array([(c, r) in keep_res for c, r in zip(prot.chain_id, prot.res_id)])
    pocket = prot[sel]
    strucio.save_structure(str(POCKETS / f"{key}_pocket.pdb"), pocket)
    strucio.save_structure(str(POCKETS / f"{key}_ref_ligand.pdb"), lig_atoms)
    contact_idx = set()
    for c in lig_atoms.coord:
        contact_idx |= set(np.where(np.linalg.norm(pocket.coord - c, axis=1) <= 4.5)[0])
    lining = sorted({f"{pocket.res_name[i]}{pocket.res_id[i]}" for i in contact_idx}, key=lambda s: int(''.join(ch for ch in s if ch.isdigit()) or 0))
    return {"center": [round(float(x), 2) for x in centre], "radius": RADIUS, "n_pocket_atoms": int(len(pocket)), "n_ligand_atoms": int(len(lig_atoms)), "lining_residues": lining[:40], "pseudo_ligand": pseudo, **meta}


def pseudo_ligand(centre):
    """Six dummy carbon atoms around the predicted pocket centre; used only to place the docking box (gnina --autobox_ligand) and the in-pocket check."""
    off = np.array([[3, 0, 0], [-3, 0, 0], [0, 3, 0], [0, -3, 0], [0, 0, 3], [0, 0, -3]], float)
    a = struc.AtomArray(6)
    a.coord = np.array(centre) + off
    a.chain_id[:] = "X"; a.res_id[:] = 1; a.res_name[:] = "PSD"; a.atom_name[:] = ["C1", "C2", "C3", "C4", "C5", "C6"]; a.element[:] = "C"; a.hetero[:] = True
    return a


def af_download(url: str, gene: str) -> Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    dest = CACHE / f"AF_{gene}.pdb"
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=120) as r:
            dest.write_bytes(r.read())
    return dest


FAMILY = lambda g: "bitter" if g.startswith("TAS2R") else ("classC_VFT" if g in ("TAS1R1", "TAS1R2", "TAS1R3", "CASR", "GPRC6A", "GRM1", "GRM4") else "other")


def load_reference(pj_entry):
    from modules.receptors.transfer import ca_trace
    at = load(CACHE / f"{pj_entry['pdb']}.cif")
    ca, sq, _ = ca_trace(at, pj_entry["chains"])
    return ca, sq, np.array(pj_entry["center"])


def scan_reference(t, acc):
    """Ligand-defined pocket from the best experimental entry, preferring an extracellular-site ligand. Returns (info, rec) or None."""
    cands = []
    for e in (t.get("experimental") or [])[:18]:
        chains, comps, gchains = entry_detail(e["id"], acc)
        if not chains:
            continue
        allowed = {c[0] for c in comps if c[0] not in JUNK and (c[2] or 0) >= 100}
        if not allowed:
            continue
        atoms = load(download(e["id"]))
        bl = best_ligand(atoms, chains, allowed)
        if bl is None:
            continue
        score, lig, comp, nres, contact = bl
        site = site_label(atoms, chains, gchains, lig) if t["mechanism"] == "gpcr_orthosteric" else ("extracellular" if t["mechanism"] == "gpcr_vft" else "unknown")
        if t["mechanism"] == "gpcr_vft":                           # class C receptors: the tastant (amino acid, sweetener) site is the venus-flytrap domain (roughly residues 1-540), not the transmembrane domain
            site = "extracellular" if float(np.median(contact.res_id)) <= 540 else "transmembrane_domain"
        neg = any(w in e["title"].lower() for w in NEG_TITLE)
        rank = (0 if site == "extracellular" else 1 if site in ("unknown", "midmembrane") else 2, 1 if neg else 0, len(cands))
        cands.append((rank, e, atoms, chains, lig, comp, nres, site))
        if rank[:2] == (0, 0):
            break
    if not cands:
        return None
    rank, e, atoms, chains, lig, comp, nres, site = sorted(cands, key=lambda c: c[0])[0]
    info = write_pocket(t["gene"], atoms, chains, lig, "T1", {"pdb": e["id"], "ligand": comp, "method": e["method"], "resolution": e["resolution"], "chains": chains, "n_contact_residues": nres, "site": site, "title": e["title"]}, False)
    tier = "T1" if site in ("extracellular", "unknown") else "T2"
    rec = dict(tier=tier, docking=site not in ("intracellular", "transmembrane_domain"), structure={"source": "experimental", "id": e["id"], "resolution": e["resolution"], "method": e["method"]}, ligand=comp, site=site,
               note=f"pocket from the co-crystal/cryo-EM ligand ({site} site)" + ("; only a ligand in the " + site.replace("_", " ") + " was found, not a tastant site: treated by template transfer instead" if site in ("intracellular", "transmembrane_domain") else ""))
    return info, rec


def main():
    from modules.receptors.transfer import ca_trace, transfer_site
    from modules.receptors.pocket_finder import find_pockets, find_pockets_gpcr
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    reg = json.loads(REG.read_text())["targets"]
    pj_path = POCKETS / "pockets.json"
    pj = json.loads(pj_path.read_text()) if pj_path.exists() else {}
    tiers = json.loads((POCKETS / "tiers.json").read_text()) if (POCKETS / "tiers.json").exists() else {}
    save = lambda: (pj_path.write_text(json.dumps(pj, indent=1)), (POCKETS / "tiers.json").write_text(json.dumps(tiers, indent=1)))
    todo = [t for t in reg if not a.only or t["gene"] in a.only]
    # pass 1: ligand-defined references
    for t in todo:
        g, acc = t["gene"], t["uniprot"]["accession"]
        rec = {"gene": g, "uniprot": acc, "modality": t["modality"], "mechanism": t["mechanism"], "docking": False, "tier": None, "structure": None, "ligand": None, "note": ""}
        if t["mechanism"] in ("channel_ion", "signalling"):
            best = (t.get("experimental") or [None])[0]
            rec.update(tier="T4", structure=({"source": "experimental", "id": best["id"], "resolution": best["resolution"]} if best else ({"source": "alphafold", "id": (t.get("alphafold") or {}).get("id")} if t.get("alphafold") else None)),
                       note="no tastant-binding pocket to dock into" + ("; the tastant is the ion itself (Na+ or H+): model by concentration, pH and flux" if t["mechanism"] == "channel_ion" else "; downstream signalling protein"))
            tiers[g] = rec; print(f"{g:8s} T4", flush=True); save(); continue
        try:
            r = scan_reference(t, acc)
        except Exception as exc:
            r = None; rec["note"] = f"reference scan failed: {type(exc).__name__}: {exc}"
        if r is not None and r[1]["docking"]:
            pj[f"rx_{g.lower()}"] = r[0]; rec.update(r[1])
            print(f"{g:8s} {rec['tier']}  {rec['structure']['id']}  {rec['ligand']}  {rec['site']}", flush=True)
        else:
            rec.update(tier="pending", note=(r[1]["note"] if r else rec.get("note") or "no ligand-defined site"))
        tiers[g] = rec; save()
    # pass 2: everything pending gets a template-transferred site, else a geometric one
    for t in todo:
        g, acc = t["gene"], t["uniprot"]["accession"]
        rec = tiers[g]
        if rec["tier"] != "pending":
            continue
        try:
            fam = FAMILY(g)
            refs = {k[3:].upper(): v for k, v in pj.items() if k.startswith("rx_") and not v.get("pseudo_ligand") and v.get("site") in ("extracellular", "unknown", None) and FAMILY(k[3:].upper()) == fam and fam != "other"}
            # target structure: best experimental chain, else the AlphaFold model
            if t.get("alphafold") and t["alphafold"].get("pdb_url"):
                path = af_download(t["alphafold"]["pdb_url"], g); atoms = load(path); chains = ["A"]; src, sid, res_ = "alphafold", t["alphafold"]["id"], None
            else:
                rec.update(tier="none", note="no structure available"); save(); print(f"{g:8s} none", flush=True); continue
            tca, tseq, _ = ca_trace(atoms, chains)
            best = None
            for rg, rv in refs.items():
                if rg == g:
                    continue
                try:
                    rca, rsq, rc = load_reference(rv)
                except Exception:
                    continue
                tr = transfer_site(rca, rsq, rc, tca, tseq)
                if tr and (best is None or tr["identity"] > best[0]["identity"]):
                    best = (tr, rg)
            if best is not None and best[0]["kept"] >= 0.5:
                tr, rg = best
                lig = pseudo_ligand(tr["center"])
                info = write_pocket(g, atoms, chains, lig, "T3", {"pdb": sid, "ligand": f"site transferred from {rg}", "method": src, "resolution": res_, "template": rg, "template_pdb": refs[rg]["pdb"], "identity": round(tr["identity"], 3),
                                                                  "pocket_rmsd": round(tr["rmsd"], 2), "pocket_kept": round(tr["kept"], 2)}, True)
                pj[f"rx_{g.lower()}"] = info
                rec.update(tier="T3", docking=True, structure={"source": src, "id": sid, "resolution": res_}, ligand=f"site transferred from {rg}",
                           note=f"AlphaFold model; site transferred from {rg} ({refs[rg]['pdb']}), pocket identity {tr['identity']:.0%}, pocket C-alpha RMSD {tr['rmsd']:.1f} A")
                print(f"{g:8s} T3  from {rg}  id={tr['identity']:.2f} rmsd={tr['rmsd']:.2f}", flush=True)
            else:
                cat = atoms[(~atoms.hetero) & (atoms.atom_name == "CA")].coord
                prot = atoms[~atoms.hetero].coord
                ps = find_pockets_gpcr(prot, cat) if t["mechanism"] == "gpcr_orthosteric" else find_pockets(prot, min_enclosed=7, max_scan=8.0, top=5)
                if not ps:
                    rec.update(tier="none", note="no template and the geometric finder found no pocket"); print(f"{g:8s} no pocket", flush=True); save(); continue
                lig = pseudo_ligand(ps[0]["center"])
                info = write_pocket(g, atoms, chains, lig, "T3", {"pdb": sid, "ligand": "geometric candidate site (LIGSITE-style)", "method": src, "resolution": res_, "finder_rank1_points": ps[0]["n_points"], "finder_enclosure": round(ps[0]["mean_enclosure"], 2)}, True)
                pj[f"rx_{g.lower()}"] = info
                rec.update(tier="T3", docking=True, structure={"source": src, "id": sid, "resolution": res_}, ligand="geometric candidate site",
                           note="AlphaFold model; no ligand-bound homologue, so a geometric candidate site (low confidence; see results/validation/pocket_transfer)")
                print(f"{g:8s} T3  geometric", flush=True)
        except Exception as exc:
            rec.update(tier="error", note=f"{type(exc).__name__}: {exc}"); print(f"{g:8s} ERROR {exc}", flush=True)
        save()
    save()


if __name__ == "__main__":
    main()
