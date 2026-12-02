#!/usr/bin/env python
"""Write docs/PEPTIDE_PAPER_REFERENCE_CHECKS.md: every reference of the manuscript and the supplement with the identifier that was looked up and the record the registry returned.

    python paper_peptides/references/write_log.py     (run after build_manuscript.py)
"""
import json
from pathlib import Path
P = Path(__file__).resolve().parent.parent
refs = json.loads((P / "references" / "refs.json").read_text())
out = ["# Reference checks", "",
       "Every reference in the manuscript and the supplement comes from `paper_peptides/references/refs.json`. That registry holds only records that were looked up in Crossref (by DOI, or by title, first author and year) or on the arXiv abstract page (`verify_refs.py`, `build_refs.py`, 2026-11-23 to 2026-11-25). `build_manuscript.py` stops on any citation that is not in the registry, so a reference cannot be typed into the paper by hand. A reference that could not be verified was left out.", "",
       "Limits of the check: the lookup confirms that the paper exists with this title, first author, year, journal and DOI. It does not confirm that the cited statement is made in it. Statements were checked against abstracts or the text where it could be read; paywalled papers were not read in full. The year shown is the year in the registry (often the online year), which can differ by one from the volume year.", "",
       "Citations proposed in the co-author draft that were not used because they were wrong or could not be verified: Durrant and McCammon 2011, Wang et al. 2004 and Friesner et al. 2004 (cited for Vina, Vinardo and AutoDock4, which are Trott et al., Quiroga and Villarreal, and Morris et al.), Gupta et al. 2024 (ToxinPred 3.0 is Rathore et al. 2024), Panda et al. 2012 (the digest data are from Ibrahem et al.), McNutt et al. 2023 (not found; GNINA 1.0 is McNutt et al. 2021), Vovk et al. 2005 (record found without authors, not used).", ""]
for name in ("manuscript", "supplement"):
    cited = json.loads((P / "references" / f"cited_{name}.json").read_text())
    out += [f"## {name.capitalize()} ({len(cited)} references)", "", "| key | identifier | record (title) |", "|---|---|---|"]
    for k in sorted(cited, key=lambda k: (refs[k]["authors"][0]["family"].lower() if refs[k]["authors"] else "", refs[k].get("print_year") or refs[k]["year"])):
        r = refs[k]
        out.append(f"| {k} | {r['id']} | {r['check']}; {r['title'][:80]} |")
    out.append("")
(P.parent / "docs" / "PEPTIDE_PAPER_REFERENCE_CHECKS.md").write_text("\n".join(out) + "\n")
print("log written")
