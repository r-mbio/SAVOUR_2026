#!/usr/bin/env python
"""Check every entry of modules/reporting/discovery_report.REFERENCES against Crossref (title, year, volume, pages, DOI).

  python scripts/verify_references.py [--json out.json]
Prints, for each reference, the best Crossref match and a similarity score so that mismatches are visible; entries without a
DOI in Crossref (reports, some old journals) must be checked by hand."""
import argparse
import difflib
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from modules.reporting.discovery_report import REFERENCES  # noqa: E402


def query(ref):
    q = urllib.parse.quote(ref)
    url = f"https://api.crossref.org/works?query.bibliographic={q}&rows=3&mailto=savoury-twin@example.org"
    req = urllib.request.Request(url, headers={"User-Agent": "SAVOUR-reference-check/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read())["message"]["items"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    a = ap.parse_args()
    out = []
    for ref in REFERENCES:
        try:
            items = query(ref)
        except Exception as exc:
            out.append({"ref": ref, "error": str(exc)})
            continue
        best = None
        for it in items:
            title = (it.get("title") or [""])[0]
            cont = (it.get("container-title") or [""])[0]
            year = (it.get("issued", {}).get("date-parts") or [[None]])[0][0]
            cand = {"title": title, "journal": cont, "year": year, "volume": it.get("volume"), "pages": it.get("page"), "doi": it.get("DOI"),
                    "authors": [x.get("family") for x in it.get("author", [])][:4]}
            sim = difflib.SequenceMatcher(None, re.sub(r"\W+", " ", ref.lower()), re.sub(r"\W+", " ", f"{title} {cont} {year}".lower())).ratio()
            cand["similarity"] = round(sim, 2)
            if best is None or sim > best["similarity"]:
                best = cand
        out.append({"ref": ref, "match": best})
        time.sleep(0.4)
    for o in out:
        print("\n" + o["ref"])
        m = o.get("match")
        print("   ->", "ERROR " + o["error"] if "error" in o else f"{m['authors']} | {m['title']} | {m['journal']} {m['year']};{m['volume']}:{m['pages']} | doi:{m['doi']} | sim {m['similarity']}")
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
