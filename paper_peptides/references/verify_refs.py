#!/usr/bin/env python
"""Look every candidate reference up in Crossref and keep it only if the first-author surname and year match.

    python verify_refs.py queries.txt     # lines:  key | free-text title/author query | first-author surname | year
Writes <queries>.json with the Crossref metadata of the accepted hit and prints a compact line per query.
No personal details are sent: anonymous Crossref API, query text only.
"""
import json, re, sys, time, urllib.parse, urllib.request
from difflib import SequenceMatcher

def get(url):
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "reference-check/1.0"}), timeout=30) as r:
                return json.load(r)
        except Exception as e:
            err = e; time.sleep(2)
    return {"error": str(err)}

def main(path):
    out = {}
    for line in open(path):
        if not line.strip() or line.startswith("#"):
            continue
        time.sleep(1.2); key, q, sur, yr = [x.strip() for x in line.split("|")]
        if q.startswith("doi:"):
            r = get("https://api.crossref.org/works/" + urllib.parse.quote(q[4:].strip(), safe="/"))
            d = {"message": {"items": [r["message"]]}} if "message" in r else {}
            q = (r.get("message", {}).get("title") or [""])[0] if d else q
        else:
          d = get("https://api.crossref.org/works?rows=5&select=DOI,title,author,issued,container-title,volume,issue,page,article-number,type&query.bibliographic=" + urllib.parse.quote(q))
        best, why = None, "no hit"
        for it in d.get("message", {}).get("items", []):
            au = it.get("author") or []
            fam = (au[0].get("family", "") if au else "").lower()
            y = (it.get("issued", {}).get("date-parts") or [[None]])[0][0]
            title = (it.get("title") or [""])[0]
            sim = SequenceMatcher(None, title.lower(), q.lower()).ratio()
            ok = sur.lower() in fam and y is not None and abs(y - int(yr)) <= 1
            if ok and (best is None or sim > best[1]):
                best = (it, sim)
            why = f"closest: {fam} {y} {title[:70]}" if best is None else why
        if best:
            it = best[0]; out[key] = it
            print(f"OK   {key:14s} {it['DOI']:38s} {(it.get('title') or [''])[0][:80]}")
        else:
            print(f"FAIL {key:14s} {why}")
    json.dump(out, open(path.rsplit(".", 1)[0] + ".json", "w"), indent=1)

main(sys.argv[1])
