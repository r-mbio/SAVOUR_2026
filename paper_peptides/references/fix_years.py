#!/usr/bin/env python
"""Add the print (volume) year from Crossref to every DOI record in refs.json: a citation should carry the year of the issue, not the year of the online-first date."""
import json, time, urllib.request, urllib.parse
refs = json.load(open("refs.json"))
for k, r in refs.items():
    if not r["id"].startswith("doi:") or "print_year" in r:
        continue
    for wait in (0, 10):
        time.sleep(wait or 1.0)
        try:
            u = "https://api.crossref.org/works/" + urllib.parse.quote(r["id"][4:], safe="/()<>:;-.")
            m = json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "reference-check/1.0"}), timeout=30))["message"]
            break
        except Exception as e:
            m = None
    if m is None:
        print("FAILED", k); continue
    pp = (m.get("published-print", {}).get("date-parts") or [[None]])[0][0]
    r["print_year"] = pp or r["year"]
    if pp and pp != r["year"]:
        print(f"{k}: {r['year']} -> {pp}")
json.dump(refs, open("refs.json", "w"), indent=1, ensure_ascii=False)
