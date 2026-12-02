#!/usr/bin/env python
"""Build refs.json (the registry every citation must come from) out of the Crossref records that passed verify_refs.py (q*.json, raise_q.json) and the arXiv abstract pages.

    python build_refs.py
Each entry keeps the registry's own metadata (authors, year, title, journal, volume, issue, pages, DOI). Nothing is typed by hand, so the paper's reference list can only contain looked-up records.
"""
import glob, json, re, time, urllib.request

def initials(given):
    return "".join(p[0] for p in re.split(r"[\s\-\.]+", given or "") if p and p[0].isalpha())

def from_crossref(it, how):
    au = []
    for a in it.get("author") or []:
        fam = a.get("family") or a.get("name", "")
        fam = fam.title() if fam.isupper() and len(fam) > 1 else fam                 # Crossref sometimes returns upper-case surnames
        au.append({"family": fam, "ini": initials(a.get("given")).upper(), "org": "family" not in a})
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", (it.get("title") or [""])[0])).strip().rstrip(".")
    return {"authors": au, "year": (it.get("issued", {}).get("date-parts") or [[0]])[0][0], "title": t, "journal": (it.get("container-title") or [""])[0],
            "volume": it.get("volume", ""), "issue": it.get("issue", ""), "pages": it.get("page") or it.get("article-number") or "", "id": "doi:" + it["DOI"].lower(), "check": how}

def arxiv(i):
    for wait in (0, 20, 60, 120):
        time.sleep(wait)
        try:
            h = urllib.request.urlopen(urllib.request.Request(f"https://arxiv.org/abs/{i}", headers={"User-Agent": "reference-check/1.0"}), timeout=30).read().decode(); break
        except Exception as e:
            err = e
    else:
        raise SystemExit(f"arXiv {i}: {err}")
    au = re.findall(r'citation_author" content="(.*?)"', h)
    return {"authors": [{"family": a.split(", ")[0], "ini": initials(a.split(", ")[1]) if ", " in a else "", "org": False} for a in au],
            "year": int(re.search(r'citation_date" content="(\d{4})', h).group(1)), "title": re.sub(r"\s+", " ", re.search(r'citation_title" content="(.*?)"', h).group(1)),
            "journal": "arXiv", "volume": "", "issue": "", "pages": "", "id": f"arXiv:{i}", "check": "arXiv record"}

def main():
    refs, by_doi = {}, {}
    def add(key, rec):
        if rec["id"] in by_doi:
            return by_doi[rec["id"]]
        refs[key] = rec; by_doi[rec["id"]] = key; return key
    for f in sorted(glob.glob("q[0-9]*.json")):
        for k, it in json.load(open(f)).items():
            add(k, from_crossref(it, "Crossref record"))
    old = json.load(open("refs_numbered_backup.json"))
    for k in ("pepbenchmark", "saltymeta", "guo2017"):
        add(k, arxiv(old[k]["id"].split(":")[1]))
    # Raise's list: DOI-deduplicated against the keys above; new records are keyed surname+year(+letter)
    L = [l for l in open("raise_refs.txt").read().split("\n") if l.strip()]
    q = [l.split("|") for l in open("raise_q.txt").read().split("\n")]
    raise_rec = json.load(open("raise_q.json"))
    alias = {}
    for i, l in enumerate(L):
        m = re.search(r"\((\d{4}[a-z]?)\)", l); sur = re.split(r"[ ,]", l.strip())[0].lower(); yr = m.group(1)
        it = raise_rec.get(q[i][0].strip())
        if not it:
            continue
        rec = from_crossref(it, "Crossref record")
        key = add(f"{sur}{yr}", rec)
        alias[f"{sur}{yr}"] = key
    json.dump(refs, open("refs.json", "w"), indent=1, ensure_ascii=False)
    json.dump(alias, open("raise_alias.json", "w"), indent=1)
    print(len(refs), "references in the registry")

main()
