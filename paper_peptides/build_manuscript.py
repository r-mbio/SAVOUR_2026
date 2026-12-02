#!/usr/bin/env python
"""Fill manuscript_template.md from the result files and write manuscript.md. Every {{file::key::key ;; format}} must resolve; the build fails otherwise.

    python paper_peptides/build_manuscript.py
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from peptide_common import PAPER, load

PAT = re.compile(r"\{\{\s*(.*?)\s*\}\}")
FMT = {"f0": lambda x: f"{x:.0f}", "f1": lambda x: f"{x:.1f}", "f2": lambda x: f"{x:.2f}", "f3": lambda x: f"{x:.3f}", "pct0": lambda x: f"{100 * x:.0f} %", "pct1": lambda x: f"{100 * x:.1f} %", "len": lambda x: str(len(x)), "": lambda x: str(x)}


def resolve(expr: str) -> str:
    path, _, fmt = expr.partition(";;")
    segs = [s.strip() for s in path.split("::")]
    obj = load(segs[0])
    for s in segs[1:]:
        obj = obj[int(s)] if isinstance(obj, list) else obj[s]
    f = fmt.strip()
    if f not in FMT:
        raise ValueError(f"unknown format '{f}' in {{{{{expr}}}}}")
    return FMT[f](obj)


CITE = re.compile(r"\[(\+?)@([a-z0-9]+(?:\s*;\s*@[a-z0-9]+)*)\]")


def _year(rec):
    return rec.get("print_year") or rec["year"]


def _surname_text(rec):
    au = rec["authors"]
    if not au:
        return "Anonymous"
    nm = lambda a: re.sub(r"^The ", "", a["family"]) if a.get("org") else a["family"]
    if au[0].get("org") or len(au) == 1:          # an organisation is cited by name alone
        return nm(au[0])
    if len(au) == 2:
        return f"{nm(au[0])} and {nm(au[1])}"
    return f"{nm(au[0])} et al."


def _year_labels(keys, refs):
    """Same author text and year for two cited records: add a, b, c in order of key (Harvard convention)."""
    groups = {}
    for k in keys:
        groups.setdefault((_surname_text(refs[k]), _year(refs[k])), []).append(k)
    lab = {}
    for (s, y), ks in groups.items():
        for i, k in enumerate(sorted(ks, key=lambda k: refs[k]["title"].lower())):
            lab[k] = f"{y}{'abcdefgh'[i]}" if len(ks) > 1 else f"{y}"
    return lab


def _clean(text):
    import html
    t = html.unescape(text)
    t = t.replace("( ", "(").replace(" )", ")").replace(" ,", ",")
    if t.isupper():                                   # all-capital titles from old journals: sentence case
        t = t.capitalize()
    return re.sub(r"\s+", " ", t).strip()


def _format_ref(rec):
    """APA 7 reference entry (Springer Food and Bioprocess Technology): Family, I. I., & Family, I. (Year). Title. *Journal*, vol(issue), pages. https://doi.org/..."""
    rec = dict(rec, title=_clean(rec["title"]), journal=_clean(rec["journal"]))
    if not rec["journal"] and rec["id"].startswith("doi:10.1101/"):
        rec["journal"] = "bioRxiv"
    au = rec["authors"]

    def nm(a):
        if a.get("org"):
            return re.sub(r"^The ", "", a["family"])
        ini = " ".join(c + "." for c in re.findall(r"[A-Za-z]", a["ini"] or "")) if a.get("ini") else ""
        return f"{a['family']}, {ini}".strip().rstrip(",")

    names = [nm(a) for a in au]
    if len(names) > 20:
        names = names[:19] + ["\u2026 " + names[-1]]
        auth = ", ".join(names)
    elif len(names) > 1:
        auth = ", ".join(names[:-1]) + ", & " + names[-1]
    else:
        auth = names[0] if names else "Anonymous"
    jr = rec["journal"]
    if jr in ("bioRxiv", "arXiv"):
        loc = f"*{jr}*. "
    elif jr:
        vol = f", {rec['volume']}" if rec["volume"] else ""
        iss = f"({rec['issue']})" if rec["issue"] else ""
        pg = f", {rec['pages'].replace('-', chr(8211))}" if rec["pages"] else ""
        loc = f"*{jr}*{vol}{iss}{pg}. "
    else:
        loc = f"{rec['publisher']}. " if rec.get("publisher") else ""
    ident = rec["id"].replace("doi:", "https://doi.org/")
    return f"{auth} ({_year(rec)}). {rec['title'].rstrip('.')}. {loc}{ident}".replace("..", ".")


def render(text: str):
    """Resolve {{numbers}} from the result files and [@key] / [+@key] citations from the verified registry (author-year); the reference list holds exactly the cited records, alphabetically."""
    import json
    refs = json.loads((PAPER / "references" / "refs.json").read_text())
    seen = []

    def sub(m):
        try:
            v = resolve(m.group(1))
        except (KeyError, IndexError, ValueError, TypeError) as e:
            raise SystemExit(f"cannot resolve {{{{{m.group(1)}}}}}: {type(e).__name__} {e}")
        seen.append((m.group(1), v))
        return v

    out = PAT.sub(sub, text)
    cited = []
    for m in CITE.finditer(out):
        for k in re.findall(r"@([a-z0-9]+)", m.group(0)):
            if k not in refs:
                raise SystemExit(f"citation @{k} is not in the verified reference registry")
            if k not in cited:
                cited.append(k)
    lab = _year_labels(cited, refs)

    def cite(m):
        ks = re.findall(r"@([a-z0-9]+)", m.group(0))
        if m.group(1):                                   # narrative: Author (year)
            return " and ".join(f"{_surname_text(refs[k])} ({lab[k]})" for k in ks)
        parts = []                                       # consecutive records by the same authors share one author text: "Author, 2020a, 2020b"
        for k in ks:
            s = _surname_text(refs[k])
            if parts and parts[-1][0] == s:
                parts[-1][1].append(lab[k])
            else:
                parts.append((s, [lab[k]]))
        return "(" + "; ".join(f"{s}, {', '.join(sorted(ys))}" for s, ys in parts) + ")"

    out = CITE.sub(cite, out)
    if "<!-- REFERENCES -->" in out:
        lines = sorted(cited, key=lambda k: (_surname_text(refs[k]).lower(), lab[k]))
        out = out.replace("<!-- REFERENCES -->", "## References\n" + "\n\n".join(_format_ref(refs[k]).replace(f"({_year(refs[k])})", f"({lab[k]})", 1) for k in lines))
    assert "{{" not in out and "}}" not in out, "unresolved placeholder"
    return out, seen, cited


def main():
    import json
    allseen = []
    for name, outname in (("manuscript_template.md", "manuscript.md"), ("supplement_template.md", "supplement.md")):
        if not (PAPER / name).exists():
            continue
        out, seen, cited = render((PAPER / name).read_text())
        (PAPER / outname).write_text(out)
        (PAPER / "references" / f"cited_{outname[:-3]}.json").write_text(json.dumps(cited))
        allseen += seen
        print(f"{outname}: {len(seen)} numbers, {len(cited)} references, words {len(out.split())}")
    (PAPER / "manuscript_numbers.tsv").write_text("\n".join(f"{e}\t{v}" for e, v in allseen) + "\n")


if __name__ == "__main__":
    main()
