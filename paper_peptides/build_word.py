#!/usr/bin/env python
"""Word files of the peptide paper: the manuscript with its main figures and tables, and the supplement with the supplementary methods, results, figures and tables.

    python paper_peptides/build_word.py [--out submission_drafts]
Uses pandoc and the shared polish() of paper/build_docx.py (line numbers, figure pages, landscape tables)."""
import argparse, json, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "paper"))
from build_docx import polish  # noqa: E402


def natural(stem):
    m = re.match(r"(table|fig)(S?)(\d+)(b?)", stem)
    return (m.group(2) == "S", int(m.group(3)), m.group(4)) if m else (0, 0, "")


def fabt_caption(cap):
    """Springer style: bold 'Fig. N' with no punctuation after the number and none at the end of the caption."""
    cap = re.sub(r"^Figure (S?\d+)[.:]?\s*", r"**Fig. \1** ", cap)
    return cap.rstrip().rstrip(".")


def times(docx):
    """Journal text format: plain Times New Roman, 10 pt."""
    from docx import Document
    from docx.oxml.ns import qn
    doc = Document(str(docx))
    for st in doc.styles:
        if st.type == 1 and st.font is not None:
            st.font.name = "Times New Roman"
            rpr = st.element.get_or_add_rPr()
            rf = rpr.find(qn("w:rFonts"))
            if rf is not None:
                for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
                    rf.set(qn(a), "Times New Roman")
    for name in ("Normal", "Body Text", "First Paragraph", "Compact"):
        try:
            from docx.shared import Pt
            doc.styles[name].font.size = Pt(10)
        except KeyError:
            pass
    doc.save(str(docx))


def build(text_md, kind_filter, label, out, name):
    manifest = json.loads((ROOT / "paper_peptides" / "manifest.json").read_text())
    parts = [text_md.rstrip(), "", "# Figures", ""]
    figs = sorted((m for m in manifest if m["kind"] == "figure" and kind_filter(m["stem"])), key=lambda m: natural(m["stem"]))
    for it in figs:
        png = ROOT / next(f for f in it["files"] if f.endswith(".png"))
        parts += [f"![{fabt_caption(it.get('caption', it['title']))}]({png})", ""]
    tabs = sorted((m for m in manifest if m["kind"] == "table" and kind_filter(m["stem"])), key=lambda m: natural(m["stem"]))
    parts += ["# Tables", ""]
    for it in tabs:
        parts += [(ROOT / next(f for f in it["files"] if f.endswith(".md"))).read_text().rstrip(), ""]
    src = out / f"{name}.md"; src.write_text("\n".join(parts))
    docx = out / f"{name}.docx"
    r = subprocess.run(["pandoc", str(src), "-o", str(docx), "--resource-path", str(ROOT)], capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(r.stderr)
    polish(docx)
    times(docx)
    print(f"{docx.name}: {len(figs)} figures, {len(tabs)} tables")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default=str(ROOT / "submission_drafts")); a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    P = ROOT / "paper_peptides"
    build((P / "manuscript.md").read_text(), lambda s: "S" not in re.match(r"(?:table|fig)(S?)", s).group(1), "main", out, "paper2_taste_peptides_manuscript")
    build((P / "supplement.md").read_text(), lambda s: "S" in re.match(r"(?:table|fig)(S?)", s).group(1), "supp", out, "paper2_taste_peptides_supplement")


if __name__ == "__main__":
    main()
