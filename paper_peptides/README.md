# Manuscript build

Sources and build for "SAVOUR: an AI pipeline for screening taste peptides in food protein hydrolysates" (in silico only).

```bash
python paper_peptides/build_all.py
```

| File | What it is |
|---|---|
| `manuscript_template.md`, `supplement_template.md` | The text. Every number is a `{{placeholder}}` resolved from `backend/results`; citations are `[@key]` (parenthetical) or `[+@key]` (narrative) and are resolved to author-year references |
| `manuscript.md`, `supplement.md`, `manuscript_numbers.tsv` | Built output: resolved text and the value behind every placeholder |
| `references/refs.json` | The verified reference registry (each record was looked up in Crossref or arXiv); only cited records are printed |
| `references/` (scripts) | `verify_refs.py`, `build_refs.py`, `fix_years.py` and `write_log.py` (the log is `docs/PEPTIDE_PAPER_REFERENCE_CHECKS.md`) |
| `make_figures.py`, `figures/`, `figures_src/` | Figures 1 to 7 and S1 to S3 (Figure 1 is the architecture diagram in `figures_src/`) |
| `make_tables.py`, `tables/` | Tables 1 to 9 and S1 to S22 as CSV and Markdown |
| `manifest.json`, `MANIFEST.md` | Every item, whether it is in place, and the hash of each source file |
| `build_word.py` | Word versions of the manuscript and supplement (needs `pandoc`) |
| `backend/tests/test_paper_peptides_build.py` | Fails if anything is missing or stale, or if a qualitative claim no longer matches the results |

Scores are rankings, not measured tastes; no wet-lab, receptor-assay or sensory data are included.
