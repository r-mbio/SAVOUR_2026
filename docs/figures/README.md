# Figures

| File | What it is |
|---|---|
| `figstyle.py` | Shared journal style for every figure: Nature column widths (89 and 183 mm), Arial, 5.8 to 8 pt text, one muted colour-blind-safe palette (validated with the data-viz palette checker), a hatch, marker or line style on every series so colour is never the only cue, 95 % Wilson intervals for proportions, exact-size vector PDF and 600 dpi PNG |
| `make_architecture.py` | The platform architecture figure (`architecture.{svg,pdf,png}`), every label checked against the repository |
| `../../paper/make_figures.py`, `../../paper_peptides/make_figures.py` | The 7 and 8 data figures of the two papers, read from `backend/results` (nothing typed in) |

Rules the scripts follow: no title inside the image (legends are in each paper's `manifest.json` and the Word draft); bars always start at zero and dot-and-interval plots are used when an axis does not; axis limits are computed from the data and the intervals so no interval is clipped; reference-line labels sit beside the data on a white background, never on a bar; error bars appear only where the sample size is stored in the result file.

Palette caveat: ochre and green are only about 7 apart under protan simulation (a WARN, legal with a second encoding) and blue and purple are close, so series are always also distinguished by hatch or marker and labelled directly or in a legend.

Rebuild: `python docs/figures/make_architecture.py`, `python paper/build_all.py`, `python paper_peptides/build_all.py` (from `backend/`). Word drafts: `python paper/build_docx.py paper` or `paper_peptides` (written outside the repository).
