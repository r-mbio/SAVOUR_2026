# SAVOUR

**SAVOUR: an AI pipeline for screening taste peptides in food protein hydrolysates**

SAVOUR (*Screening with AI of Virtual hydrolysates for Overall flavour: Umami, kokumi and bitterness Ranking*) digests a food protein in silico, scores every released peptide for umami, kokumi and bitterness, filters the candidates and ranks the enzymes that release them.

This repository holds the code, scripts, data and stored results behind the manuscript (`paper_peptides/`), so that every figure, table and number can be rebuilt and checked. The work is in silico only: no wet-lab, receptor-assay or sensory data are included, and the predictions are rankings, not measured tastes.

## The pipeline

1. **Food protein sequences** (FASTA).
2. **Virtual enzymatic hydrolysis**: protease cleavage rules plus structure-based accessibility (AlphaFold), ten endoproteases, four exopeptidases and three modifiers (`backend/modules/hydrolysis`).
3. **Taste scoring**: ESM-2 (650M) embeddings and 15 physicochemical features, fused with a SMILES-based chemistry model, one logistic regression per taste, reported as a percentile against random food-protein fragments (`backend/modules/taste`, `backend/modules/chemistry`). A rule-based layer (meaty and brothy axes, enzyme and process ranking) is not a trained model.
4. **Screening filters**: toxicity flag, allergen motifs, bitterness, solubility, applicability domain, split-conformal prediction sets (`backend/modules/safety`).
5. **Ranked output**: peptides plus an enzyme or process ranking, with novelty judged against chance.

## Repository layout

| Path | Content |
|---|---|
| `paper_peptides/` | Manuscript and supplement sources, figure and table scripts, the reference registry and the build (`build_all.py`) |
| `backend/modules/` | The pipeline code |
| `backend/scripts/` | One script per analysis in the paper (see `docs/REPRODUCIBILITY.md`) |
| `backend/data/` | Training tables, protein sets, receptor structures and pockets |
| `backend/models/` | Trained models used by the paper (Python pickles and PyTorch weights: load only files you trust) |
| `backend/results/` | Stored result files from which the paper is built |
| `backend/tests/` | `test_paper_peptides_build.py` checks that every figure, table and number is present, current and consistent with the text |
| `docs/` | Method notes and the reference-check log |

## Rebuild the paper from the stored results

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r backend/requirements.txt pytest
python paper_peptides/build_all.py          # figures, tables, manuscript and supplement text, manifest
cd backend && python -m pytest tests/test_paper_peptides_build.py -q
```

Every number in the manuscript is a placeholder resolved from `backend/results`, and the manifest records the hash of each source file. Re-running the analyses themselves is described in `docs/REPRODUCIBILITY.md`; the ESM-2 embeddings and the receptor docking need a GPU and take hours.

## Licence, data and third-party material

The code is released under the PolyForm Noncommercial 1.0.0 licence (`LICENSE`). This is a source-available, non-commercial licence, not an open-source one. Training and benchmark datasets were compiled from published sources and remain subject to their original licences (`THIRD_PARTY_NOTICES.md`). Odour data used for one supporting check are research-use only and are not redistributed. Third-party code and model weights (xBitterT5, BioT5+, iBitter-GRE, ESM-Umami, Boltz-2) were used as published and are not redistributed here.

## Citation

See `CITATION.cff`.

## Contact

Rajesh Sathyamoorthy (r.sathyamoorthy@massey.ac.nz) and Munish Puri (m.puri@massey.ac.nz), Riddet Institute, Massey University, Palmerston North, New Zealand.
