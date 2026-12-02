# Third-party material

The LICENSE (PolyForm Noncommercial 1.0.0) covers the SAVOUR code and the result tables this project generated.
It does **not** cover the datasets, models and sequences below, which keep their own terms. Status is what the
project knows today; "to verify" means the terms have not been read from the source and must be checked before any release.

| Material | Used for | Terms | Status |
|---|---|---|---|
| UniProt / Swiss-Prot sequences (`backend/data/proteins`) | substrate proteins | CC BY 4.0 (UniProt) | to verify |
| ESM2 protein language model | peptide features | MIT (Meta) | to verify |
| KokumiPD kokumi peptide data | labels, comparison | authors' permission required | **permission not yet obtained** |
| BPS-1000 | benchmark | permission required | **permission requested, not yet granted** |
| iBitter-SCM, iUmami-SCM, TastePepAI, ToxinPred3, AlgPred2 data (`backend/data/peptides/external`, `safety_training`) | labels and safety screens | each source's own licence | to verify |
| Supplementary spreadsheet `backend/data/ci3c01728_si_001 (4).xlsx` | kokumi peptide extraction | publisher's supplement terms | to verify |
| AlphaFold DB models of three proteins (`backend/data/structures/alphafold_proteins/`: P02754, P02666, P04776) | structure accessibility in the release model | CC BY 4.0 (AlphaFold Protein Structure Database; cite Jumper et al. 2021 and Varadi et al. 2022) | licence known, citation to add to the paper |
| Protein structures and ligand metadata for the receptor registry (`backend/data/receptors/pockets/`: pocket extracts and reference ligands from PDB entries; full structures are cached locally and not versioned) | receptor pockets and docking | RCSB PDB data are freely usable (CC0); cite each entry's primary publication | structure IDs are in `docs/RECEPTORS_TABLE.md` and `pockets.json` |
| Receptor and protein metadata | accessions, names | UniProt: CC BY 4.0 | fetched 2026-10-31 |
| Small-molecule control ligands (`backend/data/receptors/ligands.json`) | docking controls | PubChem (NCBI; data free to use, cite PubChem) and the RCSB chemical component dictionary | fetched 2026-10-31 |
| Barley seed proteins (`backend/data/proteins/barley_storage.fasta`, 39 reviewed UniProt sequences) | digestion of brewer's spent grain protein | CC BY 4.0 (UniProt; cite The UniProt Consortium) | downloaded 2026-10-31 via the UniProt REST API |
| Peptide list from a bovine BLG tryptic hydrolysate (`backend/data/validation/blg_trypsin/observed_peptides.csv`, 137 unique sequences transcribed from Tables 1A, 1B, 2) | validation of the release model | CC BY (Frontiers in Molecular Biosciences 2024, 10.3389/fmolb.2024.1444457) | cite the article; sequences checked against P02754 |
| Biopython (Shrake-Rupley solvent accessibility) | structure accessibility | Biopython licence (BSD-3-Clause-style) | to verify |
| Taste thresholds, Yamaguchi equation constants, yeast-extract composition ranges | mixture scorer and benchmark | published values quoted from secondary sources (a umami reference, a flavour journal paper, patents, a supplier sheet) | to verify against the primary papers |
| FSANZ Schedule 18 text (30 April 2026) | regulatory check of the nucleotide enzymes | Commonwealth of Australia legislation, CC BY 4.0 | read from legislation.gov.au |
| Python and frontend dependencies | runtime | see `pyproject.toml`, `frontend/package.json` | to verify |

Do not redistribute the rows of any dataset marked "permission" or "to verify" until its terms are confirmed.
