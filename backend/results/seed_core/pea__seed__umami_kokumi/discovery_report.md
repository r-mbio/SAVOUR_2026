# Peptide discovery — target: umami_kokumi
*predicted — screening result, not validated; confirm by synthesis, receptor assay and sensory panel*

Source: **pea (seed)** — 27 protein(s), 8377 residues; 31947 candidate peptides, 400 deep-scored, **180 passed** all constraints. Scoring backend: `taste_v2_esm2+rules`.

Target weights: umami 0.50, kokumi 0.50


## Top peptides

| # | Peptide | Target | vs random | Bitter | Tox | Conf | Evidence | Released by |
|---|---------|--------|-----------|--------|-----|------|----------|-------------|
| 1 | `ESEA` | 0.70 | 98.7% | 0.14 | 0.00 | 0.21 | predicted | papain |
| 2 | `ESENR` | 0.63 | 99.0% | 0.15 | 0.00 | 0.21 | predicted | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 3 | `DER` | 0.72 | 97.9% | 0.14 | 0.00 | 0.26 | predicted | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 4 | `EDR` | 0.73 | 98.0% | 0.18 | 0.00 | 0.26 | predicted | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 5 | `ESV` | 0.78 | 98.9% | 0.19 | 0.00 | 0.24 | literature | papain, ficin |
| 6 | `DEDE` | 0.82 | 99.9% | 0.21 | 0.00 | 0.24 | predicted | ficin |
| 7 | `SEE` | 0.82 | 99.4% | 0.21 | 0.00 | 0.22 | literature | alcalase, ficin |
| 8 | `EAEA` | 0.68 | 97.9% | 0.19 | 0.00 | 0.18 | predicted | papain |
| 9 | `EDKKE` | 0.60 | 97.9% | 0.19 | 0.00 | 0.17 | predicted | ficin |
| 10 | `DEEWR` | 0.73 | 99.8% | 0.23 | 0.00 | 0.25 | predicted | papain |
| 11 | `DEGSE` | 0.67 | 99.2% | 0.22 | 0.00 | 0.15 | predicted | ficin |
| 12 | `TSDE` | 0.55 | 91.4% | 0.12 | 0.00 | 0.31 | predicted | ficin, alcalase |
| 13 | `DEA` | 0.70 | 97.3% | 0.20 | 0.00 | 0.17 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 14 | `DDEE` | 0.84 | 99.9% | 0.24 | 0.00 | 0.22 | predicted | ficin |
| 15 | `ETRDR` | 0.54 | 94.0% | 0.16 | 0.00 | 0.22 | predicted | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 16 | `EEESQR` | 0.69 | 99.4% | 0.23 | 0.00 | 0.15 | predicted | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 17 | `EDDE` | 0.84 | 99.9% | 0.24 | 0.00 | 0.22 | predicted | ficin |
| 18 | `ASDE` | 0.60 | 95.4% | 0.18 | 0.00 | 0.24 | predicted | neutrase |
| 19 | `EGTA` | 0.58 | 93.8% | 0.16 | 0.00 | 0.19 | predicted | alcalase |
| 20 | `EWDHE` | 0.72 | 99.8% | 0.24 | 0.00 | 0.23 | predicted | ficin |
| 21 | `DVGE` | 0.73 | 99.2% | 0.23 | 0.00 | 0.17 | predicted | ficin |
| 22 | `DEGV` | 0.71 | 98.9% | 0.24 | 0.00 | 0.17 | predicted | papain |
| 23 | `EKE` | 0.75 | 98.4% | 0.23 | 0.00 | 0.20 | predicted | ficin |
| 24 | `ETSK` | 0.54 | 90.3% | 0.13 | 0.00 | 0.26 | predicted | alcalase |
| 25 | `ESA` | 0.60 | 92.2% | 0.16 | 0.00 | 0.17 | predicted | bromelain, papain, aspergillus_oryzae_protease, alcalase |

## Recommended processes

### 1. papain
papain alone (pH 6.5, 65.0 °C); 8.0 h, E/S 1.0 %. Predicted to release 9/15 selected peptides (share of hydrolysate 0.55 %), pool bitterness 0.18, DH ≈ 54 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.18 with this enzyme choice.
- Verified by full simulation: safety grade B, backend taste_v2_esm2+rules.

### 2. papain → neutrase → glutaminase
one-pot cocktail papain + neutrase + glutaminase (shared pH 6.5, 50.0 °C); 8.0 h, E/S 1.0 %. Predicted to release 9/15 selected peptides (share of hydrolysate 0.76 %), pool bitterness 0.13, DH ≈ 28 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.13 with this enzyme choice.
- Verified by full simulation: safety grade A, backend taste_v2_esm2+rules.
- ⚠ Alternative cocktail: its objective differs by +0.05 from the best single enzyme, which is preferred unless a cocktail wins by more than 0.05.

### 3. trypsin → glutaminase
one-pot cocktail trypsin + glutaminase (shared pH 7.5, 50.0 °C); 8.0 h, E/S 1.0 %. Predicted to release 4/15 selected peptides (share of hydrolysate 0.90 %), pool bitterness 0.07, DH ≈ 40 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.07 with this enzyme choice.
- ⚠ Alternative cocktail: its objective differs by +0.00 from the best single enzyme, which is preferred unless a cocktail wins by more than 0.05.

## Off-flavour guidance

- Bitterness: the shortlist excludes bitter peptides outright; the recommended one-pot processes control bitterness through the choice of enzyme(s) (no ultrafiltration or sequential trimming step).
- Use enzymatic hydrolysis only — acid hydrolysis forms 3-MCPD and is blocked by the safety gate.
- Avoid excessive heat: burnt / acrylamide / CML risks rise steeply above ~140 °C with reducing sugars.
- Met/Cys-rich peptides are penalised for this target (sulfurous off-notes); they are preferred only for meaty / brothy targets.

## Excluded

- not distinguishable from random protein fragments: 99 (e.g. DD, DNE, END, DQIE)
- too bitter: 75 (e.g. EIE, EPD, EPQE, EWE)
- reported bitter in literature: 26 (e.g. DV, LD, DR, IE)
- target taste score below minimum: 18 (e.g. DND, NED, EGDIIA, DSINA)
- off-flavour risk: 2 (e.g. VC, CE)
- not promoted to the deep tier (low rule-tier prior for this target): 31547

*All values are model predictions. Confirm by peptide synthesis, CaSR/T1R1-T1R3 receptor assays and a trained sensory panel before any claim.*