# Peptide discovery — target: umami_kokumi
*predicted — screening result, not validated; confirm by synthesis, receptor assay and sensory panel*

Source: **rice (flat)** — 38 protein(s), 14857 residues; 60014 candidate peptides, 400 deep-scored, **183 passed** all constraints. Scoring backend: `taste_v2_esm2+rules`.

Target weights: umami 0.50, kokumi 0.50


## Top peptides

| # | Peptide | Target | vs random | Bitter | Tox | Conf | Evidence | Released by |
|---|---------|--------|-----------|--------|-----|------|----------|-------------|
| 1 | `DER` | 0.72 | 97.9% | 0.14 | 0.00 | 0.26 | predicted | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 2 | `DGEGEA` | 0.67 | 99.3% | 0.17 | 0.00 | 0.21 | predicted | papain, aspergillus_oryzae_protease |
| 3 | `TEA` | 0.65 | 95.7% | 0.14 | 0.00 | 0.23 | literature | bromelain, papain, aspergillus_oryzae_protease, alcalase |
| 4 | `EGDA` | 0.68 | 98.0% | 0.17 | 0.00 | 0.19 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 5 | `EDR` | 0.73 | 98.0% | 0.18 | 0.00 | 0.26 | predicted | bromelain |
| 6 | `ESV` | 0.78 | 98.9% | 0.19 | 0.00 | 0.24 | literature | papain, ficin |
| 7 | `TSE` | 0.66 | 95.9% | 0.16 | 0.00 | 0.27 | literature | alcalase, ficin |
| 8 | `DEAA` | 0.61 | 95.6% | 0.16 | 0.00 | 0.19 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 9 | `DSE` | 0.68 | 96.3% | 0.17 | 0.00 | 0.24 | predicted | alcalase |
| 10 | `SEE` | 0.82 | 99.4% | 0.21 | 0.00 | 0.22 | literature | alcalase, ficin |
| 11 | `ESLA` | 0.63 | 96.7% | 0.18 | 0.00 | 0.23 | literature | bromelain |
| 12 | `EDAK` | 0.70 | 98.7% | 0.21 | 0.00 | 0.17 | predicted | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 13 | `DGA` | 0.69 | 96.8% | 0.18 | 0.00 | 0.27 | predicted | papain, aspergillus_oryzae_protease, alcalase, bromelain |
| 14 | `EVGHGD` | 0.55 | 96.6% | 0.19 | 0.00 | 0.20 | predicted | alcalase |
| 15 | `EVDAR` | 0.60 | 98.1% | 0.21 | 0.00 | 0.17 | predicted | aspergillus_oryzae_protease, bromelain |
| 16 | `DSAV` | 0.57 | 93.3% | 0.15 | 0.00 | 0.29 | literature | papain |
| 17 | `DEK` | 0.68 | 96.4% | 0.19 | 0.00 | 0.19 | literature | papain, aspergillus_oryzae_protease |
| 18 | `EEKDR` | 0.66 | 99.2% | 0.23 | 0.00 | 0.17 | predicted | papain, aspergillus_oryzae_protease |
| 19 | `EADA` | 0.60 | 95.2% | 0.18 | 0.00 | 0.16 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 20 | `DADE` | 0.69 | 98.5% | 0.22 | 0.00 | 0.22 | predicted | ficin |
| 21 | `DAER` | 0.70 | 98.7% | 0.23 | 0.00 | 0.16 | predicted | papain |
| 22 | `EADR` | 0.71 | 98.9% | 0.23 | 0.00 | 0.16 | predicted | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 23 | `ESEERR` | 0.61 | 98.5% | 0.23 | 0.00 | 0.20 | predicted | bromelain |
| 24 | `DEGRE` | 0.70 | 99.8% | 0.25 | 0.00 | 0.16 | predicted | ficin |
| 25 | `DTEY` | 0.61 | 95.7% | 0.20 | 0.00 | 0.23 | predicted | bromelain |

## Recommended processes

### 1. aspergillus_oryzae_protease → glutaminase → ficin
one-pot cocktail aspergillus_oryzae_protease + glutaminase + ficin (shared pH 6.5, 55.0 °C); 8.0 h, E/S 2.0 %. Predicted to release 8/15 selected peptides (share of hydrolysate 0.37 %), pool bitterness 0.17, DH ≈ 46 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.17 with this enzyme choice.
- Verified by full simulation: safety grade A, backend taste_v2_esm2+rules.
- ⚠ Cocktail chosen over a single enzyme: the process objective is +0.10 better than the best single enzyme (a single enzyme is preferred unless a cocktail wins by more than 0.05).

### 2. aspergillus_oryzae_protease → glutaminase → papain
one-pot cocktail aspergillus_oryzae_protease + glutaminase + papain (shared pH 6.5, 50.0 °C); 8.0 h, E/S 2.0 %. Predicted to release 7/15 selected peptides (share of hydrolysate 0.37 %), pool bitterness 0.17, DH ≈ 37 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.17 with this enzyme choice.
- Verified by full simulation: safety grade A, backend taste_v2_esm2+rules.
- ⚠ Cocktail chosen over a single enzyme: the process objective is +0.09 better than the best single enzyme (a single enzyme is preferred unless a cocktail wins by more than 0.05).

### 3. papain
papain alone (pH 6.5, 65.0 °C); 8.0 h, E/S 1.0 %. Predicted to release 6/15 selected peptides (share of hydrolysate 0.25 %), pool bitterness 0.17, DH ≈ 54 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.17 with this enzyme choice.

## Off-flavour guidance

- Bitterness: the shortlist excludes bitter peptides outright; the recommended one-pot processes control bitterness through the choice of enzyme(s) (no ultrafiltration or sequential trimming step).
- Use enzymatic hydrolysis only — acid hydrolysis forms 3-MCPD and is blocked by the safety gate.
- Avoid excessive heat: burnt / acrylamide / CML risks rise steeply above ~140 °C with reducing sugars.
- Met/Cys-rich peptides are penalised for this target (sulfurous off-notes); they are preferred only for meaty / brothy targets.

## Excluded

- not distinguishable from random protein fragments: 98 (e.g. DD, ETND, DHHD, DPRD)
- too bitter: 73 (e.g. EWE, EPD, DPE, EIE)
- reported bitter in literature: 31 (e.g. DR, DY, EF, EGG)
- target taste score below minimum: 12 (e.g. DIND, DTTQTA, DAPIVA, DVNNNA)
- off-flavour risk: 2 (e.g. VC, CE)
- toxicity heuristic flag: 1 (e.g. ELAFA)
- not promoted to the deep tier (low rule-tier prior for this target): 59614

*All values are model predictions. Confirm by peptide synthesis, CaSR/T1R1-T1R3 receptor assays and a trained sensory panel before any claim.*