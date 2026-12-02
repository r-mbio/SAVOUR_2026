# Peptide discovery — target: umami_kokumi
*predicted — screening result, not validated; confirm by synthesis, receptor assay and sensory panel*

Source: **soy (seed)** — 29 protein(s), 12520 residues; 44470 candidate peptides, 400 deep-scored, **178 passed** all constraints. Scoring backend: `taste_v2_esm2+rules`.

Target weights: umami 0.50, kokumi 0.50


## Top peptides

| # | Peptide | Target | vs random | Bitter | Tox | Conf | Evidence | Released by |
|---|---------|--------|-----------|--------|-----|------|----------|-------------|
| 1 | `DER` | 0.72 | 97.9% | 0.14 | 0.00 | 0.26 | predicted | papain, aspergillus_oryzae_protease |
| 2 | `SSEE` | 0.65 | 97.2% | 0.15 | 0.00 | 0.23 | predicted | alcalase |
| 3 | `ESV` | 0.78 | 98.9% | 0.19 | 0.00 | 0.24 | literature | papain, ficin |
| 4 | `DQDE` | 0.69 | 98.3% | 0.18 | 0.00 | 0.28 | predicted | ficin |
| 5 | `DEDDE` | 0.78 | 99.9% | 0.20 | 0.00 | 0.23 | predicted | ficin |
| 6 | `DSE` | 0.68 | 96.3% | 0.17 | 0.00 | 0.24 | predicted | ficin, alcalase |
| 7 | `ESE` | 0.85 | 99.8% | 0.21 | 0.00 | 0.24 | literature | ficin, alcalase |
| 8 | `DDEDE` | 0.80 | 100.0% | 0.21 | 0.00 | 0.22 | predicted | ficin |
| 9 | `ESLA` | 0.63 | 96.7% | 0.18 | 0.00 | 0.23 | literature | bromelain, papain, aspergillus_oryzae_protease |
| 10 | `DDDDE` | 0.69 | 99.6% | 0.21 | 0.00 | 0.26 | predicted | ficin |
| 11 | `EDVR` | 0.60 | 95.2% | 0.16 | 0.00 | 0.27 | predicted | aspergillus_oryzae_protease, papain |
| 12 | `ESQE` | 0.68 | 98.0% | 0.20 | 0.00 | 0.17 | predicted | alcalase |
| 13 | `EASA` | 0.55 | 91.9% | 0.13 | 0.00 | 0.19 | predicted | papain |
| 14 | `EDDK` | 0.74 | 99.2% | 0.22 | 0.00 | 0.17 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 15 | `EEGSK` | 0.70 | 99.6% | 0.23 | 0.00 | 0.18 | literature | trypsin, papain, aspergillus_oryzae_protease, bromelain |
| 16 | `DEK` | 0.68 | 96.4% | 0.19 | 0.00 | 0.19 | literature | papain, aspergillus_oryzae_protease |
| 17 | `DEA` | 0.70 | 97.3% | 0.20 | 0.00 | 0.17 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 18 | `DEE` | 0.84 | 99.8% | 0.23 | 0.00 | 0.20 | literature | ficin |
| 19 | `EQDE` | 0.76 | 99.4% | 0.23 | 0.00 | 0.20 | predicted | ficin |
| 20 | `DTAE` | 0.68 | 97.9% | 0.21 | 0.00 | 0.20 | predicted | ficin |
| 21 | `EQDKE` | 0.63 | 99.0% | 0.23 | 0.00 | 0.16 | predicted | ficin |
| 22 | `EWDR` | 0.68 | 97.9% | 0.21 | 0.00 | 0.24 | predicted | trypsin, papain, bromelain, aspergillus_oryzae_protease |
| 23 | `ASDE` | 0.60 | 95.4% | 0.18 | 0.00 | 0.24 | predicted | neutrase |
| 24 | `EVGQD` | 0.58 | 97.1% | 0.21 | 0.00 | 0.18 | predicted | alcalase |
| 25 | `ETDK` | 0.58 | 93.8% | 0.17 | 0.00 | 0.18 | predicted | papain |

## Recommended processes

### 1. papain → ficin → neutrase
one-pot cocktail papain + ficin + neutrase (shared pH 6.5, 65.0 °C); 8.0 h, E/S 1.0 %. Predicted to release 10/15 selected peptides (share of hydrolysate 0.49 %), pool bitterness 0.13, DH ≈ 50 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.13 with this enzyme choice.
- Verified by full simulation: safety grade C, backend taste_v2_esm2+rules.
- ⚠ Cocktail chosen over a single enzyme: the process objective is +0.12 better than the best single enzyme (a single enzyme is preferred unless a cocktail wins by more than 0.05).

### 2. bromelain → ficin → neutrase
one-pot cocktail bromelain + ficin + neutrase (shared pH 6.5, 65.0 °C); 8.0 h, E/S 1.0 %. Predicted to release 10/15 selected peptides (share of hydrolysate 0.50 %), pool bitterness 0.14, DH ≈ 47 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.14 with this enzyme choice.
- Verified by full simulation: safety grade C, backend taste_v2_esm2+rules.
- ⚠ Cocktail chosen over a single enzyme: the process objective is +0.11 better than the best single enzyme (a single enzyme is preferred unless a cocktail wins by more than 0.05).

### 3. ficin
ficin alone (pH 6.0, 67.0 °C); 8.0 h, E/S 1.0 %. Predicted to release 7/15 selected peptides (share of hydrolysate 0.44 %), pool bitterness 0.21, DH ≈ 54 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.21 with this enzyme choice.

## Off-flavour guidance

- Bitterness: the shortlist excludes bitter peptides outright; the recommended one-pot processes control bitterness through the choice of enzyme(s) (no ultrafiltration or sequential trimming step).
- Use enzymatic hydrolysis only — acid hydrolysis forms 3-MCPD and is blocked by the safety gate.
- Avoid excessive heat: burnt / acrylamide / CML risks rise steeply above ~140 °C with reducing sugars.
- Met/Cys-rich peptides are penalised for this target (sulfurous off-notes); they are preferred only for meaty / brothy targets.

## Excluded

- not distinguishable from random protein fragments: 112 (e.g. DD, DIE, DQD, DIAE)
- too bitter: 69 (e.g. EPD, EPQE, EPRE, EGE)
- reported bitter in literature: 26 (e.g. DV, LD, IE, EW)
- target taste score below minimum: 10 (e.g. DTPVVA, DNLNA, DTLTA, DNLTA)
- off-flavour risk: 5 (e.g. ECE, CE, LC, VC)
- not promoted to the deep tier (low rule-tier prior for this target): 44070

*All values are model predictions. Confirm by peptide synthesis, CaSR/T1R1-T1R3 receptor assays and a trained sensory panel before any claim.*