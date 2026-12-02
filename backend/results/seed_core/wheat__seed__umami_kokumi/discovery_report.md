# Peptide discovery — target: umami_kokumi
*predicted — screening result, not validated; confirm by synthesis, receptor assay and sensory panel*

Source: **wheat (seed)** — 65 protein(s), 15643 residues; 30076 candidate peptides, 400 deep-scored, **106 passed** all constraints. Scoring backend: `taste_v2_esm2+rules`.

Target weights: umami 0.50, kokumi 0.50


## Top peptides

| # | Peptide | Target | vs random | Bitter | Tox | Conf | Evidence | Released by |
|---|---------|--------|-----------|--------|-----|------|----------|-------------|
| 1 | `TEA` | 0.65 | 95.7% | 0.14 | 0.00 | 0.23 | literature | papain, aspergillus_oryzae_protease, bromelain, alcalase |
| 2 | `ESAV` | 0.60 | 95.3% | 0.15 | 0.00 | 0.23 | predicted | papain |
| 3 | `ASEQ` | 0.64 | 97.0% | 0.18 | 0.00 | 0.19 | predicted | neutrase |
| 4 | `EATK` | 0.57 | 93.0% | 0.14 | 0.00 | 0.20 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 5 | `DGA` | 0.69 | 96.8% | 0.18 | 0.00 | 0.27 | predicted | bromelain |
| 6 | `TAE` | 0.75 | 98.5% | 0.22 | 0.00 | 0.19 | predicted | ficin, alcalase |
| 7 | `SAE` | 0.66 | 95.8% | 0.19 | 0.00 | 0.19 | predicted | ficin, alcalase |
| 8 | `EHGA` | 0.62 | 96.6% | 0.20 | 0.00 | 0.17 | predicted | papain, aspergillus_oryzae_protease, alcalase, bromelain |
| 9 | `EASR` | 0.58 | 93.4% | 0.16 | 0.00 | 0.21 | predicted | bromelain |
| 10 | `EEAMPSA` | 0.56 | 97.3% | 0.19 | 0.00 | 0.19 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 11 | `EGEA` | 0.70 | 98.8% | 0.24 | 0.00 | 0.17 | predicted | papain, aspergillus_oryzae_protease, bromelain |
| 12 | `DVSA` | 0.56 | 92.1% | 0.16 | 0.00 | 0.27 | predicted | aspergillus_oryzae_protease, bromelain, alcalase, papain |
| 13 | `EGVDCGA` | 0.53 | 96.5% | 0.10 | 0.00 | 0.20 | predicted | papain |
| 14 | `ESAVTGK` | 0.50 | 94.7% | 0.20 | 0.00 | 0.17 | predicted | trypsin, aspergillus_oryzae_protease |
| 15 | `ETTE` | 0.57 | 93.2% | 0.18 | 0.00 | 0.17 | predicted | alcalase |
| 16 | `AEA` | 0.72 | 98.0% | 0.25 | 0.00 | 0.19 | literature | papain, neutrase, aspergillus_oryzae_protease |
| 17 | `GEASE` | 0.61 | 98.5% | 0.26 | 0.00 | 0.14 | predicted | ficin |
| 18 | `EGVVK` | 0.59 | 97.8% | 0.26 | 0.00 | 0.20 | predicted | trypsin, aspergillus_oryzae_protease, alcalase, bromelain |
| 19 | `EGGDA` | 0.67 | 99.3% | 0.28 | 0.00 | 0.14 | predicted | papain, aspergillus_oryzae_protease |
| 20 | `VAEGE` | 0.65 | 99.2% | 0.28 | 0.00 | 0.12 | predicted | neutrase |
| 21 | `DFAK` | 0.60 | 95.1% | 0.23 | 0.00 | 0.15 | predicted | trypsin, bromelain |
| 22 | `EGKEV` | 0.60 | 98.0% | 0.27 | 0.00 | 0.14 | predicted | papain |
| 23 | `ATE` | 0.63 | 94.1% | 0.22 | 0.00 | 0.14 | predicted | neutrase, ficin, alcalase |
| 24 | `SVE` | 0.60 | 92.2% | 0.20 | 0.00 | 0.22 | predicted | ficin |
| 25 | `EHQA` | 0.54 | 90.3% | 0.18 | 0.00 | 0.20 | predicted | papain, aspergillus_oryzae_protease, bromelain, alcalase |

## Recommended processes

### 1. bromelain
bromelain alone (pH 7.0, 60.0 °C); 6.0 h, E/S 2.0 %. Predicted to release 8/15 selected peptides (share of hydrolysate 0.51 %), pool bitterness 0.15, DH ≈ 56 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.15 with this enzyme choice.
- Verified by full simulation: safety grade C, backend taste_v2_esm2+rules.

### 2. trypsin → bromelain → glutaminase
one-pot cocktail trypsin + bromelain + glutaminase (shared pH 7.5, 50.0 °C); 8.0 h, E/S 2.0 %. Predicted to release 8/15 selected peptides (share of hydrolysate 0.51 %), pool bitterness 0.15, DH ≈ 50 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.15 with this enzyme choice.
- Verified by full simulation: safety grade C, backend taste_v2_esm2+rules.
- ⚠ Alternative cocktail: its objective differs by -0.01 from the best single enzyme, which is preferred unless a cocktail wins by more than 0.05.

### 3. aspergillus_oryzae_protease
aspergillus_oryzae_protease alone (pH 7.5, 50.0 °C); 6.0 h, E/S 2.0 %. Predicted to release 7/15 selected peptides (share of hydrolysate 0.42 %), pool bitterness 0.19, DH ≈ 57 %.
- Debittering: No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool bitterness is 0.19 with this enzyme choice.

## Off-flavour guidance

- Bitterness: the shortlist excludes bitter peptides outright; the recommended one-pot processes control bitterness through the choice of enzyme(s) (no ultrafiltration or sequential trimming step).
- Use enzymatic hydrolysis only — acid hydrolysis forms 3-MCPD and is blocked by the safety gate.
- Avoid excessive heat: burnt / acrylamide / CML risks rise steeply above ~140 °C with reducing sugars.
- Met/Cys-rich peptides are penalised for this target (sulfurous off-notes); they are preferred only for meaty / brothy targets.

## Excluded

- not distinguishable from random protein fragments: 173 (e.g. DISE, DD, RD, AD)
- too bitter: 69 (e.g. EGE, VE, QE, EL)
- reported bitter in literature: 23 (e.g. DR, DV, LD, DF)
- target taste score below minimum: 22 (e.g. NED, DINNE, DQQLA, DNTTG)
- off-flavour risk: 7 (e.g. CE, CD, MD, MEE)
- not promoted to the deep tier (low rule-tier prior for this target): 29676

*All values are model predictions. Confirm by peptide synthesis, CaSR/T1R1-T1R3 receptor assays and a trained sensory panel before any claim.*