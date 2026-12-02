#!/usr/bin/env python
"""Write MANIFEST.md and manifest.json: every figure and table, what it was built from, and the hash of each source, so that a stale figure can be detected.

    python paper_peptides/make_manifest.py
"""
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from peptide_common import CSV_SOURCES, PAPER, ROOT, SOURCES, source_paths

S = lambda *n: source_paths(n)
CODE = ["backend/modules/safety/learned_safety.py", "backend/data/background/background_windows.npz"]
CAPTIONS = {'fig1_pipeline': 'Figure 1. SAVOUR, an AI pipeline from food protein to ranked taste peptides, with the tests behind each stage. Architecture of the pipeline: (1) food protein sequences; (2) virtual enzymatic hydrolysis with a release model (protease cleavage rules and structure-based accessibility from AlphaFold models), checked against one published digest; (3) taste scoring, in which ESM-2 embeddings, 15 physicochemical features and a chemistry model from SMILES feed one logistic regression per taste (umami, kokumi, bitter), reported as a percentile against random food-protein fragments, beside a rule-based layer (meaty and brothy axes, enzyme and process ranking) that is not a trained model; (4) filters for toxicity, allergen, bitterness, solubility and applicability domain; (5) a ranked shortlist with an enzyme or process hint. Blue marks trained AI models, orange rule-based components, green the tests in this paper and grey data or supporting evidence. The four green boxes list the tests and the stages each one tests. Receptor modelling (pocket-fit screen, docking, Boltz-2 co-folding) and one published digest check are supplementary evidence. All results are computational; no wet-lab, receptor-assay or sensory data are included.', 'fig2_internal_benchmark': "Figure 2. On a similarity-grouped split the SAVOUR model is not distinguishable from the best simple baseline, and removing the random-fragment negatives lowers its AUC. AUC against random protein fragments for the SAVOUR model, retrained baselines and two ablations, for kokumi (a), umami (b), bitter (c) and sweet (d). Black diamond, SAVOUR model; blue circles, baselines; red open squares, ablations; bars, 95 % bootstrap intervals. The shaded band and dotted line mark the SAVOUR model's own interval and value, so a method inside the band is not distinguishable from it. n+ is the number of test positives.", 'fig3_official_splits': "Figure 3. On the official benchmark files the SAVOUR fused model scores above the published figures, with overlapping intervals. MCC of the SAVOUR sequence model (black diamond) and of retrained baselines (blue), with 95 % intervals, on the official independent test sets for umami (a) and bitter (b). The green diamond is the fused recipe (no interval computed); the dashed red line is the published predictor's MCC. Train and test class counts are above each panel.", 'figS3_digest_and_odorants': "Figure S3. The release model reproduces a real digest only when structure is ignored, and structure predicts meat-like odour for small molecules. (a) AUC of the peptide-release model (blue) and of two trivial rules (grey) for separating observed tryptic peptides of beta-lactoglobulin from the candidate peptides; the lines start at zero and the dashed line is chance. (b) AUC for meat-like odour of a fingerprint random forest (blue) and a 'contains sulfur' rule (grey) on internal cross-validation and on two external subsets of odorant molecules (not peptides); bars are 95 % intervals and the axis does not start at zero.", 'figS1_esm_ablation': 'Figure S1. ESM ablations on the similarity-grouped split. a-d, test AUC against random protein fragments for ESM-2 at four model sizes (rows) and five layers (columns, from early to last), mean pooling plus the 15 literature features and logistic regression; the red frame marks the reference (650M at the layer chosen on validation for the SAVOUR model). e-h, difference in AUC to the reference for other pooling schemes, no literature features and four other classifier heads (circles: pooling and features; squares: heads); bars are 95 % paired bootstrap intervals; filled red or green marks an interval that excludes zero (worse or better than the reference), open blue marks one that includes zero. Nothing was chosen on the test split.', 'fig4_leakage': 'Figure 4. Near-duplicate leakage in the official test sets inflates AUC. (a) Share of the test peptides that share a 5-mer with a training peptide, with 95 % Wilson intervals. (b, c) AUC of three models for umami (b) and bitter (c) on peptides that share no 5-mer with the training set (green triangle, as a grouped split would leave), on all test peptides (blue circle) and on those that share a 5-mer (ochre square); the grey bar joins the points of one model. Subset sizes are in the panel titles. The axes do not start at zero. The umami subset that shares a 5-mer is not shown (fewer than 10 peptides or one class only).', 'fig5_calibration_applicability': 'Figure 5. Scores should be read as rankings: calibration is imperfect, prediction-set coverage is near the nominal level, and shortlisted peptides score high for kokumi and umami and low for bitter. (a, b) Reliability curves (mean predicted score against the fraction positive) against random fragments (a) and against benchmark negatives (b), with the expected calibration error (ECE); the dashed line is perfect calibration and the grey area below it is over-confidence. (c) Split-conformal coverage of the prediction sets for test positives (blue circles) and test negatives (ochre squares); the dashed line is the nominal 0.90. The scores are rankings, not probabilities. Panel c does not start at zero. (d) Distribution of the taste scores of the shortlisted peptides (violin, box showing median and quartiles, and individual peptides); the scores are rankings.', 'fig6_novelty': 'Figure 6. About half of the shortlisted peptides are novel within chance; the rest are exact matches, variants or scrambles of known peptides. (a) Number and share of the shortlisted peptides in each class from a comparison with a curated table of known taste peptides. (b, c) Share of shortlisted peptides that are sub- or superstrings (b) or scrambles (c) of a known peptide, by peptide length (solid blue), against the rate expected for random protein fragments (dashed grey); blue shading marks lengths where the observed share exceeds chance, grey where it is below. (d) Similarity of each shortlisted peptide to its nearest known taste peptide, by peptide length (violin where there are at least five peptides, box showing median and quartiles, individual peptides); grey squares are the median similarity of random protein fragments of the same length.', 'figS2_receptor_evidence': 'Figure S2. Receptor modelling places some known ligands correctly, but docking affinity showed no discrimination of taste-active peptides or of CaSR potency. (a) AUC of each scoring component for separating actives from inactives on four receptor sets (GNINA affinity, structural score, pharmacophore, final score and a peptide-length control); points are AUC, bars 95 % intervals, dashed line is chance, and the axis does not start at zero. (b) Redocking of each reference ligand into its own pocket: RMSD of the top-ranked pose (ochre squares) and the closest pose (blue circles) to the crystal pose; the green zone is within 2 Å (success). (c) Error of the predicted pocket centre from the real ligand centroid, by receptor family; the green zone is within 4 Å and each point is one structure. (d) GNINA binding energy of the actives (blue) and the inactives (grey) in each of the four sets (violin, box showing median and quartiles, individual peptides); more negative is a better score, and the groups overlap. (e) GNINA binding energy of 32 gamma-glutamyl peptides against their published human CaSR potency class (potent, 10 uM or less; intermediate, 30 to 100 uM; weak, 300 uM or more), with the Spearman correlation and its 95 % interval; Table S17.', 'fig7_seed_application': 'Figure 7. Applied to soy, pea, wheat and rice protein sets, SAVOUR returns a short list of peptides with high predicted umami and kokumi and low predicted bitterness, and ranks enzyme sets for releasing them. Each protein set (29, 27, 65 and 38 reviewed storage and seed-core proteins) was digested in silico and scored for an umami and kokumi target. (a) Number of peptides passing the filters, with and without storage-protein weighting (the weights are assumptions). (b) Predicted umami, kokumi and bitterness scores of every peptide that passed, side by side within each protein set, as violin, box and individual points. (c) Predicted umami against predicted bitterness of each passing peptide; the wanted corner is high umami and low bitterness. (d) The ten best-ranked soy and pea peptides with their three predicted scores. (e) The enzyme set ranked first by the process search for each protein set (no storage-protein weighting) and the number of passing peptides it releases; these are model outputs, and no yield was measured. Scores are rankings, not measured tastes.'}

ITEMS = [  # (kind, file stem, title, sources)
    ("figure", "fig1_pipeline", "Figure 1. SAVOUR, an AI pipeline from food protein to ranked taste peptides, with the tests behind each stage.", []),
    ("figure", "fig2_internal_benchmark", "Figure 2. On a similarity-grouped split the SAVOUR model is not distinguishable from the best simple baseline, and removing the random-fragment negatives lowers its AUC.", S("bench")),
    ("figure", "fig3_official_splits", "Figure 3. On the official benchmark files the SAVOUR fused model scores above the published figures, with overlapping intervals.", S("official", "fusion")),
    ("figure", "fig4_leakage", "Figure 4. Near-duplicate leakage in the official test sets inflates AUC.", S("leak")),
    ("figure", "fig5_calibration_applicability", "Figure 5. Scores should be read as rankings: calibration is imperfect, prediction-set coverage is near the nominal level, and shortlisted peptides score high for kokumi and umami and low for bitter.", S("bench", "app", "ad_pp")),
    ("figure", "fig6_novelty", "Figure 6. About half of the shortlisted peptides are novel within chance; the rest are exact matches, variants or scrambles of known peptides.", S("nov", "nov_pp")),
    ("figure", "fig7_seed_application", "Figure 7. Applied to soy, pea, wheat and rice protein sets, SAVOUR returns a short list of low-bitterness, high-umami and high-kokumi peptides and ranks enzyme sets for releasing them.", S("seed", "picks", "sd_soy", "sd_pea", "sd_wheat", "sd_rice")),
    ("figure", "figS2_receptor_evidence", "Figure S2. Receptor modelling places some known ligands correctly, but docking affinity showed no discrimination of taste-active peptides or of CaSR potency.", S("dock", "redock", "pocket", "dock_pp", "casr", "casr_pp")),
    ("figure", "figS3_digest_and_odorants", "Figure S3. The release model reproduces a real digest only when structure is ignored, and structure predicts meat-like odour for small molecules.", S("blg", "aroma")),
    ("table", "table1_data_and_split", "Table 1. Held-out test split", S("bench")),
    ("table", "table2_internal_benchmark", "Table 2. Internal benchmark: AUC against random fragments", S("bench")),
    ("table", "table3_official_splits", "Table 3. Official benchmark splits", S("official", "fusion")),
    ("table", "table4_leakage", "Table 4. Near-duplicate leakage", S("leak")),
    ("table", "table5_chemistry_representation", "Table 5. Chemical representation", S("smiles")),
    ("table", "table6_toxicity", "Table 6. Toxicity against the ToxinPred 3.0 method", S("tox")),
    ("table", "tableS18_docking_enrichment", "Table S18. Docking enrichment", S("dock")),
    ("table", "tableS19_structure_validation", "Table S19. Structure and release checks", S("redock", "pocket", "blg")),
    ("table", "tableS20_odorant_validation", "Table S20. Odorant validation", S("aroma")),
    ("table", "table7_applicability", "Table 7. Applicability domain and conformal coverage", S("app")),
    ("table", "table8_novelty", "Table 8. Novelty against chance", S("nov")),
    ("table", "table9_seed_core", "Table 9. Whole-seed simulation", S("seed")),
    ("table", "tableS21_picks", "Table S21. High-ranked and low-ranked example peptides", S("picks")),
    ("table", "tableS1_internal_benchmark_full", "Table S1. Internal benchmark in full", S("bench")),
    ("table", "tableS2_fusion_official", "Table S2. Sequence and chemistry fusion on the official files", S("fusion")),
    ("table", "tableS3_language_model_ensemble", "Table S3. Language-model ensemble, internal split", S("v3")),
    ("table", "tableS3b_language_model_ensemble_official", "Table S3b. Language-model ensemble, official files", S("v3")),
    ("table", "tableS4_key_odorants", "Table S4. Key odorants", S("aroma")),
    ("table", "tableS5_kokumipd", "Table S5. KokumiPD graph network on our kokumi split", S("gnn")),
    ("table", "tableS6_esm_ablation", "Table S6. ESM ablations: size, layer, pooling, head, features", S("esmabl")),
    ("table", "tableS7_neural_baselines", "Table S7. Neural networks trained from scratch", S("neural")),
    ("table", "tableS8_published_predictors", "Table S8. Newer published predictors on the official files", S("pubpred")),
    ("table", "tableS9_matched_threshold", "Table S9. BTP640: matched threshold and tuned models", S("matched")),
    ("table", "tableS10_btp720_replication", "Table S10. Replication on BTP720", S("b720")),
    ("table", "tableS11_bitter_grouped_cv", "Table S11. Bitter grouped cross-validation", S("bcv")),
    ("table", "tableS12_similarity_to_training", "Table S12. AUC against similarity to training", S("sim")),
    ("table", "tableS13_bitter_cv_vs_xbittert5", "Table S13. Bitter grouped CV: ours and xBitterT5 retrained", S("bcvx")),
    ("table", "tableS14_docking_scoring_functions", "Table S14. Docking enrichment under four scoring functions", S("dsens")),
    ("table", "tableS15_docking_human_sweet_structure", "Table S15. Docking into the experimental human sweet receptor structure", S("hsweet")),
    ("table", "tableS16_boltz_cofolding", "Table S16. Boltz-2 co-folding enrichment", S("boltz")),
    ("table", "tableS17_casr_published_activity", "Table S17. Docking against published human CaSR activity", S("casr") + ["backend/results/validation/casr_published/docking.json"]),
    ("figure", "figS1_esm_ablation", "Figure S1. ESM ablations", S("esmabl")),
    ("manuscript", "manuscript", "Manuscript text (numbers resolved from the result files)", [f"backend/results/{f}" for f in sorted(set(SOURCES.values()) | set(CSV_SOURCES.values()))] + CODE),
    ("manuscript", "supplement", "Supplementary methods and results (numbers resolved from the result files)", [f"backend/results/{f}" for f in sorted(set(SOURCES.values()) | set(CSV_SOURCES.values()))] + CODE),
]


def sha(rel):
    p = ROOT / rel
    return hashlib.sha256(p.read_bytes()).hexdigest()[:12] if p.exists() else "MISSING"


def files_of(kind, stem):
    if kind == "figure":
        return [f"paper_peptides/figures/{stem}.png", f"paper_peptides/figures/{stem}.pdf"]
    if kind == "table":
        return [f"paper_peptides/tables/{stem}.csv", f"paper_peptides/tables/{stem}.md"]
    return ["paper_peptides/supplement.md"] if stem == "supplement" else ["paper_peptides/manuscript.md"]


def main():
    rows, js = [], []
    for kind, stem, title, srcs in ITEMS:
        fs = files_of(kind, stem)
        ok = all((ROOT / f).exists() for f in fs)
        rows.append(f"| {title} | {', '.join(Path(f).name for f in fs)} | {'in place' if ok else 'MISSING'} | {'; '.join(Path(s).name + ' ' + sha(s) for s in srcs) if len(srcs) <= 6 else str(len(srcs)) + ' result files'} |")
        js.append({"kind": kind, "stem": stem, "title": title, "caption": CAPTIONS.get(stem, title), "files": fs, "in_place": ok, "sources": {s: sha(s) for s in srcs}})
    md = ["# Figures, tables and manuscript: what is in place and what each was built from", "",
          "Built by `python paper_peptides/build_all.py`. The hash is the first 12 characters of the SHA-256 of the source file when the item was built; `tests/test_paper_peptides_build.py` fails if a source has changed since.", "",
          "| item | files | status | built from (file and hash) |", "|---|---|---|---|"] + rows
    (PAPER / "MANIFEST.md").write_text("\n".join(md) + "\n")
    (PAPER / "manifest.json").write_text(json.dumps(js, indent=1))
    print(sum(1 for j in js if j["in_place"]), "of", len(js), "items in place")


if __name__ == "__main__":
    main()
