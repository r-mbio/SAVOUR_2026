#!/usr/bin/env python
"""Write the peptide paper's tables (CSV and Markdown) from backend/results. Every cell is computed from a result file.

    python paper_peptides/make_tables.py
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from peptide_common import TAB, load, rows

TASKS = ["kokumi", "umami", "bitter", "sweet"]
METHODS = [("taste_v2", "SAVOUR model"), ("esm_lit_lr", "ESM-2 + features (retrained)"), ("esm_lr", "ESM-2 embedding only"), ("physchem_lr", "15 physicochemical features"),
           ("single_feature", "best single physicochemical feature"), ("scm", "dipeptide propensity (SCM-style)"), ("aac_dpc_rf", "AAC+DPC random forest"), ("aac_dpc_svm", "AAC+DPC SVM"),
           ("abl_no_background", "ablation: no random-fragment negatives"), ("abl_no_verified_negatives_weight", "ablation: benchmark negatives down-weighted")]
f2 = lambda x: f"{x:.2f}"
f3 = lambda x: f"{x:.3f}"
ci = lambda v, lo, hi, f=f2: f"{f(v)} [{f(lo)}–{f(hi)}]"


DISPLAY = {"taste_v2": "SAVOUR model", "recipe": "SAVOUR sequence model", "esm_l8": "ESM-2 layer 8 (LR)", "comp_rf": "composition random forest", "finetune": "fine-tuned ESM-2",
           "ensemble": "mean rank: SAVOUR sequence model, composition RF, fine-tuned ESM-2", "ensemble_light": "mean rank: SAVOUR sequence model, composition RF",
           "esm_lit_lr": "ESM-2 + 15 features (LR)", "morgan_lr": "Morgan fingerprint (LR)", "desc_lr": "RDKit descriptors (LR)", "maccs_lr": "MACCS keys (LR)", "chem_lr": "chemistry features combined (LR)",
           "esm_lit_chem_lr": "ESM-2 + 15 features + chemistry (LR)", "chemberta_lr": "ChemBERTa embedding (LR)", "morgan_rf": "Morgan fingerprint (RF)", "chem_rf": "chemistry features combined (RF)",
           "fusion_seq+chem_rf": "SAVOUR sequence model + chemistry RF (fusion)", "fusion_seq+chemberta_lr": "SAVOUR sequence model + ChemBERTa (fusion)", "fusion_seq+morgan_rf": "SAVOUR sequence model + Morgan RF (fusion)",
           "fused (production recipe)": "SAVOUR fused model", "our production model": "SAVOUR toxicity model", "our_production_model": "SAVOUR toxicity model",
           "ESM-Umami recipe (ESM-2 8M + stacking)": "ESM-Umami (ESM-2 8M + stacking; re-implementation)",
           "Our recipe (ESM-2 + 15 features, LR; layer 16/22/33)": "SAVOUR sequence model (ESM-2 + 15 features, LR; layer 16/22/33)"}
TEXT = [("mean rank of recipe, comp_rf and finetune", "mean rank of the SAVOUR sequence model, composition RF and fine-tuned ESM-2"), ("our production model", "the SAVOUR toxicity model")]


def write(stem, title, header, body, note=""):
    body = [[DISPLAY.get(c, c) if isinstance(c, str) else c for c in r] for r in body]
    for a, b in TEXT:
        note = note.replace(a, b)
    TAB.mkdir(parents=True, exist_ok=True)
    with open(TAB / f"{stem}.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(header); w.writerows(body)
    md = [f"**{title}**", "", "| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"] + ["| " + " | ".join(str(c) for c in r) + " |" for r in body]
    if note:
        md += ["", note]
    (TAB / f"{stem}.md").write_text("\n".join(md) + "\n")


def t1():
    b = load("bench"); s = b["split"]
    body = [[t, b["tasks"][t]["n_test_pos"], b["tasks"][t]["n_test_bg"], b["tasks"][t]["n_test_exneg"], b["tasks"][t]["layer"]] for t in TASKS]
    write("table1_data_and_split", "Table 1. Held-out test split of the internal benchmark", ["Task", "Test positives", "Random-fragment negatives", "Benchmark negatives", "ESM-2 layer used"], body,
          f"Similarity-grouped split of {s['train'] + s['val'] + s['test']} rows: {s['train']} train, {s['val']} validation, {s['test']} test. Benchmark negatives are peptides reported as not having the taste (only umami and bitter have them).")


def t2():
    b = load("bench")
    head = ["Method"] + [f"{t} AUC [95 % CI]" for t in TASKS]
    body = []
    for k, lab in METHODS:
        body.append([lab] + [ci(b["tasks"][t]["metrics"][k]["auc_bg"], *b["tasks"][t]["ci"][k]["auc_bg"]) for t in TASKS])
    write("table2_internal_benchmark", "Table 2. Internal benchmark: AUC against random protein fragments", head, body,
          "Baselines are re-implementations of published method families retrained on the identical split, not the published web servers. The SCM-style baseline is without the genetic-algorithm tuning of the original. 95 % bootstrap intervals over test rows (1000 resamples).")
    long = []
    for t in TASKS:
        for k, lab in METHODS:
            m, c = b["tasks"][t]["metrics"][k], b["tasks"][t]["ci"][k]
            d = b["tasks"][t]["diff_vs_taste_v2"].get(k)
            long.append([t, lab, ci(m["auc_bg"], *c["auc_bg"]), ci(m["ap_bg"], *c["ap_bg"]), ci(m["auc_exneg"], *c["auc_exneg"]) if m.get("auc_exneg") is not None and "auc_exneg" in c else "n/a",
                         ci(d["auc_bg"]["mean"], *d["auc_bg"]["ci"], f3) if d else "—"])
    write("tableS1_internal_benchmark_full", "Table S1. Internal benchmark in full", ["Task", "Method", "AUC vs random fragments", "AP vs random fragments", "AUC vs benchmark negatives", "Δ AUC (SAVOUR model − method) [95 % CI]"], long)


def t3():
    o = load("official")
    fu = load("fusion")
    body = []
    for t in ("umami", "bitter"):
        ms = o["tasks"][t]["methods"]
        for k, m in ms.items():
            k = k.replace("taste_v2 recipe (ESM-2 + features, LR)", "SAVOUR sequence model (ESM-2 + features, LR)")
            body.append([t, k, ci(m["acc"], *m["ci"]["acc"], f3), ci(m["mcc"], *m["ci"]["mcc"], f3), ci(m["auc"], *m["ci"]["auc"], f3), f2(m["sn"]), f2(m["sp"])])
        for k, m in fu["tasks"][t]["models"].items():
            if k.startswith("chemistry") or k.startswith("fused"):
                body.append([t, f"SAVOUR {k.replace('fused (production recipe)', 'fused model').replace('chemistry only', 'chemistry model').replace('sequence only', 'sequence model')} (no interval computed)", f3(m["acc"]), f3(m["mcc"]), f3(m["auc"]), f2(m["sn"]), f2(m["sp"])])
        for name, v, note in o["published"][t]:
            body.append([t, f"published: {name}", f3(v["acc"]) if v.get("acc") is not None else "n/r", f3(v["mcc"]) if v.get("mcc") is not None else "n/r", "n/r", "n/r", "n/r"])
    write("table3_official_splits", "Table 3. Official benchmark splits of published predictors", ["Task", "Method", "ACC [95 % CI]", "MCC [95 % CI]", "AUC [95 % CI]", "Sensitivity", "Specificity"], body,
          "Models were trained on the official training file only and evaluated once on the official independent test file; thresholds were chosen on out-of-fold training scores. The SAVOUR fused model (sequence + chemistry) and the chemistry-only model come from a separate run on the same files without bootstrap intervals. Published numbers are quoted from the abstracts of the papers and were produced by the authors' own pipelines (n/r: not reported there). "
          f"Umami: {o['tasks']['umami']['n_train'][0]} + / {o['tasks']['umami']['n_train'][1]} − training, {o['tasks']['umami']['n_test'][0]} + / {o['tasks']['umami']['n_test'][1]} − test. Bitter: {o['tasks']['bitter']['n_train'][0]} + / {o['tasks']['bitter']['n_train'][1]} − training, {o['tasks']['bitter']['n_test'][0]} + / {o['tasks']['bitter']['n_test'][1]} − test.")


def t4():
    lk = load("leak"); body = []
    for t in ("umami", "bitter"):
        for m, subs in lk[t]["methods"].items():
            for s, v in subs.items():
                body.append([t, m, s, v["n"], f3(v["acc"]), f3(v["mcc"]), f3(v["auc"])])
    write("table4_leakage", "Table 4. Near-duplicate leakage in the official test sets", ["Task", "Model", "Test subset", "n", "ACC", "MCC", "AUC"], body,
          "A test peptide counts as leaking if it shares a 5-mer with any training peptide. 'No shared 5-mer' approximates a similarity-grouped split.")


def t5():
    sm, fu, v3 = load("smiles"), load("fusion"), load("v3")
    body = []
    for t in TASKS:
        if t not in sm["main"]:
            continue
        pt, c, d = sm["main"][t]["point"], sm["main"][t]["ci"], sm["main"][t]["diff_vs_reference"]
        for k in pt:
            dd = d.get(k)
            body.append([t, k, ci(pt[k]["auc_bg"], *c[k]["auc_bg"]), ci(dd["auc_bg"]["mean"], *dd["auc_bg"]["ci"], f3) if dd else "—"])
    write("table5_chemistry_representation", "Table 5. Does a chemical (SMILES) representation add accuracy? Internal split, AUC vs random fragments", ["Task", "Model", "AUC [95 % CI]", "Δ AUC (SAVOUR model − model) [95 % CI]"], body,
          "A peptide's SMILES is a deterministic function of its sequence, so any gain can only come from a different inductive bias. Same similarity-grouped split as the SAVOUR model.")
    fb = []
    for t, v in fu["tasks"].items():
        for k, m in v["models"].items():
            fb.append([t, k, f3(m["auc"]), f3(m["acc"]), f3(m["mcc"]), f2(m["sn"]), f2(m["sp"])])
    write("tableS2_fusion_official", "Table S2. Sequence and chemistry fusion on the official splits", ["Task", "Model", "AUC", "ACC", "MCC", "Sensitivity", "Specificity"], fb)
    g = []
    for t, v in v3["grouped"].items():
        for k, m in v["metrics"].items():
            g.append([t, k, f3(m["auc_bg"]), f3(m["ap_bg"])])
    write("tableS3_language_model_ensemble", "Table S3. Protein language-model ensemble on the internal split (separate experiment, not the SAVOUR model)", ["Task", "Model", "AUC vs random fragments", "AP"], g)
    go = []
    for t, v in v3["official"].items():
        for k, m in v.items():
            go.append([t, k, ci(m["acc"], *m["ci"]["acc"], f3), ci(m["mcc"], *m["ci"]["mcc"], f3), f3(m["auc"]), f2(m["sn"]), f2(m["sp"])])
    write("tableS3b_language_model_ensemble_official", "Table S3b. The same ensemble experiment on the official files", ["Task", "Model", "ACC [95 % CI]", "MCC [95 % CI]", "AUC", "Sensitivity", "Specificity"], go,
          "Separate experiment (protein language models ESM-2, ESM-1v, ProtT5, their concatenation, a random forest, an SVM, the dipeptide scorer and a stack); thresholds from out-of-fold training scores; test read once.")


def t6():
    tx = load("tox"); body = []
    for part, lab in (("full_test", "full independent test set"), ("neardup_filtered_test", "near-duplicates removed")):
        for model, d in tx[part].items():
            for slc, m in d.items():
                body.append([lab, model.replace("_", " "), slc, m["n"], f3(m["auc"]), f3(m["ap"]), f3(m["mcc"]), f3(m["f1"])])
    pub = tx["published_toxinpred3_independent"]
    write("table6_toxicity", "Table 6. Toxicity model against the published ToxinPred 3.0 method, on its data", ["Test set", "Model", "Length slice", "n", "AUC", "AP", "MCC", "F1"], body,
          f"Published (independent set): extra-trees AAC+DPC AUC {pub['ET AAC+DPC']['auc']}, ACC {pub['ET AAC+DPC']['acc']}, MCC {pub['ET AAC+DPC']['mcc']}; hybrid with motifs AUC {pub['hybrid ML+motif']['auc']}, MCC {pub['hybrid ML+motif']['mcc']}. "
          "The re-implementation is the published method rebuilt from the plain data files (no third-party code or model was run).")


def t7():
    d = load("dock"); body = []
    for k, v in d.items():
        r = [k.replace("|", " / "), f"{v['n_pos']}/{v['n_neg']}"]
        for c in ("GNINA affinity", "structural (decoy-calibrated)", "pharmacophore", "final (pharmacophore + structural)", "length (control)"):
            x = v["components"][c]; r.append(ci(x["auc"], *x["ci"]))
        body.append(r)
    write("tableS18_docking_enrichment", "Table S18. Docking enrichment: does each component separate known actives from inactives?", ["Pocket / taste / inactives", "n (+/−)", "GNINA affinity", "Structural (decoy-calibrated)", "Pharmacophore", "Final (pharmacophore + structural)", "Length (control)"], body,
          "AUC of each component with 95 % bootstrap intervals; 0.5 means no discrimination. The length column is a control: peptide length alone.")


def t8():
    rd, pt, bl = load("redock"), load("pocket"), load("blg"); s = rd["summary"]
    body = [["Redocking of each reference ligand into its own pocket", f"top-ranked pose within 2 Å for {s['top1_within_2A']} of {s['n_docked_with_reference']}; closest pose within 2 Å for {s['best_within_2A']}; median top-1 RMSD {s['median_rmsd_top1']:.1f} Å"]]
    for fam, v in pt["by_family"].items():
        body.append([f"Pocket transfer, leave-one-out: {fam}", f"{v['n_pairs']} template-target pairs; median error {v['median_distance_A']:.1f} Å; {100 * v['share_within_4A']:.0f} % within 4 Å"])
    gf = pt["geometric_finder"]["targets"]; n = len(gf)
    body.append(["Geometric pocket finder (no template)", f"top-1 within 8 Å of the true site for {sum(1 for x in gf if x['top1_distance_A'] <= 8)} of {n} structures; one of the top 3 for {sum(1 for x in gf if x['best_of_top3_A'] <= 8)} of {n}"])
    for k, v in bl["models"].items():
        body.append([f"Digest of bovine β-lactoglobulin: {k}", f"AUC {v['auc']:.3f}"])
    write("tableS19_structure_validation", "Table S19. Structure and release checks against known answers", ["Check", "Result"], body,
          f"Digest check: {bl['n_observed_unique']} peptides identified by LC-MS/MS in a 60 min trypsin hydrolysate (degree of hydrolysis {100 * bl['dh']:.1f} %) against {bl['n_candidates']} candidate substrings; AUC is the chance that an observed peptide outranks an unobserved one of the same length (0.5 = no skill). "
          "Presence only, no intensities; one protein, one enzyme, one degree of hydrolysis.")


def t9():
    al = load("aroma"); body = []
    ing, ex = al["internal_cluster_grouped_cv"], al["external_goodscents"]
    for lab, rf, sb in (("Internal, similarity-clustered 5-fold CV", ing["random_forest"], ing["contains_sulfur_baseline"]), ("External (Good Scents compounds not in training)", ex["all_not_in_training"]["random_forest"], ex["all_not_in_training"]["contains_sulfur_baseline"]),
                        ("External, dissimilar (Tanimoto < 0.5)", ex["dissimilar_max_tanimoto_below_0.5"]["random_forest"], ex["dissimilar_max_tanimoto_below_0.5"]["contains_sulfur_baseline"])):
        for name, r in (("fingerprint random forest", rf), ("'contains sulfur' rule", sb)):
            body.append([lab, name, f"{r['n']:,}", f"{r['positives']} ({100 * r['prevalence']:.1f} %)", ci(r["auc"], *r["auc_ci95"], f3), ci(r["average_precision"], *r["average_precision_ci95"], f3)])
    write("tableS20_odorant_validation", "Table S20. Can molecular structure predict a meat-like odour? Public odour data, small volatile molecules", ["Test", "Model", "Compounds", "Meat-like", "AUC [95 % CI]", "Average precision [95 % CI]"], body,
          f"Label meat_like: Leffingwell = {al['label_definition']['leffingwell']}; Good Scents = a descriptor pattern. Research use only: Leffingwell and Arctander are CC-BY-NC and Good Scents is a scraped dump; no data or model is stored in the repository. These are odorants, not peptides.")
    kk = [[k["compound"], f3(k["score"]), f2(k["percentile_among_leffingwell_oof"]), k["leffingwell_label_meat_like"]] for k in al["sanity_key_odorants"]]
    write("tableS4_key_odorants", "Table S4. Key odorants scored by the model that did not see them", ["Compound", "Score", "Percentile among out-of-fold scores", "Leffingwell label (meat-like)"], kk)


def t10():
    n, a, d = load("nov"), load("app"), load("derived")
    body = [[k, v, f"{100 * v / n['n_peptides']:.1f} %"] for k, v in n["classes"].items()]
    write("table8_novelty", "Table 8. Novelty of the shortlisted peptides against the curated taste-peptide table, judged against chance", ["Class", "Peptides", "Share"], body,
          f"{n['n_peptides']} peptides shortlisted across the stored runs (top N per run); median similarity to the nearest known peptide {n['median_nearest_similarity']:.2f}. 'Novel' means the similarity is within what random protein fragments of the same length show. "
          "The table covers curated taste peptides only; it is not a search of the whole literature.")
    ap = [[t, v["layer"], f3(v["ad_threshold_cosine_dist"]), f"{100 * v['share_test_out_of_domain']:.1f} %", f"{100 * v['share_candidates_out_of_domain']:.1f} %", f2(v["coverage_test_positives"]), f2(v["coverage_test_negatives"]), f"{100 * v['share_candidates_confident_positive']:.1f} %"] for t, v in a["tasks"].items()]
    write("table7_applicability", "Table 7. Applicability domain and split-conformal coverage", ["Task", "ESM-2 layer", "Distance threshold (cosine)", "Test rows out of domain", "Shortlisted out of domain", f"Coverage of test positives (nominal {a['tasks']['umami']['nominal_coverage']})", "Coverage of test negatives", "Shortlisted: confident positive"], ap,
          f"Out of domain: cosine distance to the 5 nearest training rows above the 95th percentile of the same distance over validation rows. {100 * a['share_candidates_out_of_domain_any_task']:.1f} % of the {a['n_candidates']} shortlisted peptides are out of domain for at least one task.")


def t11():
    sd, pk = rows("seed"), rows("picks")
    body = [[r["seed"], r["mode"], r["proteins"], r["passing"], r["top_peptide"], r["best_process"], r["process_released"], r["verified_grade"]] for r in sd]
    write("table9_seed_core", "Table 9. Whole-seed simulation on seed-core protein sets (umami + kokumi target)", ["Seed", "Mode", "Proteins", "Peptides passing filters", "Top peptide", "Best enzyme set", "Peptides released", "Process verification grade"], body,
          "Flat: every protein counts equally. Seed: storage-protein groups carry assumed literature-style mass shares (assumptions, not measurements). Only the process simulation uses the weights; which peptides are scored and pass does not depend on them.")
    p = [[r["source"], r["role"], r["sequence"], r["parent_protein"], r["predicted_umami"], r["predicted_kokumi"], r["predicted_bitter"], r["percentile_vs_random_fragments"], r["model_confidence"], r["nearest_reported_peptide"], r["solubility_screen"]] for r in pk]
    write("tableS21_picks", "Table S21. One high-ranked and one low-ranked peptide per protein source (predictions only)", ["Source", "Role", "Sequence", "Parent protein", "Umami", "Kokumi", "Bitter", "Percentile vs random fragments", "Model confidence", "Nearest reported peptide", "Solubility screen"], p,
          "Selection rule: high = highest calibrated percentile among reported new predictions; low = nearest the 5th percentile of the rule-meeting 5-mers. Predictions only; nothing here has been made or tested.")
    g = load("derived")["gnn"]
    write("tableS5_kokumipd", "Table S5. Internal comparison with the KokumiPD graph network on our kokumi test split", ["Model", "AUC", "AP"], [["SAVOUR model (kokumi)", f3(g["ours_auc"]), f3(g["ours_ap"])], ["KokumiPD GNN", f3(g["gnn_auc"]), f3(g["gnn_ap"])]],
          f"{g['n_pos']} held-out kokumi positives against random protein fragments ({g['n']} rows). A different task from the one the network was trained for (kokumi against other-taste molecules), and its training set may contain some of our test positives; read it as a sanity check, not a head-to-head benchmark.")


def t12():
    e = load("esmabl")["tasks"]
    labs = []
    for c in e["kokumi"]["configs"]:
        lab = c["label"].replace("production layer", "layer chosen on validation") if c["group"] == "reference" else c["label"]
        labs.append((c["group"], lab, c["label"]))
    body = []
    for gi, (grp, lab, key) in enumerate(labs):
        row = [grp, lab]
        for t in TASKS:
            cf = e[t]["configs"][gi]
            assert cf["label"] == key, (t, cf["label"], key)
            row.append(ci(cf["test"]["auc_bg"], *cf["test"]["auc_bg_ci"], f3))
        body.append(row)
    write("tableS6_esm_ablation", "Table S6. ESM ablations: model size, layer, pooling, classifier head and features", ["Group", "Configuration"] + [f"{t} AUC [95 % CI]" for t in TASKS], body,
          "AUC against random protein fragments on the held-out similarity-grouped test split, same rows and negatives as Table S1. Every configuration is reported; the regularisation of each head was chosen on validation average precision and nothing was chosen on the test split. "
          "The reference is ESM-2 650M at the layer chosen on validation for the SAVOUR model (kokumi 33, umami 16, bitter 22, sweet 22), mean pooling, plus the 15 literature features, logistic regression. Layers are 5 per model size, not all layers. ESM-2 150M was not run. "
          "Paired differences against the reference are in the result file.")


def t13():
    n = load("neural")["tasks"]
    e = load("esmabl")["tasks"]
    body = []
    for t in TASKS:
        if t not in n:
            continue
        s = n[t]["selected"]
        ref = next(c for c in e[t]["configs"] if c["group"] == "reference")["test"]["auc_bg"]
        body.append([t, ci(s["cnn"]["test"]["auc_bg"], *s["cnn"]["auc_ci"], f3), ci(s["transformer"]["test"]["auc_bg"], *s["transformer"]["auc_ci"], f3), f3(ref),
                     f'{s["cnn"]["width"]} / {s["cnn"]["lr"]}', f'{s["transformer"]["width"]} / {s["transformer"]["lr"]}', str(n[t]["n_test_pos"])])
    write("tableS7_neural_baselines", "Table S7. Sequence-only neural networks trained from scratch on the clean split",
          ["Taste", "CNN AUC [95 % CI]", "Transformer AUC [95 % CI]", "SAVOUR sequence model AUC", "CNN width / lr", "Transformer width / lr", "Test positives"], body,
          "AUC against random protein fragments on the held-out similarity-grouped test split, same rows, negatives and weights as Table S1. One binary model per taste, input is the amino-acid sequence only (no protein language model, no literature features). "
          "Four settings of width and learning rate per architecture, three seeds each; the setting and the epoch were chosen on validation average precision and the test split was scored once, on the average of the three seeds. These replace the earlier v1 networks, which were trained on contaminated labels.")


def t14():
    pp = load("pubpred")
    body = []
    for task in ("bitter", "umami"):
        for r in pp[task]:
            def c(k):
                s = r[k]
                return "-" if "auc" not in s else f'{s["auc"]:.3f} [{s["auc_ci"][0]:.3f}, {s["auc_ci"][1]:.3f}]'
            body.append([task, r["model"], r["run"], f'{r["share_5mer_with_own_training"]:.0%}', c("all"), c("novel") + f' (n={r["novel"]["n"]})', f'{r["all"]["mcc"]:.3f}', f'{r["all"]["acc"]:.3f}'])
    write("tableS8_published_predictors", "Table S8. Newer published predictors on the official test files",
          ["Task", "Model", "How it was run", "Test peptides sharing a 5-mer with own training", "AUC all [95 % CI]", "AUC no shared 5-mer [95 % CI]", "MCC all", "ACC all"], body,
          "Official independent test files: BTP640 test (128 peptides) for bitter and UMP442 test (89 peptides) for umami. xBitterT5 was run with the authors' published weights; iBitter-GRE was retrained from the authors' code and published feature files; ESM-Umami was re-implemented from the authors' training script because no trained model is released (the pickle was not loaded). "
          "MCC and ACC use each model's own 0.5 decision rule; nothing was tuned on the test set. UmamiCPM was not run (its inputs are the outputs of four other predictors) and web-server-only predictors (iUP-BERT, UMPred-FRL, BERT4Bitter, iUmami-DRLF) were not queried. Intervals are 95 % bootstrap over test peptides and are wide.")


def t15():
    mm = load("matched")["models"]
    body = []
    for k, r in sorted(mm.items(), key=lambda kv: -kv[1]["auc"]):
        d = r.get("auc_diff_vs", {})
        def f(p):
            return "-" if p not in d else f'{d[p]["mean"]:+.3f} [{d[p]["ci"][0]:+.3f}, {d[p]["ci"][1]:+.3f}]'
        body.append([k, f'{r["auc"]:.3f} [{r["auc_ci"][0]:.3f}, {r["auc_ci"][1]:.3f}]', f'{r["mcc_own_rule"]:.3f}', f'{r["mcc_oracle"]:.3f}', f("xBitterT5-640"), f("iBitter-GRE"), r["note"]])
    write("tableS9_matched_threshold", "Table S9. BTP640 test: matched threshold and models tuned on the training file only",
          ["Model", "AUC [95 % CI]", "MCC, own decision rule", "MCC, best threshold on the test file", "AUC difference to xBitterT5 (ours minus theirs)", "AUC difference to iBitter-GRE", "Chosen on the training file"], body,
          "All our models were trained on the official BTP640 training file (512 peptides) only; layer, head and regularisation were chosen by 5-fold cross-validation AUC on that file and the test file (128 peptides) was scored once. 'Own decision rule': ours, the threshold maximising MCC on out-of-fold training scores; published models, their 0.5 rule. "
          "'Best threshold on the test file' is the largest MCC over all thresholds on the test labels; it is an optimistic upper bound computed identically for every model, to remove the effect of the cut-off, and is not an achievable accuracy. Differences are paired bootstrap (2000 resamples).")


def t16():
    r = load("b720")
    body = []
    for k, v in sorted(r["models"].items(), key=lambda kv: -kv[1]["auc"]):
        d = v.get("auc_diff_vs", {}).get("xBitterT5-720")
        body.append([k, f'{v["auc"]:.3f} [{v["auc_ci"][0]:.3f}, {v["auc_ci"][1]:.3f}]', f'{v["mcc_own_rule"]:.3f}', f'{v["mcc_oracle"]:.3f}', "-" if d is None else f'{d["mean"]:+.3f} [{d["ci"][0]:+.3f}, {d["ci"][1]:+.3f}]', v["note"]])
    write("tableS10_btp720_replication", "Table S10. Replication on a second official bitter benchmark (BTP720)",
          ["Model", "AUC [95 % CI]", "MCC, own decision rule", "MCC, best threshold on the test file", "AUC difference to xBitterT5-720 (ours minus theirs)", "Chosen on the training file"], body,
          f"BTP720 (576 training, 144 test peptides; 72 bitter in each of train and test halves as released) was not used for any choice before this run. The candidate set was fixed on BTP640 (Table S9) and nothing was changed afterwards; every candidate was trained on the BTP720 training file only, chosen by 5-fold cross-validation AUC on it, and the test file was scored once. xBitterT5-720 is the authors' published weights. "
          f"{r['test_share_5mer_with_training']:.0%} of the test peptides share a 5-mer with the training peptides. The best-threshold MCC uses the test labels and is optimistic (identical treatment for all).")


def t17():
    r = load("bcv")
    body = []
    for k, v in sorted(r["models"].items(), key=lambda kv: -kv[1]["auc"]):
        d = v["diff_vs_recipe"]
        body.append([k, f'{v["auc"]:.3f} [{v["auc_ci"][0]:.3f}, {v["auc_ci"][1]:.3f}]', f'{min(v["per_fold_auc"]):.3f} to {max(v["per_fold_auc"]):.3f}', f'{d["mean"]:+.3f} [{d["ci"][0]:+.3f}, {d["ci"][1]:+.3f}]'])
    write("tableS11_bitter_grouped_cv", "Table S11. Bitter peptides: grouped 5-fold cross-validation over all bitter data",
          ["Model", "Pooled out-of-fold AUC [95 % CI]", "Per-fold AUC", "Difference to the SAVOUR sequence model [95 % CI]"], body,
          f"{r['n']} peptides ({r['n_pos']} bitter): our bitter table plus the BTP640 and BTP720 files, peptides labelled both ways removed. Folds are groups of peptides linked by shared 5-mers, so no near-duplicate crosses a fold. All models and hyperparameters were fixed before the run; the fine-tuned model chose its epoch on a held-out part of each training fold. "
          "SAVOUR sequence model: ESM-2 650M layer 22 + 15 features, logistic regression; ESM-2 layer 8 (LR): ESM-2 layer 8, logistic regression; composition random forest: amino-acid and dipeptide composition; fine-tuned ESM-2: last 6 layers trained end to end; mean rank: average rank of the listed models. xBitterT5 and iBitter-GRE were not retrained on these folds, so they are not in this table.")


def t18():
    sm = load("sim")
    cols = ["Our recipe", "Tuned A", "Composition random forest", "xBitterT5", "iBitter-GRE", "Nearest-neighbour"]
    body = []
    for fn in ("BTP640 test", "BTP720 test"):
        for b, v in sm[fn]["bins"].items():
            row = [fn, b, str(v["n"])]
            for c in cols:
                hit = next((x for k, x in v["models"].items() if k.startswith(c)), None)
                row.append("-" if hit is None else f'{hit["auc"]:.3f} [{hit["ci"][0]:.2f}, {hit["ci"][1]:.2f}]')
            body.append(row)
    write("tableS12_similarity_to_training", "Table S12. AUC against similarity to the training peptides, official bitter test files",
          ["Test file", "Subset", "n", "SAVOUR sequence model", "Tuned ESM-2 only (LR)", "Composition random forest", "xBitterT5", "iBitter-GRE", "Nearest-neighbour (no learning)"], body,
          "Each test peptide's highest sequence identity to any training peptide of the same file (1 minus normalised Levenshtein distance) was computed; the peptides were split into three equal-size bins of it, and into subsets that share no 3-, 4- or 5-mer with the training peptides. "
          "The nearest-neighbour baseline predicts a peptide's label from its most similar training peptide and learns nothing; its AUC measures how much of the file is explained by similarity alone. "
          "Our models are trained on the same official training file; xBitterT5 uses the published weights of the matching benchmark (640 or 720); iBitter-GRE is the authors' stacking code on their feature files (BTP640 only). 95 % bootstrap intervals; bins hold 20 to 90 peptides, so intervals are wide.")


def t19():
    r = load("bcvx")["models"]
    body = []
    for k, v in sorted(r.items(), key=lambda kv: -kv[1]["auc"]):
        d = v["diff_vs_xbitterT5"]
        body.append([k, f'{v["auc"]:.3f} [{v["auc_ci"][0]:.3f}, {v["auc_ci"][1]:.3f}]', f'{min(v["per_fold_auc"]):.3f} to {max(v["per_fold_auc"]):.3f}', "-" if k.startswith("xBitterT5") else f'{d["mean"]:+.3f} [{d["ci"][0]:+.3f}, {d["ci"][1]:+.3f}]'])
    write("tableS13_bitter_cv_vs_xbittert5", "Table S13. Bitter grouped cross-validation: our models and xBitterT5 retrained on the same folds",
          ["Model", "Pooled out-of-fold AUC [95 % CI]", "Per-fold AUC", "Difference to xBitterT5 (this model minus xBitterT5) [95 % CI]"], body,
          "Same peptides and folds as Table S11. xBitterT5 was retrained from the authors' code on each training part with their settings (BioT5+ large, sequence and SELFIES input, last three decoder blocks, learning rate 5e-4, batch 8, 50 epochs) and the model after the last epoch scored the held-out fold; "
          "nothing was tuned on the held-out folds, for any model. The paired differences are bootstrap (2000 resamples). iBitter-GRE was not retrained on these folds.")


def t20():
    ds = load("dsens")["scorings"]
    names = {"casr|kokumi|random": "CaSR, kokumi actives against random fragments", "t1r1_t1r3|umami|verified": "T1R1/T1R3 template, umami actives against bitter peptides",
             "t1r1_t1r3|umami|random": "T1R1/T1R3 template, umami actives against random fragments", "t2r|bitter|verified": "TAS2R14, bitter actives against presumed non-bitter peptides"}
    body = []
    for key, label in names.items():
        for sc, v in ds.items():
            row = [label, sc]
            for c in ("binding energy", "ligand efficiency", "CNN affinity", "length (control)"):
                r = v["sets"][key][c]
                row.append("-" if r is None else f'{r["auc"]:.2f} [{r["ci"][0]:.2f}, {r["ci"][1]:.2f}]')
            body.append(row)
    write("tableS14_docking_scoring_functions", "Table S14. Docking enrichment under four scoring functions",
          ["Receptor set", "Scoring function", "Binding energy AUC [95 % CI]", "Ligand efficiency AUC", "CNN affinity AUC", "Length (control) AUC"], body,
          "AUC for separating known actives from length-matched inactives (0.5 = no discrimination); 40 actives and 40 inactives per set, peptides of 2 to 5 residues, docked with GNINA into the template pockets under its default scoring function, Vina, Vinardo and AutoDock4. "
          "GNINA's default affinity is Vina's own function, so those two rows agree. The CNN affinity is added by GNINA's rescoring and is reported for each docking. This run sampled its peptides from the current training table, which has changed since the first enrichment run (Table 7), so 252 of the 320 peptides differ from those of Table 7; in both runs the intervals include 0.5.")


def t21():
    d = load("hsweet")
    body = []
    for k, v in d["sets"].items():
        row = [k + (" (pocket transferred: no experimental human T1R1/T1R3)" if v["transferred"] else ""), f'{v["n_pos"]}/{v["n_neg"]}']
        for c in ("GNINA affinity", "CNN affinity", "length (control)"):
            r = v["components"][c]
            row.append("-" if r is None else f'{r["auc"]:.2f} [{r["ci"][0]:.2f}, {r["ci"][1]:.2f}]')
        body.append(row)
    c = d["control_sucralose_redock"]
    write("tableS15_docking_human_sweet_structure", "Table S15. Docking into the experimental human sweet receptor structure (T1R2/T1R3, PDB 9UTC)",
          ["Actives against", "n (+/-)", "GNINA affinity AUC [95 % CI]", "CNN affinity AUC", "Length (control) AUC"], body,
          f"Peptides of 2 to 5 residues docked with GNINA (default scoring) into the sucralose site of the human T1R2/T1R3 venus-flytrap domains (cryo-EM, 2025); 40 actives and 40 length-matched random food-protein fragments per set. "
          f"Control: sucralose redocked into its own site, best pose {c['centroid_dev_A']:.1f} A from the deposited ligand. AUC below 0.5 means the random fragments scored higher than the actives. "
          "The AUCs are not interpreted as evidence for or against a receptor preference: with this many comparisons some intervals exclude 0.5 by chance, and the CNN affinity depends on peptide composition.")


def t22():
    d = load("boltz")
    names = {"casr|kokumi|random": "CaSR, kokumi actives against random fragments", "t1r1_t1r3|umami|verified": "T1R1/T1R3, umami actives against bitter peptides",
             "t1r1_t1r3|umami|random": "T1R1/T1R3, umami actives against random fragments", "t2r|bitter|verified": "TAS2R14, bitter actives against presumed non-bitter peptides"}
    body = []
    for key, label in names.items():
        v = d["sets"][key]
        row = [label, f'{v["n_pos"]}/{v["n_neg"]}']
        for c in ("pair_iptm", "iptm", "complex_plddt", "length (control)"):
            r = v["components"][c]
            row.append("-" if r is None else f'{r["auc"]:.2f} [{r["ci"][0]:.2f}, {r["ci"][1]:.2f}]')
        body.append(row)
    write("tableS16_boltz_cofolding", "Table S16. Boltz-2 co-folding enrichment",
          ["Receptor set", "n (+/-)", "Peptide-receptor pair ipTM AUC [95 % CI]", "ipTM AUC", "Complex pLDDT AUC", "Length (control) AUC"], body,
          "Same peptides as Table 7. Each peptide was co-folded with the ligand-binding domain of its receptor (CaSR residues 20 to 610; T1R1 and T1R3 residues 1 to 500; TAS2R14 full length) in single-sequence mode (no alignment), one sample per complex, no pocket restraint. "
          "AUC for separating actives from length-matched inactives (0.5 = no discrimination). The ligand ipTM is omitted because Boltz defines it for non-polymer ligands and it is constant for a peptide chain.")


def t23():
    d = load("casr")
    def row(label, r, aucs=None):
        return [label, f'{r["spearman"]:+.2f} [{r["ci95"][0]:+.2f}, {r["ci95"][1]:+.2f}]', f'{r["partial_size"]:+.2f}', f'{r["auc_potent_vs_weak"]:.2f}', f'{r["size_corr"]:+.2f}']
    prim = {"spearman": d["spearman_score_vs_pActivity"], "ci95": d["ci95"], "partial_size": d["partial_spearman_controlling_size"], "auc_potent_vs_weak": d["auc_potent_vs_weak"], "size_corr": d["spearman_size_vs_score"]}
    body = [row("Neutral ligands, default search (pre-specified)", prim)] + [row(k.capitalize() + " (exploratory)", v) for k, v in d["exploratory"].items()]
    write("tableS17_casr_published_activity", "Table S17. GNINA docking against published human CaSR activity of gamma-glutamyl peptides",
          ["Docking variant", "Spearman, score vs potency [95 % CI]", "Spearman after removing size", "AUC potent vs weak", "Score vs size (Spearman)"], body,
          f"{d['n']} gamma-glutamyl peptides with a human CaSR activity from Ohsu et al. 2010 [R20] (Xenopus oocytes; lowest concentration giving a current, 0.1 to 1000 uM; read from the open-access text and not yet checked against the PDF), docked into the CaSR pocket with the gamma peptide bond. "
          f"Potent: 10 uM or less ({d['n_potent']} peptides); weak: 300 uM or more ({d['n_weak']}). A positive correlation would mean that docking ranks peptides by potency. Peptides with non-standard residues, amides and alcohols were excluded in advance. "
          "Inactive peptides are reported in the source only as data not shown, so they could not be included. The exploratory variants (charged ligands, deeper search, CNN affinity) were added after the first result.")


def main():
    for f in (t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21, t22, t23):
        f()
    print("tables written to", TAB)


if __name__ == "__main__":
    main()
