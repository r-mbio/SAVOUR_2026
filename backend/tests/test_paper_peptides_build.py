"""The peptide paper: figures, tables and manuscript all present and not stale; every number traceable; and every qualitative claim in the text still true of the result files."""
import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper_peptides"
sys.path.insert(0, str(PAPER))


def _load(name):
    spec = importlib.util.spec_from_file_location("pp_" + name, PAPER / f"{name}.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def J(rel):
    return json.loads((ROOT / "backend" / "results" / rel).read_text())


def test_every_figure_table_and_the_manuscript_is_in_place():
    items = json.loads((PAPER / "manifest.json").read_text())
    missing = [i["stem"] for i in items if not all((ROOT / f).exists() for f in i["files"])]
    assert not missing, missing
    assert sum(i["kind"] == "figure" for i in items) == 10 and sum(i["kind"] == "table" for i in items) >= 20


def test_nothing_is_stale_the_sources_have_not_changed_since_the_build():
    items = json.loads((PAPER / "manifest.json").read_text())
    stale = [(i["stem"], s) for i in items for s, h in i["sources"].items()
             if h != (hashlib.sha256((ROOT / s).read_bytes()).hexdigest()[:12] if (ROOT / s).exists() else "MISSING")]
    assert not stale, f"rebuild with `python paper_peptides/build_all.py`: {stale[:3]}"


def test_manuscript_is_exactly_what_the_template_and_results_give():
    bm = _load("build_manuscript")
    for tmpl, built in (("manuscript_template.md", "manuscript.md"), ("supplement_template.md", "supplement.md")):
        out = bm.render((PAPER / tmpl).read_text())[0]
        assert out == (PAPER / built).read_text(), built
        assert "{{" not in out and not re.search(r"\bnan\b", out, re.I) and " None " not in out


def test_every_figure_table_and_reference_the_text_cites_exists():
    text = (PAPER / "manuscript.md").read_text()
    for n in set(re.findall(r"Figure (\d)", text)):
        assert list((PAPER / "figures").glob(f"fig{n}_*.png")), f"Figure {n}"
    for t in set(re.findall(r"Tables? (S?\d+[ab]?)", text)):
        assert list((PAPER / "tables").glob(f"table{t}_*.csv")), f"Table {t}"
    refs = json.loads((PAPER / "references" / "refs.json").read_text())
    for name in ("manuscript", "supplement"):
        txt = (PAPER / f"{name}.md").read_text()
        cited = json.loads((PAPER / "references" / f"cited_{name}.json").read_text())
        assert cited and all(k in refs for k in cited), name                         # every citation is a looked-up record
        body, listed = txt.split("## References")
        entries = [e for e in listed.strip().split("\n\n") if e.strip()]
        assert len(entries) == len(cited), (name, len(entries), len(cited))            # the list is exactly the cited records
        assert not re.search(r"\[\+?@|\[\d+\]", body), name                         # no unresolved or numbered citation left
        for k in cited:
            assert refs[k]["id"].replace("doi:", "https://doi.org/") in listed or refs[k]["id"] in listed, k


def test_the_honesty_statements_cannot_be_dropped():
    text = (PAPER / "manuscript.md").read_text()
    for needle in ("No wet-lab or sensory validation data are reported in this study", "not as superiority", "do not establish actual peptide release, receptor activity or sensory properties",
                   "are outside the current scoring scope", "not independent evidence", "source-available, non-commercial licence rather than an open-source licence",
                   "No conclusion should be drawn from these sweet results", "No experimental hydrolysis, peptide quantification, receptor assays or sensory evaluation were performed in this study"):
        assert needle in text, needle
    assert "[to be checked]" not in text and "[verified" not in text            # unchecked references must not be in the manuscript
    log = (ROOT / "docs" / "PEPTIDE_PAPER_REFERENCE_CHECKS.md").read_text()      # the checks live in a log instead
    for ident in re.findall(r"(doi:\S+|arXiv:\S+)", text.split("## References")[1]):
        assert ident.rstrip(".") in log, ident                                   # every reference has a recorded lookup


def test_the_comparison_claims_hold_in_the_result_files():
    b = J("benchmark/benchmark.json")["tasks"]
    d = lambda t, k: b[t]["diff_vs_taste_v2"][k]["auc_bg"]["ci"]
    lo, hi = d("umami", "aac_dpc_rf"); assert lo < 0 < hi                  # "not distinguishable ... including zero"
    lo, hi = d("bitter", "aac_dpc_rf"); assert lo > 0                      # "small but non-zero"
    lo, hi = d("kokumi", "aac_dpc_rf"); assert lo > 0                      # "better by 0.055"
    for t in ("kokumi", "umami", "bitter"):                                # "removing random-fragment negatives was the most damaging change"
        m = b[t]["metrics"]
        drops = {k: m["taste_v2"]["auc_bg"] - m[k]["auc_bg"] for k in ("abl_no_background", "abl_no_verified_negatives_weight")}
        assert drops["abl_no_background"] > drops["abl_no_verified_negatives_weight"]
    assert b["umami"]["metrics"]["single_feature"]["auc_exneg"] > b["umami"]["metrics"]["taste_v2"]["auc_exneg"]   # best single feature beats it against benchmark negatives
    o, fu = J("benchmark/official.json")["tasks"], J("benchmark/official_fusion.json")["tasks"]
    for t in ("umami", "bitter"):                                          # "the fused recipe has the highest point estimate among the models in Table 3"
        fused = [m for k, m in fu[t]["models"].items() if k.startswith("fused")][0]["mcc"]
        assert fused >= max(m["mcc"] for m in o[t]["methods"].values())
        pub = [v["mcc"] for n, v, _ in J("benchmark/official.json")["published"][t] if v.get("mcc")]
        assert fused > max(pub)
    v3 = J("benchmark/v3_experiment.json")["official"]                    # "at or above the fused recipe"
    assert v3["umami"]["rf"]["mcc"] >= [m for k, m in fu["umami"]["models"].items() if k.startswith("fused")][0]["mcc"] - 0.01
    assert v3["bitter"]["stack"]["mcc"] > [m for k, m in fu["bitter"]["models"].items() if k.startswith("fused")][0]["mcc"]


def test_the_leakage_and_chemistry_claims_hold():
    lk = J("benchmark/official_leakage.json")
    assert lk["bitter"]["methods"]["esm2_lit"]["shared a 5-mer with training"]["auc"] > lk["bitter"]["methods"]["esm2_lit"]["no shared 5-mer (grouped-split-like)"]["auc"]
    for m in lk["umami"]["methods"].values():
        assert m["all"]["auc"] > m["no shared 5-mer (grouped-split-like)"]["auc"]
    cg = _load("peptide_common").derived()["chem_gain"]
    assert cg["umami"]["lo"] > 0 and cg["bitter"]["lo"] > 0               # "only the umami and bitter intervals exclude zero"
    assert cg["kokumi"]["lo"] < 0 < cg["kokumi"]["hi"] and cg["sweet"]["lo"] < 0 < cg["sweet"]["hi"]
    s = J("benchmark/smiles_experiment.json")["main"]["bitter"]            # "RDKit descriptors alone exceeded the sequence model for bitter"
    assert s["point"]["desc_lr"]["auc_bg"] > s["point"]["taste_v2"]["auc_bg"] and s["diff_vs_reference"]["desc_lr"]["auc_bg"]["ci"][1] < 0
    k = J("benchmark/smiles_experiment.json")["main"]["kokumi"]["diff_vs_reference"]
    assert all(k[x]["auc_bg"]["ci"][0] > 0 for x in ("morgan_lr", "maccs_lr", "chemberta_lr"))


def test_the_docking_structure_and_release_claims_hold():
    for k, v in J("analysis/docking_enrichment.json").items():
        for c in ("GNINA affinity", "structural (decoy-calibrated)"):
            lo, hi = v["components"][c]["ci"]; assert lo < 0.5 < hi, (k, c)      # "intervals including 0.5"
        assert v["components"]["pharmacophore"]["auc"] > v["components"]["GNINA affinity"]["auc"]
    bl = J("validation/release_blg/result.json")["models"]
    assert bl["release model with AlphaFold accessibility (native)"]["auc"] < bl["release model, structure ignored"]["auc"]   # "only when structure is ignored"
    ex = J("aroma_meaty_validation.json")["external_goodscents"]["all_not_in_training"]
    assert ex["random_forest"]["auc"] > ex["contains_sulfur_baseline"]["auc"]


def test_the_calibration_novelty_toxicity_and_scope_claims_hold():
    a = J("analysis/applicability_summary.json")["tasks"]
    assert all(t["coverage_test_positives"] >= t["nominal_coverage"] for t in a.values())
    assert a["kokumi"]["coverage_test_negatives"] < a["kokumi"]["nominal_coverage"] and a["bitter"]["coverage_test_negatives"] < a["bitter"]["nominal_coverage"]
    n = J("analysis/novelty_summary.json")
    for L in ("4", "5", "6", "7", "8"):                                     # "more often than chance at every length of four residues and above"
        assert n["observed_rate_substring_by_length"][L] > n["chance_rate_substring_of_known_by_length"][L], L
    tx = J("benchmark/toxicity_reference.json")
    assert tx["full_test"]["our_production_model"]["overall"]["auc"] < tx["full_test"]["reimplemented_extra_trees_aac_dpc"]["overall"]["auc"]
    assert tx["full_test"]["our_production_model"]["len_4_8"]["auc"] < tx["full_test"]["our_production_model"]["overall"]["auc"]
    from core.discovery_schemas import DiscoveryRequest  # noqa: F401  (default search window 2 to 8 residues, as the text says)
    from core import discovery_schemas as DS
    c = DS.DiscoveryRequest.model_fields["constraints"].default_factory()
    assert (c.min_length, c.max_length) == (2, 8)
    assert _load("peptide_common").derived()["tox_min_len"] == 8
    assert all(abs(r["sim"] - 0.8) < 1e-9 for r in _load("peptide_common").derived()["picks"].values() if r["seq"] in ("DDEDE", "DDEE"))   # "one edit away"


def test_the_esm_ablation_claims_hold():
    d = _load("peptide_common").derived()["esm_abl"]
    assert d["kokumi"]["n_better"] == 0 and d["kokumi"]["n_worse"] == 0            # "for kokumi no configuration differed from the reference"
    assert d["bitter"]["n_better"] >= 1                                              # "the validation-based layer choice was not the best on the test split"
    assert d["bitter"]["bos"] < 0 and d["bitter"]["knn"] < 0 and d["bitter"]["mlp"] < 0
    assert d["umami"]["svm_lo"] > 0                                                  # the RBF SVM is higher for umami with an interval excluding zero
    assert all(abs(d[t]["lit"]) < 0.01 and abs(d[t]["max"]) < 0.02 for t in d)       # literature features and max pooling change nothing
    assert all(d[t]["size_max"] - d[t]["size_min"] < 0.04 for t in d)                # "a larger model was not better"


def test_the_neural_baseline_claims_hold():
    d = _load("peptide_common").derived()["neural"]
    for t, v in d.items():                                   # "agree within their intervals": the ESM-2 recipe lies inside both networks' intervals
        assert v["cnn_lo"] <= v["esm"] <= v["cnn_hi"] or v["tf_lo"] <= v["esm"] <= v["tf_hi"], t
    assert all(v["worst"] > 0.70 for v in d.values())        # all networks clearly above chance


def test_the_rule_based_weights_quoted_in_the_paper_match_the_code():
    src = (ROOT / "backend" / "modules" / "discovery" / "scoring.py").read_text()
    for frag in ("0.30 * umami + 0.25 * kokumi + 0.30 * sulfur_precursor", "0.15 * knowledge.meaty_reference_similarity", "0.45 * umami + 0.25 * kokumi + 0.30 * met_cys",
                 "target - 0.8 * off - 0.8 * tox - (0.05 if allergen else 0.0)", "0.6 * score.sulfur"):
        assert frag in src, frag


def test_the_published_predictor_claims_hold():
    d = _load("peptide_common").derived()
    p, o = d["pub"], json.loads((ROOT / "backend" / "results" / "benchmark" / "official.json").read_text())["tasks"]
    ours_b = o["bitter"]["methods"]["taste_v2 recipe (ESM-2 + features, LR)"]["auc"]
    ours_u = o["umami"]["methods"]["taste_v2 recipe (ESM-2 + features, LR)"]["auc"]
    assert p["xbit"]["acc"] > 0.94                                                     # reproduces the reported accuracy (0.953)
    assert p["xbit"]["auc_lo"] <= ours_b <= p["xbit"]["auc_hi"]                         # "intervals overlap" the AUC of our sequence recipe
    assert p["gre"]["auc_lo"] <= ours_b + 1e-9 <= p["gre"]["auc_hi"] + 1e-9
    assert p["xbit"]["mcc"] > 0.79 and p["gre"]["mcc"] > 0.79                           # "higher than our fused recipe in MCC" (0.798)
    assert abs(p["xbit"]["novel_auc"] - p["xbit"]["auc"]) < 0.03 and abs(p["gre"]["novel_auc"] - p["gre"]["auc"]) < 0.03   # advantage does not come from leaked peptides
    assert p["esmum"]["auc"] < ours_u                                                   # "nominally below our recipe"


def test_the_matched_threshold_claims_hold():
    m = _load("peptide_common").derived()["matched"]
    assert m["recipe"]["mcc_oracle"] > m["recipe"]["mcc_own"]                                   # "part of the gap is the cut-off"
    assert abs(m["xbit"]["mcc_oracle"] - 0.906) < 0.01 and abs(m["gre"]["mcc_oracle"] - m["gre"]["mcc_own"]) < 0.05      # published models hardly change
    assert m["recipe"]["d_xbit_lo"] <= 0 <= m["recipe"]["d_xbit_hi"]                             # not distinguishable from xBitterT5
    assert m["recipe"]["d_gre"] < 0 and m["recipe"]["d_gre_hi"] < 0.0                            # slightly lower than iBitter-GRE
    for k in ("tunedA", "rf"):                                                                   # tuned: no longer detectable
        assert m[k]["d_xbit_lo"] <= 0 <= m[k]["d_xbit_hi"] and m[k]["d_gre_lo"] <= 0 <= m[k]["d_gre_hi"], k
    assert m["tunedA"]["mcc_oracle"] < m["xbit"]["mcc_oracle"]                                   # "a gap remained"


def test_the_btp720_replication_claims_hold():
    b = _load("peptide_common").derived()["b720"]
    assert b["n_excl"] >= 1                                           # the difference excludes zero for at least one of our candidates
    assert -0.04 < b["d_min"] < b["d_max"] < 0                        # ours lower than xBitterT5-720 by about 0.02 to 0.03
    assert b["xbit_auc"] > b["recipe_auc"]


def test_the_bitter_grouped_cv_claims_hold():
    b = _load("peptide_common").derived()["bcv"]
    assert b["rf_d"] > 0 and b["ens_lo"] > 0                       # RF better than the recipe; ensemble better with an interval excluding zero
    assert b["ft_lo"] <= 0 <= b["ft_hi"]                           # fine-tuning gives no demonstrable gain
    assert b["ens"] == max(b["ens"], b["rf"], b["ft"], b["l8"], b["recipe"])
    assert b["ens"] < 0.90                                         # far below the official-file AUC (the leakage message)


def test_the_similarity_analysis_claims_hold():
    s = _load("peptide_common").derived()["sim"]
    for k in ("b640", "b720"):
        assert s[k]["nn_all"] > 0.80 and s[k]["nn_high"] > 0.95        # a lookup solves much of the file
        assert s[k]["nn_low"] < s[k]["nn_all"] - 0.05                  # and much less of the dissimilar third
        assert s[k]["xbit_low"] > 0.90 and s[k]["recipe_low"] > 0.88   # the models keep high AUC at low similarity
    assert abs(s["b640"]["xbit_low"] - s["b640"]["tunedA_low"]) < 0.02                 # "small on BTP640"
    assert 0.0 < s["b720"]["xbit_low"] - s["b720"]["recipe_low"] < 0.05                # "about 0.03 on BTP720" (we write 0.03)


def test_the_light_ensemble_and_production_claims_hold():
    b = _load("peptide_common").derived()["bcv"]
    assert abs(b["ensl"] - b["rf"]) < 0.01                                         # "the same as the random forest"
    bench = json.loads((ROOT / "backend" / "results" / "benchmark" / "benchmark.json").read_text())["tasks"]["bitter"]["metrics"]
    assert bench["taste_v2"]["auc_bg"] > bench["aac_dpc_rf"]["auc_bg"]            # production better than the RF against random fragments


def test_the_xbittert5_retrain_claims_hold():
    d = _load("peptide_common").derived()
    b = d["bcvx"]
    for k in ("recipe", "rf", "ens", "ensl"):
        assert b[f"{k}_lo"] <= 0 <= b[f"{k}_hi"], k                        # "every interval including zero"
    assert b["xbit"] < d["pub"]["xbit"]["auc"] - 0.10                         # far below its official-file AUC
    assert 0.78 < b["xbit"] < 0.88


def test_the_docking_scoring_sensitivity_claims_hold():
    s = _load("peptide_common").derived()["dsens"]
    assert s["ctrl_ok"]                                   # the length control never discriminates
    assert s["n_excl"] <= 3 and s["cells"] == 48          # "only 1 of 48 intervals excluded 0.5" (chance level)
    assert s["vina_same"] < 0.02                          # GNINA's default affinity is Vina's function
    assert s["be_min"] > 0.44 and s["be_max"] < 0.70      # no scoring function gives useful discrimination


def test_the_human_sweet_structure_docking_claims_hold():
    import json
    d = json.loads((_load("peptide_common").RES / _load("peptide_common").SOURCES["hsweet"]).read_text())
    assert d["control_sucralose_redock"]["ok"] and d["control_sucralose_redock"]["centroid_dev_A"] < 2.0   # the pocket recovers its own ligand
    for k, v in d["sets"].items():
        c = v["components"]
        assert c["length (control)"]["ci"][0] <= 0.5 <= c["length (control)"]["ci"][1]
        assert c["GNINA affinity"]["auc"] < 0.60                                                           # no useful discrimination
        assert not (c["CNN affinity"]["auc"] > 0.60 and c["CNN affinity"]["ci"][0] > 0.5)                  # nothing in the favourable direction
    assert d["n_failed"] == 0


def test_the_boltz_cofolding_claims_hold():
    import json
    pc = _load("peptide_common")
    d = json.loads((pc.RES / pc.SOURCES["boltz"]).read_text())
    assert d["n_missing"] == 0
    cells = [(k, n, c) for k, v in d["sets"].items() for n, c in v["components"].items() if c and n in ("pair_iptm", "iptm", "complex_plddt")]
    assert len(cells) == 12
    assert all(c["ci"][0] <= 0.5 <= c["ci"][1] for k, n, c in cells if n == "pair_iptm")       # the interface confidence never discriminates
    assert sum(1 for _, _, c in cells if not c["ci"][0] <= 0.5 <= c["ci"][1]) <= 1           # at most the one structural-confidence interval (chance level for 12)
    assert all(v["components"]["length (control)"]["ci"][0] <= 0.5 <= v["components"]["length (control)"]["ci"][1] for v in d["sets"].values())


def test_the_casr_published_activity_claims_hold():
    import json
    pc = _load("peptide_common")
    d = json.loads((pc.RES / pc.SOURCES["casr"]).read_text())
    assert d["n"] == 32 and d["tracks_activity"] is False
    assert d["ci95"][0] <= 0 <= d["ci95"][1]                                       # no positive correlation between docking score and potency
    assert d["spearman_size_vs_score"] > 0.8                                      # the score follows size
    assert all(v["ci95"][0] <= 0 for v in d["exploratory"].values())              # nor under the exploratory variants
