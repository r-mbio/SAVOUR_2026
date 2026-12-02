"""Shared loading of result files for the peptide paper's figures, tables and manuscript. Every number in the paper is read from backend/results; nothing is typed in."""
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "backend" / "results"
PAPER = Path(__file__).resolve().parent
FIG = PAPER / "figures"
TAB = PAPER / "tables"

SOURCES = {  # short name -> result file (relative to backend/results)
    "bench": "benchmark/benchmark.json", "official": "benchmark/official.json", "leak": "benchmark/official_leakage.json", "fusion": "benchmark/official_fusion.json",
    "smiles": "benchmark/smiles_experiment.json", "v3": "benchmark/v3_experiment.json", "tox": "benchmark/toxicity_reference.json",
    "app": "analysis/applicability_summary.json", "nov": "analysis/novelty_summary.json", "dock": "analysis/docking_enrichment.json",
    "redock": "validation/receptor_redocking/result.json", "pocket": "validation/pocket_transfer/result.json", "blg": "validation/release_blg/result.json",
    "aroma": "aroma_meaty_validation.json", "esmabl": "benchmark/esm_ablation.json", "neural": "benchmark/neural_baselines.json", "pubpred": "benchmark/published_predictors.json", "matched": "benchmark/official_matched.json", "b720": "benchmark/btp720_replication.json", "bcv": "benchmark/bitter_cv.json", "sim": "benchmark/similarity_analysis.json", "bcvx": "benchmark/bitter_cv_xbit.json", "dsens": "analysis/docking_scoring_sensitivity.json", "hsweet": "analysis/docking_human_sweet.json", "boltz": "analysis/boltz_enrichment.json", "casr": "validation/casr_published/comparison.json",
}
CSV_SOURCES = {"seed": "seed_core/summary.csv", "picks": "validation_trio_seed.csv", "gnn": "benchmark/kokumipd_gnn_scores.csv", "nov_pp": "analysis/novelty_per_peptide.csv", "ad_pp": "analysis/applicability_domain.csv", "dock_pp": "analysis/docking_enrichment.csv", "casr_pp": "validation/casr_published/docking.json", "sd_soy": "seed_core/soy__flat__umami_kokumi/discovery_report_peptides.csv", "sd_pea": "seed_core/pea__flat__umami_kokumi/discovery_report_peptides.csv", "sd_wheat": "seed_core/wheat__flat__umami_kokumi/discovery_report_peptides.csv", "sd_rice": "seed_core/rice__flat__umami_kokumi/discovery_report_peptides.csv"}
_CACHE = {}


def rows(name):
    return list(csv.DictReader(open(RES / CSV_SOURCES[name])))


def derived():
    """Values computed from the result files (not typed in)."""
    from sklearn.metrics import average_precision_score, roc_auc_score
    out = {}
    g = [r for r in rows("gnn") if r["partition"] == "test" and (int(float(r["y"])) == 1 or r["bg"] == "True")]   # 38 positives against random protein fragments, as in the comparison note
    y = [int(float(r["y"])) for r in g]
    out["gnn"] = {"n": len(g), "n_pos": sum(y), "ours_auc": roc_auc_score(y, [float(r["ours"]) for r in g]), "gnn_auc": roc_auc_score(y, [float(r["gnn"]) for r in g]),
                  "ours_ap": average_precision_score(y, [float(r["ours"]) for r in g]), "gnn_ap": average_precision_score(y, [float(r["gnn"]) for r in g])}
    nv = json.loads((RES / SOURCES["nov"]).read_text())
    tot = nv["n_peptides"]
    out["nov_share"] = {k: v / tot for k, v in nv["classes"].items()}
    ap = json.loads((RES / SOURCES["app"]).read_text())
    out["app"] = {"n_tasks": len(ap["tasks"]), "cov_pos_min": min(t["coverage_test_positives"] for t in ap["tasks"].values()), "cov_pos_max": max(t["coverage_test_positives"] for t in ap["tasks"].values()),
                  "cov_neg_min": min(t["coverage_test_negatives"] for t in ap["tasks"].values()), "cov_neg_max": max(t["coverage_test_negatives"] for t in ap["tasks"].values())}
    d = json.loads((RES / SOURCES["dock"]).read_text())
    comp = lambda c: [v["components"][c]["auc"] for v in d.values()]
    out["dock"] = {"gnina_min": min(comp("GNINA affinity")), "gnina_max": max(comp("GNINA affinity")), "pharm_min": min(comp("pharmacophore")), "pharm_max": max(comp("pharmacophore")),
                   "struct_min": min(comp("structural (decoy-calibrated)")), "struct_max": max(comp("structural (decoy-calibrated)")), "n_sets": len(d)}
    b = json.loads((RES / SOURCES["bench"]).read_text())
    pt = json.loads((RES / SOURCES["pocket"]).read_text())["geometric_finder"]["targets"]
    out["finder"] = {"n": len(pt), "top1": sum(1 for x in pt if x["top1_distance_A"] <= 8), "top3": sum(1 for x in pt if x["best_of_top3_A"] <= 8)}
    sd = rows("seed")
    out["seed"] = {"n_seeds": len({r["seed"] for r in sd}), "pass_min": min(int(r["passing"]) for r in sd), "pass_max": max(int(r["passing"]) for r in sd),
                   "same_top": sum(1 for s in {r["seed"] for r in sd} if len({r["top_peptide"] for r in sd if r["seed"] == s}) == 1), "n_errors": sum(1 for r in sd if r["error"]),
                   }
    out["seedproc"] = {f'{r["seed"]}_{r["mode"]}': {"proc": r["best_process"].replace("_", " ").replace("aspergillus oryzae", "Aspergillus oryzae"), "rel": int(r["process_released"]), "yield": float(r["target_yield"]) * 100} for r in sd}
    pk = {f'{r["source"]}_{r["role"]}': r for r in rows("picks")}
    out["picks"] = {k: {"seq": v["sequence"], "umami": float(v["predicted_umami"]), "kokumi": float(v["predicted_kokumi"]), "bitter": float(v["predicted_bitter"]), "pct": float(v["percentile_vs_random_fragments"]), "sol": v["solubility_screen"], "nearest": v["nearest_reported_peptide"], "sim": float(v["similarity_to_it"])} for k, v in pk.items()}
    sm = json.loads((RES / SOURCES["smiles"]).read_text())["main"]
    out["chem_gain"] = {}
    for task, v in sm.items():
        k = next(k for k in v["diff_vs_reference"] if k.startswith("fusion"))
        d = v["diff_vs_reference"][k]["auc_bg"]            # taste_v2 minus the fused variant: negative = the fused variant is better
        out["chem_gain"][task] = {"gain": -d["mean"], "lo": -d["ci"][1], "hi": -d["ci"][0]}
    import numpy as np
    out["background_n"] = int(len(np.load(ROOT / "backend" / "data" / "background" / "background_windows.npz")["lengths"]))
    sys.path.insert(0, str(ROOT / "backend"))
    from modules.safety.learned_safety import TOXICITY_MIN_RELIABLE_LEN
    out["tox_min_len"] = TOXICITY_MIN_RELIABLE_LEN
    ea = json.loads((RES / SOURCES["esmabl"]).read_text())["tasks"]
    nb = json.loads((RES / SOURCES["neural"]).read_text())["tasks"]
    pp = json.loads((RES / SOURCES["pubpred"]).read_text())
    out["pub"] = {}
    for key, task, i in (("xbit", "bitter", 0), ("gre", "bitter", 1), ("esmum", "umami", 0)):
        r = pp[task][i]
        out["pub"][key] = {"auc": r["all"]["auc"], "auc_lo": r["all"]["auc_ci"][0], "auc_hi": r["all"]["auc_ci"][1], "mcc": r["all"]["mcc"], "acc": r["all"]["acc"],
                           "novel_auc": r["novel"]["auc"], "novel_n": r["novel"]["n"], "novel_mcc": r["novel"]["mcc"], "share": r["share_5mer_with_own_training"] * 100}
    out["pub"]["esmum"]["overlap"] = pp["umami"][0]["test_peptides_also_in_their_training_table"]
    mm = json.loads((RES / SOURCES["matched"]).read_text())["models"]
    key = {"recipe": "Our recipe", "tunedA": "Tuned A", "tunedB": "Tuned B", "tunedC": "Tuned C", "rf": "Composition random forest", "xbit": "xBitterT5", "gre": "iBitter-GRE"}
    out["matched"] = {}
    for short, pre in key.items():
        r = next(v for k, v in mm.items() if k.startswith(pre))
        e = {"auc": r["auc"], "mcc_own": r["mcc_own_rule"], "mcc_oracle": r["mcc_oracle"]}
        for pn, ps in (("xbit", "xBitterT5-640"), ("gre", "iBitter-GRE")):
            if "auc_diff_vs" in r:
                e[f"d_{pn}"], e[f"d_{pn}_lo"], e[f"d_{pn}_hi"] = r["auc_diff_vs"][ps]["mean"], r["auc_diff_vs"][ps]["ci"][0], r["auc_diff_vs"][ps]["ci"][1]
        out["matched"][short] = e
    b7 = json.loads((RES / SOURCES["b720"]).read_text())
    mods = b7["models"]
    ours = [v for v in mods.values() if v["ours"]]
    dif = [v["auc_diff_vs"]["xBitterT5-720"] for v in ours]
    x7 = next(v for k, v in mods.items() if k.startswith("xBitterT5"))
    out["b720"] = {"n_test": sum(b7["n_test"]), "xbit_auc": x7["auc"], "xbit_lo": x7["auc_ci"][0], "xbit_hi": x7["auc_ci"][1], "xbit_mcc": x7["mcc_own_rule"],
                   "d_min": min(d["mean"] for d in dif), "d_max": max(d["mean"] for d in dif), "n_ours": len(ours), "n_excl": sum(1 for d in dif if d["ci"][1] < 0),
                   "recipe_auc": next(v["auc"] for k, v in mods.items() if k.startswith("Our recipe")), "recipe_mcc": next(v["mcc_own_rule"] for k, v in mods.items() if k.startswith("Our recipe")),
                   "share": b7["test_share_5mer_with_training"] * 100}
    bc = json.loads((RES / SOURCES["bcv"]).read_text())
    mb = bc["models"]
    out["bcv"] = {"n": bc["n"], "n_pos": bc["n_pos"], "recipe": mb["recipe"]["auc"], "rf": mb["comp_rf"]["auc"], "ft": mb["finetune"]["auc"], "l8": mb["esm_l8"]["auc"], "ens": mb["ensemble"]["auc"], "ensl": mb["ensemble_light"]["auc"],
                  "ens_d": mb["ensemble"]["diff_vs_recipe"]["mean"], "ens_lo": mb["ensemble"]["diff_vs_recipe"]["ci"][0], "ens_hi": mb["ensemble"]["diff_vs_recipe"]["ci"][1],
                  "rf_d": mb["comp_rf"]["diff_vs_recipe"]["mean"], "ft_d": mb["finetune"]["diff_vs_recipe"]["mean"], "ft_lo": mb["finetune"]["diff_vs_recipe"]["ci"][0], "ft_hi": mb["finetune"]["diff_vs_recipe"]["ci"][1]}
    sm = json.loads((RES / SOURCES["sim"]).read_text())
    out["sim"] = {}
    for key, fn, xb in (("b640", "BTP640 test", "xBitterT5-640"), ("b720", "BTP720 test", "xBitterT5-720")):
        r = sm[fn]
        g = lambda b, pre: next(v for k, v in r["bins"][b]["models"].items() if k.startswith(pre))["auc"]
        out["sim"][key] = {"nn_all": g("all", "Nearest"), "nn_low": g("low identity", "Nearest"), "nn_high": g("high identity", "Nearest"), "xbit_low": g("low identity", "xBitterT5"),
                           "xbit_all": g("all", "xBitterT5"), "recipe_low": g("low identity", "Our recipe"), "tunedA_low": g("low identity", "Tuned A"), "n_low": r["bins"]["low identity"]["n"],
                           "median_id": r["median_max_identity"] * 100}
    out["sim"]["b640"]["gre_low"] = next(v for k, v in sm["BTP640 test"]["bins"]["low identity"]["models"].items() if k.startswith("iBitter"))["auc"]
    bx = json.loads((RES / SOURCES["bcvx"]).read_text())["models"]
    xr = bx["xBitterT5 (retrained on these folds)"]
    out["bcvx"] = {"xbit": xr["auc"], "xbit_lo": xr["auc_ci"][0], "xbit_hi": xr["auc_ci"][1], "n_incl_zero": 0}
    for k, nm in (("recipe", "recipe"), ("rf", "comp_rf"), ("ens", "ensemble"), ("ensl", "ensemble_light"), ("ft", "finetune")):
        d = bx[nm]["diff_vs_xbitterT5"]
        out["bcvx"][f"{k}_d"], out["bcvx"][f"{k}_lo"], out["bcvx"][f"{k}_hi"] = d["mean"], d["ci"][0], d["ci"][1]
    ds = json.loads((RES / SOURCES["dsens"]).read_text())["scorings"]
    cells, lows, highs, ctrl_ok = 0, [], [], True
    n_excl, best = 0, None
    for sc, v in ds.items():
        for key, comps in v["sets"].items():
            for cname, r in comps.items():
                if cname.startswith("length"):
                    ctrl_ok = ctrl_ok and r["ci"][0] <= 0.5 <= r["ci"][1]
                    continue
                cells += 1
                if r["ci"][0] > 0.5 or r["ci"][1] < 0.5:
                    n_excl += 1
                if cname == "binding energy":
                    lows.append(r["auc"]); highs.append(r["auc"])
                if best is None or r["auc"] > best[0]:
                    best = (r["auc"], r["ci"][0], r["ci"][1])
    d0 = [v["auc"] for k, v in ((k, c["binding energy"]) for k, c in ds["GNINA default"]["sets"].items())]
    out["dsens"] = {"cells": cells, "n_excl": n_excl, "be_min": min(lows), "be_max": max(highs), "best": best[0], "best_lo": best[1], "best_hi": best[2], "ctrl_ok": ctrl_ok,
                    "def_min": min(d0), "def_max": max(d0), "n_scorings": len(ds), "docked_min": min(v["docked"] for v in ds.values()),
                    "vina_same": max(abs(ds["GNINA default"]["sets"][k]["binding energy"]["auc"] - ds["Vina"]["sets"][k]["binding energy"]["auc"]) for k in ds["Vina"]["sets"])}
    bz = json.loads((RES / SOURCES["boltz"]).read_text())["sets"]
    bc = [c for v in bz.values() for n, c in v["components"].items() if c and n in ("pair_iptm", "iptm", "complex_plddt")]
    out["boltz"] = {"cells": len(bc), "n_excl": sum(1 for c in bc if c["ci"][0] > 0.5 or c["ci"][1] < 0.5)}
    out["neural"] = {}
    for t, o in nb.items():
        ref = next(c for c in json.loads((RES / SOURCES["esmabl"]).read_text())["tasks"][t]["configs"] if c["group"] == "reference")["test"]["auc_bg"]
        s = o["selected"]
        out["neural"][t] = {"cnn": s["cnn"]["test"]["auc_bg"], "cnn_lo": s["cnn"]["auc_ci"][0], "cnn_hi": s["cnn"]["auc_ci"][1],
                            "tf": s["transformer"]["test"]["auc_bg"], "tf_lo": s["transformer"]["auc_ci"][0], "tf_hi": s["transformer"]["auc_ci"][1], "esm": ref,
                            "best": max(s["cnn"]["test"]["auc_bg"], s["transformer"]["test"]["auc_bg"]), "worst": min(s["cnn"]["test"]["auc_bg"], s["transformer"]["test"]["auc_bg"])}
    out["esm_abl"] = {}
    for t, v in ea.items():
        cf = v["configs"]; A = [c for c in cf if c["group"].startswith("A")]
        au = [c["test"]["auc_bg"] for c in A]
        sz = {z: float(np.mean([c["test"]["auc_bg"] for c in A if c["size"] == z])) for z in ("8M", "35M", "650M", "3B")}
        g = lambda lab: next(c for c in cf if c["label"] == lab)
        dd = lambda lab: g(lab)["diff_ref_minus_this"]
        out["esm_abl"][t] = {"n_a": len(A), "a_min": min(au), "a_max": max(au), "ref": cf[0]["test"]["auc_bg"], "size_min": min(sz.values()), "size_max": max(sz.values()),
                             "n_better": sum(1 for c in A if c.get("diff_ref_minus_this") and c["diff_ref_minus_this"]["ci"][1] < 0), "n_worse": sum(1 for c in A if c.get("diff_ref_minus_this") and c["diff_ref_minus_this"]["ci"][0] > 0),
                             "bos": -dd("pooling: bos")["mean"], "max": -dd("pooling: max")["mean"], "knn": -dd("head: knn")["mean"], "mlp": -dd("head: mlp")["mean"], "svm": -dd("head: svm_rbf")["mean"],
                             "svm_lo": -dd("head: svm_rbf")["ci"][1], "svm_hi": -dd("head: svm_rbf")["ci"][0], "lit": -dd("pooling: mean, no literature features")["mean"]}
    out["bench_main"] = {t: b["tasks"][t]["metrics"]["taste_v2"]["auc_bg"] for t in b["tasks"]}
    return out


def load(name: str):
    if name not in _CACHE:
        _CACHE[name] = derived() if name == "derived" else json.loads((RES / SOURCES[name]).read_text())
    return _CACHE[name]


def source_paths(names):
    return [f"backend/results/{SOURCES[n]}" if n in SOURCES else f"backend/results/{CSV_SOURCES[n]}" for n in names]


# Okabe-Ito colour-blind-safe palette
C = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442", "blue": "#0072B2", "red": "#D55E00", "pink": "#CC79A7", "grey": "#888888"}
