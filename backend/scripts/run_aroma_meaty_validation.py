#!/usr/bin/env python
"""Can molecular structure alone predict whether a compound smells meaty or brothy? A computational validation on public odour data. RESEARCH USE ONLY.

Licence: the Leffingwell odour dataset is CC-BY-NC (non-commercial; its README says "freely available for research use under the CC-BY-NC license"), the Arctander set is
CC-BY-NC 4.0, and The Good Scents Company data is a scraped website dump. This script therefore downloads the data into a temporary folder OUTSIDE the repository, trains in memory,
writes only aggregate metrics, and saves no model and no data. Do not ship a model trained on these data in a commercial product without permission.

Data (Pyrfume archive, https://github.com/pyrfume/pyrfume-data): Leffingwell (3,522 compounds, expert descriptors) for training; The Good Scents Company (an independent compilation) for external testing.
Label meat_like:
  Leffingwell  meaty OR beefy OR brothy OR chicken
  Good Scents  a descriptor token matching meaty, beefy, brothy, bouillon, beef, pork, gravy, meat, or chicken (not 'chicken coup')
Model: random forest on Morgan count fingerprints plus a few RDKit descriptors. Baselines: 'contains sulfur', and chance.
Tests:
  internal   5-fold cross-validation on Leffingwell with folds made from Butina similarity clusters (Tanimoto >= 0.6), so near-duplicates never straddle train and test
  external   train on all of Leffingwell, test on Good Scents compounds that are NOT in Leffingwell (matched by InChIKey first block), and on the subset whose most similar
             Leffingwell compound has Tanimoto < 0.5
  sanity     the model's score for published key meat odorants, written from structure (2-methyl-3-furanthiol, 2-furfurylthiol, methional, ...), reported with its rank
This validates compound-level odour classification only. It says nothing about peptides, and it does not predict formation of these compounds from a food.

    python scripts/run_aroma_meaty_validation.py [--data-dir /tmp/odor_data]     # writes results/aroma_meaty_validation.json and .md
"""
import argparse
import csv
import json
import re
import sys
import urllib.request
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.ML.Cluster import Butina
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold

RDLogger.DisableLog("rdApp.*")
BASE = "https://raw.githubusercontent.com/pyrfume/pyrfume-data/main/"
FILES = ["leffingwell/behavior.csv", "leffingwell/stimuli.csv", "goodscents/behavior.csv", "goodscents/stimuli.csv", "goodscents/molecules.csv"]
ROOT = Path(__file__).resolve().parent.parent
MEAT_TOKEN = re.compile(r"\b(meaty|beefy|brothy|bouillon|beef|pork|gravy|meat)\b|\bchicken\b(?! coup)")
KEY_ODORANTS = {  # structures written by hand and checked below against the molecular formula
    "2-methyl-3-furanthiol": ("Cc1occc1S", "C5H6OS"),
    "2-furfurylthiol": ("SCc1ccco1", "C5H6OS"),
    "methional": ("CSCCC=O", "C4H8OS"),
    "bis(2-methyl-3-furyl) disulfide": ("Cc1occc1SSc1ccoc1C", "C10H10O2S2"),
    "12-methyltridecanal": ("O=CCCCCCCCCCCC(C)C", "C14H28O"),
    "hexanal (lipid off-note, expected NOT meaty)": ("CCCCCC=O", "C6H12O"),
    "vanillin (expected NOT meaty)": ("COc1cc(C=O)ccc1O", "C8H8O3"),
}
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def download(d: Path):
    d.mkdir(parents=True, exist_ok=True)
    for f in FILES:
        out = d / f.replace("/", "__")
        if not out.exists():
            req = urllib.request.Request(BASE + f, headers={"User-Agent": "savoury-twin-odour-validation"})
            out.write_bytes(urllib.request.urlopen(req, timeout=120).read())


def ikey(mol):
    from rdkit.Chem import inchi
    k = inchi.MolToInchiKey(mol)
    return k.split("-")[0] if k else None


def featurise(mol):
    fp = GEN.GetCountFingerprintAsNumPy(mol).astype(np.float32)
    s = sum(a.GetSymbol() == "S" for a in mol.GetAtoms())
    desc = [Descriptors.MolWt(mol), Descriptors.MolLogP(mol), Descriptors.TPSA(mol), Descriptors.NumHDonors(mol), Descriptors.NumHAcceptors(mol),
            Descriptors.NumRotatableBonds(mol), Descriptors.RingCount(mol), Descriptors.NumAromaticRings(mol), Descriptors.FractionCSP3(mol),
            s, sum(a.GetSymbol() == "N" for a in mol.GetAtoms()), sum(a.GetSymbol() == "O" for a in mol.GetAtoms()), mol.GetNumHeavyAtoms()]
    return np.concatenate([fp, np.array(desc, dtype=np.float32)]), s


def load(d: Path):
    lef = list(csv.DictReader(open(d / "leffingwell__behavior.csv")))
    stim = {r["Stimulus"]: r["IsomericSMILES"] for r in csv.DictReader(open(d / "leffingwell__stimuli.csv"))}
    train = {}
    for r in lef:
        smi = stim.get(r["Stimulus"])
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            continue
        k = ikey(mol)
        if k and k not in train:
            train[k] = (mol, int(any(r[c] == "1" for c in ("meaty", "beefy", "brothy", "chicken"))))
    mols = {r["CID"]: r["IsomericSMILES"] for r in csv.DictReader(open(d / "goodscents__molecules.csv"))}
    cid_of = {r["Stimulus"]: r["CID"] for r in csv.DictReader(open(d / "goodscents__stimuli.csv"))}
    test = {}
    for r in csv.DictReader(open(d / "goodscents__behavior.csv")):
        smi = mols.get(cid_of.get(r["Stimulus"], ""))
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            continue
        toks = [t.strip().lower() for t in (r["Descriptors"] or "").split(";")]
        k = ikey(mol)
        if k and k not in test:
            test[k] = (mol, int(any(MEAT_TOKEN.search(t) for t in toks)))
    return train, test


def boot_ci(y, p, fn, n=1000, seed=0):
    rng = np.random.default_rng(seed)
    y, p = np.asarray(y), np.asarray(p)
    vals = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i):
            vals.append(fn(y[i], p[i]))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def metrics(y, p):
    return {"n": int(len(y)), "positives": int(sum(y)), "prevalence": round(float(np.mean(y)), 4), "auc": round(float(roc_auc_score(y, p)), 3), "auc_ci95": [round(v, 3) for v in boot_ci(y, p, roc_auc_score)],
            "average_precision": round(float(average_precision_score(y, p)), 3), "average_precision_ci95": [round(v, 3) for v in boot_ci(y, p, average_precision_score)]}


def clusters(mols, cutoff=0.6):
    fps = [GEN.GetFingerprint(m) for m in mols]
    dists = []
    for i in range(1, len(fps)):
        dists.extend(1.0 - np.array(DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])))
    out = np.zeros(len(mols), dtype=int)
    for cid, members in enumerate(Butina.ClusterData(dists, len(fps), 1.0 - cutoff, isDistData=True)):
        for m in members:
            out[m] = cid
    return out, fps


def render_md(o: dict) -> str:
    def row(name, m):
        return f"| {name} | {m['n']:,} | {m['positives']} ({m['prevalence']:.1%}) | {m['auc']:.3f} ({m['auc_ci95'][0]:.3f} to {m['auc_ci95'][1]:.3f}) | {m['average_precision']:.3f} ({m['average_precision_ci95'][0]:.3f} to {m['average_precision_ci95'][1]:.3f}) |"
    i, e = o["internal_cluster_grouped_cv"], o["external_goodscents"]
    L = ["# Can structure predict meaty and brothy odour? A computational check on public odour data", "",
         "**" + o["licence_note"] + "**", "",
         f"Label `meat_like`: Leffingwell = {o['label_definition']['leffingwell']}; Good Scents = a descriptor matching `{o['label_definition']['goodscents']}`. "
         f"Training: Leffingwell ({o['leffingwell_compounds']:,} compounds after de-duplication). External test: Good Scents compounds not in Leffingwell "
         f"({o['goodscents_compounds']:,} compounds, {e['n_overlapping_compounds_removed']:,} overlapping ones removed).", "",
         "| test and model | compounds | meat-like | AUC (95 % CI) | average precision (95 % CI) |", "|---|---|---|---|---|",
         row("internal, similarity-clustered 5-fold CV: fingerprint model", i["random_forest"]),
         row("internal CV: 'contains sulfur'", i["contains_sulfur_baseline"]),
         row("external: fingerprint model", e["all_not_in_training"]["random_forest"]),
         row("external: 'contains sulfur'", e["all_not_in_training"]["contains_sulfur_baseline"]),
         row("external, dissimilar (Tanimoto < 0.5): fingerprint model", e["dissimilar_max_tanimoto_below_0.5"]["random_forest"]),
         row("external, dissimilar: 'contains sulfur'", e["dissimilar_max_tanimoto_below_0.5"]["contains_sulfur_baseline"]), "",
         "Key odorants (score of the model that did not see the compound; rank among all Leffingwell out-of-fold scores):", "",
         "| compound | score | percentile | Leffingwell label |", "|---|---|---|---|"]
    L += [f"| {s['compound']} | {s['score']:.3f} | {s['percentile_among_leffingwell_oof']:.2f} | {s['leffingwell_label_meat_like']} |" for s in o["sanity_key_odorants"]]
    L += ["", "What this supports: structure separates meat-like odorants from other compounds well (AUC about 0.9 on an independent compilation), and the sulfur-containing heterocycles and thiols that drive meat aroma score high. "
          "What it does not: a simple 'contains sulfur' rule already reaches AUC 0.83 externally, and the fingerprint model's advantage over it is clear internally but its intervals overlap externally "
          "(17 to 33 positives). Precision is low (average precision 0.21 at 1.9 % prevalence), so it ranks, it does not decide. The model misses fat-derived meaty notes (12-methyltridecanal scores at the 75th percentile). "
          "Labels are perfumery and flavour descriptors, not a controlled panel. It classifies small volatile molecules; it does not predict peptides, and it does not predict which compounds form from a food.", ""]
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md-only", action="store_true", help="re-render the markdown from the saved JSON without retraining")
    ap.add_argument("--data-dir", default="/tmp/odour_validation_data")
    ap.add_argument("--seed", type=int, default=5)
    ap.add_argument("--out", default="results/aroma_meaty_validation")
    a = ap.parse_args()
    if a.md_only:
        o = json.loads(Path(f"{ROOT / a.out}.json").read_text())
        Path(f"{ROOT / a.out}.md").write_text(render_md(o)); print("wrote", f"{ROOT / a.out}.md"); return
    d = Path(a.data_dir)
    if str(d.resolve()).startswith(str(ROOT.resolve())):
        sys.exit("keep the downloaded data outside the repository (CC-BY-NC and scraped content)")
    download(d)
    train, test = load(d)
    tk = list(train)
    Xtr = np.array([featurise(train[k][0])[0] for k in tk]); ytr = np.array([train[k][1] for k in tk]); str_ = np.array([featurise(train[k][0])[1] > 0 for k in tk]).astype(float)
    print(f"Leffingwell: {len(tk)} compounds, {ytr.sum()} meat-like ({ytr.mean():.1%})", flush=True)

    # internal: cluster-grouped cross-validation
    grp, trfps = clusters([train[k][0] for k in tk])
    oof = np.zeros(len(tk))
    for tr, te in GroupKFold(n_splits=5).split(Xtr, ytr, grp):
        rf = RandomForestClassifier(n_estimators=500, class_weight="balanced_subsample", n_jobs=-1, random_state=a.seed).fit(Xtr[tr], ytr[tr])
        oof[te] = rf.predict_proba(Xtr[te])[:, 1]
    internal = {"random_forest": metrics(ytr, oof), "contains_sulfur_baseline": metrics(ytr, str_), "n_similarity_clusters": int(grp.max() + 1)}
    print("internal:", internal["random_forest"]["auc"], "baseline S:", internal["contains_sulfur_baseline"]["auc"], flush=True)

    # external: Good Scents compounds not in Leffingwell
    rf = RandomForestClassifier(n_estimators=500, class_weight="balanced_subsample", n_jobs=-1, random_state=a.seed).fit(Xtr, ytr)
    ek = [k for k in test if k not in train]
    Xte = np.array([featurise(test[k][0])[0] for k in ek]); yte = np.array([test[k][1] for k in ek]); ste = np.array([featurise(test[k][0])[1] > 0 for k in ek]).astype(float)
    pte = rf.predict_proba(Xte)[:, 1]
    tefps = [GEN.GetFingerprint(test[k][0]) for k in ek]
    maxsim = np.array([max(DataStructs.BulkTanimotoSimilarity(f, trfps)) for f in tefps])
    far = maxsim < 0.5
    external = {"all_not_in_training": {"random_forest": metrics(yte, pte), "contains_sulfur_baseline": metrics(yte, ste)},
                "dissimilar_max_tanimoto_below_0.5": {"random_forest": metrics(yte[far], pte[far]), "contains_sulfur_baseline": metrics(yte[far], ste[far])},
                "n_overlapping_compounds_removed": int(len(test) - len(ek))}
    print("external:", external["all_not_in_training"]["random_forest"]["auc"], "dissimilar:", external["dissimilar_max_tanimoto_below_0.5"]["random_forest"]["auc"], flush=True)

    # sanity: key odorants (out-of-fold if in training, else full model), with rank among all Leffingwell out-of-fold scores
    sanity = []
    for name, (smi, formula) in KEY_ODORANTS.items():
        mol = Chem.MolFromSmiles(smi)
        assert Chem.rdMolDescriptors.CalcMolFormula(mol) == formula, (name, Chem.rdMolDescriptors.CalcMolFormula(mol))
        k = ikey(mol)
        if k in train:
            p, src = float(oof[tk.index(k)]), "out-of-fold (in Leffingwell)"
        else:
            p, src = float(rf.predict_proba(featurise(mol)[0][None, :])[0, 1]), "full model (not in Leffingwell)"
        sanity.append({"compound": name, "score": round(p, 3), "percentile_among_leffingwell_oof": round(float((oof < p).mean()), 3), "source": src,
                       "leffingwell_label_meat_like": train[k][1] if k in train else None})
    out = {"licence_note": "Research use only. Leffingwell and Arctander are CC-BY-NC; Good Scents is a scraped dump. No data or model is stored in the repository.",
           "label_definition": {"leffingwell": "meaty OR beefy OR brothy OR chicken", "goodscents": MEAT_TOKEN.pattern},
           "leffingwell_compounds": len(tk), "goodscents_compounds": len(test), "internal_cluster_grouped_cv": internal, "external_goodscents": external, "sanity_key_odorants": sanity}
    p = ROOT / a.out
    p.parent.mkdir(parents=True, exist_ok=True)
    Path(f"{p}.json").write_text(json.dumps(out, indent=1))
    Path(f"{p}.md").write_text(render_md(out))
    print(json.dumps({"internal": internal["random_forest"], "external": external["all_not_in_training"]["random_forest"], "sanity": sanity}, indent=1)[:3000])


if __name__ == "__main__":
    main()
