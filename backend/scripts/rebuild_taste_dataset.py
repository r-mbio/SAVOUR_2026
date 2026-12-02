#!/usr/bin/env python
"""Rebuild a label-correct taste-peptide master table from the raw benchmark files.

Why: the earlier bulk import (analysis/clone_and_import_repos.py) ignored the label columns of the
benchmark repositories and kept every sequence as a positive. 716 sequences ended up as both
"umami" and "bitter", and hundreds of verified NEGATIVES were stored as positives. Here each raw
file is parsed with its own label semantics; every (sequence, task) gets votes from named sources,
and contradictions are dropped rather than guessed.

Output: data/peptides/taste_master.csv  (sequence, task, label, n_sources, sources)
        data/peptides/taste_master_report.json (counts, conflicts, per-source tallies)
"""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

BACKEND = Path(__file__).resolve().parent.parent
D = BACKEND / "data" / "peptides"
EXT = D / "external"
RAW = EXT / "raw"
SEED = BACKEND / "data" / "seed"
AA = set("ACDEFGHIKLMNPQRSTVWY")

votes = defaultdict(lambda: defaultdict(list))     # seq -> task -> [(label, source)]
tally = defaultdict(lambda: defaultdict(int))      # source -> "task:label" -> n


def clean(seq):
    s = "".join(str(seq).split())
    if any(c.islower() for c in s):      # lower case marks modified residues (g = gamma-Glu, p = pyroGlu; modules/peptides/modified.py): never a plain sequence
        return None
    s = s.upper()
    return s if 2 <= len(s) <= 40 and set(s) <= AA else None


def vote(seq, task, label, source):
    s = clean(seq)
    if s is None:
        return
    votes[s][task].append((int(label), source))
    tally[source][f"{task}:{int(label)}"] += 1


def fasta_pairs(path):
    head = None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            head = line[1:]
        elif line and head is not None:
            yield head, line
            head = None


# ── umami ───────────────────────────────────────────────────────────────────
for f in ("umamitrain_label.csv", "umamitest_label.csv"):
    for r in csv.DictReader(open(RAW / "gcforest" / f)):
        vote(r["sequence"], "umami", r["label"], "gcforest")
for h, s in fasta_pairs(RAW / "gcforest" / "Test_Length.fasta"):
    vote(s, "umami", 1 if h.startswith("postive") else 0, "gcforest")
for h, s in fasta_pairs(RAW / "gcforest" / "Test_Novel.fasta"):
    vote(s, "umami", 1 if h.startswith("postive") else 0, "gcforest")
for f in ("iUmami_train-positive.txt", "iUmami_test-positive.txt"):
    for line in open(EXT / f):
        vote(line.strip(), "umami", 1, "iumami_scm")
for f in ("iUmami_train-negative.txt", "iUmami_test-negative.txt"):
    for line in open(EXT / f):
        vote(line.strip(), "umami", 0, "iumami_scm")
for f in ("Umami_training_dataset.csv", "Umami_testing_dataset.csv"):
    p = RAW / "conglb" / "b4" / f
    cols = list(csv.DictReader(open(p)))
    for r in cols:
        seq = r.get("SEQUENCE") or r.get("Sequence") or r.get("sequence")
        taste = (r.get("TASTE") or r.get("Taste") or r.get("taste") or "").lower()
        if seq and taste in ("umami", "non-umami"):
            vote(seq, "umami", 1 if taste == "umami" else 0, "umami_b4")
for h, s in fasta_pairs(RAW / "conglb" / "b1" / "UmamiPeptides.test.fasta"):
    vote(s, "umami", h.split("|")[-1], "umami_b1")

# ── bitter ──────────────────────────────────────────────────────────────────
for f in ("train.csv", "val.csv", "test.csv", "test235.csv", "val128.csv", "train512.csv"):
    for r in csv.DictReader(open(RAW / "conglb" / f)):
        lab = r.get("taste", r.get("bitter"))
        vote(r["seq"], "bitter", lab, "conglb")
for h, s in fasta_pairs(RAW / "conglb" / "b1" / "BitterPeptide.train.fasta"):
    vote(s, "bitter", h.split("|")[-1], "conglb")
for r in csv.DictReader(open(RAW / "conglb" / "b2" / "bitter.csv")):
    vote(r["Peptide sequence"], "bitter", 1, "bitterdb_conglb")
for r in csv.DictReader(open(RAW / "bitterpep_gcn" / "labels.csv")):
    vote(r["desc"], "bitter", r["label"], "bitterpep_gcn")
for r in csv.DictReader(open(RAW / "bipe" / "00_bitter_peps_data.csv")):
    vote(r["sequence"], "bitter", 1, "bipe")
for f, lab in (("iBitter_train-positive.fasta", 1), ("iBitter_test-positive.fasta", 1),
               ("iBitter_train-negative.fasta", 0), ("iBitter_test-negative.fasta", 0)):
    for h, s in fasta_pairs(EXT / f):
        vote(s, "bitter", lab, "ibitter_scm")

# ── multi-taste positives (TastePeptidesDB-style single/multi taste table) ──
for r in csv.DictReader(open(RAW / "conglb" / "b3" / "All_Taste_Peptides_with_single_taste.csv")):
    for t in (x.strip().lower() for x in r["Taste"].split(",")):
        if t in ("umami", "bitter", "sweet", "kokumi"):
            vote(r["PepName"], t, 1, "tastedb_b3")

# ── TastePepAI header code: [sour, sweet, bitter, salty, umami] ─────────────
for h, s in fasta_pairs(RAW / "tastepepai" / "Input_taste_peptides.fasta"):
    if len(h) == 5:
        if h[1] == "1": vote(s, "sweet", 1, "tastepepai")
        if h[2] == "1": vote(s, "bitter", 1, "tastepepai")
        if h[4] == "1": vote(s, "umami", 1, "tastepepai")

# ── curated seed tables ─────────────────────────────────────────────────────
# kokumi: all rows except parse artefacts (words copied out of the source/reference columns)
words = set()
for fn in SEED.glob("known_*_peptides*.csv"):
    for r in csv.DictReader(open(fn)):
        for col in ("source", "reference"):
            for w in "".join(c if c.isalpha() else " " for c in (r.get(col) or "")).upper().split():
                if len(w) >= 5:
                    words.add(w)
for r in csv.DictReader(open(SEED / "known_kokumi_peptides.csv")):
    s = clean(r["sequence"])
    if s and s not in words:
        vote(s, "kokumi", 1, "seed_kokumi")
# sweet: TastePepMap / BIOPEP table, whose binary columns also assert other tastes
for fn in ("known_sweet_peptides.csv", "known_sweet_peptides_biopep.csv"):
    for r in csv.DictReader(open(SEED / fn)):
        vote(r["sequence"], "sweet", 1, "seed_sweet")
        for t in ("kokumi", "umami", "bitter"):
            if str(r.get(t, "0")).strip() in ("1", "1.0"):
                vote(r["sequence"], t, 1, "tastepepmap")
# umami / bitter seed rows that carry a literature reference (not a bulk GitHub import)
for fn, task in (("known_umami_peptides.csv", "umami"), ("known_bitter_peptides.csv", "bitter")):
    for r in csv.DictReader(open(SEED / fn)):
        src, ref = (r.get("source") or "").strip(), (r.get("reference") or "").strip()
        if ref and not src.startswith("http"):
            vote(r["sequence"], task, 1, f"literature:{ref[:30]}")

# staged extra sources (BIOPEP, partner data, assay results): written by scripts/ingest_labels.py
for fn in sorted((D / "external" / "extra").glob("*.csv")):
    for r in csv.DictReader(open(fn)):
        vote(r["sequence"], r["task"], r["label"], r["source"][:40])

# modified peptides (gamma-Glu, pyroGlu; notation in modules/peptides/modified.py): cannot be embedded by ESM-2, so they are kept in their own table
sys.path.insert(0, str(BACKEND))
from modules.peptides import modified as MOD  # noqa: E402
mod_rows = {}
for fn in [SEED / "known_modified_kokumi.csv"] + sorted((D / "external" / "extra").glob("*.csv")):
    if not fn.exists():
        continue
    for r in csv.DictReader(open(fn)):
        q = r.get("sequence", "").strip()
        if MOD.valid(q):
            task = r.get("task") or "kokumi"
            lab = r.get("label")
            lab = 1 if lab in (None, "", "kokumi", "1") else int(lab) if str(lab).isdigit() else 1
            mod_rows.setdefault((q, task), set()).add((lab, (r.get("source") or r.get("reference") or fn.stem)[:40]))
with open(D / "taste_modified.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["sequence", "task", "label", "sources", "smiles"])
    for (q, task), vs in sorted(mod_rows.items()):
        labs = {l for l, _ in vs}
        if len(labs) == 1:
            w.writerow([q, task, labs.pop(), ";".join(sorted({s_ for _, s_ in vs})), MOD.to_smiles(q)])

# ── resolve ─────────────────────────────────────────────────────────────────
rows, conflicts = [], []
for seq, per_task in votes.items():
    for task, vs in per_task.items():
        pos = sorted({s for l, s in vs if l == 1})
        neg = sorted({s for l, s in vs if l == 0})
        if pos and neg:
            conflicts.append((seq, task, pos, neg))
            continue
        rows.append((seq, task, 1 if pos else 0, len(pos or neg), ";".join(pos or neg)))
rows.sort()
with open(D / "taste_master.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["sequence", "task", "label", "n_sources", "sources"])
    w.writerows(rows)

summary = {}
for task in ("kokumi", "umami", "bitter", "sweet"):
    summary[task] = {"positives": sum(1 for r in rows if r[1] == task and r[2] == 1),
                     "negatives": sum(1 for r in rows if r[1] == task and r[2] == 0),
                     "conflicts_dropped": sum(1 for c in conflicts if c[1] == task)}
(D / "taste_master_report.json").write_text(json.dumps(
    {"summary": summary, "sources": {k: dict(v) for k, v in tally.items()},
     "conflict_examples": [{"seq": c[0], "task": c[1], "pos": c[2], "neg": c[3]} for c in conflicts[:25]]}, indent=2))
print(json.dumps(summary, indent=2))
