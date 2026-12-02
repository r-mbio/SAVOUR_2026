#!/usr/bin/env python3
# DEPRECATED — DO NOT USE FOR TRAINING DATA.
# This importer ignores the label columns of the benchmark repositories and keeps every sequence it finds as a
# positive, including the benchmarks' NEGATIVE splits (this produced ~600 mislabelled bitter/umami "positives" and 716
# sequences labelled both umami and bitter). Use scripts/rebuild_taste_dataset.py, which parses each file's own labels.
from pathlib import Path
import subprocess
import shutil
import csv
import re
import pandas as pd

ROOT = Path(__file__).resolve().parents[4]
TMP = ROOT / 'tmp_repos'
TMP.mkdir(exist_ok=True)
OUT = ROOT / 'backend' / 'data' / 'peptides' / 'analysis' / 'imported_external.csv'
AA_SET = set(list('ACDEFGHIKLMNPQRSTVWY'))

REPOS = [
    'https://github.com/Tommylegend2021/Umami-gcForest',
    'https://github.com/Umami-TD/Umami_TD',
    'https://github.com/DiPizio-Lab/BitterPep-GCN',
    'https://github.com/conglb/bitterness-of-peptide',
    'https://github.com/leleshidawang/BIPE',
    'https://github.com/Huzzi-beep/Bitter-Peptide-Prediction-Benchmark',
    'https://github.com/leleshidawang/TastepepAI',
    'https://github.com/peptastepredictor/Pep-Taste-Predictor',
    'https://github.com/igem-rec-chennai/PeptideTastePredictor',
    'https://github.com/mpraveen2302-dotcom/FlavourSeq',
    'https://github.com/frgoe003/Flavor-Analysis-and-Recognition-Transformer'
]


def git_clone(url):
    name = url.rstrip('/').split('/')[-2] + '__' + url.rstrip('/').split('/')[-1]
    dest = TMP / name
    if dest.exists():
        print('Already cloned', name)
        return dest
    subprocess.check_call(['git','clone',url,str(dest)])
    return dest


def is_valid_peptide(seq):
    if not seq or not isinstance(seq, str):
        return False
    s = seq.strip().upper()
    if len(s) < 2:
        return False
    return all(ch in AA_SET for ch in s)


def extract_from_csv(path):
    try:
        df = pd.read_csv(path, dtype=str, low_memory=False)
    except Exception:
        try:
            df = pd.read_csv(path, sep='\t', dtype=str, low_memory=False)
        except Exception:
            return []
    return extract_seqs_from_df(df)


def extract_from_xlsx(path):
    try:
        df = pd.read_excel(path)
    except Exception:
        return []
    return extract_seqs_from_df(df)


def extract_from_fasta(path):
    seqs = []
    with open(path) as fh:
        s = ''
        for line in fh:
            line=line.strip()
            if line.startswith('>'):
                if s:
                    if is_valid_peptide(s): seqs.append(s.upper())
                    s=''
            else:
                s += line
        if s and is_valid_peptide(s): seqs.append(s.upper())
    return seqs


def extract_seqs_from_df(df):
    cols = [c.lower() for c in df.columns]
    candidates = []
    for candidate in ['sequence','seq','peptide','name','peptide_sequence','peptide_seq','smiles']:
        if candidate in cols:
            c = df.columns[cols.index(candidate)]
            vals = df[c].astype(str).str.strip()
            for v in vals:
                if isinstance(v,str) and re.match(r'^[A-Za-z]{1,50}$', v):
                    if is_valid_peptide(v): candidates.append(v.upper())
    if candidates:
        return candidates
    # fallback: scan all columns for letter-only short strings
    for c in df.columns:
        for v in df[c].astype(str).astype(str).str.strip():
            if re.match(r'^[A-Za-z]{2,50}$', v) and is_valid_peptide(v):
                candidates.append(v.upper())
    return list(set(candidates))


def scan_repo(repo_path, repo_url):
    results = []
    for p in repo_path.rglob('*'):
        if p.is_file():
            ext = p.suffix.lower()
            try:
                if ext in ['.csv','.tsv']:
                    seqs = extract_from_csv(p)
                elif ext in ['.xlsx','.xls']:
                    seqs = extract_from_xlsx(p)
                elif ext in ['.fa','.fasta']:
                    seqs = extract_from_fasta(p)
                elif ext in ['.txt']:
                    seqs = extract_from_fasta(p)
                else:
                    continue
            except Exception as e:
                print('Error reading', p, e)
                continue
            for s in seqs:
                results.append({'sequence':s,'source_repo':repo_url,'filename':str(p.relative_to(repo_path))})
    return results


def infer_label_from_repo(repo_url):
    u = repo_url.lower()
    if 'umami' in u:
        return 'umami'
    if 'kokumi' in u:
        return 'kokumi'
    if 'bitter' in u or 'bitterness' in u:
        return 'bitter'
    return ''


def write_imported(rows):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=['sequence','label','source_repo','filename'])
        writer.writeheader()
        for r in rows:
            writer.writerow(r)
    print('Wrote', OUT)


def merge_into_seed(rows):
    # add sequences with inferred labels into seed CSVs
    seed_dir = ROOT / 'backend' / 'data' / 'seed'
    import csv as _csv
    # load existing seeds
    seeds = {
        'umami': seed_dir / 'known_umami_peptides.csv',
        'bitter': seed_dir / 'known_bitter_peptides.csv',
        'kokumi': seed_dir / 'known_kokumi_peptides.csv'
    }
    existing = {k:set() for k in seeds}
    headers = {}
    for k,p in seeds.items():
        if p.exists():
            with open(p,newline='') as fh:
                r = _csv.DictReader(fh)
                headers[k]=r.fieldnames
                for row in r:
                    seq = row.get('sequence','').strip().upper()
                    if seq: existing[k].add(seq)
        else:
            headers[k]=['sequence','label','source','reference']
    added_counts = {k:0 for k in seeds}
    # append new sequences
    for lbl in ['umami','bitter','kokumi']:
        p = seeds[lbl]
        rows_lbl = [r for r in rows if r['label']==lbl]
        if not rows_lbl:
            continue
        # read existing rows
        existing_rows = []
        if p.exists():
            with open(p,newline='') as fh:
                r = _csv.DictReader(fh)
                headers[lbl]=r.fieldnames
                for row in r:
                    existing_rows.append(row)
        # add new unique
        for r in rows_lbl:
            s = r['sequence']
            if s not in existing[lbl]:
                newrow = {h:'' for h in headers[lbl]}
                newrow['sequence']=s
                if 'label' in headers[lbl]:
                    newrow['label']=lbl
                if 'source' in headers[lbl]:
                    newrow['source']=r['source_repo']
                existing_rows.append(newrow)
                existing[lbl].add(s)
                added_counts[lbl]+=1
        # write back
        with open(p,'w',newline='') as fh:
            writer = _csv.DictWriter(fh, fieldnames=headers[lbl])
            writer.writeheader()
            for row in existing_rows:
                writer.writerow(row)
    print('Merged into seeds, added counts:', added_counts)
    return added_counts


def main():
    all_rows = []
    for url in REPOS:
        try:
            repo_path = git_clone(url)
        except Exception as e:
            print('Failed to clone', url, e)
            continue
        label = infer_label_from_repo(url)
        rows = scan_repo(repo_path, url)
        for r in rows:
            r['label'] = label
        print('Found', len(rows), 'sequences in', url)
        all_rows.extend(rows)
    # deduplicate
    uniq = {}
    for r in all_rows:
        seq = r['sequence']
        if seq not in uniq:
            uniq[seq]=r
    rows = [ {'sequence':s,'label':uniq[s].get('label',''),'source_repo':uniq[s].get('source_repo',''),'filename':uniq[s].get('filename','')} for s in uniq]
    write_imported(rows)
    # merge labeled ones into seeds
    merge_into_seed(rows)
    # rebuild combined and plots
    subprocess.check_call(['python3', str(ROOT / 'backend' / 'models' / 'transformer_peptide' / 'build_dataset.py')])
    subprocess.check_call(['python3', str(ROOT / 'backend' / 'data' / 'peptides' / 'analysis' / 'plot_dataset_distribution.py')])

if __name__=='__main__':
    main()
