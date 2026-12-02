#!/usr/bin/env python
"""Build 'seed core' protein sets: proteins that are actually present in the mature seed, instead of a whole (mostly non-seed) proteome.

Raw input (data/proteins/seed_core_raw/<crop>.fasta) is the UniProt reviewed set returned by
  (taxonomy_id:<taxon>) AND reviewed:true AND (keyword:KW-0758 [seed storage] OR tissue specificity seed/endosperm/cotyledon OR protein name containing
  oleosin / trypsin inhibitor / lectin / agglutinin / lipoxygenase / late embryogenesis / albumin / globulin / glutelin / prolamin / gliadin / glutenin / zein /
  vicilin / legumin / glycinin / conglycinin / napin / amylase inhibitor)
(soy 3847, pea 3888, wheat 4565, rice 4530). Entries that matched on a broad term but are not seed proteins (kinases, hexokinases, starch-synthesis and
chloroplast enzymes, receptor kinases, transcription factors, stem glycoproteins, nodule lectin, ...) are removed by the exclusion lists below; O. sativa subsp. indica
entries duplicating japonica ones are dropped. The sets are a curated approximation of the seed protein complement, not a measured proteome.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW, OUT = ROOT / "data/proteins/seed_core_raw", ROOT / "data/proteins/seed_core"
EXCLUDE = {
    "soy": r"^(ITPK3|VSPA|VSPB|S25K)_",
    "pea": r"^(LECR|MTF1|LECN)_",
    "wheat": r"^(GLGL2|GLGS)_",
    "rice": r"^LOXC|^(?!GLU|GL19|GLB63|PRO|RA05|RAG1|RA16|AGI_|IBBR|OLEO|LEA|CUCIN|AI17|LOX|BP73|40)",
}


def main():
    OUT.mkdir(exist_ok=True)
    for crop, ex in EXCLUDE.items():
        keep, drop, seen = [], [], set()
        for block in (RAW / f"{crop}.fasta").read_text().split(">")[1:]:
            head = block.split("\n", 1)[0]
            entry = head.split("|")[2].split(" ")[0]
            if re.search(ex, entry):
                drop.append(entry); continue
            if "indica" in head:  # duplicates of japonica entries
                drop.append(entry); continue
            if entry in seen:
                continue
            seen.add(entry); keep.append(">" + block.rstrip("\n"))
        (OUT / f"{crop}.fasta").write_text("\n".join(keep) + "\n")
        print(f"{crop}: kept {len(keep)}, removed {len(drop)}")


if __name__ == "__main__":
    main()
