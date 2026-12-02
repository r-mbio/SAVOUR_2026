"""The human taste and oral-sensation receptor targets this project treats as in scope, with what each one senses and how it can be modelled.

mechanism   what kind of molecular event the receptor mediates, which decides the right model:
  gpcr_orthosteric   ligand binds an orthosteric pocket of a GPCR: docking into that pocket is meaningful
  gpcr_vft           venus-flytrap domain of a class-C GPCR (ligand binds the extracellular domain): docking into the domain
  channel_ligand     ion channel with a ligand site (blockers, agonists): docking possible but gating is not captured
  channel_ion        channel passing the tastant ion (Na+, H+): there is no ligand to dock; model by concentration, pH and flux
  scavenger          lipid-binding membrane protein: docking of fatty acids possible
  signalling         downstream signalling protein: not a tastant target, registered for completeness
Targets come from standard taste biology (receptor families named in the reviews); the accessions, structures and ligands are fetched from UniProt, RCSB and PubChem, not typed in."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple


@dataclass(frozen=True)
class Target:
    gene: str
    name: str
    modality: str            # umami | sweet | kokumi | bitter | salty | sour | fat | pungent | cooling | signalling
    mechanism: str
    note: str = ""
    controls: Tuple[str, ...] = ()       # PubChem names of known ligands used as positive controls (looked up, not typed as structures)


BITTER = ["TAS2R1", "TAS2R3", "TAS2R4", "TAS2R5", "TAS2R7", "TAS2R8", "TAS2R9", "TAS2R10", "TAS2R13", "TAS2R14", "TAS2R16", "TAS2R19", "TAS2R20",
          "TAS2R30", "TAS2R31", "TAS2R38", "TAS2R39", "TAS2R40", "TAS2R41", "TAS2R42", "TAS2R43", "TAS2R45", "TAS2R46", "TAS2R50", "TAS2R60"]

# positive controls by receptor (names are looked up in PubChem; only well-known agonists/antagonists the literature associates with the receptor)
CONTROLS: Dict[str, Tuple[str, ...]] = {
    "TAS2R14": ("flufenamic acid",), "TAS2R46": ("strychnine",), "TAS2R10": ("strychnine",), "TAS2R4": ("quinine",), "TAS2R38": ("phenylthiocarbamide", "propylthiouracil"),
    "TAS2R16": ("salicin",), "TAS2R43": ("aristolochic acid",), "TAS2R31": ("saccharin",), "TAS2R7": ("quinine",), "TAS2R39": ("epicatechin",), "TAS2R1": ("picrotoxinin",),
    "TAS2R8": ("denatonium benzoate",), "TAS2R13": ("denatonium benzoate",), "TAS2R5": ("cycloheximide",), "TAS2R9": ("ofloxacin",), "TAS2R19": ("quinine",), "TAS2R40": ("sodium benzoate",),
    "CASR": ("cinacalcet", "L-tryptophan", "L-phenylalanine"), "GPRC6A": ("L-ornithine", "L-arginine"), "TAS1R2": ("sucralose", "aspartame"), "TAS1R3": ("sucralose",),
    "TAS1R1": ("L-glutamic acid", "inosine monophosphate"), "GRM4": ("L-AP4",), "GRM1": ("glutamic acid",),
    "SCNN1A": ("amiloride",), "TRPV1": ("capsaicin",), "TRPA1": ("allyl isothiocyanate",), "TRPM8": ("menthol",),
    "FFAR4": ("TUG-891", "alpha-linolenic acid"), "FFAR1": ("TAK-875", "linoleic acid"), "CD36": ("oleic acid",), "OTOP1": ("zinc",),
}

TARGETS: List[Target] = (
    [Target("TAS1R1", "Taste receptor type 1 member 1 (umami, with TAS1R3)", "umami", "gpcr_vft", "human T1R1/T1R3 has no experimental structure; docking uses an ortholog proxy"),
     Target("TAS1R2", "Taste receptor type 1 member 2 (sweet, with TAS1R3)", "sweet", "gpcr_vft"),
     Target("TAS1R3", "Taste receptor type 1 member 3 (shared sweet/umami subunit)", "umami", "gpcr_vft"),
     Target("GRM1", "Metabotropic glutamate receptor 1 (candidate umami receptor)", "umami", "gpcr_vft", "candidate umami receptor in taste buds"),
     Target("GRM4", "Metabotropic glutamate receptor 4 (candidate umami receptor)", "umami", "gpcr_vft", "taste-variant of mGluR4 in rodents; candidate")]
    + [Target("CASR", "Extracellular calcium-sensing receptor (kokumi)", "kokumi", "gpcr_vft"),
       Target("GPRC6A", "G-protein coupled receptor family C group 6 member A (amino acids, kokumi candidate)", "kokumi", "gpcr_vft")]
    + [Target(g, f"Taste receptor type 2 member {g[5:]} (bitter)", "bitter", "gpcr_orthosteric") for g in BITTER]
    + [Target("SCNN1A", "Epithelial sodium channel alpha (salty, amiloride-sensitive)", "salty", "channel_ion", "ENaC is a heterotrimer or heterotetramer; Na+ passes the pore, amiloride blocks it"),
       Target("SCNN1B", "Epithelial sodium channel beta", "salty", "channel_ion"),
       Target("SCNN1G", "Epithelial sodium channel gamma", "salty", "channel_ion"),
       Target("SCNN1D", "Epithelial sodium channel delta", "salty", "channel_ion"),
       Target("OTOP1", "Proton channel otopetrin-1 (sour)", "sour", "channel_ion", "proton-selective channel in sour taste cells"),
       Target("PKD2L1", "Polycystic kidney disease 2-like 1 protein (sour candidate)", "sour", "channel_ion"),
       Target("PKD1L3", "Polycystic kidney disease protein 1-like 3 (sour candidate)", "sour", "channel_ion"),
       Target("ACCN2", "Acid-sensing ion channel 1 (sour candidate)", "sour", "channel_ion"),
       Target("ACCN3", "Acid-sensing ion channel 3 (sour candidate)", "sour", "channel_ion"),
       Target("CD36", "Platelet glycoprotein 4 / fatty acid translocase (fat)", "fat", "scavenger"),
       Target("FFAR4", "Free fatty acid receptor 4 / GPR120 (fat)", "fat", "gpcr_orthosteric"),
       Target("FFAR1", "Free fatty acid receptor 1 / GPR40 (fat)", "fat", "gpcr_orthosteric"),
       Target("TRPV1", "Transient receptor potential cation channel V1 (pungent, heat)", "pungent", "channel_ligand"),
       Target("TRPA1", "Transient receptor potential cation channel A1 (pungent)", "pungent", "channel_ligand"),
       Target("TRPM8", "Transient receptor potential cation channel M8 (cooling)", "cooling", "channel_ligand"),
       Target("TRPM5", "Transient receptor potential cation channel M5 (taste signalling)", "signalling", "signalling"),
       Target("GNAT3", "Guanine nucleotide-binding protein G(t) subunit alpha-3 / gustducin", "signalling", "signalling"),
       Target("PLCB2", "1-phosphatidylinositol 4,5-bisphosphate phosphodiesterase beta-2", "signalling", "signalling"),
       Target("ITPR3", "Inositol 1,4,5-trisphosphate receptor type 3", "signalling", "signalling"),
       Target("CALHM1", "Calcium homeostasis modulator 1 (ATP release)", "signalling", "signalling"),
       Target("CALHM3", "Calcium homeostasis modulator 3 (ATP release)", "signalling", "signalling")]
)
TARGETS = [Target(t.gene, t.name, t.modality, t.mechanism, t.note, CONTROLS.get(t.gene, ())) for t in TARGETS]
BY_GENE: Dict[str, Target] = {t.gene: t for t in TARGETS}
