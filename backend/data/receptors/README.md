# Receptor Structures

Primary receptor files used by the docking stack:

- `casr_binding_site.pdb`: human CaSR extracellular domain crystal structure from PDB `5K5S`.
- `t1r1_t1r3_binding_site.pdb`: closest experimental umami template available in PDB, `5X2M` (medaka fish T1r2a-T1r3 ligand-binding domains). Human TAS1R1/TAS1R3 full-length experimental data was not found in PDB during this check.
- `sweet_t1r2_t1r3` uses the same `5X2M` T1R2A-T1R3 ligand-binding-domain template as the repository sweet receptor proxy.
- `t2r_binding_site.pdb`: human bitter receptor template from PDB `8RQL` (TAS2R14).
- `t2r46_binding_site.pdb`: human bitter receptor alternative from PDB `7XP6` (TAS2R46).

Human AlphaFold fallbacks are stored under:

- `backend/data/structures/alphafold/AF-Q7RTX1-F1-model_v6.pdb`
- `backend/data/structures/alphafold/AF-Q7RTX0-F1-model_v6.pdb`

The docking wrapper resolves these local files through the receptor manifest in `backend/data/structures/receptors.json`.
