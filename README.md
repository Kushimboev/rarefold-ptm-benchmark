# RareFold_PTM — do structure predictors place post-translationally modified residues correctly?

A benchmark of how AI structure predictors place the side chains of post-translationally modified (PTM) residues,
measured against crystal structures released after every model's training cut-off, and of whether the models'
confidence reveals when the placement is wrong.

- **Preprint:** bioRxiv, DOI [10.64898/2026.11.26.769521](https://doi.org/10.64898/2026.11.26.769521)
- **Data package** (predictions, inputs, derived tables, code snapshot): Zenodo, all versions DOI [10.5281/zenodo.24490114](https://doi.org/10.5281/zenodo.24490114)

## What is measured
- **Models:** RareFold (49-letter alphabet), Boltz-2, Chai-1 and AlphaFold 3, with identical inputs: the same ColabFold
  MMseqs2 alignment for every chain, no templates, monomers, five diffusion samples from one seed (RareFold is deterministic),
  each model's own top-ranked sample analysed; four further seeds as a sampling check.
- **Hold-out set:** 176 PTM sites in X-ray structures (≤ 2.0 Å) released on or after 1 July 2025, with no pre-cutoff
  structure carrying the same modification at the same UniProt position. It is a census of the PDB, not a sample.
- **A model-free ruler** built from experiment alone: the crystal-to-crystal noise floor of the added atoms, the closest
  member of a pre-cutoff rotamer library (oracle) and the modal rotamer (model-free guess).
- **Controls:** neighbouring canonical side chains in the same prediction, the same site predicted with the parent residue,
  a steric-clash audit, the deposited electron density, and confidence (pLDDT) at residue and atom level.

All decision thresholds were written down before the corresponding numbers existed; `decision_rules.md` lists every rule
with the date it was fixed, and rules added after a measurement are marked post hoc.

## Layout
```
dataset/             census, verified hold-out sites, site QC, leakage annotation
benchmark/           per-site results for every model (results_*.tsv), summary tables and controls
supplement_tables/   the supporting-information tables as TSV
scripts/             the whole pipeline, numbered in run order:
  p0*–p2*            census, experimental pairs, noise floor, rotamer baselines, hold-out selection, inputs
  p3_, p4_, p9_, p13_  predictions: RareFold, Boltz-2, Chai-1, AlphaFold 3
  p5_analyse.py      per-site metrics for one model run (python3 scripts/p5_analyse.py <model>)
  p6b–p42            controls, confidence, sampling, density, sensitivity analyses and the supplement tables
patches/             the one-line fix to RareFold's predict_sc.py and the exact model versions
```

## Not in this repository
Structure predictions, model inputs and the electron-density maps are in the Zenodo package; third-party code and
model weights are not redistributed (AlphaFold 3 outputs are subject to its Output Terms of Use, included in the package).
