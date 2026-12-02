#!/usr/bin/env python3
"""S10 ga R34-R38 qatorlari (qayta ishga tushirsa bo'ladi) va captions.json ga S14-S18. R37 natijasi benchmark/r37_verdict.txt dan (bo'lsa)."""
import json, os
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); S = f"{BASE}/paper/supplement"
r37 = open(f"{BASE}/benchmark/r37_verdict.txt").read().strip() if os.path.exists(f"{BASE}/benchmark/r37_verdict.txt") else "PENDING"
NEW = [
 ["R34", "2026-11-25", "Matched distal control: neighbouring canonical atoms beyond Cγ (δ and further); per-site added − distal, UniProt-bootstrap CI lower bound > 0 → PTM-specific gap upheld; catastrophic rate at pLDDT ≥ 90 PTM vs distal atoms, ratio CI lower bound ≤ 1 → no 'more often' claim",
  "Gap upheld in all three all-atom models (oxidation: distal 0.35–0.38 Å, added − distal +0.81 to +1.22 Å, CI > 0). Ratio at pLDDT ≥ 90: all classes 3.5–5.0× (CI lower 1.5–2.3); oxidation Boltz-2 2.3× [1.1–4.0], Chai-1 and AlphaFold 3 CI include 1 → no claim (Table S14)"],
 ["R35", "2026-11-25", "Electron density (PDBe 2mFo−DFc, mFo−DFc): reference supported if ≥ 1.0σ and no mFo−DFc ≤ −3σ; prediction supported if mFo−DFc ≥ +3σ; ≥ 75 % of catastrophic placements 'reference supported, prediction not' → density supports the deposited rotamer; ≥ 25 % 'prediction supported' → ambiguous reference",
  "28/33 (85 %) reference supported and prediction not; 0/33 prediction supported → density supports the deposited rotamer; 3 weak references, excluding them changes no median by more than 0.07 Å (Table S15)"],
 ["R36", "2026-11-25", "Added-atom pLDDT (models reporting per-atom values): AUROC CI lower ≥ 0.70 (all classes) → recommend as warning; ≥ 50 % of catastrophic placements at added-atom pLDDT ≥ 90 → atom-level confidence also fails",
  "AlphaFold 3 AUROC 0.76 [0.64–0.88], Chai-1 0.70 [0.62–0.78] → no recommendation; catastrophic at added-atom pLDDT ≥ 90: 0/54 and 2/59 → no 'also fails' claim; Boltz-2 reports one value per residue (Table S16)"],
 ["R37", "2026-11-25", "Four further seeds (25 samples) at oxidation sites; fraction of seed-42 catastrophic sites with any sample ≤ 1.0 Å: ≤ 20 % sampling problem across seeds, ≥ 50 % ranking problem", r37],
 ["R39", "2026-11-25", "Sulfur configuration of methionine sulfoxide at all MHO sites: sign of the signed volume (CG−SD)·((CE−SD)×(OD1−SD)) in prediction vs crystal (descriptive; written after one inverted site was seen in the Fig. 3C example)",
  "Boltz-2 inverted at 2/2 sites, AlphaFold 3 at 1/2, Chai-1 and RareFold 0/2; both crystal configurations match the CCD ideal (Table S19)"],
 ["R38", "2026-11-25", "UniProt modified-residue annotation of oxidation sites; proteins with non-PDB evidence counted (descriptive)", "0/25 proteins with evidence independent of the PDB; 10 PDB-derived annotations, 15 none (Table S18)"],
]
L = open(f"{S}/S10_decision_rules.tsv").read().rstrip("\n").split("\n")
NEW.sort(key=lambda r: int(r[0][1:]))
L = [l for l in L if l.split("\t")[0] not in {r[0] for r in NEW}] + ["\t".join(r) for r in NEW]
open(f"{S}/S10_decision_rules.tsv", "w").write("\n".join(L) + "\n")
C = json.load(open(f"{S}/captions.json"))
C["intro"] = C["intro"].replace("(Table S13: scripts/p26_filter_sensitivity.py)", "(Table S13: scripts/p26_filter_sensitivity.py; Tables S14–S18: scripts/p27–p32)")
caps = {
 "S14": ("S14_matched_distal_control.tsv", "Matched distal control (R34). The added atoms lie at the distal end of the side chain, so the canonical control is repeated on the heavy atoms beyond Cγ (δ and further) of neighbouring residues (±8) that have them (Arg, Asn, Asp, Gln, Glu, His, Ile, Leu, Lys, Met, Phe, Trp, Tyr), in the same predictions, local frame and symmetry handling. Medians of per-site values with 95 % confidence intervals from a UniProt-clustered bootstrap (10 000 resamples; ratios 2 000). Catastrophic: RMSD > 2 Å; residue pLDDT for both PTM and canonical points.", None),
 "S15": ("S15_electron_density.tsv", "Electron density at oxidised Cys/Met sites (R35). PDBe 2mFo−DFc and mFo−DFc maps, σ = map RMS over the unit cell, trilinear interpolation at the deposited added atoms (conformer A) and at each model's top-ranked added atoms after superposition of the ±5-residue N/CA/C window. Reference supported: mean 2mFo−DFc ≥ 1.0σ and no mFo−DFc ≤ −3.0σ. Prediction supported: mFo−DFc ≥ +3.0σ at a predicted added atom. Weak references: CSD_9rgu_D_225, CSO_9qxq_A_844, CSO_9s7x_A_54. Per-site values: benchmark/r35_density.tsv of the data package.", None),
 "S16": ("S16_atom_level_plddt.tsv", "Atom-level confidence of the added atoms (R36). Mean pLDDT over the added atoms for models that report per-atom values (AlphaFold 3, Chai-1; Boltz-2 reports one value per residue). AUROC for catastrophic placements (RMSD > 2 Å) with 95 % confidence intervals from a UniProt-clustered bootstrap (2 000 resamples). Pre-set: recommendation only if the lower bound is ≥ 0.70.", None),
 "S17": ("S17_additional_seeds.tsv", "Additional seeds at oxidised Cys/Met sites (R37): four further seeds with five diffusion samples each (25 samples per site including seed 42). Rescue: a seed-42 top-ranked catastrophic site with any of the 25 samples within 1.0 Å. Best-of-25 is a diagnostic, not a selection available to users; the main tables keep the seed-42 top-ranked sample.", None),
 "S19": ("S19_sulfoxide_configuration.tsv", "Sulfur configuration of methionine sulfoxide (R39). Signed volume V = (CG − SD) · ((CE − SD) × (OD1 − SD)) of the top-ranked prediction and of the crystal (|V| < 1.0 Å³ would be undetermined); its sign fixes the sulfoxide diastereomer. The CCD ideal coordinates of MHO give V = +3.85 Å³. Descriptive analysis, specified after one inverted site was seen while choosing the example of Fig. 3C.", None),
 "S18": ("S18_oxidation_origin.tsv", "UniProt annotation of the oxidised Cys/Met sites (R38). Modified-residue features at the mapped UniProt position and their evidence codes; ECO:0007829 marks annotations imported from PDB structures. No protein has evidence for the oxidation that is independent of the PDB.", None),
}
have = {t["title"].strip().rstrip(".").replace("Table ", "") for t in C["tables"]}
for k, (f, cap, w) in caps.items():
    if k == "S17" and not os.path.exists(f"{S}/{f}"): continue
    ent = {"title": f"Table {k}. ", "file": f, "caption": cap}
    C["tables"] = [t for t in C["tables"] if t["file"] != f] + [ent]
C["tables"].sort(key=lambda t: int(t["title"].split("S")[1].split(".")[0]))
json.dump(C, open(f"{S}/captions.json", "w"), ensure_ascii=False, indent=1)
print("S10 qatorlari:", len(L) - 1, "| jadvallar:", [t["title"].strip() for t in C["tables"]][-6:], "| R37:", r37[:40])
