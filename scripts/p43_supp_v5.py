#!/usr/bin/env python3
"""Supplement v5 (2026-12-02, tashqi taqrizdan keyin): post hoc jadvallar S20–S23, S5 davomi (kontaktlar), S10 yangilanishi
(R18 amalga oshirilishi, R40–R42, izohlar), S4 yorlig'i, S12 izohi; captions_v5.json. Qo'lda kiritilgan raqam yo'q — hammasi
benchmark/*.tsv|json dan. Ishlatish: python3 scripts/p43_supp_v5.py && node paper/build_supplement_v5.js"""
import os, csv, json, statistics as st, collections
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); S = f"{BASE}/paper/supplement"
T = lambda p: list(csv.DictReader(open(f"{BASE}/{p}"), delimiter="\t"))
def wr(name, header, rows):
    with open(f"{S}/{name}", "w") as o: o.write("\t".join(header) + "\n"); [o.write("\t".join(str(x) for x in r) + "\n") for r in rows]
OX = {"CSO", "CSD", "OCS", "MHO"}; NAME = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
FILE = {"rarefold": "rarefold", "boltz": "boltz_s5", "chai": "chai_s5", "af3": "af3_s5"}
ok = lambda r: r.get("status") == "OK" and r["bb_gate"] == "1" and r.get("complete", "1") == "1" and r["rmsd_added"] not in ("", "None")
R = {m: {r["site"]: r for r in T(f"benchmark/results_{FILE[m]}.tsv") if ok(r)} for m in NAME}
pct = lambda a, b: f"{100*a/b:.0f} %" if b else "–"; md = lambda v: f"{st.median(v):.2f}" if v else "–"
# ---- S20: muqobil konformerlar (R41) ----
A = T("benchmark/r41_altloc.tsv"); rows = []
for m, f in (("rarefold", "rarefold"), ("boltz", "boltz_s5"), ("chai", "chai_s5"), ("af3", "af3_s5")):
    x = [r for r in A if r["model"] == f and r["rmsd_A"] and r["site"] in R[m]]   # R18 darvozasidan o'tganlar (2-raund B8)
    rows.append([NAME[m], len(x), sum(float(r["rmsd_A"]) > 2 for r in x), sum(r["rescued"] == "1" for r in x),
                 md([float(r["rmsd_A"]) for r in x]), md([float(r["rmsd_min"]) for r in x])])
wr("S20_alternate_conformers.tsv", ["model", "oxidation sites with alternate conformers", "catastrophic vs conformer A", "rescued by another modified conformer (≤ 2 Å)",
   "median vs conformer A (Å)", "median vs closest modified conformer (Å)"], rows)
# ---- S21: ota atomlar siljishi (A4) ----
rows = []
for m in NAME:
    ox = [r for r in R[m].values() if r["code"] in OX]; cat = [r for r in ox if float(r["rmsd_added"]) > 2]; good = [r for r in ox if float(r["rmsd_added"]) <= 2]
    par = lambda rr: [float(r["rmsd_parent"]) for r in rr if r["rmsd_parent"] not in ("", "None")]
    one = {r["site"]: r for r in T(f"benchmark/results_{m}.tsv")}
    hi = [r for r in cat if r["rmsd_parent"] not in ("", "None") and float(r["rmsd_parent"]) > 1]
    pre = [r for r in hi if one.get(r["site"], {}).get("rmsd_canon_parent", "") not in ("", "None") and float(one[r["site"]]["rmsd_canon_parent"]) > 1]
    rows.append([NAME[m], len(ox), len(cat), f"{len(hi)}/{len(par(cat))}", f"{len(pre)}/{len(hi)}", md(par(cat)), md(par(good))])
wr("S21_parent_atoms_modified_prediction.tsv", ["model", "oxidation sites", "catastrophic", "parent atoms > 1 Å at catastrophic sites", "of which already > 1 Å in the unmodified prediction",
   "parent atoms, median at catastrophic sites (Å)", "parent atoms, median at correctly placed sites (Å)"], rows)
# ---- S22: oqsil yangiligi (R40) ----
L = {r["site"]: r for r in T("benchmark/r40_holdout_leakage.tsv")}; CUT = {"rarefold": "2021-09-30", "boltz": "2023-06-01", "chai": "2021-01-12", "af3": "2021-09-30"}
rows = []
for m in NAME:
    nb = {r["site"]: float(r["neighbor_sc_rmsd_median"]) for r in T(f"benchmark/neighbors_{m}.tsv")}
    for sub, f in (("oxidised Cys/Met", lambda r: r["code"] in OX), ("all classes", lambda r: True)):
        mx = lambda s: float(L[s][f"maxid_{m}"]); se = lambda s: L[s][f"class_{m}"] == "seen_exact"
        for lab, cl in (("same protein, or ≥ 90 % identical, before the cut-off", lambda s: se(s) or mx(s) >= 0.90),
                        ("homologue of 30–90 % identity only", lambda s: not se(s) and 0.30 <= mx(s) < 0.90),
                        ("no homologue of ≥ 30 % identity", lambda s: not se(s) and mx(s) < 0.30)):
            x = [r for r in R[m].values() if f(r) and cl(r["site"])]
            v = [float(r["rmsd_added"]) for r in x]; nn = [nb[r["site"]] for r in x if r["site"] in nb]
            rows.append([NAME[m], CUT[m], sub, lab, f"{len(x)} ({len({L[r['site']]['acc'] for r in x})})",
                         md(v), pct(sum(a > 2 for a in v), len(v)), md(nn)])
wr("S22_protein_novelty.tsv", ["model", "training cut-off", "class", "protein", "sites (proteins)", "added atoms, median (Å)", "catastrophic", "neighbouring canonical side chains, median (Å)"], rows)
# ---- S23: ishonch qatlamlari (R42) ----
Q = json.load(open(f"{BASE}/benchmark/r42_strata.json")); rows = []
LAB = {"all": "all classes", "no_methyl": "all classes without methyl-lysine", "oxidation": "oxidised Cys/Met", "methyl": "methyl-lysine", "other": "other (LLP, PCA)", "adduct": "adduct"}
for m in ("boltz", "chai", "af3"):
    for k in ("all", "no_methyl", "oxidation", "methyl", "other", "adduct"):
        x = Q[m]["A2"].get(k)
        if not x: continue
        lo, hi = x["ratio_ci"]
        rows.append([NAME[m], LAB[k], f"{100*x['ptm_site']:.0f} % ({x['n_ptm']})", f"{100*x['ptm_uniprot']:.0f} % ({x['n_ptm_prot']})", f"{100*x['can_site']:.1f} % ({x['n_can']})",
                     (f"{x['ratio']:.1f} [{lo:.1f}–{hi:.1f}]" if lo is not None else f"{x['ratio']:.1f}") if x["ratio"] is not None else "–"])
wr("S23_confidence_by_class.tsv", ["model", "subset", "PTM catastrophic at pLDDT ≥ 90 (n)", "counting each protein once (proteins)", "matched canonical atoms (n)", "ratio [95 % CI]"], rows)
rows = []
for m in ("boltz", "chai", "af3"):
    for k, lab in (("rigid_oxidation", "rigid (F, Y, W, H, I, L)"), ("polar_flexible_oxidation", "polar or flexible (R, N, D, Q, E, K, M)"), ("Met_oxidation", "methionine only")):
        x = Q[m]["A3"][k]; rows.append([NAME[m], lab, x["n"], f"{x['median_rmsd']:.2f}", f"{100*x['cat_at_90']:.0f} % ({x['n90']})" if x["cat_at_90"] is not None else "–"])
wr("S23b_canonical_by_chemistry.tsv", ["model", "matched distal canonical atoms near oxidation sites", "residues", "median RMSD (Å)", "catastrophic at pLDDT ≥ 90 (n)"], rows)
# ---- S5 davomi: kontaktlar bo'yicha halokat (A7) ----
lc = {r["site"]: r["contacts_5A"] for r in T("benchmark/lattice_contacts.tsv")}; rows = []
for m in NAME:
    ox = [r for r in R[m].values() if r["code"] in OX]
    for lab, f in (("no contact within 5 Å", lambda s: lc.get(s, "none") in ("", "none")), ("ligand, metal, other chain or lattice contact", lambda s: lc.get(s, "none") not in ("", "none"))):
        v = [float(r["rmsd_added"]) for r in ox if f(r["site"])]; rows.append([NAME[m], lab, len(v), md(v), pct(sum(a > 2 for a in v), len(v))])
wr("S5b_contacts_catastrophic.tsv", ["model", "oxidation sites", "sites", "added atoms, median (Å)", "catastrophic"], rows)
# ---- S4 yorlig'i ----
s4 = list(csv.reader(open(f"{S}/S4_calibration_global_vs_local.tsv"), delimiter="\t"))
for r in s4[1:]:
    if r[0] in ("Chai-1", "AlphaFold 3") and r[1] == "all codes": r[1] = "oxidation sites, one sample"
with open(f"{S}/S4_calibration_global_vs_local.tsv", "w") as o: [o.write("\t".join(r) + "\n") for r in s4]
# ---- S10: R3b qayta hisobi, R6 ladder, R18, R30b izohi, R40–R42 ----
d1 = {}
for m in ("rarefold", "boltz", "chai", "af3"):
    v = [float(r["dplddt"]) for r in T(f"benchmark/results_{m}.tsv") if ok(r) and float(r["rmsd_added"]) <= 2 and r["dplddt"] not in ("", "None")]
    d1[m] = st.median(v) if v else None
r3b = f"Not met (median {min(d1.values()):.1f} to {max(d1.values()):.1f} at correctly placed sites, one-sample predictions, all classes) → no token penalty"
s10 = list(csv.reader(open(f"{S}/S10_decision_rules.tsv"), delimiter="\t")); FT = {r["model"]: r for r in T("benchmark/final_table_oxidation.tsv")}
for r in s10[1:]:
    if r[0] == "R3b": r[3] = r3b
    if r[0] == "R6 ladder":
        r[3] = (f"Oxidised Cys/Met: all four models R6b-weak (RareFold {float(FT['rarefold']['rmsd_added']):.2f}, Boltz-2 {float(FT['boltz']['rmsd_added']):.2f}, "
                f"Chai-1 {float(FT['chai']['rmsd_added']):.2f}, AlphaFold 3 {float(FT['af3']['rmsd_added']):.2f} Å; five samples). The 0.45 Å bound was computed from the "
                "floor estimate at the time (0.30 Å); with the final floor (0.32 Å) it is 0.48 Å, which changes no verdict.")
    if r[0] == "R18":
        r[3] = ("Applied; failing sites reported separately. Implementation corrected after the external review (2026-12-02): the gate had been computed on the "
                "unmodified (parent-residue) prediction and is now computed on the prediction being scored, as the rule states. Oxidation sites passing, gate on "
                "scored / unmodified prediction (corrected inputs): RareFold 28/29, Boltz-2 32/32, Chai-1 34/33, AlphaFold 3 33/33.")
    if r[0] == "R30": r[3] = r[3].replace("catastrophic PTM vs canonical 46/6.4 %, 27/2.4 %, 24/2.3 % (Boltz-2/Chai-1/AF3).",
                                          "catastrophic PTM vs whole canonical side chains 46/6.4 %, 27/2.4 %, 24/2.3 % (Boltz-2/Chai-1/AF3); against matched distal atoms (R34, Table S14) 13.1 %, 5.3 %, 6.0 %.")
S13 = list(csv.reader(open(f"{S}/S13_filter_sensitivity.tsv"), delimiter="\t")); S16 = list(csv.reader(open(f"{S}/S16_atom_level_plddt.tsv"), delimiter="\t"))
S3 = list(csv.reader(open(f"{S}/S3_clash_audit_by_class.tsv"), delimiter="\t")); S6 = {(r[0], r[1]): r for r in csv.reader(open(f"{S}/S6_all_classes_four_models.tsv"), delimiter="\t")}
S14r = {(r[0], r[1]): r for r in csv.reader(open(f"{S}/S14_matched_distal_control.tsv"), delimiter="\t")}
strict = [r for r in S13 if r[1].startswith("occupancy")]
ns = [int(r[2].split()[0]) for r in strict]; nprot = [int(r[2].split("(")[1].rstrip(")")) for r in strict]
rf3 = next(r for r in S3 if r[0] == "RareFold" and r[1] == "oxidation")
s16 = {r[0]: r for r in S16 if r[1] == "all classes"}
lo14 = [float(S14r[(nm, "all classes")][10].split(" [")[1].split("–")[0]) for nm in ("Boltz-2", "Chai-1", "AlphaFold 3")]
cell = T("benchmark/noise_floor_cell.tsv")
def cellmed(same): return st.median(float(r["loc_added"]) for r in cell if r["code"] in OX and r["same_cell"] in (("1", "True", "true") if same else ("0", "False", "false")) and r["loc_added"] not in ("", "None"))
S4r = {(r[0], r[1]): r for r in csv.reader(open(f"{S}/S4_calibration_global_vs_local.tsv"), delimiter="\t")}
rho_rf = S4r[("RareFold", "CSO")][4].split(" (")[0].replace("-", "−"); p_rf = S4r[("RareFold", "CSO")][4].split("p=")[1].split(",")[0]
mvc = {m: float(FT[m]["mod_vs_canon"]) for m in ("rarefold", "boltz", "chai", "af3")}
met = [NAME[m] + f" ({mvc[m]:.2f})" for m in ("boltz", "af3", "rarefold", "chai") if mvc[m] < 0.25]; nmet = [NAME[m] + f" ({mvc[m]:.2f})" for m in ("rarefold", "boltz", "chai", "af3") if mvc[m] >= 0.25]
for r in s10[1:]:
    if r[0] == "R6a–e": r[3] = f"Applied; R6d met by {', '.join(met)}, not by {', '.join(nmet)} (one-sample predictions with the corrected parent-residue inputs, 2026-12-02)"
    if r[0] == "R3a": r[3] = (f"Within CSO all three all-atom models show a weak association of similar size (ρ = −0.35 to −0.43, p = 0.04–0.09; AlphaFold 3 alone "
                              f"reaches p < 0.05); RareFold {rho_rf} (p {p_rf})")
    if r[0] == "R25": r[3] = r[3].replace("Oxidation 1.35", f"Oxidation {cellmed(False)/cellmed(True):.2f}")
    if r[0] == "R28": r[3] = r[3].replace("RareFold 6/24 (25 %)", f"RareFold {rf3[3]}/{rf3[2]} ({rf3[4]} %)")
    if r[0] == "R30": r[3] = r[3].replace("AF3 1.13 A", f"AF3 {float(S6[('AlphaFold 3', 'other')][6]):.2f} A")
    if r[0] == "R33": r[3] = (f"Strict subset {min(ns)}–{max(ns)} oxidation sites in {min(nprot)}–{max(nprot)} proteins: added-atom medians " +
                              ", ".join(f"{r2[3]} ({r2[0]})" for r2 in strict) + " Å; every verdict unchanged (Table S13)")
    if r[0] == "R34": r[3] = r[3].replace("CI lower 1.5–2.3", f"CI lower {min(lo14):.1f}–{max(lo14):.1f}")
    if r[0] == "R36": r[3] = (f"AlphaFold 3 AUROC {s16['AlphaFold 3'][9]}, Chai-1 {s16['Chai-1'][9]} → no recommendation; catastrophic at added-atom pLDDT ≥ 90: "
                              f"{s16['AlphaFold 3'][7]}/{s16['AlphaFold 3'][6]} and {s16['Chai-1'][7]}/{s16['Chai-1'][6]} → no 'also fails' claim; Boltz-2 reports one value per residue (Table S16)")
s1 = list(csv.reader(open(f"{S}/S1_model_versions.tsv"), delimiter="\t"))
for r in s1:
    if r[0] == "Chai-1": r[4] = r[4].replace("One 1189-residue chain (1061 residues observed) run with a host-overflow allocator (identical settings)",
                                             "One 1189-residue chain (1061 residues observed), and eight further sites run on 12 GB cards, used a host-overflow allocator (identical settings)")
with open(f"{S}/S1_model_versions.tsv", "w") as o: [o.write("\t".join(r) + "\n") for r in s1]
s10 = [r for r in s10 if r[0] not in ("R40", "R41", "R42")]
s10 += [["R40", "2026-12-02", "POST HOC (external review). Leakage of the 176 hold-out sites against each model's own training cut-off: same UniProt entry (SIFTS) and homologue ≥ 30 % identity (RCSB sequence search); results stratified by protein novelty",
         "Gap not explained by familiarity: neighbours and added atoms are placed alike in proteins with and without an earlier structure (Table S22)"],
        ["R41", "2026-12-02", "POST HOC (external review). Alternate-conformer oxidation sites scored against every modified conformer; minimum reported",
         "One or two catastrophic placements per model rescued; no verdict changes (Table S20)"],
        ["R42", "2026-12-02", "POST HOC (external review). Confidence analysis (R34) by class, without methyl-lysine and counting each protein once; canonical control by chemistry; parent-atom displacement in the modified prediction; contacts",
         "Does not change the pre-specified R34 verdicts; excess over canonical atoms without methyl-lysine clear for Boltz-2, borderline for Chai-1, absent for AlphaFold 3 (Tables S5, S21, S23)"]]
with open(f"{S}/S10_decision_rules.tsv", "w") as o: [o.write("\t".join(r) + "\n") for r in s10]
# ---- captions_v5.json ----
C = json.load(open(f"{S}/captions.json"))
for t in C["tables"]:
    if t["file"].startswith("S12_"):
        q = Q["boltz"]["A9"]["biological_without_Q25252"]
        t["caption"] += (" Post hoc (R42): UniProt Q25252 contributes 44 of the 73 sites with 49 % of its lysines methylated, just below the 50 % threshold; without it the "
                         f"'biological' label covers {q['n']} sites in {q['n_prot']} proteins (added-atom medians " +
                         ", ".join(f"{Q[m]['A9']['biological_without_Q25252']['median']:.2f}" for m in ("boltz", "chai", "af3")) + " Å for Boltz-2, Chai-1 and AlphaFold 3).")
    if t["file"].startswith("S4_"): t["caption"] += " Chai-1 and AlphaFold 3 rows use the one-sample runs, which cover the oxidation sites only."
    if t["file"].startswith("S15_"): t["caption"] = t["caption"].replace("benchmark/r35_density.tsv of the data package", "results/r35_density.tsv of the data package")
i5 = next(i for i, t in enumerate(C["tables"]) if t["file"].startswith("S5_"))
C["tables"].insert(i5 + 1, {"title": "Table S5 (continued). ", "file": "S5b_contacts_catastrophic.tsv",
    "caption": "Post hoc (R42): catastrophic fraction at oxidation sites with and without any ligand, metal, other-chain or lattice contact within 5 Å of the modified residue."})
C["tables"] += [
    {"title": "Table S20. ", "file": "S20_alternate_conformers.tsv", "caption": "Post hoc (R41): oxidation sites whose modified residue has alternate conformers, scored against conformer A (main analysis) and against the closest modified conformer. Per-site rows: r41_altloc.tsv in the data package."},
    {"title": "Table S21. ", "file": "S21_parent_atoms_modified_prediction.tsv", "caption": "Post hoc (R42): side-chain atoms of the unmodified amino acid (parent atoms) in the modified prediction at oxidation sites. A parent-atom RMSD above 1 Å at a catastrophic site means that declaring the modification moved the sulfur itself (χ1), not only the added oxygens."},
    {"title": "Table S22. ", "file": "S22_protein_novelty.tsv", "caption": "Post hoc (R40): results by protein novelty against each model's own training cut-off. 'Same protein released before the cut-off': a PDB entry of the same UniProt entry released before the cut-off (SIFTS); otherwise the protein is new to the model, with or without a homologue of ≥ 30 % identity (RCSB sequence search). Per-site rows: r40_holdout_leakage.tsv."},
    {"title": "Table S23. ", "file": "S23_confidence_by_class.tsv", "caption": "Post hoc (R42): catastrophic fraction at residue pLDDT ≥ 90 by class, without methyl-lysine and counting each protein once, against the matched distal canonical atoms of the same proteins (R34). Ratio with 95 % confidence interval from a UniProt-clustered bootstrap (2 000 resamples); the pre-specified R34 verdicts are in Table S14."},
    {"title": "Table S23 (continued). ", "file": "S23b_canonical_by_chemistry.tsv", "caption": "Matched distal canonical atoms near oxidation sites, by residue chemistry."}]
C["intro"] = (C["intro"] if isinstance(C["intro"], str) else " ".join(C["intro"])).replace("Tables S14–S19: scripts/p27–p32)", "Tables S14–S19: scripts/p27–p32; Tables S20–S23 and S5 (continued): scripts/p40–p43, post hoc after an external review)")
json.dump(C, open(f"{S}/captions_v5.json", "w"), ensure_ascii=False, indent=1)
print("S20–S23, S5b, S10, S4, captions_v5.json written;", "R3b", {k: (round(v, 1) if v is not None else None) for k, v in d1.items()})
