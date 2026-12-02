#!/usr/bin/env python3
"""Supplement S14-S18 (R34-R38) va S10 ga R33-R38 qatorlari. Kirish: benchmark/r34_summary.tsv, r35_density.tsv, r36_summary.tsv,
r37_summary.tsv (bo'lsa), r38_ox_origin.tsv. Chiqish: paper/supplement/S14..S18 *.tsv; S10_decision_rules.tsv (R33-R38 qatorlari yangilanadi)."""
import csv, os, numpy as np
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"; OUT = f"{BASE}/paper/supplement"
NM = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
CL = {"oxidation": "oxidised Cys/Met", "ALL": "all classes"}
rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
def tsv(name, header, rows):
    with open(f"{OUT}/{name}.tsv", "w") as o:
        o.write("\t".join(header) + "\n")
        for r in rows: o.write("\t".join(str(x) for x in r) + "\n")
f2 = lambda x: f"{float(x):.2f}"; pm = lambda x: f"{float(x):+.2f}"
# S14 — R34
rows = []
for x in rd(f"{BM}/r34_summary.tsv"):
    m, c = x["model"], x["cls"]
    v_a = "—" if (m == "rarefold" or c != "oxidation") else ("gap upheld" if float(x["d_lo"]) > 0 else "not upheld")
    if x.get("ratio"):
        p90 = f"{float(x['p90']):.0f} % ({x['n_p90']})"; c90 = f"{float(x['c90']):.1f} % ({x['n_c90']})"
        rr = f"{float(x['ratio']):.1f} [{float(x['r_lo']):.1f}–{float(x['r_hi']):.1f}]"
        v_b = "descriptive" if m == "rarefold" else ("higher" if float(x["r_lo"]) > 1 else "not shown (CI includes 1)")
    else: p90 = c90 = rr = v_b = "—"
    rows.append([NM[m], CL[c], f"{x['sites']} ({x['uniprot']})", f2(x["added"]), f2(x["nb_all"]),
                 f"{f2(x['dplus'])} [{f2(x['dplus_lo'])}–{f2(x['dplus_hi'])}]", f"{pm(x['d'])} [{pm(x['d_lo'])}, {pm(x['d_hi'])}]", v_a, p90, c90, rr, v_b])
tsv("S14_matched_distal_control", ["model", "class", "sites (proteins)", "added atoms, median (Å)", "neighbours, whole side chain (Å)",
    "neighbours, distal atoms (Å) [95 % CI]", "added − distal per site, median (Å) [95 % CI]", "R34a", "catastrophic at pLDDT ≥ 90: PTM (n)",
    "distal canonical atoms (n)", "ratio [95 % CI]", "R34b"], rows)
# S15 — R35
D = rd(f"{BM}/r35_density.tsv"); rows = []
for m in ("rarefold", "boltz", "chai", "af3"):
    R = [x for x in D if x["model"] == m]; C = [x for x in R if x["catastrophic"] == "1"]; ok = [x for x in R if x["reference_supported"] == "1"]
    md = lambda q, k: f"{np.median([float(x[k]) for x in q]):.2f}" if q else "—"
    rows.append([NM[m], len(R), len(C), sum(x["reference_supported"] == "1" and x["prediction_supported"] == "0" for x in C),
                 sum(x["prediction_supported"] == "1" for x in C), sum(x["reference_supported"] == "0" for x in C),
                 md(C, "dep_2fofc_mean_sigma"), md(C, "pred_2fofc_mean_sigma"), f"{max(float(x['pred_fofc_max_sigma']) for x in C):.1f}" if C else "—",
                 sum(x["water_within_1.2A_of_pred"] == "1" for x in C),
                 f"{np.median([float(x['rmsd_added']) for x in R]):.2f} / {np.median([float(x['rmsd_added']) for x in ok]):.2f}",
                 f"{100*np.mean([x['catastrophic']=='1' for x in R]):.0f} / {100*np.mean([x['catastrophic']=='1' for x in ok]):.0f}"])
tsv("S15_electron_density", ["model", "oxidation sites", "catastrophic placements", "reference supported, prediction not", "prediction supported (mFo−DFc ≥ +3σ)",
    "weak reference", "2mFo−DFc at deposited added atoms, median (σ)", "2mFo−DFc at predicted added atoms, median (σ)", "max mFo−DFc at predicted atoms (σ)",
    "modelled water ≤ 1.2 Å from predicted atom", "median added-atom RMSD, all / supported references (Å)", "catastrophic %, all / supported references"], rows)
# S16 — R36
rows = []
for x in rd(f"{BM}/r36_summary.tsv"):
    rows.append([NM[x["model"]], CL[x["cls"]], x["sites"], f"{float(x['p_add']):.1f}", f"{float(x['p_res']):.1f}",
                 f"{x['n_hi']} ({'—' if x['cat_hi'] == 'nan' else f'{float(x[chr(99)+chr(97)+chr(116)+chr(95)+chr(104)+chr(105)]):.0f} %'})",
                 x["n_cat"], x["cat_ge90"], x["cat_ge70"], f"{float(x['auroc']):.2f} [{float(x['a_lo']):.2f}–{float(x['a_hi']):.2f}]", f"{float(x['auroc_res']):.2f}"])
tsv("S16_atom_level_plddt", ["model", "class", "sites", "added-atom pLDDT, median", "residue pLDDT, median", "sites with added-atom pLDDT ≥ 90 (catastrophic)",
    "catastrophic placements", "of which added-atom pLDDT ≥ 90", "of which ≥ 70", "AUROC, added-atom pLDDT [95 % CI]", "AUROC, residue pLDDT"], rows)
# S17 — R37 (agar tayyor bo'lsa)
if os.path.exists(f"{BM}/r37_summary.tsv"):
    V = {"sampling problem across seeds": "sampling problem across seeds", "within the samples of one seed (oraliq)": "intermediate: sampling problem within one seed"}
    rows = [[NM[x["model"]], x["sites"], x["catastrophic_seed42"], x["rescued_5"], f"{x['rescued_25']} ({float(x['rescued_25_pct']):.0f} %)", x["best25_median"],
             f"{float(x['best25_catastrophic_pct']):.0f}", x["top25_median"], f"{float(x['top25_catastrophic_pct']):.0f}", V.get(x["verdict"], x["verdict"])] for x in rd(f"{BM}/r37_summary.tsv")]
    tsv("S17_additional_seeds", ["model", "oxidation sites", "catastrophic, seed-42 top-ranked", "rescued within 5 samples (seed 42)", "rescued within 25 samples (5 seeds)",
        "best of 25, median (Å)", "best of 25, > 2 Å (%)", "top-ranked of 25 by own score, median (Å)", "top-ranked of 25, > 2 Å (%)", "R37 verdict"], rows)
# S18 — R38
rows = [[x["site"], x["uniprot"], x["unp_pos"], x["entry_type"], x["oxidation_annotation"], x["label"]] for x in rd(f"{BM}/r38_ox_origin.tsv")]
tsv("S18_oxidation_origin", ["site", "UniProt", "UniProt position", "entry type", "UniProt modified-residue annotation [evidence]", "label (R38)"], rows)
# S19 — R39
rows = [[NM[x["model"]], x["site"], x["rmsd_added"], x["V_crystal"], x["V_pred"], x["predicted_vs_crystal"], x["crystal_vs_CCD_ideal"]] for x in rd(f"{BM}/r39_mho_config.tsv")]
tsv("S19_sulfoxide_configuration", ["model", "site", "added-atom RMSD (Å)", "signed volume, crystal (Å³)", "signed volume, prediction (Å³)", "prediction vs crystal", "crystal vs CCD ideal"], rows)
print("S14-S19 yozildi")
