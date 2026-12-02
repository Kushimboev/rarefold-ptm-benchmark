#!/usr/bin/env python3
"""Supplement v6 (2026-12-02, 3-raund mustaqil o'qish). p43_supp_v5.py va p45_r43_llp_geometry.py dan KEYIN yurgiziladi.
S5 davomi: kontakt turi uch guruh (R43); S23: CI ikki xona, kichik n izohi; S23 davomi: lizin (metil oqsillari) va δ-kanoniklar (N, D, I, L) (R43);
S3 izohi: LLP kovalent geometriyasi (R43); S10: ASCII belgilar, model nomlari, eskirgan raqamlar, R43 qatori; captions_v6.json.
Qo'lda kiritilgan raqam yo'q — hammasi benchmark/*.tsv|json dan."""
import os, csv, json, re, statistics as st
from itertools import combinations
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); S = f"{BASE}/paper/supplement"
T = lambda p: list(csv.DictReader(open(f"{BASE}/{p}"), delimiter="\t"))
def wr(name, header, rows):
    with open(f"{S}/{name}", "w") as o: o.write("\t".join(header) + "\n"); [o.write("\t".join(str(x) for x in r) + "\n") for r in rows]
OX = {"CSO", "CSD", "OCS", "MHO"}; NAME = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
FILE = {"rarefold": "rarefold", "boltz": "boltz_s5", "chai": "chai_s5", "af3": "af3_s5"}
ok = lambda r: r.get("status") == "OK" and r["bb_gate"] == "1" and r.get("complete", "1") == "1" and r["rmsd_added"] not in ("", "None")
R = {m: {r["site"]: r for r in T(f"benchmark/results_{FILE[m]}.tsv") if ok(r)} for m in NAME}
pct = lambda a, b: f"{100*a/b:.0f} %" if b else "–"; md = lambda v: f"{st.median(v):.2f}" if v else "–"
OUT = {}
# ---- S5 davomi: kontakt turi (R43) ----
lc = {r["site"]: r["contacts_5A"] for r in T("benchmark/lattice_contacts.tsv")}
def grp(s):
    c = lc.get(s, "none")
    return "none within 5 Å" if c in ("", "none") else ("crystal lattice only" if c == "lattice" else "ligand, metal or other chain")
rows = []
for m in NAME:
    ox = [r for r in R[m].values() if r["code"] in OX]
    for lab in ("none within 5 Å", "crystal lattice only", "ligand, metal or other chain"):
        v = [float(r["rmsd_added"]) for r in ox if grp(r["site"]) == lab]
        rows.append([NAME[m], lab, len(v), md(v), f"{sum(a > 2 for a in v)}/{len(v)} ({pct(sum(a > 2 for a in v), len(v))})"])
        OUT[(m, lab)] = (len(v), st.median(v) if v else None, sum(a > 2 for a in v))
wr("S5b_contacts_catastrophic.tsv", ["model", "contacts of the modified residue in the crystal", "oxidation sites", "added atoms, median (Å)", "catastrophic"], rows)
# ---- S23: formatlash (R42) ----
Q = json.load(open(f"{BASE}/benchmark/r42_strata.json")); rows = []
LAB = {"all": "all classes", "no_methyl": "all classes without methyl-lysine", "oxidation": "oxidised Cys/Met", "methyl": "methyl-lysine", "other": "other (LLP, PCA)", "adduct": "adduct"}
def rat(x):
    if x["ratio"] is None: return "–"
    lo, hi = x["ratio_ci"]
    if x["ratio"] == 0 and hi == 0: return "0 (no catastrophic PTM placement)"
    if lo is None: return f"{x['ratio']:.1f} (too few sites for an interval)"
    return f"{x['ratio']:.1f} [{lo:.2f}–{hi:.2f}]"
for m in ("boltz", "chai", "af3"):
    for k in ("all", "no_methyl", "oxidation", "methyl", "other", "adduct"):
        x = Q[m]["A2"].get(k)
        if not x: continue
        rows.append([NAME[m], LAB[k], f"{100*x['ptm_site']:.0f} % ({x['n_ptm']})", f"{100*x['ptm_uniprot']:.0f} % ({x['n_ptm_prot']})", f"{100*x['can_site']:.1f} % ({x['n_can']})", rat(x)])
wr("S23_confidence_by_class.tsv", ["model", "subset", "PTM catastrophic at pLDDT ≥ 90 (n)", "counting each protein once (proteins)", "matched canonical atoms (n)", "ratio [95 % CI]"], rows)
# ---- S23 davomi: kimyo bo'yicha kanoniklar + lizin va δ (R43) ----
rows = []
for m in ("boltz", "chai", "af3"):
    for k, lab in (("rigid_oxidation", "near oxidation sites: rigid (F, Y, W, H, I, L)"), ("polar_flexible_oxidation", "near oxidation sites: polar or flexible (R, N, D, Q, E, K, M)"),
                   ("Met_oxidation", "near oxidation sites: methionine only")):
        x = Q[m]["A3"][k]; rows.append([NAME[m], lab, x["n"], f"{x['median_rmsd']:.2f}", f"{100*x['cat_at_90']:.0f} % ({x['n90']})" if x["cat_at_90"] is not None else "–"])
    P = [r for r in T(f"benchmark/r34_points_{m}.tsv") if r["kind"] != "ptm"]
    for lab, f in (("post hoc: distal atoms at δ (N, D, I, L), near oxidation sites", lambda r: r["resname"] in ("ASN", "ASP", "ILE", "LEU") and r["chem"] == "oxidation"),
                   ("post hoc: lysine, near methyl-lysine sites", lambda r: r["resname"] == "LYS" and r["chem"] == "methyl")):
        x = [r for r in P if f(r)]; x90 = [r for r in x if float(r["plddt"]) >= 90]; c90 = sum(r["catastrophic"] in ("1", "True") for r in x90)
        rows.append([NAME[m], lab, len(x), md([float(r["rmsd"]) for r in x]), f"{pct(c90, len(x90))} ({len(x90)})"])
        OUT[(m, lab)] = (c90, len(x90))
wr("S23b_canonical_by_chemistry.tsv", ["model", "matched distal canonical atoms", "residues", "median RMSD (Å)", "catastrophic at pLDDT ≥ 90 (n)"], rows)
# ---- modellar aro moslik (R43) ----
A = {m: {s: float(r["rmsd_added"]) for s, r in R[m].items() if r["code"] in OX} for m in ("boltz", "chai", "af3")}
common = sorted(set.intersection(*(set(v) for v in A.values())))
def spearman(x, y):
    rk = lambda v: {i: r for r, i in enumerate(sorted(range(len(v)), key=lambda j: v[j]))}
    rx, ry = rk(x), rk(y); n = len(x); return 1 - 6 * sum((rx[i] - ry[i]) ** 2 for i in range(n)) / (n * (n * n - 1))
conc = {"n_common": len(common), "rho": {f"{a}-{b}": round(spearman([A[a][s] for s in common], [A[b][s] for s in common]), 2) for a, b in combinations(A, 2)},
        "catastrophic_in_all_three": [s for s in common if all(A[m][s] > 2 for m in A)], "catastrophic_in_none": sum(all(A[m][s] <= 2 for m in A) for s in common)}
json.dump(conc, open(f"{BASE}/benchmark/r43_concordance.json", "w"), indent=1)
# ---- LLP geometriyasi (R43, p45) ----
G = json.load(open(f"{BASE}/benchmark/r43_llp_geometry_summary.json"))
others = [m for m in ("rarefold", "chai", "af3")]
llp_note = (f"Post hoc (R43): covalent geometry of pyridoxal-lysine (LLP). In {G['boltz']['bond_off_gt_0.3']} of {G['boltz']['n']} Boltz-2 predictions at least one covalent bond "
            f"of LLP deviates by more than 0.3 Å from the median of the deposited structures, and the C2 methyl carbon is detached (> 2 Å) in {G['boltz']['c2_methyl_detached']}; "
            f"RareFold, Chai-1 and AlphaFold 3: {max(G[m]['bond_off_gt_0.3'] for m in others)} of {G['af3']['n']} (largest deviation {max(G[m]['max_dev'] for m in others):.2f} Å). "
            "Per-site values: results/r43_llp_geometry.tsv of the data package.")
# ---- S10: tozalash va R43 ----
s10 = list(csv.reader(open(f"{S}/S10_decision_rules.tsv"), delimiter="\t"))
def clean(t):
    t = t.replace("=>", "⇒").replace("<=", "≤").replace(">=", "≥").replace("2x oracle", "2 × oracle").replace("AF3", "AlphaFold 3")
    t = re.sub(r"(\d) A\b", r"\1 Å", t); t = re.sub(r"\((\d) A\)", r"(\1 Å)", t)
    return t
R30 = {(r["model"], r["cls"]): r for r in T("benchmark/r30_allclass.tsv")}
for r in s10:
    r[2], r[3] = clean(r[2]), clean(r[3])
    if r[0] == "R30":
        r[3] = re.sub(r"\(Boltz-2 [\d.]+ Å vs AlphaFold 3 [\d.]+ Å\)", f"(Boltz-2 {float(R30[('boltz', 'other')]['added']):.2f} Å vs AlphaFold 3 {float(R30[('af3', 'other')]['added']):.2f} Å)", r[3])
    if r[0] == "R30":   # R30b: barcha sinflar, PTM halokati pLDDT >= 90 (3-raund qayta tahlilidan keyin Chai-1 o'zgardi)
        r[3] = re.sub(r"catastrophic PTM vs whole canonical side chains (\d+)/([\d.]+) %, (\d+)/([\d.]+) %, (\d+)/([\d.]+) %",
                      lambda mm: "catastrophic PTM vs whole canonical side chains " + ", ".join(f"{100*Q[m]['A2']['all']['ptm_site']:.0f}/{mm.group(2*i+2)} %" for i, m in enumerate(("boltz", "chai", "af3"))), r[3])
    if r[0] == "R34":
        _ra = [Q[m]["A2"]["all"]["ratio"] for m in ("boltz", "chai", "af3")]; _lo = [Q[m]["A2"]["all"]["ratio_ci"][0] for m in ("boltz", "chai", "af3")]
        r[3] = re.sub(r"all classes [\d.]+–[\d.]+× \(CI lower [\d.]+–[\d.]+\)", f"all classes {min(_ra):.1f}–{max(_ra):.1f}× (CI lower {min(_lo):.1f}–{max(_lo):.1f})", r[3])
s10 = [r for r in s10 if r[0] != "R43"]
c = lambda m, lab: OUT[(m, lab)]
lysl = "post hoc: lysine, near methyl-lysine sites"
s10.append(["R43", "2026-12-02", "POST HOC (independent reading of the final draft). Oxidation sites split by contact type (ligand, metal or other chain; lattice only; none); "
            "lysine and δ-position canonical atoms as comparators in the confidence analysis; agreement between the all-atom models on failing sites; covalent geometry of pyridoxal-lysine",
            f"Catastrophic at {c('boltz', 'ligand, metal or other chain')[2]}/{c('boltz', 'ligand, metal or other chain')[0]}, {c('chai', 'ligand, metal or other chain')[2]}/{c('chai', 'ligand, metal or other chain')[0]} "
            f"and {c('af3', 'ligand, metal or other chain')[2]}/{c('af3', 'ligand, metal or other chain')[0]} sites with a ligand, metal or other chain; contact-free sites keep the gap (Table S5). "
            f"Lysine of the methyl-lysine proteins at pLDDT ≥ 90: {pct(*c('boltz', lysl))}, {pct(*c('chai', lysl))}, {pct(*c('af3', lysl))} catastrophic (Table S23). "
            f"{len(conc['catastrophic_in_all_three'])} oxidation sites fail in all three all-atom models (Spearman ρ {min(conc['rho'].values()):.2f}–{max(conc['rho'].values()):.2f}). "
            f"Boltz-2 distorts LLP bonds at {G['boltz']['bond_off_gt_0.3']}/{G['boltz']['n']} sites (Table S3)"])
with open(f"{S}/S10_decision_rules.tsv", "w") as o: [o.write("\t".join(r) + "\n") for r in s10]
# ---- captions_v6.json ----
C = json.load(open(f"{S}/captions_v5.json"))
for t in C["tables"]:
    f = t["file"]
    if f.startswith("S3_"): t["note"] = llp_note
    if f.startswith("S5b_"):
        t["caption"] = ("Post hoc (R42, R43): oxidation sites by the contacts of the modified residue within 5 Å in the crystal: none, crystal lattice only, "
                        "or a ligand, metal or other chain (with or without lattice contacts). The predictions are monomeric, so these partners are absent from them.")
    if f.startswith("S23b_"):
        t["caption"] = ("Matched distal canonical atoms by residue chemistry, residue pLDDT for the catastrophic fraction. Near oxidation sites (R42) and, post hoc (R43), "
                        "residues whose distal atoms sit at δ (Asn, Asp, Ile, Leu), the depth of the added oxygens of oxidised cysteine, and lysine in the proteins of the methyl-lysine sites.")
    if f.startswith("S23_"): t["caption"] = t["caption"].rstrip(".") + ". Where a class has too few sites for a bootstrap interval, the ratio is given without one."
    if f.startswith(("S14_", "S15_", "S16_")): t["size"] = 14
C["intro"] = C["intro"].replace("scripts/p40–p43", "scripts/p40–p45").replace("post hoc after an external review", "post hoc after external reviews")
json.dump(C, open(f"{S}/captions_v6.json", "w"), ensure_ascii=False, indent=1)
print("S5b, S23, S23b, S10 (R43), captions_v6.json;", json.dumps(conc))
