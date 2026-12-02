#!/usr/bin/env python3
"""Supplement jadvallari (TSV) — hammasi mavjud natija fayllaridan, yangi o'lchov yo'q. Chiqish: paper/supplement/S*.tsv
S2 pol: bir xil/turli panjara (R25) · S3 to'qnashuv sinf bo'yicha (R28) · S4 global vs lokal kalibratsiya (R23) · S5 kontekst (R24)
S6 to'rt model barcha sinflar (R30) · S11 sampling vs ranking (R31) · S12 metil kelib chiqishi (R32) · S7 AUROC (R26; asosiy + 1 namuna) · S8 1 vs 5 namuna (R20/R29) · S9 ko'milgan/sirt + uzunlik (R10/R7)"""
import csv, os, sys, collections, numpy as np
from scipy.stats import spearmanr, mannwhitneyu
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"; OUT = f"{BASE}/paper/supplement"
sys.path.insert(0, f"{BASE}/scripts"); os.environ["RFPTM_MAIN"] = "s5"; import main_sel as MS
os.makedirs(OUT, exist_ok=True)
NAME = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}; M = list(NAME)
def tsv(name, header, rows):
    with open(f"{OUT}/{name}.tsv", "w") as o:
        o.write("\t".join(header) + "\n")
        for r in rows: o.write("\t".join(str(x) for x in r) + "\n")
def fl(x):
    try: return float(x)
    except: return None
med = lambda v: f"{np.median(v):.2f}" if len(v) else "–"
cat = lambda v: f"{100*np.mean(np.array(v) > 2):.0f}" if len(v) else "–"
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
# S2 — R25
R = list(csv.DictReader(open(f"{BM}/noise_floor_cell.tsv"), delimiter="\t")); rows = []
for c in sorted({r["code"] for r in R}):
    a = [float(r["loc_added"]) for r in R if r["code"] == c and r["same_cell"] == "1"]; b = [float(r["loc_added"]) for r in R if r["code"] == c and r["same_cell"] == "0"]
    if len(a) >= 5 and len(b) >= 5: rows.append((c, len(a), med(a), len(b), med(b), f"{np.median(b)/np.median(a):.2f}", f"{mannwhitneyu(a, b).pvalue:.2g}"))
tsv("S2_noise_floor_crystal_form", ["PTM code", "pairs, same crystal form", "median (Å)", "pairs, different form", "median (Å)", "ratio", "p (Mann–Whitney)"], rows)
# S3 — R28 sinf bo'yicha (asosiy rejim)
R = list(csv.DictReader(open(f"{BM}/r28_clash.tsv"), delimiter="\t")); rows = []
for m in M:
    for c in ("oxidation", "methyl", "adduct", "phospho", "other"):
        v = [r for r in R if r["model"] == m and r["chem"] == c and fl(r["rmsd_added"]) is not None and float(r["rmsd_added"]) > 2]
        if v:
            cl = [float(r["min_dist_pred"]) < 2.2 for r in v if fl(r["min_dist_pred"]) is not None]
            rows.append((NAME[m], c, len(v), sum(cl), f"{100*np.mean(cl):.0f}", f"{np.median([float(r['min_dist_pred']) for r in v if fl(r['min_dist_pred']) is not None]):.2f}"))
tsv("S3_clash_audit_by_class", ["model", "class", "catastrophic placements", "with clash (< 2.2 Å)", "%", "median closest approach (Å)"], rows)
# S4 — R23 (1 namuna; RareFold uslubidagi global tekislash bilan solishtirish)
R = list(csv.DictReader(open(f"{BM}/calib_global_local.tsv"), delimiter="\t")); rows = []
def rho(rs, k):
    x = [fl(r["plddt"]) for r in rs]; y = [fl(r[k]) for r in rs]; ok = [(a, b) for a, b in zip(x, y) if a is not None and b is not None]
    if len(ok) < 10: return f"n={len(ok)}"
    r_, p = spearmanr(*zip(*ok)); return f"{r_:+.2f} (p={p:.2g}, n={len(ok)})"
for m in M:
    Rm = [r for r in R if r["model"] == m]
    for c in ["all codes"] + sorted({r["code"] for r in Rm}):
        Rc = Rm if c == "all codes" else [r for r in Rm if r["code"] == c]
        if len(Rc) < 10: continue
        G18 = [r for r in Rc if r["gate"] == "1"]
        rows.append((NAME[m], c, rho(Rc, "global_added"), rho(G18, "global_added"), rho(G18, "local_added")))
tsv("S4_calibration_global_vs_local", ["model", "codes", "ρ global superposition, all sites", "ρ global, backbone-gated", "ρ local frame, backbone-gated (this work)"], rows)
# S5 — R24 kontekst
ctx = {r["site"]: r["contacts_5A"] for r in csv.DictReader(open(f"{BM}/lattice_contacts.tsv"), delimiter="\t")}
rows = []
for m in M:
    Rm = [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"]
    allv = [float(r["rmsd_added"]) for r in Rm]
    lat = [float(r["rmsd_added"]) for r in Rm if "lattice" in ctx.get(r["site"], "")]
    none = [float(r["rmsd_added"]) for r in Rm if ctx.get(r["site"]) == "none"]
    rows.append((NAME[m], len(allv), med(allv), len(lat), med(lat), len(none), med(none)))
tsv("S5_crystal_context", ["model", "oxidation sites", "median (Å)", "with lattice contact", "median (Å)", "without any contact*", "median (Å)"], rows)
# S6 — barcha sinflar, to'rt model, asosiy rejim (R29 5 namuna; R30)
rows = []
for m in M:
    Rm = [r for r in MS.results_rows(m) if MS.main_ok(r)]
    for c in sorted({r["chem"] for r in Rm}):
        rs = [r for r in Rm if r["chem"] == c]
        g = lambda k: np.nanmedian([fl(r[k]) if fl(r[k]) is not None else np.nan for r in rs])
        v = [float(r["rmsd_added"]) for r in rs]
        byu = collections.defaultdict(list)   # R30a: har UniProt bir marta (UniProt medianalarining medianasi)
        for r in rs: byu[ann[r['site']]['acc']].append(float(r["rmsd_added"]))
        vu = [float(np.median(x)) for x in byu.values()]
        rows.append((NAME[m], c, len(rs), len(byu), f"{g('floor_added'):.2f}", f"{g('oracle_added'):.2f}", med(v), med(vu), f"{g('modal_added'):.2f}", f"{g('skill'):.2f}", cat(v)))
tsv("S6_all_classes_four_models", ["model", "class", "sites", "UniProt", "floor (Å)", "oracle (Å)", "model, site median (Å)", "model, UniProt median (Å)", "modal (Å)", "S", "> 2 Å (%)"], rows)
# S11 — R31 sampling vs ranking (5 namuna; best-of-5 faqat diagnostika)
rows = []
S = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open(f"{BM}/r31_samples.tsv"), delimiter="\t"):
    S[(r["model"], r["chem"])][r["site"]].append((int(r["top"]), float(r["rmsd_added"])))
for m in ("boltz", "chai", "af3"):
    for c in ["oxidation"] + sorted({k[1] for k in S if k[0] == m} - {"oxidation"}) + ["all classes"]:
        sites = {s: v for k, d in S.items() if k[0] == m and (c == "all classes" or k[1] == c) for s, v in d.items()}
        if not sites: continue
        top = {s: [x for t, x in v if t == 1][0] for s, v in sites.items()}; best = {s: min(x for _, x in v) for s, v in sites.items()}
        spread = [max(x for _, x in v) - min(x for _, x in v) for v in sites.values()]
        catas = [s for s in sites if top[s] > 2]; resc = [s for s in catas if best[s] <= 1.0]
        rows.append((NAME[m], c, len(sites), len(catas), len(resc), f"{100*len(resc)/len(catas):.0f}" if catas else "–",
                     med(list(top.values())), med(list(best.values())), cat(list(best.values())), med(spread)))
tsv("S11_sampling_vs_ranking", ["model", "class", "sites", "catastrophic (top-ranked)", "rescued by any sample ≤ 1 Å", "rescued (%)",
    "median top-ranked (Å)", "median best-of-5 (Å)", "best-of-5 > 2 Å (%)", "median spread max − min (Å)"], rows)
# S12 — R32 metil kelib chiqishi
rows = [(r["site"], r["acc"], r["pdb"], r["n_lys"], r["frac_lys_methylated"], r["text_hit"] or "–", r["uniprot_methyl"] or "–", r["label"].lower())
        for r in csv.DictReader(open(f"{BM}/r32_methyl_origin.tsv"), delimiter="\t")]
tsv("S12_methyl_origin", ["site", "UniProt", "PDB", "Lys in chain", "fraction of Lys methylated", "reductive-methylation text", "UniProt methylation annotation (all ECO:0007829, PDB-derived)", "label (R32)"], rows)
# S7 — R26 AUROC
rows = []
for suf, lab in (("", "five samples (main)"), ("_1s", "one sample")):
    p = f"{BM}/r26_auroc{suf}.tsv"
    if not os.path.exists(p): continue
    for r in csv.DictReader(open(p), delimiter="\t"):
        if r["model"] == "rarefold" and suf == "_1s": continue
        rows.append((NAME[r["model"]], lab if r["model"] != "rarefold" else "deterministic", r["n_ptm"], f"{float(r['auroc_ptm']):.2f} [{float(r['ci_lo']):.2f}–{float(r['ci_hi']):.2f}]",
                     r["n_canon"], f"{float(r['auroc_canon']):.2f} [{float(r['ci_lo_c']):.2f}–{float(r['ci_hi_c']):.2f}]"))
tsv("S7_auroc", ["model", "sampling", "modified residues", "AUROC [95 % CI]", "neighbouring canonical residues", "AUROC [95 % CI]"], rows)
# S8 — 1 vs 5 namuna
rows = []
for m in ("boltz", "chai", "af3"):
    one = {r["site"]: r for r in csv.DictReader(open(f"{BM}/results_{m}.tsv"), delimiter="\t") if MS.main_ok(r) and r["chem"] == "oxidation"}
    p5 = f"{BM}/results_{m}_s5.tsv"
    if not os.path.exists(p5): continue
    five = {r["site"]: r for r in csv.DictReader(open(p5), delimiter="\t") if MS.main_ok(r) and r["chem"] == "oxidation"}
    com = sorted(set(one) & set(five)); a = [float(one[s]["rmsd_added"]) for s in com]; b = [float(five[s]["rmsd_added"]) for s in com]
    from scipy.stats import wilcoxon
    p = wilcoxon(a, b).pvalue if len(com) > 5 else float("nan")
    rows.append((NAME[m], len(com), med(a), cat(a), med(b), cat(b), f"{np.median(b)-np.median(a):+.2f}", f"{p:.2g}"))
tsv("S8_one_vs_five_samples", ["model", "common sites", "1 sample median (Å)", "> 2 Å (%)", "5 samples median (Å)", "> 2 Å (%)", "Δ median (Å)", "p (Wilcoxon)"], rows)
# S9 — R10 ko'milgan/sirt va R7 uzunlik
rows = []
for m in M:
    Rm = [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"]
    for lab, f in (("buried (RSA < 20 %)", lambda r: r["buried"] == "1"), ("exposed", lambda r: r["buried"] == "0"),
                   ("chain ≤ 256", lambda r: int(r["chain_len"]) <= 256), ("chain 257–600", lambda r: 256 < int(r["chain_len"]) <= 600), ("chain > 600", lambda r: int(r["chain_len"]) > 600)):
        v = [float(r["rmsd_added"]) for r in Rm if f(r)]
        rows.append((NAME[m], lab, len(v), med(v), cat(v)))
tsv("S9_burial_and_length_strata", ["model", "stratum", "sites", "median added-atom RMSD (Å)", "> 2 Å (%)"], rows)
print("supplement TSVs:", sorted(os.listdir(OUT)))
