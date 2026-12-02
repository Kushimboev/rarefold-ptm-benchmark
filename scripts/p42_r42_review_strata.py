#!/usr/bin/env python3
"""R42 (POST HOC — tashqi taqriz 2026-12-02): oldindan yozilgan hukmlarni (R34 va b.) O'ZGARTIRMAYDI, faqat qatlamlaydi.
 A2  pLDDT ≥ 90 dagi halokat ulushi: PTM sinfi bo'yicha, metil-lizinsiz, sayt- va UniProt-vaznli; PTM/kanonik nisbati,
     UniProt-klaster bootstrap 95 % CI (2000) — manba benchmark/r34_points_<model>.tsv (p27).
 A3  moslangan distal kanonik nazorat kimyo bo'yicha: qattiq (F Y W H I L V) vs qutbli/egiluvchan (R N D Q E K M S T C), Met alohida.
 A4  oksidlanish halokatlari: ota atomlar (Cβ–Sγ; χ1) ham siljiganmi (mod-bashorat rmsd_parent > 1 Å) yoki faqat qo'shilgan atomlar.
 A7  kontakt (ligand/metal/boshqa zanjir/lattice ≤ 5 Å) bo'yicha halokat ulushi va mediana.
 A9  metil-lizin: Q25252 (0.488 metillangan Lys, R32 chegarasi 0.50) kimyoviy deb olinsa "biologik" qism.
Chiqish: benchmark/r42_strata.json (+ ekranga xulosa)"""
import os, csv, json, statistics as st, collections, random
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
T = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
MODELS = {"boltz": "boltz_s5", "chai": "chai_s5", "af3": "af3_s5"}
OX = {"CSO", "CSD", "OCS", "MHO"}
ok = lambda r: r.get("status") == "OK" and r["bb_gate"] == "1" and r.get("complete", "1") == "1" and r["rmsd_added"] not in ("", "None")
random.seed(42); out = {}
def rates(pts):   # pts: list of (uniprot, catastrophic)
    if not pts: return None
    site = sum(c for _, c in pts) / len(pts)
    byu = collections.defaultdict(list); [byu[u].append(c) for u, c in pts]
    return site, st.mean(sum(v) / len(v) for v in byu.values()), len(pts), len(byu)
import numpy as np
def boot_ratio(ptm, can, n=2000, seed=1):
    """p27_r34_matched_control.cl_boot bilan AYNAN bir xil sxema: UniProt klaster, n resample, default_rng(seed), 2.5/97.5 persentil."""
    items = [dict(acc=u, y=c, k="p") for u, c in ptm] + [dict(acc=u, y=c, k="c") for u, c in can]
    by = collections.defaultdict(list); [by[x["acc"]].append(x) for x in items]
    keys = list(by); rng = np.random.default_rng(seed); vals = []
    for _ in range(n):
        smp = [x for k in rng.choice(keys, len(keys)) for x in by[k]]
        a = [x["y"] for x in smp if x["k"] == "p"]; b = [x["y"] for x in smp if x["k"] == "c"]
        if a and b and np.mean(b) > 0: vals.append(np.mean(a) / np.mean(b))
    return tuple(float(v) for v in np.percentile(vals, [2.5, 97.5])) if vals else (None, None)
# S14 da oldindan yozilgan (R34) qatorlar uchun CI aynan o'sha jadvaldan olinadi — ikki jadval bir xil bo'lsin
S14 = {(r[0], r[1]): r[10] for r in csv.reader(open(f"{BASE}/paper/supplement/S14_matched_distal_control.tsv"), delimiter="\t")}
NM = {"boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
def s14_ci(m, k):
    v = S14.get((NM[m], {"all": "all classes", "oxidation": "oxidised Cys/Met"}.get(k, "")))
    if not v: return None
    lo, hi = v.split(" [")[1].rstrip("]").split("–"); return float(lo), float(hi)
for m in MODELS:
    pts = T(f"{BASE}/benchmark/r34_points_{m}.tsv"); hi = [p for p in pts if float(p["plddt"]) >= 90]
    cat = lambda p: p["catastrophic"] in ("1", "True", "true")
    can = [(p["uniprot"], cat(p)) for p in hi if p["kind"] != "ptm"]
    res = {}
    for name, f in [("all", lambda p: True), ("no_methyl", lambda p: p["chem"] != "methyl")] + [(c, (lambda c: lambda p: p["chem"] == c)(c)) for c in sorted({p["chem"] for p in pts if p["kind"] == "ptm"})]:
        ptm = [(p["uniprot"], cat(p)) for p in hi if p["kind"] == "ptm" and f(p)]
        cn = [(p["uniprot"], cat(p)) for p in hi if p["kind"] != "ptm" and f(p)]
        rp, rc = rates(ptm), rates(cn)
        if not rp or not rc: continue
        lo, up = s14_ci(m, name) or (boot_ratio(ptm, cn) if len(ptm) >= 5 else (None, None))
        res[name] = dict(ptm_site=rp[0], ptm_uniprot=rp[1], n_ptm=rp[2], n_ptm_prot=rp[3], can_site=rc[0], can_uniprot=rc[1], n_can=rc[2],
                         ratio=rp[0] / rc[0] if rc[0] else None, ratio_ci=[lo, up])
    rigid, polar = set("FYWHILV"), set("RNDQEKMSTC")
    aa = {"PHE": "F", "TYR": "Y", "TRP": "W", "HIS": "H", "ILE": "I", "LEU": "L", "VAL": "V", "ARG": "R", "ASN": "N", "ASP": "D", "GLN": "Q", "GLU": "E", "LYS": "K", "MET": "M", "SER": "S", "THR": "T", "CYS": "C"}
    a3 = {}
    for nm, sel in (("rigid", rigid), ("polar_flexible", polar), ("Met", {"M"})):
        for sub, f in (("all", lambda p: True), ("oxidation", lambda p: p["chem"] == "oxidation")):
            x = [p for p in pts if p["kind"] != "ptm" and aa.get(p["resname"], p["resname"]) in sel and f(p)]
            h = [cat(p) for p in x if float(p["plddt"]) >= 90]
            if x: a3[f"{nm}_{sub}"] = dict(n=len(x), median_rmsd=st.median(float(p["rmsd"]) for p in x), cat_at_90=(sum(h) / len(h) if h else None), n90=len(h))
    R = [r for r in T(f"{BASE}/benchmark/results_{MODELS[m]}.tsv") if ok(r) and r["code"] in OX]
    catx = [r for r in R if float(r["rmsd_added"]) > 2]
    par = [float(r["rmsd_parent"]) for r in catx if r["rmsd_parent"] not in ("", "None")]
    a4 = dict(n_ox=len(R), n_cat=len(catx), parent_gt1=sum(v > 1 for v in par), parent_median=st.median(par) if par else None,
              noncat_parent_median=st.median(float(r["rmsd_parent"]) for r in R if float(r["rmsd_added"]) <= 2 and r["rmsd_parent"] not in ("", "None")))
    lc = {r["site"]: r["contacts_5A"] for r in T(f"{BASE}/benchmark/lattice_contacts.tsv")}
    a7 = {}
    for nm, f in (("contact_free", lambda s: lc.get(s, "none") in ("", "none")), ("any_contact", lambda s: lc.get(s, "none") not in ("", "none")),
                  ("lattice_only", lambda s: lc.get(s, "") == "lattice")):
        x = [float(r["rmsd_added"]) for r in R if f(r["site"])]
        if x: a7[nm] = dict(n=len(x), median=st.median(x), cat=sum(v > 2 for v in x) / len(x))
    s12 = {r["site"]: r for r in T(f"{BASE}/paper/supplement/S12_methyl_origin.tsv")}
    Rm = [r for r in T(f"{BASE}/benchmark/results_{MODELS[m]}.tsv") if ok(r) and r["site"] in s12]
    a9 = {}
    for nm, f in (("biological_R32", lambda r: s12[r["site"]]["label (R32)"] == "biological"),
                  ("biological_without_Q25252", lambda r: s12[r["site"]]["label (R32)"] == "biological" and s12[r["site"]]["UniProt"] != "Q25252"),
                  ("Q25252", lambda r: s12[r["site"]]["UniProt"] == "Q25252")):
        x = [float(r["rmsd_added"]) for r in Rm if f(r)]
        if x: a9[nm] = dict(n=len(x), n_prot=len({s12[r["site"]]["UniProt"] for r in Rm if f(r)}), median=st.median(x), cat=sum(v > 2 for v in x) / len(x))
    out[m] = dict(A2=res, A3=a3, A4=a4, A7=a7, A9=a9)
json.dump(out, open(f"{BASE}/benchmark/r42_strata.json", "w"), indent=1)
f = lambda v: "—" if v is None else (f"{100*v:.0f}%" if v <= 1.0001 else f"{v:.2f}")
for m, d in out.items():
    print(f"== {m}")
    for k in ("all", "no_methyl", "oxidation", "methyl", "other", "adduct", "phospho"):
        if k in d["A2"]:
            x = d["A2"][k]; print(f"  A2 {k:10} PTM {f(x['ptm_site'])} (UniProt-w {f(x['ptm_uniprot'])}, n {x['n_ptm']}/{x['n_ptm_prot']} prot) vs can {f(x['can_site'])} → ratio {x['ratio']:.1f} CI {x['ratio_ci'][0] and round(x['ratio_ci'][0],1)}–{x['ratio_ci'][1] and round(x['ratio_ci'][1],1)}")
    print("  A3", {k: (v["n90"], f(v["cat_at_90"]), round(v["median_rmsd"], 2)) for k, v in d["A3"].items()})
    print("  A4", d["A4"]); print("  A7", {k: (v["n"], round(v["median"], 2), f(v["cat"])) for k, v in d["A7"].items()}); print("  A9", {k: (v["n"], v["n_prot"], round(v["median"], 2), f(v["cat"])) for k, v in d["A9"].items()})
