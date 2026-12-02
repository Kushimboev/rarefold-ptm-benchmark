#!/usr/bin/env python3
"""tashqi taqriz #5 (09_external_review_questions) savollari uchun o'lchovlar. 0 GPU, faqat mavjud fayllar.
Q2 canon ota atomlari · Q4 uzunlik/ko'milganlik qatlamlari · Q5 kristall konteksti (metall, ligand,
interfeys, 5 A) · Q6 oqsil bo'yicha klaster-mustahkam boshma-bosh · Q7 ortiqcha ishonch."""
import csv, gzip, collections, sys
import os
import numpy as np
from scipy.stats import wilcoxon, mannwhitneyu
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
sys.path.insert(0, f"{BASE}/scripts"); import geom_common as G
def L(m): return [r for r in csv.DictReader(open(f"{BASE}/benchmark/results_{m}.tsv"), delimiter="\t") if r["status"] == "OK"]
def f(x):
    try: return float(x)
    except: return None
def md(v): v = [x for x in v if x is not None]; return round(float(np.median(v)), 2) if v else None
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
RF, BZ = L("rarefold"), L("boltz")
RFg = [r for r in RF if r["bb_gate"] == "1"]; BZg = [r for r in BZ if r["bb_gate"] == "1"]

print("== Q2: ota atomlar xatosi — mod bashorati vs PTM siz canon bashorati (darvozadan o'tganlar)")
for name, T in (("RareFold", RFg), ("Boltz-2", BZg)):
    for c in ("oxidation", "methyl", "adduct", "other"):
        rs = [r for r in T if r["chem"] == c]
        if len(rs) < 5: continue
        cp = [f(r["rmsd_canon_parent"]) for r in rs]
        print(f"  {name:8} {c:10} n={len(rs):3}  parent(mod) {md([f(r['rmsd_parent']) for r in rs])}  "
              f"parent(canon) {md(cp)}  canon<=0.5A: {sum(1 for x in cp if x is not None and x <= 0.5)}/{len(rs)}  "
              f"added(mod) {md([f(r['rmsd_added']) for r in rs])}")

print("\n== Q4: qatlamlar (RareFold, darvozadan o'tganlar): uzunlik <=256 / >256, ko'milgan / sirt")
for c in ("oxidation", "methyl", "adduct", "other"):
    rs = [r for r in RFg if r["chem"] == c]
    for lab, sub in (("<=256", [r for r in rs if int(r["chain_len"]) <= 256]), (">256", [r for r in rs if int(r["chain_len"]) > 256]),
                     ("buried", [r for r in rs if r["buried"] == "1"]), ("exposed", [r for r in rs if r["buried"] == "0"])):
        print(f"  {c:10} {lab:7} n={len(sub):3}  added {md([f(r['rmsd_added']) for r in sub])}  "
              f"halok {100*np.mean([f(r['rmsd_added'])>2 for r in sub]) if sub else float('nan'):.0f}%")
gate_len = collections.defaultdict(list)
for r in RF: gate_len["<=256" if int(r["chain_len"]) <= 256 else ">256"].append(r["bb_gate"] == "1")
print("  R18 darvozasi uzunlik bo'yicha:", {k: f"{sum(v)}/{len(v)}" for k, v in gate_len.items()})

def h2h(label, pred):
    a = {r["site"]: r for r in RFg}; b = {r["site"]: r for r in BZg}
    com = [s for s in sorted(set(a) & set(b)) if pred(a[s])]
    x = np.array([f(a[s]["rmsd_added"]) for s in com]); y = np.array([f(b[s]["rmsd_added"]) for s in com])
    if len(com) < 5: print(f"  {label:34} n={len(com)} (kam)"); return com
    print(f"  {label:34} n={len(com):3}  RF {np.median(x):.2f}  BZ {np.median(y):.2f}  BZ yaxshi {int((y<x).sum())}/{len(com)}  "
          f"Wilcoxon p={wilcoxon(x,y).pvalue:.3g}")
    return com
print("\n== Q4/Q6: boshma-bosh (ikkala modelda darvozadan o'tgan umumiy saytlar)")
com = h2h("hammasi", lambda r: True)
h2h("faqat oksidlanish", lambda r: r["chem"] == "oxidation")
h2h("<=256", lambda r: int(r["chain_len"]) <= 256)
h2h(">256", lambda r: int(r["chain_len"]) > 256)
h2h("ko'milgan", lambda r: r["buried"] == "1")
h2h("sirt", lambda r: r["buried"] == "0")
# Q6: klaster — har UniProt bitta (saytlar medianasi)
a = {r["site"]: r for r in RFg}; b = {r["site"]: r for r in BZg}
cl = collections.defaultdict(list)
for s in com: cl[ann[s]["acc"]].append((f(a[s]["rmsd_added"]), f(b[s]["rmsd_added"])))
x = np.array([np.median([p[0] for p in v]) for v in cl.values()]); y = np.array([np.median([p[1] for p in v]) for v in cl.values()])
print(f"  har oqsil BIR marta (UniProt medianasi)  n={len(cl):3}  RF {np.median(x):.2f}  BZ {np.median(y):.2f}  "
      f"BZ yaxshi {int((y<x).sum())}/{len(cl)}  Wilcoxon p={wilcoxon(x,y).pvalue:.3g}")
for c in ("oxidation", "methyl", "adduct", "other"):
    rs = [r for r in RFg if r["chem"] == c]
    print(f"  RareFold {c:10}: {len(rs)} sayt, {len({ann[r['site']]['acc'] for r in rs})} mustaqil UniProt, "
          f"{len({r['site'].split('_')[1] for r in rs})} PDB")

print("\n== Q5: kristall konteksti — nishon yon zanjirining (CB dan tashqari) 5 A ichida nima bor")
METALS = {"ZN","FE","CU","MN","MG","CA","NI","CO","NA","K","CD","HG","FE2","CU1"}
WATER = {"HOH", "DOD", "WAT"}
def context(site):
    m = ann[site]; pdb, ch, rn, code = m["pdb"], m["chain"], int(m["res_num"]), m["code"]
    d = MMCIF2Dict(gzip.open(f"/home/md/rarefold_db/cif/{pdb}.cif.gz", "rt"))
    cols = [d[k] for k in ("_atom_site.group_PDB", "_atom_site.label_atom_id", "_atom_site.label_comp_id", "_atom_site.auth_asym_id",
                           "_atom_site.label_asym_id", "_atom_site.label_seq_id", "_atom_site.label_entity_id", "_atom_site.type_symbol",
                           "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z", "_atom_site.label_alt_id")]
    mdl = d.get("_atom_site.pdbx_PDB_model_num", ["1"] * len(cols[0]))
    tgt, rest = [], []
    tgt_ent = None
    for g, an, cm, ach, lch, ls, ent, el, x, y, z, alt, mm in zip(*cols, mdl):
        if mm != mdl[0] or alt not in (".", "?", "A") or el in ("H", "D"): continue
        xyz = np.array([float(x), float(y), float(z)])
        if ach == ch and ls == str(rn) and cm == code:
            if an not in ("N", "CA", "C", "O", "CB"): tgt.append(xyz)
            tgt_ent = ent; continue
        rest.append((g, cm, ach, ent, el, xyz))
    if not tgt: return None
    T = np.array(tgt); out = set()
    for g, cm, ach, ent, el, xyz in rest:
        if np.min(np.linalg.norm(T - xyz, axis=1)) > 5.0: continue
        if cm in WATER: continue
        if el.upper() in METALS or cm in METALS: out.add("metall")
        elif g == "HETATM" and cm not in G.PARENT and len(cm) <= 3 and cm not in ("MSE",): out.add("ligand")
        elif ach != ch: out.add("boshqa_zanjir")
    return out
ctx = {}
for r in RF:
    try: ctx[r["site"]] = context(r["site"])
    except Exception as e: ctx[r["site"]] = None
for c in ("oxidation", "methyl", "adduct", "other"):
    rs = [r for r in RFg if r["chem"] == c]
    cnt = collections.Counter(k for r in rs for k in (ctx[r["site"]] or ()))
    free = [r for r in rs if ctx[r["site"]] is not None and not ctx[r["site"]]]
    busy = [r for r in rs if ctx[r["site"]]]
    print(f"  {c:10} n={len(rs):3}  {dict(cnt)}  kontaktsiz {len(free)}: added {md([f(r['rmsd_added']) for r in free])} · "
          f"kontaktli {len(busy)}: added {md([f(r['rmsd_added']) for r in busy])}")
bz = {r["site"]: r for r in BZg}
free = [s for s in bz if ctx.get(s) is not None and not ctx[s]]; busy = [s for s in bz if ctx.get(s)]
print(f"  Boltz-2 (hammasi)  kontaktsiz {len(free)}: added {md([f(bz[s]['rmsd_added']) for s in free])} · "
      f"kontaktli {len(busy)}: added {md([f(bz[s]['rmsd_added']) for s in busy])}")
with open(f"{BASE}/benchmark/site_context.tsv", "w") as o:
    o.write("site\tcontext_5A\n")
    for s, v in sorted(ctx.items()): o.write(f"{s}\t{'NA' if v is None else (','.join(sorted(v)) or 'none')}\n")

print("\n== Q7: ortiqcha ishonch (darvozadan o'tganlar; plDDT = nishon qoldiq bo'yicha o'rtacha)")
for name, T in (("RareFold", RFg), ("Boltz-2", BZg)):
    cat = [r for r in T if f(r["rmsd_added"]) is not None and f(r["rmsd_added"]) > 2.0 and f(r["plddt_mod"]) is not None]
    good = [r for r in T if f(r["rmsd_added"]) is not None and f(r["rmsd_added"]) <= 1.0 and f(r["plddt_mod"]) is not None]
    print(f"  {name:8} halokatli (>2A) n={len(cat):3}: plDDT>=90 {sum(f(r['plddt_mod'])>=90 for r in cat)}, >=70 {sum(f(r['plddt_mod'])>=70 for r in cat)}, "
          f"median {md([f(r['plddt_mod']) for r in cat])} | to'g'ri (<=1A) n={len(good)}: median {md([f(r['plddt_mod']) for r in good])}")
    if len(cat) >= 3 and len(good) >= 3:
        print(f"           Mann-Whitney (halokatli vs to'g'ri plDDT) p={mannwhitneyu([f(r['plddt_mod']) for r in cat],[f(r['plddt_mod']) for r in good]).pvalue:.3g}")
