#!/usr/bin/env python3
"""R24 (kristall panjara qo'shnilari) va R25 (pol: bir xil vs turli panjara). Qoidalar REJA §5 da o'lchovdan OLDIN.
Ishlatish (gemmi kerak): envs/chai1/bin/python scripts/p12_crystal_context.py
Chiqish: benchmark/lattice_contacts.tsv, benchmark/noise_floor_cell.tsv, jadvallar stdout ga."""
import csv, gzip, os, sys, collections
import numpy as np, gemmi
from scipy.stats import mannwhitneyu
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
def fl(x):
    try: return float(x)
    except: return None
def md(v): v = [x for x in v if x is not None]; return float(np.median(v)) if v else None
WATER = {"HOH", "DOD", "WAT"}
METALS = {"ZN","FE","CU","MN","MG","CA","NI","CO","NA","K","CD","HG","FE2","CU1"}
# ---------- R25: panjara parametrlari ----------
_cell = {}
def cell(pdb):
    if pdb not in _cell:
        try:
            doc = gemmi.cif.read(f"{CIF}/{pdb}.cif.gz"); b = doc.sole_block()
            v = [fl(b.find_value(f"_cell.{k}")) for k in ("length_a","length_b","length_c","angle_alpha","angle_beta","angle_gamma")]
            sg = (b.find_value("_symmetry.space_group_name_H-M") or b.find_value("_space_group.name_H-M_alt") or "").strip("'\" ").replace(" ", "")
            _cell[pdb] = (sg, v) if None not in v and sg else None
        except Exception: _cell[pdb] = None
    return _cell[pdb]
def same_cell(a, b):
    ca, cb = cell(a), cell(b)
    if not ca or not cb: return None
    if ca[0] != cb[0]: return False
    la, lb = ca[1], cb[1]
    return all(abs(la[i] - lb[i]) / la[i] <= 0.01 for i in range(3)) and all(abs(la[i] - lb[i]) <= 1.0 for i in range(3, 6))
CLS = {}
for c in "CSO CSD OCS MHO CSX".split(): CLS[c] = "oxidation"
for c in "SEP TPO PTR".split(): CLS[c] = "phospho"
for c in "MLY MLZ M3L ALY".split(): CLS[c] = "methyl/acetyl"
noise = list(csv.DictReader(open(f"{BASE}/benchmark/noise_floor.tsv"), delimiter="\t"))
out = []
for r in noise:
    if (fl(r["bb_rmsd"]) or 9) > 0.5 or fl(r["loc_added"]) is None: continue
    s = same_cell(r["a"], r["b"])
    out.append(dict(code=r["code"], a=r["a"], b=r["b"], loc_added=fl(r["loc_added"]), same_cell=("NA" if s is None else int(s))))
with open(f"{BASE}/benchmark/noise_floor_cell.tsv", "w") as o:
    o.write("code\ta\tb\tloc_added\tsame_cell\n")
    for r in out: o.write(f"{r['code']}\t{r['a']}\t{r['b']}\t{r['loc_added']}\t{r['same_cell']}\n")
print("=== R25: shovqin poli (qo'shilgan atomlar, bb <= 0.5) — bir xil vs turli panjara")
print(f"  juftlar: {len(out)} · bir xil {sum(r['same_cell']==1 for r in out)} · turli {sum(r['same_cell']==0 for r in out)} · NA {sum(r['same_cell']=='NA' for r in out)}")
for k in ["oxidation", "phospho", "methyl/acetyl", "Other", "ALL"]:
    sub = [r for r in out if k == "ALL" or CLS.get(r["code"], "Other") == k]
    s1 = [r["loc_added"] for r in sub if r["same_cell"] == 1]; s0 = [r["loc_added"] for r in sub if r["same_cell"] == 0]
    if len(s1) >= 5 and len(s0) >= 5:
        p = mannwhitneyu(s0, s1).pvalue; ratio = md(s0) / md(s1) if md(s1) else float("nan")
        verdict = "OSHIRADI" if ratio >= 1.5 and p < 0.05 else "sezgir emas"
        print(f"  {k:14} bir xil n={len(s1):4} median {md(s1):.2f} · turli n={len(s0):4} median {md(s0):.2f} · nisbat {ratio:.2f} · p={p:.2g} ⇒ {verdict}")
    else: print(f"  {k:14} bir xil n={len(s1)} · turli n={len(s0)} (kam)")
# ---------- R24: panjara qo'shnilari ----------
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
sites = set()
res = {}
for model in ("rarefold", "boltz", "chai", "af3"):
    sys.path.insert(0, f"{BASE}/scripts"); import main_sel as MS   # R29: asosiy rejim (5 namuna)
    res[model] = [r for r in MS.results_rows(model) if r["status"] == "OK"]
    sites |= {r["site"] for r in res[model]}
ctx = {}
for s in sorted(sites):
    m = ann[s]; code = m["code"]
    try:
        st = gemmi.read_structure(f"{CIF}/{m['pdb']}.cif.gz"); st.setup_entities(); st.remove_hydrogens(); mdl = st[0]
    except Exception: ctx[s] = None; continue
    tgt = None
    for ch in mdl:
        if ch.name not in (m["chain"], m.get("auth_chain")): continue
        for rr in ch:
            if rr.name == code and rr.label_seq == int(m["res_num"]): tgt = (ch.name, rr); break
        if tgt: break
    if not tgt: ctx[s] = None; continue
    ns = gemmi.NeighborSearch(mdl, st.cell, 6).populate()
    kinds = set()
    for a in tgt[1]:
        if a.name in ("N", "CA", "C", "O", "CB") or (a.altloc not in ("\0", "A")): continue
        for mk in ns.find_atoms(a.pos, "\0", radius=5.0):
            cra = mk.to_cra(mdl)
            if cra.residue.name in WATER: continue
            img = mk.image_idx
            if cra.chain.name == tgt[0] and cra.residue.seqid == tgt[1].seqid and img == 0: continue
            d = st.cell.find_nearest_pbc_image(a.pos, cra.atom.pos, img).dist() if img else cra.atom.pos.dist(a.pos)
            if d > 5.0: continue
            if img != 0: kinds.add("lattice")
            elif cra.residue.name in METALS or cra.atom.element.name.upper() in METALS: kinds.add("metal")
            elif cra.residue.het_flag == "H": kinds.add("ligand")
            elif cra.chain.name != tgt[0]: kinds.add("other_chain")
    ctx[s] = kinds
with open(f"{BASE}/benchmark/lattice_contacts.tsv", "w") as o:
    o.write("site\tcontacts_5A\n")
    for s, k in sorted(ctx.items()): o.write(f"{s}\t{'NA' if k is None else (','.join(sorted(k)) or 'none')}\n")
print(f"\n=== R24: panjara qo'shnilari — {len(ctx)} sayt; panjara kontaktli: {sum(1 for k in ctx.values() if k and 'lattice' in k)} · "
      f"har qanday kontaktli: {sum(1 for k in ctx.values() if k)} · kontaktsiz: {sum(1 for k in ctx.values() if k is not None and not k)} · NA {sum(1 for k in ctx.values() if k is None)}")
for model, R in res.items():
    G = [r for r in R if r["bb_gate"] == "1" and r.get("complete", "1") == "1" and fl(r["rmsd_added"]) is not None and ctx.get(r["site"]) is not None]
    for lab, sub in (("hamma sinflar", G), ("oksidlanish", [r for r in G if r["chem"] == "oxidation"])):
        w = [fl(r["rmsd_added"]) for r in sub if "lattice" in ctx[r["site"]]]; wo = [fl(r["rmsd_added"]) for r in sub if "lattice" not in ctx[r["site"]]]
        if len(w) >= 5 and len(wo) >= 5:
            p = mannwhitneyu(w, wo).pvalue; dlt = md(w) - md(wo)
            print(f"  R24a {model:8} {lab:13} panjara-kontaktli n={len(w):3} {md(w):.2f} · kontaktsiz n={len(wo):3} {md(wo):.2f} · Δ={dlt:+.2f} p={p:.2g} ⇒ "
                  f"{'HISSA QOSHADI' if dlt >= 0.5 and p < 0.05 else 'tushuntirilmaydi'}")
        else: print(f"  R24a {model:8} {lab:13} kontaktli n={len(w)} · kontaktsiz n={len(wo)} (kam)")
    ox = [r for r in G if r["chem"] == "oxidation"]; free = [r for r in ox if not ctx[r["site"]]]
    def rung(rs):
        m_ = md([fl(r["rmsd_added"]) for r in rs]); fa = md([fl(r["floor_added"]) for r in rs]); oa = md([fl(r["oracle_added"]) for r in rs])
        ma = md([fl(r["modal_added"]) for r in rs]); S = md([fl(r["skill"]) for r in rs])
        if None in (m_, fa, oa, ma): return m_, "—"
        return m_, ("R6a" if m_ <= 1.5*fa else "R6b-strong" if (m_ <= 2*oa and (S or 0) >= 0.85) else "R6b-weak" if m_ < ma - 0.3 else "R6c")
    a, ra = rung(ox); b, rb = rung(free) if len(free) >= 5 else (None, "kam")
    print(f"  R24b {model:8} oksidlanish: hamma n={len(ox)} {a:.2f} {ra} · kontaktsiz n={len(free)} {b if b is None else round(b,2)} {rb} ⇒ "
          f"{'hukm kontekstga bogliq emas' if ra == rb else 'POGONA OZGARDI'}")
