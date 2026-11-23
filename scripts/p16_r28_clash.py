#!/usr/bin/env python3
"""R28 (REJA §5, o'lchovdan OLDIN): qo'shilgan PTM atomlaridan boshqa qoldiqlarning og'ir atomlarigacha minimal masofa; to'qnashuv < 2.2 A.
Har model, R18 dan o'tgan saytlar, `mod` bashorati. Bir xil raqamli qoldiq (RareFold A/B nusxasi ham) chiqariladi.
Nazorat: o'sha saytlarning eksperimental strukturasi (shu zanjir, vodorodsiz, altloc A). Chiqish: benchmark/r28_clash.tsv + stdout."""
import csv, glob, gzip, collections, sys
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
BASE = "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"
sys.path.insert(0, f"{BASE}/scripts"); import geom_common as G
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
P5 = {"chai": "pred.model_idx_0.cif.p5.pdb", "af3": "model.cif.p5.pdb"}
def mod_path(model, s):
    if model == "rarefold": return f"{BASE}/benchmark/run_rarefold/{s}/mod/{s}_pred.pdb", "B"
    if model in P5: return f"{BASE}/benchmark/run_{model}/{s}/mod/{P5[model]}", "A"
    q = glob.glob(f"{BASE}/benchmark/run_boltz/{s}/mod/boltz_results_*/predictions/*/*_model_0.cif.p5.pdb"); return (q[0] if q else None), "A"
def tgt_pos(s):
    X = "".join(l.strip() for l in open(f"{BASE}/benchmark/sites2/{s}/{s}_X.fasta") if l[0] != ">")
    CX = "".join(l.strip() for l in open(f"{BASE}/benchmark/sites2/{s}/{s}_canonX.fasta") if l[0] != ">")
    return next(i for i, (a, b) in enumerate(zip(X, CX)) if a != b) + 1
def pred_min(path, tch, tp, code):
    tgt, other = {}, []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")): continue
        a = l[12:16].strip()
        if a[:1] in "HD": continue
        rn, ch, nm = int(l[22:26]), l[21], l[17:20]
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if rn == tp and ch == tch and nm == code: tgt[a] = xyz
        elif rn != tp: other.append(xyz)
    _, add = G.split_atoms(code, set(tgt))
    A = np.array([tgt[a] for a in add if a in tgt]); O = np.array(other)
    if not len(A) or not len(O): return None
    return float(np.min(np.linalg.norm(A[:, None, :] - O[None, :, :], axis=2)))
_c = {}
def exp_min(s):
    m = ann[s]; pdb, ch, rn, code = m["pdb"], m["chain"], int(m["res_num"]), m["code"]
    if pdb not in _c:
        _c.clear(); _c[pdb] = MMCIF2Dict(gzip.open(f"/home/md/rarefold_db/cif/{pdb}.cif.gz", "rt"))
    d = _c[pdb]; m0 = d.get("_atom_site.pdbx_PDB_model_num", ["1"])[0]
    for chain in (ch, m.get("auth_chain")):
        tgt, other = {}, []
        for a, cm, ach, ls, x, y, z, alt, el, mm in zip(d["_atom_site.label_atom_id"], d["_atom_site.label_comp_id"], d["_atom_site.auth_asym_id"],
                d["_atom_site.label_seq_id"], d["_atom_site.Cartn_x"], d["_atom_site.Cartn_y"], d["_atom_site.Cartn_z"], d["_atom_site.label_alt_id"],
                d["_atom_site.type_symbol"], d.get("_atom_site.pdbx_PDB_model_num", ["1"] * 10**7)):
            if ach != chain or ls in ".?" or alt not in ".?A" or el in ("H", "D") or mm != m0: continue
            xyz = np.array([float(x), float(y), float(z)])
            if int(ls) == rn and cm == code: tgt[a] = xyz
            elif int(ls) != rn: other.append(xyz)
        if tgt:
            _, add = G.split_atoms(code, set(tgt)); A = np.array([tgt[a] for a in add])
            if len(A) and other: return float(np.min(np.linalg.norm(A[:, None, :] - np.array(other)[None, :, :], axis=2)))
    return None
rows = []
for model in ("rarefold", "boltz", "chai", "af3"):
    for r in csv.DictReader(open(f"{BASE}/benchmark/results_{model}.tsv"), delimiter="\t"):
        if r["status"] != "OK" or r["bb_gate"] != "1" or r.get("complete", "1") != "1" or not r["rmsd_added"]: continue
        s = r["site"]; p, tch = mod_path(model, s)
        if not p: continue
        try: dm = pred_min(p, tch, tgt_pos(s), r["code"])
        except Exception: dm = None
        if dm is None: continue
        rows.append(dict(model=model, site=s, chem=r["chem"], rmsd_added=float(r["rmsd_added"]), min_dist=round(dm, 3)))
exp = {}
for s in sorted({r["site"] for r in rows}):
    try: exp[s] = exp_min(s)
    except Exception: exp[s] = None
with open(f"{BASE}/benchmark/r28_clash.tsv", "w") as o:
    o.write("model\tsite\tchem\trmsd_added\tmin_dist_pred\tmin_dist_exp\n")
    for r in rows: o.write(f"{r['model']}\t{r['site']}\t{r['chem']}\t{r['rmsd_added']}\t{r['min_dist']}\t{exp.get(r['site'])}\n")
def rate(v): return f"{100*np.mean(np.array(v) < 2.2):.0f}% (n={len(v)})" if v else "—"
for scope in ("oxidation", "all"):
    print(f"\n=== R28 — {scope} (to'qnashuv: qo'shilgan atom ↔ boshqa qoldiq < 2.2 Å)")
    for model in ("rarefold", "boltz", "chai", "af3"):
        R = [r for r in rows if r["model"] == model and (scope == "all" or r["chem"] == "oxidation")]
        cat = [r["min_dist"] for r in R if r["rmsd_added"] > 2]; good = [r["min_dist"] for r in R if r["rmsd_added"] <= 1]
        ex = [exp[r["site"]] for r in R if exp.get(r["site"]) is not None]
        rc = np.mean(np.array(cat) < 2.2) if cat else np.nan
        v = "—" if not cat else ("TO'G'RI GEOMETRIYA, NOTO'G'RI ROTAMER" if rc < 0.10 else "IMKONSIZ TO'QNASHUVLAR" if rc >= 0.25 else "oraliq (tavsifiy)")
        print(f"  {model:8} halokatli: {rate(cat):14} · to'g'ri (≤1 Å): {rate(good):14} · eksperiment: {rate(ex):14} · "
              f"median min-masofa halokatli {np.median(cat) if cat else float('nan'):.2f} Å ⇒ {v}")
