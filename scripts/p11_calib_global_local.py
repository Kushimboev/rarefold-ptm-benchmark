#!/usr/bin/env python3
"""R23 — kalibratsiya GLOBAL vs LOKAL, bir xil saytlarda, bir xil pLDDT bilan (qoida REJA §5 da o'lchovdan OLDIN).
  G   : butun zanjir Cα Kabsch (bashorat -> eksperiment, label_seq bo'yicha) -> qo'shilgan atomlar RMSD (simmetriya-tuzatilgan),
        HAMMA tahlil qilingan saytlar (darvozasiz) — RareFold maqolasi uslubi
  G18 : G, faqat R18 dan o'tgan saytlar
  L   : lokal ramka + R18 (results_<model>.tsv dagi rmsd_added; R3 bilan bir xil)
Ishlatish: p11_calib_global_local.py [rarefold] [boltz] -> benchmark/calib_global_local.tsv + jadval"""
import sys, os, csv, glob, gzip, collections
import numpy as np
from scipy.stats import spearmanr
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
sys.path.insert(0, f"{BASE}/scripts"); import geom_common as G
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
def fl(x):
    try: return float(x)
    except: return None
def pdb_atoms(path):
    R = collections.defaultdict(dict)
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")):
            a = l[12:16].strip()
            if a[:1] in "HD": continue
            R[(l[21], int(l[22:26]))][a] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return R
_c = {}
def exp_chain(pdb, chains, code, rn):
    if pdb not in _c:
        d = MMCIF2Dict(gzip.open(f"/home/md/rarefold_db/cif/{pdb}.cif.gz", "rt")); at = collections.defaultdict(dict); comp = {}
        m0 = d.get("_atom_site.pdbx_PDB_model_num", ["1"])[0]
        for a, cm, ach, ls, x, y, z, alt, mm in zip(d["_atom_site.label_atom_id"], d["_atom_site.label_comp_id"], d["_atom_site.auth_asym_id"],
                d["_atom_site.label_seq_id"], d["_atom_site.Cartn_x"], d["_atom_site.Cartn_y"], d["_atom_site.Cartn_z"],
                d["_atom_site.label_alt_id"], d.get("_atom_site.pdbx_PDB_model_num", ["1"] * 10**7)):
            if ls in ".?" or alt not in ".?A" or a[:1] in "HD" or mm != m0: continue
            at[(ach, int(ls))][a] = np.array([float(x), float(y), float(z)]); comp[(ach, int(ls))] = cm
        _c.clear(); _c[pdb] = (at, comp)
    at, comp = _c[pdb]
    for ch in chains:
        if ch and comp.get((ch, rn)) == code:
            return ch, {k[1]: v for k, v in at.items() if k[0] == ch}
    return None, None
def kabsch(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0); V, S, W = np.linalg.svd((P - Pc).T @ (Q - Qc))
    R = V @ np.diag([1, 1, np.sign(np.linalg.det(V @ W))]) @ W
    return lambda X: (X - Pc) @ R + Qc
rows = []
for model in (sys.argv[1:] or ["rarefold", "boltz"]):
    for r in csv.DictReader(open(f"{BASE}/benchmark/results_{model}.tsv"), delimiter="\t"):
        if r["status"] != "OK" or fl(r["plddt_mod"]) is None: continue
        s, code = r["site"], r["code"]; m = ann[s]
        X = "".join(l.strip() for l in open(f"{BASE}/benchmark/sites2/{s}/{s}_X.fasta") if l[0] != ">")
        CX = "".join(l.strip() for l in open(f"{BASE}/benchmark/sites2/{s}/{s}_canonX.fasta") if l[0] != ">")
        tp = next(i for i, (a, b) in enumerate(zip(X, CX)) if a != b) + 1
        if model == "rarefold": pf, tch = f"{BASE}/benchmark/run_rarefold/{s}/mod/{s}_pred.pdb", "B"
        elif model in ("chai", "af3"):
            pf, tch = f"{BASE}/benchmark/run_{model}/{s}/mod/" + {"chai": "pred.model_idx_0.cif.p5.pdb", "af3": "model.cif.p5.pdb"}[model], "A"
            if not os.path.exists(pf): continue
        else:
            g = glob.glob(f"{BASE}/benchmark/run_boltz/{s}/mod/boltz_results_*/predictions/*/*_model_0.cif.p5.pdb")
            if not g: continue
            pf, tch = g[0], "A"
        P = pdb_atoms(pf); ch, E = exp_chain(m["pdb"], [m["chain"], m.get("auth_chain")], code, int(m["res_num"]))
        if E is None or (tch, tp) not in P: continue
        # Cα: bashoratda har pozitsiyadan bittasi (A yoki B zanjir), eksperimentda label_seq
        pca = {k[1]: v["CA"] for k, v in P.items() if "CA" in v}
        common = sorted(i for i in pca if i in E and "CA" in E[i])
        if len(common) < 10: continue
        f = kabsch(np.array([pca[i] for i in common]), np.array([E[i]["CA"] for i in common]))
        pr = {a: f(v[None])[0] for a, v in P[(tch, tp)].items()}
        ex = E[int(m["res_num"])]
        par, add = G.split_atoms(code, set(ex))
        rg, n = G.sym_rmsd(pr, ex, code, add)
        if rg is None: continue
        ca_rmsd = float(np.sqrt(((np.array([f(pca[i][None])[0] for i in common]) - np.array([E[i]["CA"] for i in common])) ** 2).sum(1).mean()))
        rows.append(dict(model=model, site=s, code=code, plddt=fl(r["plddt_mod"]), global_added=round(rg, 3),
                         global_ca=round(ca_rmsd, 2), local_added=fl(r["rmsd_added"]), gate=("1" if r["bb_gate"] == "1" and r.get("complete", "1") == "1" else "0")))
with open(f"{BASE}/benchmark/calib_global_local.tsv", "w") as o:
    cols = list(rows[0]); o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")
def rho(sub, key):
    sub = [r for r in sub if r[key] is not None]
    if len(sub) < 10: return f"n={len(sub)} (kam)"
    rr, p = spearmanr([r["plddt"] for r in sub], [r[key] for r in sub]); return f"ρ={rr:+.2f} p={p:.2g} n={len(sub)}"
for model in sorted({r["model"] for r in rows}):
    R = [r for r in rows if r["model"] == model]; Gt = [r for r in R if r["gate"] == "1"]
    print(f"\n=== {model}: {len(R)} sayt (darvozadan o'tgan {len(Gt)})")
    print(f"  hamma kodlar  G : {rho(R, 'global_added'):28}  G18: {rho(Gt, 'global_added'):28}  L: {rho(Gt, 'local_added')}")
    lo = [r for r in R if r["plddt"] < 70]; hi = [r for r in R if r["plddt"] >= 90]
    for lab, sub in (("pLDDT<70", lo), ("pLDDT>=90", hi)):
        if sub: print(f"  {lab:9} n={len(sub):3}  global median {np.median([r['global_added'] for r in sub]):.2f} A · "
                      f"global Cα {np.median([r['global_ca'] for r in sub]):.1f} A · darvozadan o'tgan {sum(r['gate']=='1' for r in sub)}")
    for c in sorted({r["code"] for r in R}, key=lambda c: -sum(r["code"] == c for r in R)):
        Rc = [r for r in R if r["code"] == c]
        if len(Rc) < 10: continue
        print(f"  {c:5} G : {rho(Rc, 'global_added'):28}  G18: {rho([r for r in Rc if r['gate']=='1'], 'global_added'):28}  "
              f"L: {rho([r for r in Rc if r['gate']=='1'], 'local_added')}")
