#!/usr/bin/env python3
"""Anatomiya figurasi uchun tayyorlov: har model bashoratini eksperimentga nishon atrofidagi +-5 qoldiq backbone (N,CA,C) Kabsch bilan
ustma-ust qo'yadi (metrikamizdagi bilan bir xil lokal tekislash) va PyMOL uchun PDB yozadi: eksperiment konteksti (nishondan 8 A ichidagi
qoldiqlar), eksperimental nishon, har model nishon qoldig'i (B = qoldiq pLDDT). Chiqish: paper/figures/anatomy/<site>/*.pdb"""
import csv, glob, gzip, os, sys, collections
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
BASE = "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
P5 = {"chai": "pred.model_idx_0.cif.p5.pdb", "af3": "model.cif.p5.pdb"}
def mod_path(model, s):
    if model == "rarefold": return f"{BASE}/benchmark/run_rarefold/{s}/mod/{s}_pred.pdb"
    if model in P5: return f"{BASE}/benchmark/run_{model}/{s}/mod/{P5[model]}"
    return glob.glob(f"{BASE}/benchmark/run_boltz/{s}/mod/boltz_results_*/predictions/*/*_model_0.cif.p5.pdb")[0]
def read_pdb(path):
    R = collections.defaultdict(dict); nm = {}; B = collections.defaultdict(list)
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")): continue
        a = l[12:16].strip()
        if a[:1] in "HD": continue
        k = (l[21], int(l[22:26])); R[k][a] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]); nm[k] = l[17:20]; B[k].append(float(l[60:66]))
    return R, nm, {k: float(np.mean(v)) for k, v in B.items()}
def exp_chain(m):
    d = MMCIF2Dict(gzip.open(f"/home/md/rarefold_db/cif/{m['pdb']}.cif.gz", "rt")); m0 = d.get("_atom_site.pdbx_PDB_model_num", ["1"])[0]
    for ch in (m["chain"], m.get("auth_chain")):
        R = collections.defaultdict(dict); nm = {}
        for a, cm, ach, ls, x, y, z, alt, el, mm in zip(d["_atom_site.label_atom_id"], d["_atom_site.label_comp_id"], d["_atom_site.auth_asym_id"],
                d["_atom_site.label_seq_id"], d["_atom_site.Cartn_x"], d["_atom_site.Cartn_y"], d["_atom_site.Cartn_z"], d["_atom_site.label_alt_id"],
                d["_atom_site.type_symbol"], d.get("_atom_site.pdbx_PDB_model_num", ["1"] * 10**7)):
            if ach != ch or ls in ".?" or alt not in ".?A" or el in ("H", "D") or mm != m0: continue
            R[int(ls)][a] = np.array([float(x), float(y), float(z)]); nm[int(ls)] = cm
        if nm.get(int(m["res_num"])) == m["code"]: return R, nm
    raise SystemExit("exp residue not found")
def write(path, residues, chain, bfac=None):
    with open(path, "w") as o:
        i = 0
        for (rn, name, atoms) in residues:
            for a, x in atoms.items():
                i += 1; an = a if len(a) == 4 else " " + a
                o.write(f"HETATM{i:5d} {an:<4} {name:>3} {chain}{rn:4d}    {x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}{1.0:6.2f}{(bfac or 0):6.2f}\n")
for s in sys.argv[1:]:
    m = ann[s]; code = m["code"]; c = int(m["res_num"]); out = f"{BASE}/paper/figures/anatomy/{s}"; os.makedirs(out, exist_ok=True)
    E, en = exp_chain(m)
    X = "".join(l.strip() for l in open(f"{BASE}/benchmark/sites2/{s}/{s}_X.fasta") if l[0] != ">")
    CX = "".join(l.strip() for l in open(f"{BASE}/benchmark/sites2/{s}/{s}_canonX.fasta") if l[0] != ">")
    tp = next(i for i, (a, b) in enumerate(zip(X, CX)) if a != b) + 1
    T = np.array(list(E[c].values())); ctx = []
    for rn, atoms in E.items():
        if rn == c: continue
        if min(np.linalg.norm(T[:, None] - np.array(list(atoms.values()))[None], axis=2).min(axis=1)) < 8.0: ctx.append((rn, en[rn], atoms))
    write(f"{out}/exp_context.pdb", ctx, "C"); write(f"{out}/exp_target.pdb", [(c, code, E[c])], "E")
    info = []
    for model in ("rarefold", "boltz", "chai", "af3"):
        p = mod_path(model, s)
        if not os.path.exists(p): continue
        R, nm, B = read_pdb(p); tch = "B" if model == "rarefold" else "A"
        A, Bx = [], []
        for off in range(-5, 6):
            i = c + off
            pr = R.get(("A", i)) or R.get(("B", i))
            if not pr or i not in E: continue
            for a in ("N", "CA", "C"):
                if a in pr and a in E[i]: A.append(pr[a]); Bx.append(E[i][a])
        A, Bx = np.array(A), np.array(Bx); Pc, Qc = A.mean(0), Bx.mean(0); V, S_, W = np.linalg.svd((A - Pc).T @ (Bx - Qc))
        Rm = V @ np.diag([1, 1, np.sign(np.linalg.det(V @ W))]) @ W
        tgt = {a: (x - Pc) @ Rm + Qc for a, x in R[(tch, tp)].items()}
        write(f"{out}/{model}.pdb", [(c, code, tgt)], {"rarefold": "R", "boltz": "B", "chai": "H", "af3": "F"}[model], B.get((tch, tp)))
        info.append(f"{model}\tpLDDT={B.get((tch, tp)):.0f}\tatoms={','.join(sorted(tgt))}")
    open(f"{out}/info.tsv", "w").write("\n".join(info) + "\n"); print(s, "\n  " + "\n  ".join(info))
