#!/usr/bin/env python3
"""R41 (POST HOC — tashqi taqriz 2026-12-02, M5.1): muqobil konformerli oksidlanish saytlari.
p5_analyse eksperimentdan faqat A (yoki altlocsiz) atomlarni oladi. Bu skript har bir MODIFIKATSIYALANGAN konformer
(A, B, C, D; umumiy '.' atomlar bilan) uchun added-atom RMSD ni AYNAN p5 kodi bilan (G.local_sc, G.split_atoms, G.sym_rmsd)
hisoblaydi va eng kichigini beradi. Bashorat — asosiy (RareFold; Boltz-2/Chai-1/AF3 5-namuna top). Chiqish: benchmark/r41_altloc.tsv"""
import os, sys, gzip, glob, csv, collections
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); sys.path.insert(0, f"{BASE}/scripts")
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
src = open(f"{BASE}/scripts/p5_analyse.py").read().split("\nrows = []")[0]
sys.argv = ["p5", "boltz"]; g = {"__name__": "r41", "__file__": f"{BASE}/scripts/p5_analyse.py"}; exec(src, g)
G = g["G"]; meta = g["meta"]
OX = {"CSO", "CSD", "OCS", "MHO"}
qc = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/site_qc.tsv"), delimiter="\t")}
sites = sorted(s for s, r in qc.items() if r["code"] in OX and (r["altloc"] or float(r["occupancy_min_heavy"] or 1) < 1))
def confs(pdb, chain, seq_id, code):
    with gzip.open(f"{g['CIF']}/{pdb}.cif.gz", "rt", errors="replace") as fh: d = MMCIF2Dict(fh)
    rows = [(ch, ls, an, cm, x, y, z, alt) for ch, ls, an, cm, x, y, z, alt in zip(d["_atom_site.auth_asym_id"], d["_atom_site.label_seq_id"],
            d["_atom_site.label_atom_id"], d["_atom_site.label_comp_id"], d["_atom_site.Cartn_x"], d["_atom_site.Cartn_y"],
            d["_atom_site.Cartn_z"], d["_atom_site.label_alt_id"]) if ch == chain and ls == str(seq_id) and an[0] not in "HD"]
    alts = sorted({r[7] for r in rows if r[7] not in (".", "?")}) or ["."]
    out = {}
    for a in alts:
        at = {r[2]: np.array([float(r[4]), float(r[5]), float(r[6])]) for r in rows if r[7] in (".", "?", a)}
        cm = {r[3] for r in rows if r[7] in (".", "?", a)}
        out[a] = (at, cm)
    return out
def pred_path(model, s):
    if model == "rarefold": return f"{BASE}/benchmark/run_rarefold/{s}/mod/{s}_pred.pdb"
    if model == "boltz_s5":
        q = glob.glob(f"{BASE}/benchmark/run_boltz_s5/{s}/mod/boltz_results_*/predictions/*/*_model_0.cif.p5.pdb"); return q[0] if q else None
    return f"{BASE}/benchmark/run_{model}/{s}/mod/" + {"chai_s5": "pred.top.cif.p5.pdb", "af3_s5": "model.cif.p5.pdb"}[model]
res = []
for s in sites:
    code = s.split("_")[0]; m = meta.get(s)
    if not m: continue
    tgt = int(s.rsplit("_", 1)[1]); C = None
    for ch in [m["chain"], m.get("auth_chain")]:
        if not ch: continue
        try: C = confs(m["pdb"], ch, int(m["res_num"]), code)
        except Exception: C = None
        if C and any(code in cm for _, cm in C.values()): break
    if not C: continue
    for model in ("rarefold", "boltz_s5", "chai_s5", "af3_s5"):
        p = pred_path(model, s)
        if not p or not os.path.exists(p): continue
        pred, _ = g["read_pdb_res"](p, code, tgt, "B" if model == "rarefold" else "A")
        Lp = G.local_sc(pred) if pred else None
        if not Lp: continue
        per = {}
        for a, (at, cm) in C.items():
            if code not in cm: per[a] = "unmodified"; continue
            Le = G.local_sc(at)
            if not Le: continue
            par, add = G.split_atoms(code, set(Le)); v, _ = G.sym_rmsd(Lp, Le, code, add)
            if v is not None: per[a] = round(v, 3)
        num = {a: v for a, v in per.items() if isinstance(v, float)}
        base = num.get("A", num.get("."))
        res.append(dict(site=s, model=model, altlocs=";".join(f"{a}:{v}" for a, v in per.items()),
                        rmsd_A=base if base is not None else "", rmsd_min=min(num.values()) if num else "",
                        rescued=int(bool(num) and base is not None and base > 2 and min(num.values()) <= 2)))
cols = ["site", "model", "altlocs", "rmsd_A", "rmsd_min", "rescued"]
with open(f"{BASE}/benchmark/r41_altloc.tsv", "w") as o:
    o.write("\t".join(cols) + "\n"); [o.write("\t".join(str(r[c]) for c in cols) + "\n") for r in res]
for model in ("rarefold", "boltz_s5", "chai_s5", "af3_s5"):
    R = [r for r in res if r["model"] == model and r["rmsd_A"] != ""]
    print(f"{model:9} sites {len(R)} · catastrophic vs A {sum(r['rmsd_A'] > 2 for r in R)} · rescued by another modified conformer {sum(r['rescued'] for r in R)}")
