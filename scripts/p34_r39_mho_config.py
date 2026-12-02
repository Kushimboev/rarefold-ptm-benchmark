#!/usr/bin/env python3
"""R39 (REJA §5, O'LCHOVDAN OLDIN, 2026-11-25, commit 5cf5756; tavsifiy): metionin sulfoksid (MHO) oltingugurt konfiguratsiyasi.
V = (CG-SD)·((CE-SD)×(OD1-SD)) belgisi (qattiq jism superpozitsiyasiga bog'liq emas); |V| < 1.0 A^3 => aniqlanmagan. Model vs kristall; CCD ideal.
-> benchmark/r39_mho_config.tsv"""
import os, sys, csv, gzip, urllib.request, numpy as np
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); sys.path.insert(0, f"{BASE}/scripts"); os.environ["RFPTM_MAIN"] = "s5"
src = open(f"{BASE}/scripts/p28_r35_density.py").read().split("rows = []")[0]; g = {}; exec(src, g)
MS, ann, deposited, dep_res, pred_res = g["MS"], g["ann"], g["deposited"], g["dep_res"], g["pred_res"]
def vol(A):
    if not all(k in A for k in ("CG", "SD", "CE", "OD1")): return None
    s = A["SD"]; return float(np.dot(A["CG"] - s, np.cross(A["CE"] - s, A["OD1"] - s)))
lab = lambda v: "undetermined" if v is None or abs(v) < 1.0 else ("+" if v > 0 else "-")
# CCD ideal
txt = urllib.request.urlopen(urllib.request.Request("https://files.rcsb.org/ligands/download/MHO.cif", headers={"User-Agent": "rfptm-benchmark/1.0"}), timeout=60).read().decode()
cols, rows_ = [], []
for l in txt.splitlines():
    if l.startswith("_chem_comp_atom."): cols.append(l.split(".")[1].strip())
    elif cols and l.startswith("MHO "): rows_.append(l.split())
ia, ix, iy, iz = cols.index("atom_id"), cols.index("pdbx_model_Cartn_x_ideal"), cols.index("pdbx_model_Cartn_y_ideal"), cols.index("pdbx_model_Cartn_z_ideal")
CCD = {r[ia].strip('"'): np.array([float(r[ix]), float(r[iy]), float(r[iz])]) for r in rows_ if len(r) > iz}
vc = vol(CCD); print(f"CCD MHO ideal: V = {vc:+.2f} A^3 ({lab(vc)})")
out = []
for m in ("rarefold", "boltz", "chai", "af3"):
    for r in MS.results_rows(m):
        if not (MS.main_ok(r) and r["code"] == "MHO"): continue
        s = r["site"]; a = ann[s]; c = int(a["res_num"]); st, _ = deposited(a["pdb"].lower()); E, _ = dep_res(st, a["chain"], c)
        path, ct, cc = MS.mod_pred(m, s); P, _ = pred_res(path, {ct, cc})
        ve, vp = vol(E.get(c, {})), vol(P.get(c, {}))
        rel = "undetermined" if "undetermined" in (lab(ve), lab(vp)) else ("same" if lab(ve) == lab(vp) else "inverted")
        out.append(dict(model=m, site=s, rmsd=float(r["rmsd_added"]), ve=ve, vp=vp, crystal=lab(ve), pred=lab(vp), rel=rel,
                        crystal_vs_ccd="same" if lab(ve) == lab(vc) else ("undetermined" if lab(ve) == "undetermined" else "opposite")))
with open(f"{BASE}/benchmark/r39_mho_config.tsv", "w") as o:
    o.write("model\tsite\trmsd_added\tV_crystal\tV_pred\tcrystal\tpredicted\tpredicted_vs_crystal\tcrystal_vs_CCD_ideal\n")
    for x in out: o.write(f"{x['model']}\t{x['site']}\t{x['rmsd']:.3f}\t{x['ve']:.2f}\t{x['vp']:.2f}\t{x['crystal']}\t{x['pred']}\t{x['rel']}\t{x['crystal_vs_ccd']}\n")
for m in ("rarefold", "boltz", "chai", "af3"):
    X = [x for x in out if x["model"] == m]
    print(f"[R39 {m}] MHO {len(X)}: same {sum(x['rel']=='same' for x in X)}, inverted {sum(x['rel']=='inverted' for x in X)}, undetermined {sum(x['rel']=='undetermined' for x in X)} | "
          + " · ".join(f"{x['site'].split('_',1)[1]} {x['rel']} ({x['rmsd']:.2f} Å)" for x in X))
print("kristall vs CCD ideal:", {x["site"]: x["crystal_vs_ccd"] for x in out})
