#!/usr/bin/env python3
"""Fig. 3C (v7, 2026-12-03): residue-by-residue error profile around one site, for the three all-atom models.
RMSD of the distal side-chain atoms (beyond Cγ, the R34 definition used in Fig. 3A) of every residue within ±8 of the site in the local
residue frame (p27 functions; residues without distal atoms are left empty), the added-atom RMSD of the site itself (result tables), and each residue's pLDDT in the model.
Run with a Python that has Biopython. Usage: python3 scripts/p51_site_profile.py MHO_9ubf_A_67
Output: benchmark/site_profile_<site>.tsv"""
import os, sys
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); sys.path.insert(0, f"{BASE}/scripts")
src = open(f"{BASE}/scripts/p27_r34_matched_control.py").read().split("L = []; sites_rows = []")[0]
ns = {"__file__": f"{BASE}/scripts/p27_r34_matched_control.py"}; exec(src, ns); MS = ns["MS"]; G = ns["G"]
for site in sys.argv[1:]:
    m = ns["ann"][site]; c = int(m["res_num"]); rows = []
    for model in ("boltz", "chai", "af3"):
        pth, chn = MS.neighbour_pred(model, site); P, pn = ns["pdb_res"](pth, chn); E, en = ns["exp_chain"](m["pdb"], m["chain"]); pl = ns["plddt_by_res"](pth)
        ptm = [r for r in MS.results_rows(model) if r["site"] == site][0]
        for i in range(c - 8, c + 9):
            if i == c:
                rows.append((model, 0, m["code"], "added", float(ptm["rmsd_added"]), float(ptm["plddt_mod"]))); continue
            v = None
            if i in P and i in E and pn.get(i) == en.get(i) and pn.get(i) in ns["DPLUS"]:
                Lp, Le = G.local_sc(P[i]), G.local_sc(E[i])
                if Lp and Le: v, n = G.sym_rmsd(Lp, Le, pn[i], ns["DPLUS"][pn[i]])
            rows.append((model, i - c, (pn.get(i) or en.get(i) or "")[:3], "distal", v, pl.get(i)))
    with open(f"{BASE}/benchmark/site_profile_{site}.tsv", "w") as o:
        o.write("model\toffset\tresidue\tatoms\trmsd\tplddt\n")
        for r in rows: o.write("\t".join("" if x is None else (f"{x:.3f}" if isinstance(x, float) else str(x)) for x in r) + "\n")
    print(site, len(rows), "rows")
