#!/usr/bin/env python3
"""R35 (REJA §5, O'LCHOVDAN OLDIN, 2026-11-25, commit 4c51184): elektron zichlik. PDBe 2mFo-DFc (<id>.ccp4) va mFo-DFc (<id>_diff.ccp4),
sigma = to'liq elementar katak RMS (xarita sarlavhasi), trilinear interpolyatsiya. Deposited qo'shilgan atomlar (konformer A) va har modelning top-ranked
bashoratidagi qo'shilgan atomlar (±5 N/CA/C oynasi bo'yicha deposited ga Kabsch superpozitsiyasi).
Reference qo'llab-quvvatlangan: 2mFo-DFc o'rtacha >= 1.0 sigma va mFo-DFc min > -3.0 sigma. Bashorat qo'llab-quvvatlangan: mFo-DFc max >= +3.0 sigma.
Ishlatish: ~/miniconda3/envs/chai1/bin/python scripts/p28_r35_density.py -> benchmark/r35_density.tsv, r35_summary.txt"""
import os, sys, csv, collections, numpy as np, gemmi
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"; MAPS = os.environ.get("RFPTM_MAPS", "/home/md/rarefold_db/maps")
sys.path.insert(0, f"{BASE}/scripts"); os.environ["RFPTM_MAIN"] = "s5"
import main_sel as MS, geom_common as G
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
_maps = {}
def maps(pid):
    if pid not in _maps:
        out = []
        for f in (f"{MAPS}/{pid}.ccp4", f"{MAPS}/{pid}_diff.ccp4"):
            m = gemmi.read_ccp4_map(f); m.setup(float("nan")); out.append((m.grid, m.header_float(55)))
        _maps[pid] = out
    return _maps[pid]
def sig(gr, xyz): g, rms = gr; return g.interpolate_value(gemmi.Position(*xyz)) / rms
_st = {}
def deposited(pid):
    if pid not in _st:
        st = gemmi.read_structure(f"/home/md/rarefold_db/cif/{pid}.cif.gz"); st.setup_entities()
        ns = gemmi.NeighborSearch(st[0], st.cell, 5).populate(); _st[pid] = (st, ns)
    return _st[pid]
def dep_res(st, chain, lseq):
    """{label_seq: {atom: xyz}} konformer A, og'ir atomlar, auth zanjir"""
    R = collections.defaultdict(dict); nm = {}
    for ch in st[0]:
        if ch.name != chain: continue
        for r in ch:
            if r.label_seq is None or abs(r.label_seq - lseq) > 5: continue
            for a in r:
                if a.element.name in ("H", "D") or a.altloc not in ("\0", "A"): continue
                R[r.label_seq][a.name] = np.array(a.pos.tolist()); nm[r.label_seq] = r.name
    return R, nm
def pred_res(path, chains):
    R = collections.defaultdict(dict); nm = {}
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")) or l[21] not in chains: continue
        a = l[12:16].strip()
        if a[:1] in "HD": continue
        k = int(l[22:26]); R[k][a] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]); nm.setdefault(k, l[17:20])
        if l[17:20].strip() not in G.PARENT_SC: nm[k] = l[17:20]
    return R, nm
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0); H = (P - pc).T @ (Q - qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); D = np.diag([1, 1, d]); Rm = Vt.T @ D @ U.T
    return lambda X: (Rm @ (X - pc).T).T + qc
rows = []
for m in ("rarefold", "boltz", "chai", "af3"):
    for r in MS.results_rows(m):
        if not (MS.main_ok(r) and r["chem"] == "oxidation"): continue
        s, code = r["site"], r["code"]; a = ann[s]; pid = a["pdb"].lower(); c = int(a["res_num"])
        st, ns = deposited(pid); E, en = dep_res(st, a["chain"], c)
        if c not in E: print("deposited qoldiq yo'q", s); continue
        _, add_e = G.split_atoms(code, set(E[c]))
        path, ch_t, ch_c = MS.mod_pred(m, s); P, pn = pred_res(path, {ch_t, ch_c})
        _, add_p = G.split_atoms(code, set(P.get(c, {})))
        win = [(i, at) for i in range(c - 5, c + 6) for at in ("N", "CA", "C") if i in E and i in P and at in E[i] and at in P[i]]
        T = kabsch(np.array([P[i][at] for i, at in win]), np.array([E[i][at] for i, at in win]))
        X_dep = np.array([E[c][x] for x in sorted(add_e)]); X_pred = T(np.array([P[c][x] for x in sorted(add_p)]))
        g2, gd = maps(pid)
        d2 = [sig(g2, x) for x in X_dep]; dd = [sig(gd, x) for x in X_dep]
        p2 = [sig(g2, x) for x in X_pred]; pd = [sig(gd, x) for x in X_pred]
        near_w = near_o = 0
        for x in X_pred:
            for mk in ns.find_atoms(gemmi.Position(*x), "\0", radius=1.2):
                cra = mk.to_cra(st[0])
                if cra.residue.name == "HOH": near_w = 1
                elif not (cra.chain.name == a["chain"] and cra.residue.label_seq == c): near_o = 1
        ref_ok = float(np.mean(d2)) >= 1.0 and min(dd) > -3.0; pred_ok = max(pd) >= 3.0
        rows.append(dict(model=m, site=s, acc=a["acc"], pdb=pid, code=code, rmsd=float(r["rmsd_added"]), cat=float(r["rmsd_added"]) > 2,
                         ref2=float(np.mean(d2)), refd=float(min(dd)), pred2=float(np.mean(p2)), predd=float(max(pd)),
                         water=near_w, other=near_o, ref_ok=ref_ok, pred_ok=pred_ok, win=len(win)))
L = []
with open(f"{BM}/r35_density.tsv", "w") as o:
    o.write("model\tsite\tuniprot\tpdb\tcode\trmsd_added\tcatastrophic\tdep_2fofc_mean_sigma\tdep_fofc_min_sigma\tpred_2fofc_mean_sigma\t"
            "pred_fofc_max_sigma\twater_within_1.2A_of_pred\tother_atom_within_1.2A_of_pred\treference_supported\tprediction_supported\n")
    for x in rows:
        o.write(f"{x['model']}\t{x['site']}\t{x['acc']}\t{x['pdb']}\t{x['code']}\t{x['rmsd']:.3f}\t{int(x['cat'])}\t{x['ref2']:.2f}\t{x['refd']:.2f}\t"
                f"{x['pred2']:.2f}\t{x['predd']:.2f}\t{x['water']}\t{x['other']}\t{int(x['ref_ok'])}\t{int(x['pred_ok'])}\n")
sites = {}
for x in rows: sites[x["site"]] = x
L.append(f"Saytlar {len(sites)}: reference qo'llab-quvvatlangan {sum(x['ref_ok'] for x in sites.values())}; "
         f"deposited 2mFo-DFc median {np.median([x['ref2'] for x in sites.values()]):.2f} sigma; "
         f"qo'llab-quvvatlanmaganlar: {', '.join(f'{k} ({v[chr(114)+chr(101)+chr(102)+chr(50)]:.2f}σ, Fo-Fc min {v[chr(114)+chr(101)+chr(102)+chr(100)]:.1f})' for k, v in sorted(sites.items()) if not v['ref_ok'])}")
for m in ("rarefold", "boltz", "chai", "af3"):
    R = [x for x in rows if x["model"] == m]; C = [x for x in R if x["cat"]]
    if not R: continue
    ok = [x for x in R if x["ref_ok"]]
    L.append(f"[{m}] halokatli {len(C)}: ref✔ & bashorat✘ {sum(x['ref_ok'] and not x['pred_ok'] for x in C)} · bashorat✔ (Fo-Fc ≥ +3σ) "
             f"{sum(x['pred_ok'] for x in C)} · ref✘ {sum(not x['ref_ok'] for x in C)} | bashorat O da 2mFo-DFc median "
             f"{np.median([x['pred2'] for x in C]) if C else float('nan'):.2f}σ vs deposited {np.median([x['ref2'] for x in C]) if C else float('nan'):.2f}σ | "
             f"1.2 Å ichida suv {sum(x['water'] for x in C)}, boshqa atom {sum(x['other'] for x in C)} | "
             f"R35a: ref✔ saytlarda median {np.median([x['rmsd'] for x in ok]):.2f} Å, halokatli {100*np.mean([x['cat'] for x in ok]):.0f}% (n={len(ok)}) "
             f"[hamma: {np.median([x['rmsd'] for x in R]):.2f} Å, {100*np.mean([x['cat'] for x in R]):.0f}%, n={len(R)}]")
C = [x for x in rows if x["cat"] and x["model"] in ("boltz", "chai", "af3")]
f1 = np.mean([x["ref_ok"] and not x["pred_ok"] for x in C]); f2 = np.mean([x["pred_ok"] for x in C])
v = ("AMBIGUOUS REFERENCE (≥ 25 % bashorat qo'llab-quvvatlangan)" if f2 >= 0.25 else
     "DENSITY SUPPORTS THE DEPOSITED ROTAMER (≥ 75 %)" if f1 >= 0.75 else "tavsifiy (oraliq)")
L.append(f"R35b (3 all-atom model, halokatli {len(C)}): ref✔ & bashorat✘ {100*f1:.0f}% · bashorat✔ {100*f2:.0f}% ⇒ {v}")
x = next((x for x in rows if x["site"] == "CSO_9szn_A_271" and x["model"] == "af3"), None)
if x: L.append(f"9SZN CSO271: deposited O {x['ref2']:.2f}σ (Fo-Fc min {x['refd']:.1f}); " + " · ".join(
    f"{y['model']} O {y['pred2']:.2f}σ (Fo-Fc max {y['predd']:.1f})" for y in rows if y["site"] == "CSO_9szn_A_271"))
open(f"{BM}/r35_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
