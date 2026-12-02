#!/usr/bin/env python3
"""Bosqich B-5 — bashorat tahlili: `mod` va `canon` bashoratlarini taqqoslash.

⚠ CHIQISH FORMATI (mualliflarning predict_sc.py si): NCAA qoldiqlari A zanjiridan OLINIB
   B zanjiriga ko'chiriladi ("saved to chain B for easier visualisation"). Demak:
     canon bashoratida  A zanjiri = to'liq N qoldiq (NCAA yo'q, nishon ota-qoldiq)
     mod   bashoratida  A zanjiri = N-k qoldiq (k = zanjirdagi NCAA soni), B zanjiri = k ta NCAA
   ⇒ A zanjiridagi RAQAMLASH ikkisida BOSHQACHA. Raqam bo'yicha solishtirish 9-16 A yolg'on
   RMSD beradi (2026-11-21 da aynan shunday bo'ldi). Shuning uchun X-fasta dagi 'X' pozitsiyalari
   bo'yicha qayta moslashtiriladi.
B-faktor ustunida plDDT turadi.

Chiqish: benchmark/pilot_compare.tsv va stdout jadvali
"""
import glob, os, collections
import numpy as np

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")

def parse(p):
    ch = collections.defaultdict(lambda: collections.defaultdict(dict))
    resname = {}
    for l in open(p):
        if not l.startswith(("ATOM", "HETATM")): continue
        an, rn, c, num = l[12:16].strip(), l[17:20].strip(), l[21], int(l[22:26])
        ch[c][num][an] = (np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]), float(l[60:66]))
        resname[(c, num)] = rn
    return ch, resname

def kabsch_rmsd(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    V, S, W = np.linalg.svd(Pc.T @ Qc)
    R = V @ np.diag([1, 1, np.sign(np.linalg.det(V @ W))]) @ W
    return float(np.sqrt(((Pc @ R - Qc) ** 2).sum(1).mean())), R, P.mean(0), Q.mean(0)

rows = []
for d in sorted(glob.glob(f"{BASE}/benchmark/pilot_out/*/")):
    s = os.path.basename(d.rstrip("/"))
    pm, pc = f"{d}mod/{s}_pred.pdb", f"{d}canon/{s}_pred.pdb"
    if not (os.path.exists(pm) and os.path.exists(pc)): continue
    fx  = f"{BASE}/benchmark/sites/{s}/{s}_X.fasta"
    fcx = f"{BASE}/benchmark/sites/{s}/{s}_canonX.fasta"
    if not (os.path.exists(fx) and os.path.exists(fcx)): continue
    X  = "".join(l.strip() for l in open(fx) if not l.startswith(">"))
    CX = "".join(l.strip() for l in open(fcx) if not l.startswith(">"))
    ncaa_pos = [i for i, a in enumerate(X) if a == "X"]              # 0-indeks
    tgt = next((i for i, (a, b) in enumerate(zip(X, CX)) if a != b), None)
    if tgt is None: continue

    M, rnM = parse(pm); C, rnC = parse(pc)
    A_m, A_c, B_m = M.get("A", {}), C.get("A", {}), M.get("B", {})
    # mod A zanjiri = NCAA bo'lmagan pozitsiyalar, tartib saqlangan
    keep = [i for i in range(len(X)) if i not in set(ncaa_pos)]
    numsM, numsC = sorted(A_m), sorted(A_c)
    rec = dict(site=s, code=s.split("_")[0], n_seq=len(X), n_ncaa=len(ncaa_pos),
               n_modA=len(numsM), n_canA=len(numsC), n_modB=len(B_m))
    if len(numsM) != len(keep) or len(numsC) != len(X):
        rows.append(dict(rec, status=f"moslashmadi (kutilgan A {len(keep)}/{len(X)})")); continue

    mapM = {keep[j]: numsM[j] for j in range(len(keep))}             # orig poz -> mod A raqami
    mapC = {i: numsC[i] for i in range(len(X))}                      # orig poz -> canon A raqami

    # (1) umumiy backbone: NCAA bo'lmagan pozitsiyalar bo'yicha
    P, Q = [], []
    for i in keep:
        a, b = A_m.get(mapM[i], {}), A_c.get(mapC[i], {})
        for nm in ("N", "CA", "C"):
            if nm in a and nm in b: P.append(a[nm][0]); Q.append(b[nm][0])
    if len(P) < 9: rows.append(dict(rec, status="oyna kichik")); continue
    bb, R, pmn, qmn = kabsch_rmsd(np.array(P), np.array(Q))

    # (2) nishon qoldiq: mod da B zanjirida, canon da A da
    tgt_mod = None
    if B_m:
        # B zanjiridagi NCAA lar X pozitsiyalari tartibida yozilgan
        order = sorted(B_m)
        if tgt in ncaa_pos:
            k = ncaa_pos.index(tgt)
            if k < len(order): tgt_mod = B_m[order[k]]
    tgt_can = A_c.get(mapC[tgt])
    pl_mod = float(np.mean([v[1] for v in tgt_mod.values()])) if tgt_mod else float("nan")
    pl_can = float(np.mean([v[1] for v in tgt_can.values()])) if tgt_can else float("nan")
    pl_modall = float(np.mean([v[1] for r_ in A_m.values() for v in r_.values()])) if A_m else float("nan")
    pl_canall = float(np.mean([v[1] for r_ in A_c.values() for v in r_.values()])) if A_c else float("nan")

    # (3) nishon backbone siljishi (mod B vs canon A), umumiy superpoziciyada
    tgt_bb = ""
    if tgt_mod and tgt_can:
        nm = [a for a in ("N", "CA", "C") if a in tgt_mod and a in tgt_can]
        if nm:
            PA = np.array([tgt_mod[a][0] for a in nm]); QB = np.array([tgt_can[a][0] for a in nm])
            tgt_bb = round(float(np.sqrt((((PA - pmn) @ R - (QB - qmn)) ** 2).sum(1).mean())), 3)

    rows.append(dict(rec, status="OK", bb_mod_vs_can=round(bb, 3), tgt_bb_shift=tgt_bb,
                     plddt_tgt_mod=round(pl_mod, 1), plddt_tgt_can=round(pl_can, 1),
                     plddt_all_mod=round(pl_modall, 1), plddt_all_can=round(pl_canall, 1),
                     tgt_atoms_mod=len(tgt_mod) if tgt_mod else 0,
                     tgt_atoms_can=len(tgt_can) if tgt_can else 0,
                     resname_mod=(rnM.get(("B", sorted(B_m)[ncaa_pos.index(tgt)])) if tgt_mod else ""),
                     resname_can=(rnC.get(("A", mapC[tgt])) if tgt_can else "")))

cols = ("site code status n_seq n_ncaa n_modA n_canA n_modB bb_mod_vs_can tgt_bb_shift "
        "plddt_tgt_mod plddt_tgt_can plddt_all_mod plddt_all_can tgt_atoms_mod tgt_atoms_can "
        "resname_mod resname_can").split()
with open(f"{BASE}/benchmark/pilot_compare.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

ok = [r for r in rows if r["status"] == "OK"]
print(f"{'sayt':22} {'bb(mod~can)':>12} {'nishon bb':>10} {'plDDT nishon':>22} {'plDDT butun':>16}")
print(f"{'':22} {'A':>12} {'siljish':>10} {'mod':>10} {'canon':>10} {'mod':>8} {'canon':>8}")
print("-" * 96)
for r in ok:
    print(f"{r['site']:22} {r['bb_mod_vs_can']:12.3f} {str(r['tgt_bb_shift']):>10} "
          f"{r['plddt_tgt_mod']:10.1f} {r['plddt_tgt_can']:10.1f} "
          f"{r['plddt_all_mod']:8.1f} {r['plddt_all_can']:8.1f}")
if ok:
    print()
    bbv = sorted(r["bb_mod_vs_can"] for r in ok)
    pm_ = [r["plddt_tgt_mod"] for r in ok]; pc_ = [r["plddt_tgt_can"] for r in ok]
    am_ = [r["plddt_all_mod"] for r in ok]; ac_ = [r["plddt_all_can"] for r in ok]
    print(f"mod vs canon backbone RMSD: median {bbv[len(bbv)//2]:.2f} A  (0 bo'lsa model modifikatsiyani SEZMAYDI)")
    print(f"nishon plDDT:  mod median {sorted(pm_)[len(pm_)//2]:.1f}  vs  canon median {sorted(pc_)[len(pc_)//2]:.1f}")
    print(f"butun oqsil plDDT: mod median {sorted(am_)[len(am_)//2]:.1f}  vs  canon median {sorted(ac_)[len(ac_)//2]:.1f}")
bad = [r for r in rows if r["status"] != "OK"]
if bad: print(f"\ntashlangan: {len(bad)}"); [print("  ", r["site"], r["status"]) for r in bad[:5]]
print("PILOT_ANALYSIS_DONE")
