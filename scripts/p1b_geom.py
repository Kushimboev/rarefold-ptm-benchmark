#!/usr/bin/env python3
"""Bosqich B-0 — eksperimental geometriya va SHOVQIN POLI (model kerak emas, faqat CPU).
Har sayt uchun modifikatsiyalangan qoldiqning atomlari, chi1 burchagi, B-faktor, altloc holati.
So'ng: bir xil ketma-ketlik + bir xil pozitsiyaning turli PDB yozuvlari o'rtasida
(backbone oynasi bo'yicha superpoziciyadan keyin) yon zanjir RMSD va dchi1 -> SHOVQIN POLI.
Modelning shu poldan kichik xatosi ma'nosiz; R2/R3 chegaralarini shu pol bilan solishtiramiz.
"""
# ⚠ 2026-11-21: bu skriptning shovqin-poli qismi faqat 212 juftlik to'plami uchun (kichik quyi to'plam).
# RASMIY shovqin poli — scripts/p1d_noise.py (1 030 sayt, 2 130 juft). Shuning uchun bu skript
# noise_floor_pairsubset.* ga yozadi va p1d ning natijalarini USTIGA YOZMAYDI (avval yozardi).
import os, gzip, math, hashlib, collections, itertools, json
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
CIF, OUT = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif"), f"{BASE}/benchmark"
BB = {"N", "CA", "C", "O", "OXT"}
GAMMA = ["CG", "CG1", "OG", "OG1", "SG", "CG2"]
WIN = 5

def read_cif(pdb):
    """(auth_chain,label_seq) -> {atom: (xyz,occ,b,alt)} va comp_id; + seq ro'yxati"""
    with gzip.open(os.path.join(CIF, f"{pdb}.cif.gz"), "rt", errors="replace") as fh:
        d = MMCIF2Dict(fh)
    need = ["_atom_site.auth_asym_id", "_atom_site.label_seq_id", "_atom_site.label_atom_id",
            "_atom_site.label_comp_id", "_atom_site.Cartn_x", "_atom_site.Cartn_y",
            "_atom_site.Cartn_z", "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
            "_atom_site.label_alt_id", "_atom_site.group_PDB"]
    if not all(k in d for k in need): return {}, {}
    cols = [d[k] if isinstance(d[k], list) else [d[k]] for k in need]
    at = collections.defaultdict(dict); comp = {}
    for ch, ls, an, cm, x, y, z, oc, b, alt, grp in zip(*cols):
        # Modifikatsiyalangan qoldiqlar polimer ichida bo'lsa ham HETATM bo'lib yoziladi:
        # polimerga mansublik mezoni — label_seq_id ning borligi, group_PDB emas.
        if ls in (".", "?"): continue
        if alt not in (".", "?", "A"): continue           # faqat birinchi konformer
        try: key = (ch, int(ls)); xyz = np.array([float(x), float(y), float(z)])
        except ValueError: continue
        try: occ, bf = float(oc), float(b)
        except ValueError: occ, bf = 1.0, 0.0
        at[key][an] = (xyz, occ, bf, alt)
        comp[key] = cm
    return at, comp

def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    nv, nw = np.linalg.norm(v), np.linalg.norm(w)
    if nv < 1e-6 or nw < 1e-6: return None
    x = np.dot(v, w) / (nv * nw)
    y = np.dot(np.cross(b1n, v), w) / (nv * nw)
    return math.degrees(math.atan2(y, x))

def chi1(res):
    for g in GAMMA:
        if all(a in res for a in ("N", "CA", "CB")) and g in res:
            return dihedral(res["N"][0], res["CA"][0], res["CB"][0], res[g][0]), g
    return None, None

def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    V, S, W = np.linalg.svd(Pc.T @ Qc)
    dd = np.sign(np.linalg.det(V @ W))
    D = np.diag([1, 1, dd])
    R = V @ D @ W
    return R, P.mean(0), Q.mean(0)

# --- saytlar va guruhlar
sites = []
with open(f"{BASE}/dataset/pairs_verified.tsv") as f:
    h = f.readline().rstrip("\n").split("\t")
    seen = set()
    for line in f:
        r = dict(zip(h, line.rstrip("\n").split("\t")))
        k = (r["mod_pdb"], r["mod_chain"], r["mod_res"], r["code"])
        if k in seen: continue
        seen.add(k); sites.append(r)
groups = collections.defaultdict(list)
for s in sites:
    sid = f"{s['code']}_{s['mod_pdb']}_{s['mod_chain']}_{s['mod_res']}"
    fx = f"{OUT}/sites/{sid}/{sid}_X.fasta"
    if not os.path.exists(fx): continue
    seq = "".join(l.strip() for l in open(fx) if not l.startswith(">"))
    groups[hashlib.sha1(seq.encode()).hexdigest()[:12]].append((sid, s))
print(f"sayt {len(sites)} | guruh {len(groups)} | ko'p a'zoli guruh {sum(1 for v in groups.values() if len(v)>1)}", flush=True)

cache = {}
def get(pdb):
    if pdb not in cache:
        if len(cache) > 60: cache.clear()
        try: cache[pdb] = read_cif(pdb)
        except Exception as e: print("CIF XATO", pdb, str(e)[:50], flush=True); cache[pdb] = ({}, {})
    return cache[pdb]

# --- 1. har sayt geometriyasi
geo = []
for sid, s in [(sid, s) for v in groups.values() for sid, s in v]:
    at, comp = get(s["mod_pdb"])
    key = (s["mod_chain"], int(s["mod_res"]))
    res = at.get(key)
    if not res:
        geo.append(dict(site=sid, code=s["code"], status="atom yo'q")); continue
    c1, g = chi1(res)
    sc = [a for a in res if a not in BB]
    geo.append(dict(site=sid, code=s["code"], status="OK", comp=comp.get(key, "?"),
                    n_atom=len(res), n_sidechain=len(sc), chi1=(round(c1, 1) if c1 is not None else ""),
                    gamma=g or "", occ_min=round(min(v[1] for v in res.values()), 2),
                    b_mean=round(float(np.mean([v[2] for v in res.values()])), 1),
                    resol=s["mod_resol"], release=s["mod_release"]))
cols = "site code status comp n_atom n_sidechain chi1 gamma occ_min b_mean resol release".split()
with open(f"{OUT}/geom_exp.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for g_ in geo: o.write("\t".join(str(g_.get(c, "")) for c in cols) + "\n")

# --- 2. shovqin poli (guruh ichidagi juftlar)
nf = []
for h_, mem in groups.items():
    if len(mem) < 2: continue
    for (sa, ra), (sb, rb) in itertools.combinations(mem, 2):
        ata, _ = get(ra["mod_pdb"]); atb, _ = get(rb["mod_pdb"])
        ia, ib = int(ra["mod_res"]), int(rb["mod_res"])
        ca, cb = ra["mod_chain"], rb["mod_chain"]
        # backbone oynasi
        P, Q = [], []
        for off in range(-WIN, WIN + 1):
            A, B = ata.get((ca, ia + off)), atb.get((cb, ib + off))
            if not A or not B: continue
            for nm in ("N", "CA", "C"):
                if nm in A and nm in B: P.append(A[nm][0]); Q.append(B[nm][0])
        if len(P) < 9: nf.append(dict(a=sa, b=sb, code=ra["code"], status="oyna kichik")); continue
        P, Q = np.array(P), np.array(Q)
        R, pm, qm = kabsch(P, Q)
        bb_rmsd = float(np.sqrt((((P - pm) @ R - (Q - qm)) ** 2).sum(1).mean()))
        A, B = ata.get((ca, ia), {}), atb.get((cb, ib), {})
        shared = [a for a in A if a in B and a not in BB and a[0] not in "HD"]
        if not shared: nf.append(dict(a=sa, b=sb, code=ra["code"], status="umumiy atom yo'q")); continue
        PA = np.array([A[a][0] for a in shared]); QB = np.array([B[a][0] for a in shared])
        sc_rmsd = float(np.sqrt((((PA - pm) @ R - (QB - qm)) ** 2).sum(1).mean()))
        c1a, _ = chi1(A); c1b, _ = chi1(B)
        d1 = ""
        if c1a is not None and c1b is not None:
            d = abs(c1a - c1b) % 360; d1 = round(min(d, 360 - d), 1)
        nf.append(dict(a=sa, b=sb, code=ra["code"], status="OK", n_shared=len(shared),
                       bb_rmsd=round(bb_rmsd, 3), sc_rmsd=round(sc_rmsd, 3), dchi1=d1))
cols2 = "a b code status n_shared bb_rmsd sc_rmsd dchi1".split()
with open(f"{OUT}/noise_floor_pairsubset.tsv", "w") as o:
    o.write("\t".join(cols2) + "\n")
    for r in nf: o.write("\t".join(str(r.get(c, "")) for c in cols2) + "\n")

ok = [r for r in nf if r.get("status") == "OK"]
v = sorted(r["sc_rmsd"] for r in ok)
dv = sorted(r["dchi1"] for r in ok if r["dchi1"] != "")
def q(a, p): return a[int(len(a) * p)] if a else float("nan")
L = [f"geometriya o'qilgan sayt\t{sum(1 for g_ in geo if g_['status']=='OK')}/{len(geo)}",
     f"shovqin poli juftlari\t{len(ok)}/{len(nf)}", ""]
if ok:
    L += [f"yon zanjir RMSD (A): median {q(v,0.5):.2f} · p75 {q(v,0.75):.2f} · p90 {q(v,0.9):.2f} · max {v[-1]:.2f}",
          f"backbone RMSD (A):   median {q(sorted(r['bb_rmsd'] for r in ok),0.5):.2f}",
          f"|dchi1| (gradus):    median {q(dv,0.5):.1f} · p75 {q(dv,0.75):.1f} · p90 {q(dv,0.9):.1f}" if dv else "",
          "", "kod\tjuft\tmedian sc_RMSD"]
    bc = collections.defaultdict(list)
    for r in ok: bc[r["code"]].append(r["sc_rmsd"])
    for c, vals in sorted(bc.items(), key=lambda x: -len(x[1])):
        L.append(f"{c}\t{len(vals)}\t{sorted(vals)[len(vals)//2]:.2f}")
open(f"{OUT}/noise_floor_pairsubset_summary.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L), flush=True)
print("GEOM_DONE", flush=True)
