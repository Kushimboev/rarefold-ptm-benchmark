#!/usr/bin/env python3
"""Shovqin poli v2 — bir UniProt saytning turli PDB yozuvlari o'rtasidagi eksperimental farq.
Moslashtirish: UniProt pozitsiyasi -> har struktura uchun ALOHIDA, o'z SIFTS segmentlari orqali
(label_seq teng deb olinmaydi). Oyna: unp_pos +-5, backbone (N,CA,C) bo'yicha Kabsch superpoziciya,
keyin modifikatsiyalangan qoldiqning umumiy yon-zanjir atomlari bo'yicha RMSD va |dchi1|.
Natija: modelning shu poldan kichik xatosi ma'nosiz (R2/R3 chegaralari shu bilan solishtiriladi).
"""
import os, sys, gzip, math, collections, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geom_common as G
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
CIF, OUT = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif"), f"{BASE}/benchmark"
SIFTS = os.environ.get("RFPTM_SIFTS", "/home/md/rarefold_db/sifts/uniprot_segments_observed.tsv.gz")
BB = {"N", "CA", "C", "O", "OXT"}
GAMMA = ["CG", "CG1", "OG", "OG1", "SG", "CG2"]
WIN, MAXSTRUCT = 5, 3

seg = collections.defaultdict(list)       # (pdb,chain) -> [(acc,rb,re,sb,se)]
with gzip.open(SIFTS, "rt") as f:
    for line in f:
        if line.startswith(("#", "PDB\t")): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9: continue
        try: seg[(p[0].lower(), p[1])].append((p[2], int(p[3]), int(p[4]), int(p[7]), int(p[8])))
        except ValueError: pass
by_pdb = collections.defaultdict(list)
for (pdb, ch), v in seg.items():
    for acc, rb, re_, sb, se in v: by_pdb[pdb].append((ch, acc, rb, re_, sb, se))

def read_cif(pdb):
    with gzip.open(os.path.join(CIF, f"{pdb}.cif.gz"), "rt", errors="replace") as fh:
        d = MMCIF2Dict(fh)
    k = ["_atom_site.auth_asym_id", "_atom_site.label_seq_id", "_atom_site.label_atom_id",
         "_atom_site.label_comp_id", "_atom_site.Cartn_x", "_atom_site.Cartn_y",
         "_atom_site.Cartn_z", "_atom_site.label_alt_id"]
    if not all(x in d for x in k): return {}, {}
    cols = [d[x] if isinstance(d[x], list) else [d[x]] for x in k]
    at = collections.defaultdict(dict); comp = {}
    for ch, ls, an, cm, x, y, z, alt in zip(*cols):
        if ls in (".", "?") or alt not in (".", "?", "A"): continue
        try: key = (ch, int(ls))
        except ValueError: continue
        at[key][an] = np.array([float(x), float(y), float(z)]); comp[key] = cm
    return at, comp

def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    n = np.linalg.norm(b1)
    if n < 1e-6: return None
    b1n = b1 / n
    v = b0 - np.dot(b0, b1n) * b1n; w = b2 - np.dot(b2, b1n) * b1n
    nv, nw = np.linalg.norm(v), np.linalg.norm(w)
    if nv < 1e-6 or nw < 1e-6: return None
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w) / (nv * nw), np.dot(v, w) / (nv * nw)))

def chi1(res):
    for g in GAMMA:
        if all(a in res for a in ("N", "CA", "CB")) and g in res:
            return dihedral(res["N"][0] if isinstance(res["N"], tuple) else res["N"],
                            res["CA"], res["CB"], res[g])
    return None

def locate(pdb, acc, pos, code, comp):
    """(chain,label_seq) — qoldiq nomi `code` bo'lgan joy"""
    out = []
    for ch, a, rb, re_, sb, se in by_pdb.get(pdb, []):
        if a != acc or not (sb <= pos <= se): continue
        ls = rb + (pos - sb)
        if comp.get((ch, ls)) == code: out.append((ch, ls))
    return out

def kabsch(P, Q):
    Pm, Qm = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - Pm).T @ (Q - Qm))
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    return Vt.T @ D @ U.T, Pm, Qm

sites = []
with open(f"{BASE}/dataset/noise_sites.tsv") as f:
    f.readline()
    for line in f:
        acc, pos, code, pdbs = line.rstrip("\n").split("\t")
        sites.append((acc, int(pos), code, pdbs.split(",")))
print(f"takrorlangan sayt: {len(sites)}", flush=True)

cache = collections.OrderedDict()
def get(pdb):
    if pdb in cache: return cache[pdb]
    if not os.path.exists(os.path.join(CIF, f"{pdb}.cif.gz")): return None
    try: v = read_cif(pdb)
    except Exception: v = ({}, {})
    cache[pdb] = v
    if len(cache) > 40: cache.popitem(last=False)
    return v

res_rows, skipped = [], collections.Counter()
for i, (acc, pos, code, pdbs) in enumerate(sites):
    if i % 100 == 0: print(f"  {i}/{len(sites)}", flush=True)
    locs = []
    for pdb in pdbs[:MAXSTRUCT]:
        g = get(pdb)
        if not g: skipped["cif yo'q"] += 1; continue
        at, comp = g
        for ch, ls in locate(pdb, acc, pos, code, comp)[:1]:
            locs.append((pdb, ch, ls, at))
    if len(locs) < 2: skipped["<2 struktura"] += 1; continue
    for (pa, ca, la, ata), (pb, cb, lb, atb) in itertools.combinations(locs, 2):
        P, Q = [], []
        for off in range(-WIN, WIN + 1):
            A, B = ata.get((ca, la + off)), atb.get((cb, lb + off))
            if not A or not B: continue
            for nm in ("N", "CA", "C"):
                if nm in A and nm in B: P.append(A[nm]); Q.append(B[nm])
        if len(P) < 9: skipped["oyna kichik"] += 1; continue
        P, Q = np.array(P), np.array(Q)
        R, Pm, Qm = kabsch(P, Q)
        bb = float(np.sqrt((((R @ (P - Pm).T).T - (Q - Qm)) ** 2).sum(1).mean()))
        A, B = ata.get((ca, la), {}), atb.get((cb, lb), {})
        # vodorod/deuteriy chiqariladi: yozuvlarning ~8%ida H bor (riding H), ular
        # RMSD ni og'ir atomlar geometriyasidan chalg'itadi va atom sonini sun'iy oshiradi.
        sh = [a for a in A if a in B and a not in BB and a[0] not in "HD"]
        if not sh: skipped["umumiy atom yo'q"] += 1; continue
        PA = np.array([A[a] for a in sh]); QB = np.array([B[a] for a in sh])
        sc = float(np.sqrt((((R @ (PA - Pm).T).T - (QB - Qm)) ** 2).sum(1).mean()))
        c1a, c1b = chi1(A), chi1(B)
        d1 = ""
        if c1a is not None and c1b is not None:
            d = abs(c1a - c1b) % 360; d1 = round(min(d, 360 - d), 1)
        # --- R6a/R6e: LOKAL ramka (nishon qoldiqning N,CA,C si) + SIMMETRIYA tuzatishi,
        #     va ota / qo'shilgan atomlar ALOHIDA. Oyna konvensiyasidagi sc_rmsd sezgirlik
        #     tekshiruvi sifatida qoladi; asosiy metrika — lokal.
        LA, LB = G.local_sc(A), G.local_sc(B)
        l_all = l_par = l_add = ""; n_par = n_add = 0
        if LA and LB:
            par, add = G.split_atoms(code, set(LA) & set(LB))
            v, _ = G.sym_rmsd(LA, LB, code);            l_all = v if v is not None else ""
            v, n_par = G.sym_rmsd(LA, LB, code, par);   l_par = v if v is not None else ""
            v, n_add = G.sym_rmsd(LA, LB, code, add);   l_add = v if v is not None else ""
        res_rows.append(dict(acc=acc, pos=pos, code=code, a=pa, b=pb, n_shared=len(sh),
                             bb_rmsd=round(bb, 3), sc_rmsd=round(sc, 3), dchi1=d1,
                             loc_all=l_all, loc_parent=l_par, loc_added=l_add,
                             n_parent=n_par, n_added=n_add))
cols = ("acc pos code a b n_shared bb_rmsd sc_rmsd dchi1 "
        "loc_all loc_parent loc_added n_parent n_added").split()
with open(f"{OUT}/noise_floor.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in res_rows: o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

def q(a, p): return a[min(int(len(a) * p), len(a) - 1)] if a else float("nan")
bbv = sorted(r["bb_rmsd"] for r in res_rows)
scv = sorted(r["sc_rmsd"] for r in res_rows)
dcv = sorted(r["dchi1"] for r in res_rows if r["dchi1"] != "")
OX = set("MHO CSO CSD OCS CSX CSS CME YCM".split()); PH = set("SEP TPO PTR".split())
L = [f"juft\t{len(res_rows)}", f"unikal sayt\t{len(set((r['acc'],r['pos'],r['code']) for r in res_rows))}",
     f"tashlangan\t{dict(skipped)}", ""]
if res_rows:
    L += [f"backbone RMSD (oyna, A): median {q(bbv,0.5):.2f} · p90 {q(bbv,0.9):.2f}  <- nazorat, kichik bo'lishi kerak",
          f"YON ZANJIR RMSD (A) = SHOVQIN POLI: median {q(scv,0.5):.2f} · p75 {q(scv,0.75):.2f} · p90 {q(scv,0.9):.2f}",
          (f"|dchi1| (gradus): median {q(dcv,0.5):.1f} · p75 {q(dcv,0.75):.1f} · p90 {q(dcv,0.9):.1f}" if dcv else ""),
          "", "guruh\tjuft\tmedian sc_RMSD\tp90"]
    for lab, g in [("oksidlangan Cys/Met", OX), ("fosfo", PH)]:
        v = sorted(r["sc_rmsd"] for r in res_rows if r["code"] in g)
        if v: L.append(f"{lab}\t{len(v)}\t{q(v,0.5):.2f}\t{q(v,0.9):.2f}")
    L += ["", "kod\tjuft\tmedian sc_RMSD"]
    bc = collections.defaultdict(list)
    for r in res_rows: bc[r["code"]].append(r["sc_rmsd"])
    for c, v in sorted(bc.items(), key=lambda x: -len(x[1])):
        L.append(f"{c}\t{len(v)}\t{float(np.median(v)):.2f}")
open(f"{OUT}/noise_floor_summary.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L), flush=True)
print("NOISE_DONE", flush=True)
