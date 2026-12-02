#!/usr/bin/env python3
"""Bosqich B-3 — EKSPERIMENTAL Δ (WT ↔ modifikatsiya). Model KERAK EMAS.

SAVOL (eng jiddiy xavf, 2026-11-21 da ko'tarilgan): maqolaning markaziy figurasi
"model Δ ni sezdimi?" degan savolga asoslanadi. Lekin agar WT va modifikatsiyalangan
strukturalar o'rtasidagi HAQIQIY eksperimental farq shovqin poli bilan bir xil bo'lsa
(oksidlangan Cys/Met uchun 0.36 Å), unda o'lchanadigan SIGNAL YO'Q va figura ma'nosiz.
Bu — modelga bir sekund ham sarflashdan oldin javob berilishi SHART bo'lgan savol.

O'LCHOV: har tasdiqlangan juftlik uchun (bir xil UniProt sayt, mod va WT strukturalari)
yon zanjir farqi FAQAT KANONIK OTA ATOMLARI bo'yicha (ikkisida ham bor atomlar:
masalan CSO vs CYS => CB, SG). Modifikatsiya qo'shgan atomlar (OD) tabiiy ravishda
WT da yo'q, shuning uchun ular hisobga kirmaydi.

IKKI SUPERPOZICIYA KONVENSIYASI ataylab yonma-yon hisoblanadi:
  local  — faqat o'sha qoldiqning N, CA, C si bo'yicha (qat'iy lokal; model bashoratining
           backbone siljishi yon zanjir xatosiga qo'shilib ketmasligi uchun shu ASOSIY bo'ladi)
  window — ±5 qoldiqli backbone oynasi (p1d_noise.py shovqin polida ishlatilgan konvensiya)
Ikkisining farqi maqolada aytiladi; model bashoratlari ham IKKISIDA ham o'lchanadi.

Chiqish: benchmark/delta_exp.tsv · benchmark/delta_summary.txt
"""
import os, gzip, math, collections, itertools
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
CIF  = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
OUT  = f"{BASE}/benchmark"
BB   = {"N", "CA", "C", "O", "OXT"}
GAMMA = ["CG", "CG1", "OG", "OG1", "SG", "CG2"]
WIN  = 5

PARENT_SC = {
 "ALA":"CB", "ARG":"CB CG CD NE CZ NH1 NH2", "ASN":"CB CG OD1 ND2", "ASP":"CB CG OD1 OD2",
 "CYS":"CB SG", "GLN":"CB CG CD OE1 NE2", "GLU":"CB CG CD OE1 OE2", "GLY":"",
 "HIS":"CB CG ND1 CD2 CE1 NE2", "ILE":"CB CG1 CG2 CD1", "LEU":"CB CG CD1 CD2",
 "LYS":"CB CG CD CE NZ", "MET":"CB CG SD CE", "PHE":"CB CG CD1 CD2 CE1 CE2 CZ",
 "PRO":"CB CG CD", "SER":"CB OG", "THR":"CB OG1 CG2",
 "TRP":"CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2", "TYR":"CB CG CD1 CD2 CE1 CE2 CZ OH",
 "VAL":"CB CG1 CG2",
}
PARENT_SC = {k: set(v.split()) for k, v in PARENT_SC.items()}

def read_cif(pdb):
    with gzip.open(os.path.join(CIF, f"{pdb}.cif.gz"), "rt", errors="replace") as fh:
        d = MMCIF2Dict(fh)
    need = ["_atom_site.auth_asym_id", "_atom_site.label_seq_id", "_atom_site.label_atom_id",
            "_atom_site.label_comp_id", "_atom_site.Cartn_x", "_atom_site.Cartn_y",
            "_atom_site.Cartn_z", "_atom_site.label_alt_id"]
    if not all(k in d for k in need): return {}, {}
    cols = [d[k] if isinstance(d[k], list) else [d[k]] for k in need]
    at = collections.defaultdict(dict); comp = {}
    for ch, ls, an, cm, x, y, z, alt in zip(*cols):
        if ls in (".", "?") or alt not in (".", "?", "A"): continue
        if an and an[0] in "HD": continue                 # vodorod chiqariladi (p1d bilan bir xil)
        try: key = (ch, int(ls)); xyz = np.array([float(x), float(y), float(z)])
        except ValueError: continue
        at[key][an] = xyz; comp[key] = cm
    return at, comp

cache = collections.OrderedDict()
def get(pdb):
    if pdb in cache: cache.move_to_end(pdb); return cache[pdb]
    if not os.path.exists(os.path.join(CIF, f"{pdb}.cif.gz")): return None
    try: v = read_cif(pdb)
    except Exception: v = ({}, {})
    cache[pdb] = v
    if len(cache) > 100: cache.popitem(last=False)
    return v

def frame(res):
    if not all(a in res for a in ("N", "CA", "C")): return None
    ca = res["CA"]; v1 = res["N"] - ca; n1 = np.linalg.norm(v1)
    if n1 < 1e-6: return None
    e1 = v1 / n1; v2 = res["C"] - ca; v2 = v2 - np.dot(v2, e1) * e1
    n2 = np.linalg.norm(v2)
    if n2 < 1e-6: return None
    e2 = v2 / n2
    return ca, np.vstack([e1, e2, np.cross(e1, e2)])

def local_sc(res):
    fr = frame(res)
    if fr is None: return None
    ca, B = fr
    return {a: B @ (xyz - ca) for a, xyz in res.items() if a not in BB}

def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    V, S, W = np.linalg.svd(Pc.T @ Qc)
    D = np.diag([1, 1, np.sign(np.linalg.det(V @ W))])
    return V @ D @ W, P.mean(0), Q.mean(0)

def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n; w = b2 - np.dot(b2, b1n) * b1n
    nv, nw = np.linalg.norm(v), np.linalg.norm(w)
    if nv < 1e-6 or nw < 1e-6: return None
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w) / (nv * nw), np.dot(v, w) / (nv * nw)))

def chi1_of(res):
    for g in GAMMA:
        if all(a in res for a in ("N", "CA", "CB")) and g in res:
            return dihedral(res["N"], res["CA"], res["CB"], res[g])
    return None

# --- juftliklar ---
pairs = []
with open(f"{BASE}/dataset/pairs_verified.tsv") as f:
    h = f.readline().rstrip("\n").split("\t")
    seen = set()
    for line in f:
        r = dict(zip(h, line.rstrip("\n").split("\t")))
        k = (r["mod_pdb"], r["mod_chain"], r["mod_res"], r["wt_pdb"], r["wt_chain"], r["wt_res"])
        if k in seen: continue
        seen.add(k); pairs.append(r)
print(f"juftlik (mod×WT): {len(pairs)} · unikal mod sayt: "
      f"{len({(p['mod_pdb'],p['mod_chain'],p['mod_res']) for p in pairs})}", flush=True)

rows = []
for i, p in enumerate(pairs):
    if i % 200 == 0: print(f"  {i}/{len(pairs)}", flush=True)
    sid = f"{p['code']}_{p['mod_pdb']}_{p['mod_chain']}_{p['mod_res']}"
    rec = dict(site=sid, code=p["code"], parent=p["parent"], wt=f"{p['wt_pdb']}_{p['wt_chain']}_{p['wt_res']}",
               mod_resol=p["mod_resol"], wt_resol=p["wt_resol"])
    ga, gb = get(p["mod_pdb"]), get(p["wt_pdb"])
    if not ga or not gb: rows.append(dict(rec, status="CIF yo'q")); continue
    ka = (p["mod_chain"], int(p["mod_res"])); kb = (p["wt_chain"], int(p["wt_res"]))
    A, B = ga[0].get(ka), gb[0].get(kb)
    if not A or not B: rows.append(dict(rec, status="atom yo'q")); continue
    if ga[1].get(ka) != p["code"]: rows.append(dict(rec, status=f"mod kod {ga[1].get(ka)}")); continue
    if gb[1].get(kb) != p["parent"]: rows.append(dict(rec, status=f"wt kod {gb[1].get(kb)}")); continue

    pset = PARENT_SC.get(p["parent"]) or set()
    shared = sorted((set(A) & set(B) & pset) - BB)
    if len(shared) < 2: rows.append(dict(rec, status="ota atom < 2", n_shared=len(shared))); continue

    # (1) lokal konvensiya
    la, lb = local_sc(A), local_sc(B)
    d_local = ""
    if la and lb:
        sh = [a for a in shared if a in la and a in lb]
        if len(sh) >= 2:
            P = np.array([la[a] for a in sh]); Q = np.array([lb[a] for a in sh])
            d_local = round(float(np.sqrt(((P - Q) ** 2).sum(1).mean())), 3)

    # (2) oyna konvensiyasi (±5 qoldiq backbone)
    Pw, Qw = [], []
    for off in range(-WIN, WIN + 1):
        X, Y = ga[0].get((ka[0], ka[1] + off)), gb[0].get((kb[0], kb[1] + off))
        if not X or not Y: continue
        for nm in ("N", "CA", "C"):
            if nm in X and nm in Y: Pw.append(X[nm]); Qw.append(Y[nm])
    d_win, bb_win = "", ""
    if len(Pw) >= 9:
        Pw, Qw = np.array(Pw), np.array(Qw)
        R, pm, qm = kabsch(Pw, Qw)
        bb_win = round(float(np.sqrt((((Pw - pm) @ R - (Qw - qm)) ** 2).sum(1).mean())), 3)
        PA = np.array([A[a] for a in shared]); QB = np.array([B[a] for a in shared])
        d_win = round(float(np.sqrt((((PA - pm) @ R - (QB - qm)) ** 2).sum(1).mean())), 3)

    c1a, c1b = chi1_of(A), chi1_of(B)
    d1 = ""
    if c1a is not None and c1b is not None:
        d = abs(c1a - c1b) % 360; d1 = round(min(d, 360 - d), 1)
    rows.append(dict(rec, status="OK", n_shared=len(shared), atoms=",".join(shared),
                     d_local=d_local, d_window=d_win, bb_window=bb_win,
                     chi1_mod=(round(c1a,1) if c1a is not None else ""),
                     chi1_wt=(round(c1b,1) if c1b is not None else ""), dchi1=d1))

cols = ("site code parent wt mod_resol wt_resol status n_shared atoms d_local d_window bb_window "
        "chi1_mod chi1_wt dchi1").split()
with open(f"{OUT}/delta_exp.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

# --- xulosa ---
ok = [r for r in rows if r["status"] == "OK"]
def q(a, p): return sorted(a)[int(len(a) * p)] if a else float("nan")
GRP = {"oksidlangan Cys/Met": {"CSO","CSD","CSS","OCS","CSX","CME","YCM","CAS","CAF","MHO"},
       "fosfo": {"SEP","TPO","PTR"}, "metil/atsetil-Lys": {"MLY","M3L","MLZ","ALY"}}
# shovqin poli (p1d, oyna konvensiyasi) — taqqoslash uchun
NOISE = {"hammasi": 0.53, "oksidlangan Cys/Met": 0.36, "fosfo": 1.42}

L = [f"juftlik\t{len(rows)}", f"hisoblangan\t{len(ok)}",
     f"tashlangan\t{dict(collections.Counter(r['status'] for r in rows if r['status']!='OK'))}",
     "o'lchov: yon zanjir farqi FAQAT kanonik ota atomlari bo'yicha (mod va WT da bor atomlar)", ""]
if ok:
    dl = [r["d_local"] for r in ok if r["d_local"] != ""]
    dw = [r["d_window"] for r in ok if r["d_window"] != ""]
    bw = [r["bb_window"] for r in ok if r["bb_window"] != ""]
    dc = [r["dchi1"] for r in ok if r["dchi1"] != ""]
    L += ["=== EKSPERIMENTAL Δ (WT -> modifikatsiya) ===",
          f"lokal konvensiya (N,CA,C):  median {q(dl,.5):.2f} · p75 {q(dl,.75):.2f} · p90 {q(dl,.9):.2f} · n={len(dl)}",
          f"oyna konvensiyasi (±5):     median {q(dw,.5):.2f} · p75 {q(dw,.75):.2f} · p90 {q(dw,.9):.2f} · n={len(dw)}",
          f"  (oyna backbone nazorati:  median {q(bw,.5):.2f})",
          f"|Δchi1| (gradus):           median {q(dc,.5):.1f} · p75 {q(dc,.75):.1f} · p90 {q(dc,.9):.1f}", ""]
    L += ["=== SIGNAL vs SHOVQIN (oyna konvensiyasida, taqqoslanadigan) ===",
          "guruh\tjuft\tΔ median\tshovqin poli\tnisbat\tΔ > pol (%)"]
    for gname, cs in GRP.items():
        sub = [r for r in ok if r["code"] in cs and r["d_window"] != ""]
        if not sub: continue
        v = [r["d_window"] for r in sub]
        nf = NOISE.get(gname)
        med = q(v, .5)
        if nf:
            frac = 100.0 * sum(1 for x in v if x > nf) / len(v)
            L.append(f"{gname}\t{len(sub)}\t{med:.2f}\t{nf:.2f}\t{med/nf:.1f}×\t{frac:.0f}%")
        else:
            L.append(f"{gname}\t{len(sub)}\t{med:.2f}\t-\t-\t-")
    allv = [r["d_window"] for r in ok if r["d_window"] != ""]
    nf = NOISE["hammasi"]
    L.append(f"HAMMASI\t{len(allv)}\t{q(allv,.5):.2f}\t{nf:.2f}\t{q(allv,.5)/nf:.1f}×\t"
             f"{100.0*sum(1 for x in allv if x>nf)/len(allv):.0f}%")
    L += ["", "kod\tjuft\tΔ median (oyna)\tΔ median (lokal)\t|Δchi1| median"]
    bc = collections.defaultdict(list)
    for r in ok: bc[r["code"]].append(r)
    for c, rs in sorted(bc.items(), key=lambda x: -len(x[1])):
        w = [r["d_window"] for r in rs if r["d_window"] != ""]
        l_ = [r["d_local"] for r in rs if r["d_local"] != ""]
        d_ = [r["dchi1"] for r in rs if r["dchi1"] != ""]
        L.append(f"{c}\t{len(rs)}\t{q(w,.5):.2f}\t{q(l_,.5):.2f}\t{q(d_,.5):.1f}" if w and l_ and d_
                 else f"{c}\t{len(rs)}\t-\t-\t-")
    L += ["", "HUKM QOIDASI (R5, bu o'lchovdan OLDIN yozildi): agar Δ medianasi shovqin polidan",
          "1.5× dan kichik bo'lsa, 'model Δ ni sezdimi?' figurasi SIGNALSIZ bo'ladi va maqolaning",
          "o'qi joylashtirish aniqligiga (R2c uch chizig'i) ko'chiriladi; matched-pair tahlili esa",
          "faqat Δ > pol bo'lgan quyi to'plamda olib boriladi (soni yuqoridagi % dan ko'rinadi)."]
open(f"{OUT}/delta_summary.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L), flush=True)
print("DELTA_DONE", flush=True)
