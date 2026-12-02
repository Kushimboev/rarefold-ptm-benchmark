#!/usr/bin/env python3
"""Umumiy geometriya: lokal ramka, ota/qo'shilgan atom bo'linishi, SIMMETRIYA-tuzatilgan RMSD.

NEGA SIMMETRIYA (R6a, tashqi taqrizdan 2026-11-22): ko'p PTM larda qo'shilgan atomlar kimyoviy
jihatdan EKVIVALENT. Oddiy atom-nomi bo'yicha RMSD hisoblansa, OD1 va OD2 o'rni almashgan
FIZIK JIHATDAN TO'G'RI bashoratga 1.5-2.5 A soxta xato yoziladi. Shuning uchun RMSD barcha
ruxsat etilgan permutatsiyalar bo'yicha MINIMAL qilib olinadi.

Ikki xil simmetriya ajratiladi:
  perm  — atomlar erkin almashadi (fosfat O1P/O2P/O3P, OCS OD1/2/3, M3L CM1/2/3)
  swap  — BOG'LIQ juft almashinuv, hammasi birga (TYR/PHE halqa flipi: CD1<->CD2 VA CE1<->CE2)
          Halqa flipida atomlar mustaqil almashmaydi — butun halqa 180 gradusga buriladi.
"""
import itertools
import numpy as np

BB = {"N", "CA", "C", "O", "OXT"}

# --- kanonik qoldiqlarning yon zanjir atomlari (backbone'siz) ---
PARENT_SC = {
 "ALA": "CB", "ARG": "CB CG CD NE CZ NH1 NH2", "ASN": "CB CG OD1 ND2", "ASP": "CB CG OD1 OD2",
 "CYS": "CB SG", "GLN": "CB CG CD OE1 NE2", "GLU": "CB CG CD OE1 OE2", "GLY": "",
 "HIS": "CB CG ND1 CD2 CE1 NE2", "ILE": "CB CG1 CG2 CD1", "LEU": "CB CG CD1 CD2",
 "LYS": "CB CG CD CE NZ", "MET": "CB CG SD CE", "PHE": "CB CG CD1 CD2 CE1 CE2 CZ",
 "PRO": "CB CG CD", "SER": "CB OG", "THR": "CB OG1 CG2",
 "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2", "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH",
 "VAL": "CB CG1 CG2",
}
PARENT_SC = {k: set(v.split()) for k, v in PARENT_SC.items()}

PARENT = dict(MHO="MET", CSO="CYS", CSD="CYS", OCS="CYS", CSX="CYS", CSS="CYS", CME="CYS",
              YCM="CYS", CAS="CYS", CAF="CYS", SEP="SER", TPO="THR", PTR="TYR", MLZ="LYS",
              M3L="LYS", MLY="LYS", ALY="LYS", KCX="LYS", LLP="LYS", HYP="PRO", CGU="GLU",
              PCA="GLN", HIC="HIS", YOF="TYR", PFF="PHE", FTR="TRP", MSE="MET")

# --- simmetriya guruhlari ---
# perm: erkin almashadigan atomlar to'plamlari
PERM = {
 "OCS": [("OD1", "OD2", "OD3")],          # sulfon: uch kislorod
 "CSD": [("OD1", "OD2")],                 # sulfin: ikki kislorod
 "SEP": [("O1P", "O2P", "O3P")],          # fosfat
 "TPO": [("O1P", "O2P", "O3P")],
 "PTR": [("O1P", "O2P", "O3P")],
 "LLP": [("OP1", "OP2", "OP3")],         # PLP fosfati (2026-12-02, 3-raund: avval yo'q edi)
 "M3L": [("CM1", "CM2", "CM3")],          # trimetil
 "MLY": [("CH1", "CH2")],                 # dimetil
 "KCX": [("OQ1", "OQ2")],                 # karbamat
 "CGU": [("OE11", "OE12"), ("OE21", "OE22")],
 "ASP": [("OD1", "OD2")], "GLU": [("OE1", "OE2")], "ARG": [("NH1", "NH2")],
 "VAL": [("CG1", "CG2")], "LEU": [("CD1", "CD2")],
}
# swap: bog'liq (coupled) almashinuv — hammasi birga yoki hech biri
SWAP = {
 "TYR": [[("CD1", "CD2"), ("CE1", "CE2")]],
 "PHE": [[("CD1", "CD2"), ("CE1", "CE2")]],
 "PTR": [[("CD1", "CD2"), ("CE1", "CE2")]],      # fosfo-Tyr halqasi ham flip qiladi
 "YOF": [[("CD1", "CD2"), ("CE1", "CE2")]],
 "PFF": [[("CD1", "CD2"), ("CE1", "CE2")]],
}

def _mappings(code, names):
    """Ruxsat etilgan atom-nomi almashtirishlari ro'yxati (har biri dict: nom -> nom)."""
    maps = [dict()]
    for grp in PERM.get(code, []):
        present = [a for a in grp if a in names]
        if len(present) < 2: continue
        new = []
        for base in maps:
            for perm in itertools.permutations(present):
                m = dict(base); m.update(dict(zip(present, perm))); new.append(m)
        maps = new
    for coupled in SWAP.get(code, []):
        pairs = [(a, b) for a, b in coupled if a in names and b in names]
        if not pairs: continue
        new = []
        for base in maps:
            new.append(dict(base))                        # flip yo'q
            m = dict(base)
            for a, b in pairs: m[a] = b; m[b] = a
            new.append(m)                                  # flip bor
        maps = new
    return maps if maps else [dict()]

def frame(res):
    """Lokal ortonormal ramka (markaz CA, N va C dan). Qaytaradi (CA, 3x3) yoki None."""
    if not all(a in res for a in ("N", "CA", "C")): return None
    ca = res["CA"]
    v1 = res["N"] - ca; n1 = np.linalg.norm(v1)
    if n1 < 1e-6: return None
    e1 = v1 / n1
    v2 = res["C"] - ca; v2 = v2 - np.dot(v2, e1) * e1
    n2 = np.linalg.norm(v2)
    if n2 < 1e-6: return None
    e2 = v2 / n2
    return ca, np.vstack([e1, e2, np.cross(e1, e2)])

def local_sc(res):
    """Yon zanjir atomlari lokal ramkada (vodorodsiz). {atom: xyz}"""
    fr = frame(res)
    if fr is None: return None
    ca, B = fr
    return {a: B @ (xyz - ca) for a, xyz in res.items()
            if a not in BB and a[:1] not in ("H", "D")}

def split_atoms(code, names):
    """(ota_atomlar, qoshilgan_atomlar) — nomlar to'plami sifatida."""
    par = PARENT_SC.get(PARENT.get(code, ""), set())
    names = {a for a in names if a not in BB and a[:1] not in ("H", "D")}
    return names & par, names - par

def sym_rmsd(A, B, code, subset=None):
    """Simmetriya-tuzatilgan RMSD: A va B lokal koordinatalar dict'lari, bir xil kod.
    subset berilsa faqat shu atomlar. Qaytaradi (rmsd, n_atom) yoki (None, 0)."""
    sh = set(A) & set(B)
    if subset is not None: sh &= set(subset)
    if len(sh) < 1: return None, 0
    sh = sorted(sh)
    best = None
    for m in _mappings(code, sh):
        try:
            P = np.array([A[a] for a in sh])
            Q = np.array([B[m.get(a, a)] for a in sh])
        except KeyError:
            continue
        v = float(np.sqrt(((P - Q) ** 2).sum(1).mean()))
        if best is None or v < best: best = v
    return (round(best, 3) if best is not None else None), len(sh)
