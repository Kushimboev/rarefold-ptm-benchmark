#!/usr/bin/env python3
"""Bosqich C-1 — ASOSIY TAHLIL. Qoidalar bashoratdan OLDIN yozilgan (REJA.md §5).

Hisoblanadi (har model uchun: rarefold, boltz):
  R17  atom to'liqligi     — model modifikatsiya atomlarini umuman quradimi (RMSD dan OLDIN)
  R6   RMSD_added          — qo'shilgan atomlar, LOKAL ramkada, SIMMETRIYA-tuzatilgan
       RMSD_parent         — ota atomlar (mod vs eksperiment)
       mod vs canon        — faqat ota atomlar bo'yicha (canon da qo'shilgan atom YO'Q)
       S                   — yopish ko'rsatkichi (modal_added - model) / (modal_added - oracle_added)
  R15  muvaffaqiyat %      — RMSD_added <= 1.5 x floor_added
       halokatli xato %    — RMSD_added > 2.0 A
  R3   kalibratsiya        — Spearman(plDDT_mod, RMSD_added) kod ichida; ΔplDDT = canon - mod
  Qatlamlar: kimyoviy sinf · ko'milganlik (R10) · uzunlik (R7/R12) · leakage (R8)

⚠ FAQAT R16 dan o'tgan saytlar (benchmark/target_verify.tsv).
⚠ plDDT: RareFold 0-100; Boltz 0-1 (.npz) => x100.
"""
import os, sys, glob, json, math, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geom_common as G

BASE = "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"
CIF = "/home/md/rarefold_db/cif"
GATE_FLOOR = 0.5

def load_tsv(p, key=None):
    rows = []
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        for l in f: rows.append(dict(zip(h, l.rstrip("\n").split("\t"))))
    return {r[key]: r for r in rows} if key else rows

def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return None

def med(a): a = sorted(a); return a[len(a)//2] if a else None

# ---------- mos yozuv chiziqlari ----------
noise = load_tsv(f"{BASE}/benchmark/noise_floor.tsv")
floor_added, floor_parent = collections.defaultdict(list), collections.defaultdict(list)
for r in noise:
    if (fl(r.get("bb_rmsd")) or 9) > GATE_FLOOR: continue
    v = fl(r.get("loc_added"));  v is not None and floor_added[r["code"]].append(v)
    v = fl(r.get("loc_parent")); v is not None and floor_parent[r["code"]].append(v)
FLOOR_A = {c: med(v) for c, v in floor_added.items() if len(v) >= 5}
FLOOR_P = {c: med(v) for c, v in floor_parent.items() if len(v) >= 5}

base = load_tsv(f"{BASE}/benchmark/baseline_trivial.tsv")
modal_added, oracle_added = collections.defaultdict(list), collections.defaultdict(list)
for r in base:
    if r.get("status") != "OK": continue
    v = fl(r.get("rmsd_modal_added"));  v is not None and modal_added[r["code"]].append(v)
    v = fl(r.get("rmsd_oracle_added")); v is not None and oracle_added[r["code"]].append(v)
MODAL_A = {c: med(v) for c, v in modal_added.items() if v}
ORACLE_A = {c: med(v) for c, v in oracle_added.items() if v}

# ---------- eksperimental qoldiq ----------
import gzip
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
_cache = collections.OrderedDict()
def exp_res(pdb, chain, seq_id):
    if pdb not in _cache:
        if len(_cache) > 60: _cache.popitem(last=False)
        try:
            with gzip.open(f"{CIF}/{pdb}.cif.gz", "rt", errors="replace") as fh:
                d = MMCIF2Dict(fh)
            at = collections.defaultdict(dict); comp = {}
            for ch, ls, an, cm, x, y, z, alt in zip(
                    d["_atom_site.auth_asym_id"], d["_atom_site.label_seq_id"],
                    d["_atom_site.label_atom_id"], d["_atom_site.label_comp_id"],
                    d["_atom_site.Cartn_x"], d["_atom_site.Cartn_y"], d["_atom_site.Cartn_z"],
                    d["_atom_site.label_alt_id"]):
                if ls in (".", "?") or alt not in (".", "?", "A"): continue
                if an and an[0] in "HD": continue
                try: at[(ch, int(ls))][an] = np.array([float(x), float(y), float(z)])
                except ValueError: continue
                comp[(ch, int(ls))] = cm
            _cache[pdb] = (at, comp)
        except Exception:
            _cache[pdb] = ({}, {})
    at, comp = _cache[pdb]
    return at.get((chain, seq_id)), comp.get((chain, seq_id))

# ---------- bashoratlarni o'qish ----------
def read_pdb_res(path, code):
    """RareFold chiqishi: NCAA B zanjirida. Qaytaradi ({atom: xyz}, plddt) yoki (None, None)."""
    at, pl = {}, []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")): continue
        if l[17:20].strip() != code: continue
        an = l[12:16].strip()
        if an[:1] in ("H", "D"): continue
        at[an] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        pl.append(float(l[60:66]))
    return (at, float(np.mean(pl))) if at else (None, None)

def read_cif_res(path, code):
    at, idx = {}, None
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")): continue
        p = l.split()
        if len(p) < 15 or p[5] != code: continue
        an = p[3]
        if an[:1] in ("H", "D"): continue
        at[an] = np.array([float(p[10]), float(p[11]), float(p[12])])
        idx = int(p[8]) if p[8].lstrip("-").isdigit() else idx
    return (at or None), idx

print("mos yozuv chiziqlari tayyor:", flush=True)
for c in sorted(set(FLOOR_A) & set(MODAL_A)):
    print(f"  {c:5} floor_added {FLOOR_A[c]:.2f} · oracle {ORACLE_A.get(c, float('nan')):.2f}"
          f" · modal {MODAL_A[c]:.2f}", flush=True)
print("ANALYSE_READY", flush=True)
