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

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
# Ishlatish: p5_analyse.py [rarefold|boltz]   (2026-11-22: Boltz-2 armi qo'shildi)
MODEL = sys.argv[1] if len(sys.argv) > 1 else "rarefold"
assert MODEL in ("rarefold", "boltz", "chai", "af3", "boltz_seen", "boltz_s5", "chai_s5", "af3_s5"), MODEL
CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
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

def med(a): return float(np.median(a)) if a else None   # 2026-12-02: avval yuqori median (a[len//2]) edi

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
def read_pdb_res(path, code, resnum=None, chain=None):
    """RareFold chiqishidan BITTA qoldiq. B-faktor ustunida plDDT.

    ⚠ TUZATILDI (2026-11-22): avval fayldagi O'SHA NOMLI HAMMA qoldiq bitta dict ga yig'ilardi.
    Ko'p NCAA li zanjirda (202 saytning 109 tasi) atomlar aralashib ketardi, `canon` da esa
    parent='CYS' bilan chaqirilganda OQSILDAGI HAR BIR SISTEIN yig'ilardi — ya'ni
    mod-vs-canon taqqoslovi butunlay ma'nosiz edi. Endi aniq (chain, resnum) talab qilinadi."""
    byres = collections.defaultdict(dict)
    plres = collections.defaultdict(list)
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")): continue
        if l[17:20].strip() != code: continue
        an = l[12:16].strip()
        if an[:1] in ("H", "D"): continue
        k = (l[21], int(l[22:26]))
        byres[k][an] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        plres[k].append(float(l[60:66]))
    if not byres: return None, None
    if resnum is not None:
        cands = [k for k in byres if k[1] == resnum and (chain is None or k[0] == chain)]
        if not cands: return None, None
        k = cands[0]
    else:
        if len(byres) > 1: return None, None      # noaniq — jim tanlamaymiz
        k = next(iter(byres))
    return byres[k], float(np.mean(plres[k]))

def boltz_cif_as_pdb(path):
    """Boltz-2 mmCIF -> PDB ustunli satrlar (B-faktor = qoldiq plDDT x100, tekshirilgan:
    CIF B-faktori plddt_*.npz x 100 ga teng). Raqam = label_seq_id = ketma-ketlik pozitsiyasi,
    zanjir = A. Shunda read_pdb_res va bb_window RareFold bilan AYNAN bir xil kod bilan ishlaydi."""
    out = f"{path}.p5.pdb"
    if os.path.exists(out) and os.path.getmtime(out) >= os.path.getmtime(path) and os.path.getmtime(out) > 1795392000: return out   # 2026-11-23 qo'shtirnoq tuzatishidan oldingilar qayta yoziladi
    with open(out, "w") as o:
        for l in open(path):
            if not l.startswith(("ATOM", "HETATM")): continue
            p = l.split()
            an, comp, seq, ch = p[3].strip('"'), p[5], int(p[6]), p[15]   # ⚠ mmCIF da tutuqli nomlar qo'shtirnoqda: "C2'" (2026-11-23 da topildi: LLP ning C2'/C4'/C5' "yo'q" chiqardi)
            x, y, z, b = float(p[10]), float(p[11]), float(p[12]), float(p[17])
            nm = an if len(an) == 4 else " " + an
            o.write(f"ATOM  {int(p[1])%100000:5d} {nm:<4} {comp:>3} {ch[0]}{seq:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{b:6.2f}\n")
    return out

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

# ================= ASOSIY TAHLIL =================
verify = {l.split("\t")[0]: l.split("\t")[1] for l in
          open(f"{BASE}/benchmark/target_verify.tsv").read().splitlines()[1:]}
ann = load_tsv(f"{BASE}/dataset/holdout_sites_annot.tsv")
meta = {}
for r in ann:
    meta[f'{r["code"]}_{r["pdb"]}_{r["chain"]}_{r["res_num"]}'] = r

def exp_lookup(pdb, chain, seq_id, code, auth_chain=None):
    """Eksperimental qoldiq. ⚠ CIF auth_asym_id bo'yicha kalitlanadi, bizdagi 'chain' esa
    label asym bo'lishi mumkin — shuning uchun kod mos kelmasa auth_chain bilan qayta urinamiz."""
    for ch in [chain, auth_chain]:
        if not ch: continue
        res, comp = exp_res(pdb, ch, seq_id)
        if res and comp == code: return res
    return None

def bb_window(pred_path, pdb, chain, seq_id, win=5):
    """R18: nishon atrofidagi ±win qoldiqli backbone oynasi uchun bashorat↔eksperiment RMSD.
    Bashoratda qoldiqlar ketma-ketlik pozitsiyasi bilan raqamlanadi (A va B zanjirlarida),
    eksperimentda esa label_seq_id. Ikkisi bir xil indeks."""
    P = collections.defaultdict(dict)
    for l in open(pred_path):
        if not l.startswith(("ATOM", "HETATM")): continue
        an = l[12:16].strip()
        if an not in ("N", "CA", "C"): continue
        P[int(l[22:26])][an] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    A, B = [], []
    for off in range(-win, win + 1):
        i = seq_id + off
        pr = P.get(i)
        ex, _ = exp_res(pdb, chain, i)
        if not pr or not ex: continue
        for nm in ("N", "CA", "C"):
            if nm in pr and nm in ex: A.append(pr[nm]); B.append(ex[nm])
    if len(A) < 9: return None, 0
    A, B = np.array(A), np.array(B)
    Ac, Bc = A - A.mean(0), B - B.mean(0)
    V, S, W = np.linalg.svd(Ac.T @ Bc)
    R = V @ np.diag([1, 1, np.sign(np.linalg.det(V @ W))]) @ W
    return float(np.sqrt(((Ac @ R - Bc) ** 2).sum(1).mean())), len(A) // 3

rows = []
RUN = {"rarefold": "run_rarefold", "boltz": "run_boltz", "chai": "run_chai", "af3": "run_af3", "boltz_seen": "run_boltz_seen", "boltz_s5": "run_boltz_s5", "chai_s5": "run_chai_s5", "af3_s5": "run_af3_s5"}[MODEL]
# R21/R20: faqat `mod` yuritilgan => canon o'rniga mod (darvoza R18 mod backbone bo'yicha); seen saytlar R16 dan p7_seen_prep da o'tgan
MODONLY = MODEL in ("boltz_seen", "boltz_s5", "chai_s5", "af3_s5")
SITEDIR = "sites_seen" if MODEL == "boltz_seen" else "sites2"
if MODEL == "boltz_seen":
    import json as _j
    for _r in _j.load(open(f"{BASE}/dataset/seen_reps.json")): verify[_r["site"]] = "1"
MOD_CHAIN = "B" if MODEL == "rarefold" else "A"   # RareFold NCAA ni B zanjiriga yozadi; Boltz/Chai/AF3 hammasini A da
# Chai/AF3: p9_chai.py / p13_af3.py collect bosqichi .p5.pdb yozadi (zanjir A, raqam = ketma-ketlik pozitsiyasi, B = qoldiq pLDDT 0-100)
P5PDB = {"chai": "pred.model_idx_0.cif.p5.pdb", "af3": "model.cif.p5.pdb", "chai_s5": "pred.top.cif.p5.pdb", "af3_s5": "model.cif.p5.pdb"}
for d in sorted(glob.glob(f"{BASE}/benchmark/{RUN}/*/")):
    s = os.path.basename(d.rstrip("/"))
    if verify.get(s) != "1": continue
    if MODEL == "rarefold":
        pm, pc = f"{d}mod/{s}_pred.pdb", f"{d}canon/{s}_pred.pdb"
    elif MODEL in P5PDB:
        pm, pc = f"{d}mod/{P5PDB[MODEL]}", f"{d}canon/{P5PDB[MODEL]}"
        if MODONLY:   # R29: 5-namunali mod + 1-namunali canon (ota atomlar ustuni va R6d uchun), bo'lmasa mod o'zi
            c1 = {"chai_s5": f"{BASE}/benchmark/run_chai/{s}/canon/pred.model_idx_0.cif.p5.pdb", "af3_s5": f"{BASE}/benchmark/run_af3/{s}/canon/model.cif.p5.pdb"}.get(MODEL)
            pc = c1 if c1 and os.path.exists(c1) else pm
    else:
        cm = glob.glob(f"{d}mod/boltz_results_*/predictions/*/*_model_0.cif")
        cc = glob.glob(f"{d}canon/boltz_results_*/predictions/*/*_model_0.cif")
        if MODONLY:   # R29: boltz_s5 -> 1-namunali run_boltz canon; boltz_seen -> mod o'zi
            c1 = glob.glob(f"{BASE}/benchmark/run_boltz/{s}/canon/boltz_results_*/predictions/*/*_model_0.cif") if MODEL == "boltz_s5" else []
            cc = c1 or cm
        if not (cm and cc): continue
        pm, pc = boltz_cif_as_pdb(cm[0]), boltz_cif_as_pdb(cc[0])
    if not (os.path.exists(pm) and os.path.exists(pc)): continue
    code = s.split("_")[0]; m = meta.get(s)
    if not m: continue
    exp = exp_lookup(m["pdb"], m["chain"], int(m["res_num"]), code, m.get("auth_chain"))
    if not exp: rows.append(dict(site=s, code=code, status="eksperimental qoldiq topilmadi")); continue
    L_exp = G.local_sc(exp)
    # nishonning 1-asosli pozitsiyasi: X-fasta va canonX-fasta farq qiladigan yagona joy
    fx = f"{BASE}/benchmark/{SITEDIR}/{s}/{s}_X.fasta"
    fcx = f"{BASE}/benchmark/{SITEDIR}/{s}/{s}_canonX.fasta"
    try:
        X = "".join(l.strip() for l in open(fx) if not l.startswith(">"))
        CX = "".join(l.strip() for l in open(fcx) if not l.startswith(">"))
        tgt_pos = next(i for i, (a, b) in enumerate(zip(X, CX)) if a != b) + 1
    except Exception:
        rows.append(dict(site=s, code=code, status="nishon pozitsiyasi aniqlanmadi")); continue
    pred, pl_mod = read_pdb_res(pm, code, tgt_pos, MOD_CHAIN)
    if not pred or not L_exp: rows.append(dict(site=s, code=code, status="bashoratda qoldiq yo'q")); continue
    L_pred = G.local_sc(pred)
    if not L_pred: rows.append(dict(site=s, code=code, status="ramka yo'q")); continue

    par_e, add_e = G.split_atoms(code, set(L_exp))
    # R17: to'liqlik — bashoratda eksperimentdagi qo'shilgan atomlarning nechtasi bor
    n_add_exp = len(add_e); n_add_pred = len(add_e & set(L_pred))
    r_add, n_a = G.sym_rmsd(L_pred, L_exp, code, add_e)
    r_par, n_p = G.sym_rmsd(L_pred, L_exp, code, par_e)
    r_all, _ = G.sym_rmsd(L_pred, L_exp, code)

    # canon: nishon kanonik ota-qoldiq sifatida A zanjirida
    parent = G.PARENT.get(code, "")
    cres, pl_can = read_pdb_res(pc, parent, tgt_pos, "A")
    r_modcan = r_canpar = ""
    if cres:
        L_can = G.local_sc(cres)
        if L_can:
            v, _ = G.sym_rmsd(L_pred, L_can, parent, par_e)
            r_modcan = v if v is not None else ""
            # tashqi taqriz #5 savol 2: PTM siz (canon) bashoratning ota atomlari eksperimentga nisbatan
            v, _ = G.sym_rmsd(L_can, L_exp, parent, par_e)
            r_canpar = v if v is not None else ""

    # R18: backbone darvozasi (nishon atrofida, canon bashorati bo'yicha — u butun zanjirni beradi)
    bbw_c, nwin = bb_window(pc, m["pdb"], m["chain"], int(m["res_num"]))
    bbw_m, nwin_m = bb_window(pm, m["pdb"], m["chain"], int(m["res_num"]))
    # 2026-12-02 (tashqi taqriz, R18 talqini): R18_GATE=mod -> darvoza baholanadigan `mod` bashorat bo'yicha; canon -> eski xatti-harakat
    if os.environ.get("R18_GATE", "canon") == "mod" and bbw_m is not None: bbw, nwin = bbw_m, nwin_m
    else: bbw = bbw_c if bbw_c is not None else bbw_m
    gate = int(bbw is not None and bbw <= 1.0)

    fa, fp = FLOOR_A.get(code), FLOOR_P.get(code)
    mo, orc = MODAL_A.get(code), ORACLE_A.get(code)
    S = ""
    # 2026-12-02 (3-raund): guess oracle'dan kodning shovqin polidan ko'proq uzoq bo'lmasa S aniqlanmagan (MHO: 1.16 vs 1.09 Å)
    if r_add is not None and mo and orc and (mo - orc) > max(1e-6, fa or 0):
        S = round((mo - r_add) / (mo - orc), 3)
    rows.append(dict(site=s, code=code, status="OK", group=m["group"], chem=m["chem_class"],
                     buried=m["buried"], chain_len=m["chain_len"], leak=m["leak"],
                     rmsd_added=(r_add if r_add is not None else ""),
                     rmsd_parent=(r_par if r_par is not None else ""),
                     rmsd_all=(r_all if r_all is not None else ""),
                     n_added_exp=n_add_exp, n_added_pred=n_add_pred,
                     complete=int(n_add_pred == n_add_exp and n_add_exp > 0),
                     mod_vs_canon_parent=r_modcan,
                     rmsd_canon_parent=r_canpar,
                     plddt_mod=(round(pl_mod, 1) if pl_mod else ""),
                     plddt_canon=(round(pl_can, 1) if pl_can else ""),
                     dplddt=(round(pl_can - pl_mod, 1) if (pl_mod and pl_can) else ""),
                     floor_added=fa, oracle_added=orc, modal_added=mo, skill=S,
                     bb_window=(round(bbw, 3) if bbw is not None else ""), bb_gate=gate,
                     bb_window_canon=(round(bbw_c, 3) if bbw_c is not None else ""), bb_window_mod=(round(bbw_m, 3) if bbw_m is not None else "")))

cols = ("site code status group chem buried chain_len leak rmsd_added rmsd_parent rmsd_all "
        "n_added_exp n_added_pred complete mod_vs_canon_parent plddt_mod plddt_canon dplddt "
        "floor_added oracle_added modal_added skill bb_window bb_gate rmsd_canon_parent bb_window_canon bb_window_mod").split()
with open(f"{BASE}/benchmark/results_{MODEL}.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
ok = [r for r in rows if r["status"] == "OK"]
print(f"\ntahlil qilindi: {len(ok)}/{len(rows)}", flush=True)
bad = collections.Counter(r["status"] for r in rows if r["status"] != "OK")
if bad: print("  tashlangan:", dict(bad), flush=True)
print("ANALYSE_DONE", flush=True)
