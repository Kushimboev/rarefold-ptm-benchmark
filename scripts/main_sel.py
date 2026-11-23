"""R29 (2026-11-23): asosiy jadval qaysi bashoratdan olinishini bitta joyda belgilaydi.
RFPTM_MAIN=s5 (sukut, R29): Boltz-2/Chai-1/AF3 — 5-namunali `mod` (o'z ranjiri bo'yicha eng yuqori namuna); RareFold — o'zgarmas (deterministik).
   Qo'shni-kanonik nazorat va kanonik kalibratsiya o'sha `mod` bashoratining o'zida (±8, nishon chiqariladi).
   "Ota atomlar, modifikatsiyasiz bashorat" ustuni va R6d — 1-namunali `canon` dan.
RFPTM_MAIN=1s: avvalgi (1 namuna; qo'shni-kanonik `canon` bashoratidan) — Supplement uchun; chiqish fayllariga `_1s` qo'shimchasi."""
import os, csv, glob
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"
MODE = os.environ.get("RFPTM_MAIN", "s5"); S5 = MODE == "s5"; SUF = "" if S5 else "_1s"
TAG = {"rarefold": "rarefold", "boltz": "boltz_s5", "chai": "chai_s5", "af3": "af3_s5"}
def tag(m): return TAG[m] if S5 else m
def results_rows(m):
    rows = list(csv.DictReader(open(f"{BM}/results_{tag(m)}.tsv"), delimiter="\t"))
    if tag(m) != m:   # canon-asosli ustunlar 1-namunali run dan
        one = {r["site"]: r for r in csv.DictReader(open(f"{BM}/results_{m}.tsv"), delimiter="\t")}
        for r in rows:
            o = one.get(r["site"], {})
            for k in ("rmsd_canon_parent", "mod_vs_canon_parent", "plddt_canon", "dplddt"):
                if r.get(k, "") in ("", "None") or o.get(k, "") not in ("", "None"): r[k] = o.get(k, r.get(k, ""))
    return rows
def main_ok(r): return r["status"] == "OK" and r["bb_gate"] == "1" and r.get("complete", "1") == "1" and bool(r["rmsd_added"])
def _boltz(run, s, kind):
    q = glob.glob(f"{BM}/{run}/{s}/{kind}/boltz_results_*/predictions/*/*_model_0.cif.p5.pdb"); return q[0] if q else None
def mod_pred(m, s):
    """(fayl, nishon zanjiri, kanonik qoldiqlar zanjiri) — asosiy rejimdagi `mod` bashorati"""
    t = tag(m)
    if m == "rarefold": return f"{BM}/run_rarefold/{s}/mod/{s}_pred.pdb", "B", "A"
    p = {"chai": f"{BM}/run_chai/{s}/mod/pred.model_idx_0.cif.p5.pdb", "af3": f"{BM}/run_af3/{s}/mod/model.cif.p5.pdb",
         "chai_s5": f"{BM}/run_chai_s5/{s}/mod/pred.top.cif.p5.pdb", "af3_s5": f"{BM}/run_af3_s5/{s}/mod/model.cif.p5.pdb"}.get(t)
    if p is None: p = _boltz(f"run_{t}", s, "mod")
    return p, "A", "A"
def canon_pred(m, s):
    if m == "rarefold": return f"{BM}/run_rarefold/{s}/canon/{s}_pred.pdb"
    if m == "chai": return f"{BM}/run_chai/{s}/canon/pred.model_idx_0.cif.p5.pdb"
    if m == "af3": return f"{BM}/run_af3/{s}/canon/model.cif.p5.pdb"
    return _boltz("run_boltz", s, "canon")
def neighbour_pred(m, s):
    """qo'shni-kanonik nazorat qaysi bashoratda: s5 — `mod` ning o'zi; 1s — `canon` (avvalgi ta'rif)"""
    if S5:
        p, _, ch = mod_pred(m, s); return p, ch
    return canon_pred(m, s), "A"
