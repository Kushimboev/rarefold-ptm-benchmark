#!/usr/bin/env python3
"""R22 — Chai-1 (chai-lab 0.6.1) armi. Boltz armi bilan bir xil dizayn:
  - ketma-ketlik: kanonik + modifikatsiyalar CCD kodi bilan qavsda; mod = hamma NCAA, canon = nishondan boshqasi;
  - MSA PARITETI: RareFold/Boltz ishlatgan AYNAN o'sha ColabFold a3m; query satri kanonik ketma-ketlikka almashtiriladi
    (ustunlar o'zgarmaydi), keyin Chai formatiga (aligned.pqt, nomi = sha256(kanonik ketma-ketlik)) o'tkaziladi.
    Chai MSA ni entity'ning KANONIK bir harfli ketma-ketligi bo'yicha qidiradi (CSO -> C; 2026-11-22 da tekshirildi);
  - 1 diffuziya namunasi, 200 qadam, 3 trunk recycle, seed 42, ESM embedding (Chai standarti), shablonsiz, monomer.
Chiqish: benchmark/run_chai/<site>/<kind>/pred.model_idx_0.cif (+ .p5.pdb: zanjir A, raqam = ketma-ketlik pozitsiyasi,
B = plDDT 0-100 — p5_analyse bir xil o'quvchi bilan o'qiydi).
Ishlatish: p9_chai.py prep|run [pilot N | oxidation]"""
import os, sys, json, glob, csv, hashlib
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
sys.path.insert(0, f"{BASE}/scripts")
import p4_boltz_pilot as P
NS = int(os.environ.get("CHAI_NS", "1"))   # R29: 5 namuna -> run_chai_s5, faqat mod, eng katta aggregate_score tanlanadi
SEED = int(os.environ.get("CHAI_SEED", "42"))   # R37: qo'shimcha seedlar -> run_chai_seeds/seed<n>
OUT = (f"{BASE}/benchmark/run_chai" + ("" if NS == 1 else f"_s{NS}")) if SEED == 42 else f"{BASE}/benchmark/run_chai_seeds/seed{SEED}"
MSAD = f"{BASE}/benchmark/run_chai/_msa_pqt"
KINDS = tuple(os.environ["CHAI_KINDS"].split(",")) if os.environ.get("CHAI_KINDS") else (("mod", "canon") if NS == 1 else ("mod",))
groups = json.load(open(f"{P.MSA}/groups2.json")); h_of = {s: h for h, ss in groups.items() for s in ss}
valid = {l.split("\t")[0] for l in open(f"{BASE}/benchmark/target_verify.tsv").read().splitlines()[1:] if l.split("\t")[1] == "1"}
ox = {r["site"] for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t") if r["chem_class"] == "oxidation"}
ALTB = {"CSO_9gx9_A_175", "CSO_9ygw_A_109"}  # CSO faqat altloc B da (tahlilda tashlanadi) -> yuritilmaydi
# R30: CHAI_SET=rest -> oksidlanishdan boshqa barcha R16-yaroqli saytlar (139)
SET = (valid - ox) if os.environ.get("CHAI_SET") == "rest" else (valid & ox)
SITES = sorted(SET - ALTB, key=lambda s: len(P.read_fasta(f"{P.SITES}/{s}/{s}_X.fasta")))
def chai_seq(site, kind):
    canon, mods = P.parse_ncaa(P.read_fasta(f"{P.SITES}/{site}/{site}.fasta"))
    code = site.split("_")[0]; tgt = int(site.rsplit("_", 1)[1])   # 2026-12-02 (C1): birinchi emas, aynan nishon
    assert (tgt, code) in mods, f"{site}: nishon {tgt} {code} modifikatsiyalar ro'yxatida yo'q"
    use = dict(mods if kind == "mod" else [(p, c) for p, c in mods if p != tgt])
    return canon, "".join(f"({use[i+1]})" if (i + 1) in use else a for i, a in enumerate(canon))
def pick(argv):
    if argv and argv[0] == "sites": return argv[1:]          # aniq saytlar (masalan 9qxq qayta urinishi)
    if len(argv) > 1 and argv[0] == "pilot":
        # 5 saytlik pilot: har kodni qamrab olish uchun (CSO, CSD, OCS, MHO), qisqasidan
        out, seen = [], set()
        for s in SITES:
            c = s.split("_")[0]
            if c not in seen: out.append(s); seen.add(c)
        for s in SITES:
            if len(out) >= int(argv[1]): break
            if s not in out: out.append(s)
        return out[:int(argv[1])]
    return SITES
def done(s, k): return os.path.exists(f"{OUT}/{s}/{k}/" + ("pred.model_idx_0.cif" if NS == 1 else "pred.top.cif.p5.pdb"))
cmd, sel = sys.argv[1], pick(sys.argv[2:])
if cmd == "prep":
    from chai_lab.data.parsing.msas.aligned_pqt import a3m_to_aligned_dataframe, expected_basename
    from chai_lab.data.parsing.msas.data_source import MSADataSource
    os.makedirs(MSAD, exist_ok=True)
    for s in sel:
        canon, _ = chai_seq(s, "mod")
        dst = f"{MSAD}/{expected_basename(canon)}"
        if os.path.exists(dst): continue
        tmp = f"{MSAD}/{s}.a3m"; P.write_a3m(f"{P.MSA}/{h_of[s]}.a3m", tmp, canon)
        df = a3m_to_aligned_dataframe(tmp, MSADataSource.UNIREF90, insert_pairing_key=True)
        df.to_parquet(dst); os.remove(tmp)
    print(f"prep: {len(sel)} sayt, MSA pqt: {len(glob.glob(MSAD + '/*.pqt'))}")
elif cmd == "run":
    import time, torch, gemmi
    from pathlib import Path
    from chai_lab.chai1 import run_inference
    for s in sel:
        for k in KINDS:
            if done(s, k): print(f"  {s} {k} bor", flush=True); continue
            wd = f"{OUT}/{s}/{k}"; os.makedirs(wd, exist_ok=True)
            canon, seq = chai_seq(s, k)
            fa = f"{wd}/{s}_{k}.fasta"; open(fa, "w").write(f">protein|name=A\n{seq}\n")
            t0 = time.time()
            try:
                run_inference(fasta_file=Path(fa), output_dir=Path(wd + "/out"), msa_directory=Path(MSAD),
                              use_esm_embeddings=True, num_trunk_recycles=3, num_diffn_timesteps=200,
                              num_diffn_samples=NS, seed=SEED, device="cuda:0", low_memory=True)
                for f in glob.glob(f"{wd}/out/*"): os.replace(f, f"{wd}/{os.path.basename(f)}")
                src, dst = f"{wd}/pred.model_idx_0.cif", f"{wd}/pred.model_idx_0.cif.p5.pdb"
                if NS > 1:   # R29: Chai o'z ranjiri — eng katta aggregate_score (oracle-tanlash taqiqlangan)
                    import numpy as np
                    sc = {i: float(np.load(f"{wd}/scores.model_idx_{i}.npz")["aggregate_score"].ravel()[0]) for i in range(NS)}
                    best = max(sc, key=sc.get); json.dump({"selected_idx": best, "aggregate_score": sc}, open(f"{wd}/selected.json", "w"))
                    src, dst = f"{wd}/pred.model_idx_{best}.cif", f"{wd}/pred.top.cif.p5.pdb"
                st = gemmi.read_structure(src); st.setup_entities()
                with open(dst, "w") as o:
                    n = 0
                    for ch in st[0]:
                        for i, r in enumerate(ch):
                            for a in r:
                                n += 1; b = a.b_iso * (100 if a.b_iso <= 1.0 else 1)
                                nm = a.name if len(a.name) == 4 else " " + a.name
                                o.write(f"ATOM  {n%100000:5d} {nm:<4} {r.name:>3} A{r.label_seq or (i+1):4d}    "
                                        f"{a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}{1.0:6.2f}{b:6.2f}\n")
                print(f"  OK {s} {k} L={len(canon)} {time.time()-t0:.0f}s", flush=True)
            except Exception as e:
                import traceback
                print(f"  XATO {s} {k}: {type(e).__name__}: {str(e)[:200]}", flush=True)
                tb = traceback.format_exc().strip().splitlines()
                print("  XATO_TAIL: " + " | ".join(tb[-6:])[-1500:], flush=True)   # to'liq sabab (OOM yoki boshqa) — oxirgi qatorlar
                if torch.cuda.is_available():
                    print(f"  GPU peak {torch.cuda.max_memory_allocated()/2**30:.1f} GiB / {torch.cuda.get_device_properties(0).total_memory/2**30:.1f} GiB", flush=True)
            torch.cuda.empty_cache()
    print("CHAI_RUN_DONE", flush=True)
