#!/usr/bin/env python3
"""R27 — AlphaFold 3 (v3.0.5) armi. Chai-1 (R22) bilan AYNAN bir xil paritet:
  35 clean oksidlanish sayti (p9_chai.SITES), mod + canon; ketma-ketlik kanonik, modifikatsiyalar `ptmType` (CCD) bilan;
  MSA: RareFold/Boltz/Chai ishlatgan o'sha ColabFold a3m (`unpairedMsa`, query kanonik), `pairedMsa` bo'sh, `templates` bo'sh;
  seed 42, 1 diffuziya namunasi; `--norun_data_pipeline` (MSA qidiruvi yo'q). Monomer.
Vaznlar: /home/md/rarefold_db/af3_params (LOYIHADAN TASHQARIDA; tarqatilmaydi). Natijalar: AF3 Output Terms of Use.
Ishlatish:  python p13_af3.py prep [pilot N]   -> benchmark/run_af3/_in/*.json
            (AF3 venv) run_alphafold.py --input_dir ... (chain skriptida)
            chai1-env python p13_af3.py collect  -> <site>/<kind>/model.cif + .p5.pdb (B = qoldiq o'rtacha pLDDT)"""
import os, sys, json, glob, shutil
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
sys.path.insert(0, f"{BASE}/scripts")
import p4_boltz_pilot as P
NS = int(os.environ.get("AF3_NS", "1"))   # R29: 5 namuna -> run_af3_s5, faqat mod; yuqori <name>_model.cif = eng katta ranking_score
SEEDS = [int(x) for x in os.environ["AF3_SEEDS"].split(",")] if os.environ.get("AF3_SEEDS") else [42]   # R37: qo'shimcha seedlar
OUT = f"{BASE}/benchmark/run_af3" + ("" if NS == 1 else f"_s{NS}") + ("" if SEEDS == [42] else "_seeds"); IN = f"{OUT}/_in"; RAW = f"{OUT}/_out"
KINDS = tuple(os.environ["AF3_KINDS"].split(",")) if os.environ.get("AF3_KINDS") else (("mod", "canon") if NS == 1 else ("mod",))
def sites_and_seq():
    src = open(f"{BASE}/scripts/p9_chai.py").read().split("def done(")[0].split("cmd, sel")[0]
    g = {}; exec(src, g); return g
G = sites_and_seq(); SITES, h_of, pick = G["SITES"], G["h_of"], G["pick"]
def build(site, kind):
    canon, mods = P.parse_ncaa(P.read_fasta(f"{P.SITES}/{site}/{site}.fasta"))
    code = site.split("_")[0]; tgt = int(site.rsplit("_", 1)[1])   # 2026-12-02 (C1): birinchi emas, aynan nishon
    assert (tgt, code) in mods, f"{site}: nishon {tgt} {code} modifikatsiyalar ro'yxatida yo'q"
    use = mods if kind == "mod" else [(p, c) for p, c in mods if p != tgt]
    tmp = f"{IN}/{site}_{kind}.a3m"; P.write_a3m(f"{P.MSA}/{h_of[site]}.a3m", tmp, canon)
    a3m = open(tmp).read(); os.remove(tmp)
    if not a3m.startswith(">"): a3m = ">query\n" + a3m
    # AF3 kirish tekshiruvi: MSA ning 1-qatori AF3 o'zi hosil qiladigan ketma-ketlikka teng bo'lishi shart. AF3 modifikatsiyani CCD
    # ota-qoldig'i bilan almashtiradi; PCA (piroglutamat) uchun CCD ota-qoldig'i GLU (E), PDB/UniProt da esa GLN (Q).
    # Faqat shu pozitsiyadagi harf, faqat 1-qatorda (query) almashtiriladi; qolgan qatorlar o'zgarmaydi. (2026-11-23, R30 run)
    AF3_PARENT = {"PCA": "E"}
    fix = {p: AF3_PARENT[c] for p, c in use if c in AF3_PARENT}
    if fix:
        L = a3m.split("\n"); i = next(k for k, l in enumerate(L) if l and not l.startswith(">"))
        q = list(L[i]); assert len(q) == len(canon), (site, len(q), len(canon))
        for p, ch in fix.items(): q[p - 1] = ch
        L[i] = "".join(q); a3m = "\n".join(L)
    return {"name": f"{site}_{kind}", "modelSeeds": SEEDS, "dialect": "alphafold3", "version": 2,
            "sequences": [{"protein": {"id": "A", "sequence": canon,
                                       "modifications": [{"ptmType": c, "ptmPosition": p} for p, c in use],
                                       "unpairedMsa": a3m, "pairedMsa": "", "templates": []}}]}
def done(s, k):
    if SEEDS != [42]: return bool(glob.glob(f"{RAW}/{s.lower()}_{k}/*ranking_scores.csv"))   # R37: xom chiqish yetarli
    return os.path.exists(f"{OUT}/{s}/{k}/model.cif.p5.pdb")
cmd = sys.argv[1]; sel = pick(sys.argv[2:]) if len(sys.argv) > 2 else SITES
if cmd == "prep":
    os.makedirs(IN, exist_ok=True)
    for f in glob.glob(f"{IN}/*.json"): os.remove(f)
    n = 0
    for s in sel:
        for k in KINDS:
            if done(s, k): continue
            json.dump(build(s, k), open(f"{IN}/{s}_{k}.json", "w")); n += 1
    print(f"prep: {n} json -> {IN}")
elif cmd == "collect":
    import gemmi, numpy as np
    n = 0
    for d in glob.glob(f"{RAW}/*/"):
        name = os.path.basename(d.rstrip("/")); cif = glob.glob(f"{d}{name}_model.cif")
        if not cif: continue
        s, k = name.rsplit("_", 1); s = {x.lower(): x for x in SITES}.get(s, s); wd = f"{OUT}/{s}/{k}"   # AF3 nomni kichik harfga o'tkazishi mumkin
        if done(s, k): continue
        os.makedirs(wd, exist_ok=True)
        for f in glob.glob(f"{d}{name}_*"):
            if os.path.isfile(f): shutil.copy(f, wd)
        shutil.copy(cif[0], f"{wd}/model.cif")
        st = gemmi.read_structure(f"{wd}/model.cif"); st.setup_entities()
        with open(f"{wd}/model.cif.p5.pdb", "w") as o:
            i = 0
            for ch in st[0]:
                for r in ch:
                    b = float(np.mean([a.b_iso for a in r]))     # AF3: B = atom pLDDT (0-100) -> qoldiq o'rtachasi
                    for a in r:
                        if a.element.name in ("H", "D"): continue
                        i += 1; nm = a.name if len(a.name) == 4 else " " + a.name
                        o.write(f"ATOM  {i%100000:5d} {nm:<4} {r.name:>3} A{r.label_seq:4d}    "
                                f"{a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}{1.0:6.2f}{b:6.2f}\n")
        n += 1
    print(f"collect: {n}; tayyor {sum(done(s,k) for s in SITES for k in KINDS)}/{len(KINDS)*len(SITES)}")
