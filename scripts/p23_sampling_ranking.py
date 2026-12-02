#!/usr/bin/env python3
"""R31 (REJA §5, o'lchovdan OLDIN): sampling vs ranking. Uch all-atom model, R29 ning 5 namunasi, asosiy rejim saytlari (R17(c)/R18 top-ranked bo'yicha).
Har namuna uchun qo'shilgan atomlar RMSD (p5_analyse bilan aynan bir xil: lokal ramka, simmetriya). best-of-5 — faqat diagnostika.
Ishlatish (gemmi kerak): envs/chai1/bin/python scripts/p23_sampling_ranking.py  -> benchmark/r31_samples.tsv + hukm"""
import os, sys, glob, csv, json, tempfile, numpy as np
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"
sys.path.insert(0, f"{BASE}/scripts")
sys.argv = [sys.argv[0], "af3_s5"]
src = open(f"{BASE}/scripts/p5_analyse.py").read().split('for d in sorted(glob.glob(f"{BASE}/benchmark/{RUN}/*/")):')[0]
g = {"__name__": "p5lib", "__file__": f"{BASE}/scripts/p5_analyse.py"}; exec(src, g)
G, read_pdb_res, exp_lookup, boltz_cif_as_pdb, meta = g["G"], g["read_pdb_res"], g["exp_lookup"], g["boltz_cif_as_pdb"], g["meta"]
os.environ["RFPTM_MAIN"] = "s5"; import main_sel as MS, gemmi
TMP = tempfile.mkdtemp()
def cif_to_p5(cif, mean_b):
    st = gemmi.read_structure(cif); st.setup_entities(); out = f"{TMP}/{abs(hash(cif))}.pdb"
    with open(out, "w") as o:
        i = 0
        for ch in st[0]:
            for k, r in enumerate(ch):
                bm = float(np.mean([a.b_iso for a in r]))
                for a in r:
                    if a.element.name in ("H", "D"): continue
                    i += 1; b = bm if mean_b else a.b_iso * (100 if a.b_iso <= 1.0 else 1)
                    nm = a.name if len(a.name) == 4 else " " + a.name
                    o.write(f"ATOM  {i%100000:5d} {nm:<4} {r.name:>3} A{(r.label_seq or k + 1):4d}    {a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}{1.0:6.2f}{b:6.2f}\n")
    return out
def samples(m, s):
    """[(fayl_p5, is_top)]"""
    if m == "chai":
        d = f"{BM}/run_chai_s5/{s}/mod"; sel = json.load(open(f"{d}/selected.json"))["selected_idx"]
        return [(cif_to_p5(f"{d}/pred.model_idx_{i}.cif", False), i == sel) for i in range(5) if os.path.exists(f"{d}/pred.model_idx_{i}.cif")]
    if m == "af3":
        d = f"{BM}/run_af3_s5/_samples/{s}_mod"; rs = list(csv.DictReader(open(f"{d}/{s}_mod_ranking_scores.csv")))
        top = max(rs, key=lambda r: float(r["ranking_score"]))["sample"]
        return [(cif_to_p5(f, True), f.split("sample-")[1].split("/")[0] == top) for f in sorted(glob.glob(f"{d}/seed-42_sample-*/{s}_mod_seed-42_sample-*_model.cif"))]
    fs = sorted(glob.glob(f"{BM}/run_boltz_s5/{s}/mod/boltz_results_*/predictions/*/*_model_[0-4].cif"))
    return [(boltz_cif_as_pdb(f), f.endswith("_model_0.cif")) for f in fs]
rows = []
for m in ("boltz", "chai", "af3"):
    for r in MS.results_rows(m):
        if not MS.main_ok(r): continue
        s, code = r["site"], r["code"]; mt = meta[s]
        exp = exp_lookup(mt["pdb"], mt["chain"], int(mt["res_num"]), code, mt.get("auth_chain")); L_exp = G.local_sc(exp)
        X = "".join(l.strip() for l in open(f"{BM}/sites2/{s}/{s}_X.fasta") if l[0] != ">"); CX = "".join(l.strip() for l in open(f"{BM}/sites2/{s}/{s}_canonX.fasta") if l[0] != ">")
        tp = next(i for i, (a, b) in enumerate(zip(X, CX)) if a != b) + 1
        _, add_e = G.split_atoms(code, set(L_exp))
        try: ss = samples(m, s)
        except Exception as e: print("namuna yo'q", m, s, e); continue
        for k, (pf, top) in enumerate(ss):
            pred, pl = read_pdb_res(pf, code, tp, "A")
            v = G.sym_rmsd(G.local_sc(pred), L_exp, code, add_e)[0] if pred else None
            rows.append(dict(model=m, site=s, chem=r["chem"], sample=k, top=int(top), rmsd=v, plddt=pl, main=float(r["rmsd_added"])))
with open(f"{BM}/r31_samples.tsv", "w") as o:
    o.write("model\tsite\tchem\tsample\ttop\trmsd_added\tplddt\tmain_rmsd\n")
    for x in rows: o.write(f"{x['model']}\t{x['site']}\t{x['chem']}\t{x['sample']}\t{x['top']}\t{x['rmsd']}\t{x['plddt']}\t{x['main']}\n")
import collections
for cls in ["oxidation", "ALL"]:
    print(f"\n=== R31 — {cls}")
    for m in ("boltz", "chai", "af3"):
        by = collections.defaultdict(list)
        for x in rows:
            if x["model"] == m and x["rmsd"] is not None and (cls == "ALL" or x["chem"] == cls): by[x["site"]].append(x)
        if not by: continue
        top = {s: next((x["rmsd"] for x in v if x["top"]), None) for s, v in by.items()}
        chk = sum(abs(top[s] - v[0]["main"]) > 0.02 for s, v in by.items() if top[s] is not None)
        best = {s: min(x["rmsd"] for x in v) for s, v in by.items()}; spread = [max(x["rmsd"] for x in v) - min(x["rmsd"] for x in v) for v in by.values()]
        cat = [s for s in by if top[s] is not None and top[s] > 2]; resc = [s for s in cat if best[s] <= 1.0]
        tv = [t for t in top.values() if t is not None]
        f = 100 * len(resc) / len(cat) if cat else float("nan")
        v = ("hukm yo'q (halokatli < 5)" if len(cat) < 5 else "asosan RANKING" if f >= 50 else "asosan SAMPLING" if f <= 20 else "aralash") if cls == "oxidation" else "tavsifiy"
        print(f"  {m:6} sayt {len(by):3} | top median {np.median(tv):.2f} halokatli {100*np.mean(np.array(tv)>2):.0f}% | best-of-5 median {np.median(list(best.values())):.2f} halokatli {100*np.mean(np.array(list(best.values()))>2):.0f}% | "
              f"halokatli top {len(cat)} → ≤1 Å namunasi bor {len(resc)} ({f:.0f} %) ⇒ {v} | namunalar tarqoqligi median {np.median(spread):.2f} Å | top≠asosiy {chk}")
