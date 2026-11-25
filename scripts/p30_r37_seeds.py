#!/usr/bin/env python3
"""R37 (REJA §5, o'lchovdan OLDIN, 2026-11-25): ko'p seed. 35 toza oksidlanish sayti (p9_chai.SITES), faqat `mod`, 5 diffuziya namunasi,
qo'shimcha seed 1-4 (seed 42 = R29 asosiy run). Boshqa hamma narsa R29 bilan bir xil.
  Boltz-2 : p30_r37_seeds.py boltz prep|run|collect SEED  -> benchmark/run_boltz_seeds/seed<SEED>/<site>/mod/
  Chai-1  : CHAI_NS=5 CHAI_SEED=<n> p9_chai.py run oxidation -> benchmark/run_chai_seeds/seed<n>/<site>/mod/
  AF3     : AF3_NS=5 AF3_SEEDS=1,2,3,4 p13_af3.py prep; run_alphafold.py -> benchmark/run_af3_s5_seeds/_out/
  Tahlil  : p30_r37_seeds.py analyse  (alohida, hamma run tugagach)"""
import os, sys, glob, json, shutil, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p4_boltz_pilot as P
BASE = P.BASE
def sites():
    src = open(f"{BASE}/scripts/p9_chai.py").read().split("def done(")[0].split("cmd, sel")[0]
    g = {}; exec(src, g); return g["SITES"], g["h_of"]
if sys.argv[1] == "boltz":
    cmd, seed = sys.argv[2], int(sys.argv[3]); assert seed != 42
    SITES, h_of = sites()
    OUT = f"{BASE}/benchmark/run_boltz_seeds/seed{seed}"; BIN, BOUT = f"{OUT}/_batch_in", f"{OUT}/_batch_out"
    FLAGS = (f"--model boltz2 --use_potentials --no_kernels --sampling_steps 200 --recycling_steps 3 --output_format mmcif "
             f"--seed {seed} --override --diffusion_samples 5").split()          # R29 bayroqlari, faqat seed boshqa
    def done(s): return bool(glob.glob(f"{OUT}/{s}/mod/boltz_results_*/predictions/*/*_model_0.cif"))
    if cmd == "prep":
        os.makedirs(BIN, exist_ok=True)
        for f in glob.glob(f"{BIN}/*.yaml"): os.remove(f)
        n = 0
        for s in SITES:
            if done(s): continue
            y = P.build(s, h_of[s], "mod", f"{OUT}/{s}/mod"); shutil.copy(y, f"{BIN}/{s}_mod.yaml"); n += 1
        print(f"boltz seed {seed}: {len(SITES)} sayt · yaml {n}")
    elif cmd == "run":
        r = subprocess.run(["conda", "run", "--no-capture-output", "-n", P.ENV, "boltz", "predict", BIN, "--out_dir", BOUT] + FLAGS)
        print(f"R37_BOLTZ_SEED{seed}_RC", r.returncode, flush=True)
    elif cmd == "collect":
        n = 0
        for d in glob.glob(f"{BOUT}/boltz_results__batch_in/predictions/*/"):
            name = os.path.basename(d.rstrip("/")); s = name.rsplit("_", 1)[0]
            if not glob.glob(f"{d}*_model_0.cif") or done(s): continue
            dst = f"{OUT}/{s}/mod/boltz_results_{name}/predictions/{name}"
            os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.move(d, dst); n += 1
        print(f"boltz seed {seed} collect: {n}; tayyor {sum(done(s) for s in SITES)}/{len(SITES)}", flush=True)
elif sys.argv[1] == "analyse":
    # R37 tahlili (chai1 env, gemmi). Seed 42 = R29 asosiy run (p23 bilan aynan bir xil o'lchov); seed 1-4 = qo'shimcha.
    import csv, numpy as np
    src = open(f"{BASE}/scripts/p23_sampling_ranking.py").read().split("rows = []")[0]
    g = {"__name__": "p23lib", "__file__": f"{BASE}/scripts/p23_sampling_ranking.py"}; exec(src, g)
    MS, G, read_pdb_res, exp_lookup, meta, cif_to_p5, boltz_cif_as_pdb = g["MS"], g["G"], g["read_pdb_res"], g["exp_lookup"], g["meta"], g["cif_to_p5"], g["boltz_cif_as_pdb"]
    BM = f"{BASE}/benchmark"
    def samples(m, s, seed):
        """[(p5 fayl, modelning o'z bahosi, seed ichida top?)]"""
        if m == "boltz":
            if seed == 42: fs = sorted(glob.glob(f"{BM}/run_boltz_s5/{s}/mod/boltz_results_*/predictions/*/*_model_[0-4].cif"))
            else: fs = sorted(glob.glob(f"{BM}/run_boltz_seeds/seed{seed}/{s}/mod/boltz_results_*/predictions/*/*_model_[0-4].cif"))
            out = []
            for f in fs:
                i = f.rsplit("_model_", 1)[1].split(".")[0]; cj = os.path.join(os.path.dirname(f), os.path.basename(f).replace(f"_model_{i}.cif", "").join(["confidence_", f"_model_{i}.json"]))
                out.append((boltz_cif_as_pdb(f), json.load(open(cj))["confidence_score"], i == "0"))
            return out
        if m == "chai":
            d = f"{BM}/run_chai_s5/{s}/mod" if seed == 42 else f"{BM}/run_chai_seeds/seed{seed}/{s}/mod"
            if not os.path.exists(f"{d}/selected.json"): return []
            sel = json.load(open(f"{d}/selected.json"))
            return [(cif_to_p5(f"{d}/pred.model_idx_{i}.cif", False), float(sel["aggregate_score"][str(i)]), i == sel["selected_idx"]) for i in range(5)]
        d = f"{BM}/run_af3_s5/_samples/{s}_mod" if seed == 42 else f"{BM}/run_af3_s5_seeds/_out/{s}_mod"
        cs = glob.glob(f"{d}/*ranking_scores.csv")
        if not cs: return []
        rs = list(csv.DictReader(open(cs[0])))
        rs = [r for r in rs if int(r["seed"]) == seed]; top = max(rs, key=lambda r: float(r["ranking_score"]))["sample"]
        return [(cif_to_p5(glob.glob(f"{d}/seed-{seed}_sample-{r['sample']}/*_model.cif")[0], True), float(r["ranking_score"]), r["sample"] == top) for r in rs]
    rows, L, SUM = [], [], []
    for m in ("boltz", "chai", "af3"):
        for r in MS.results_rows(m):
            if not (MS.main_ok(r) and r["chem"] == "oxidation"): continue
            s, code = r["site"], r["code"]; mt = meta[s]
            exp = exp_lookup(mt["pdb"], mt["chain"], int(mt["res_num"]), code, mt.get("auth_chain")); L_exp = G.local_sc(exp)
            X = "".join(l.strip() for l in open(f"{BM}/sites2/{s}/{s}_X.fasta") if l[0] != ">"); CX = "".join(l.strip() for l in open(f"{BM}/sites2/{s}/{s}_canonX.fasta") if l[0] != ">")
            tp = next(i for i, (a, b) in enumerate(zip(X, CX)) if a != b) + 1
            _, add_e = G.split_atoms(code, set(L_exp))
            for seed in (42, 1, 2, 3, 4):
                for k, (pf, sc, top) in enumerate(samples(m, s, seed)):
                    pred, pl = read_pdb_res(pf, code, tp, "A")
                    v = G.sym_rmsd(G.local_sc(pred), L_exp, code, add_e)[0] if pred else None
                    rows.append(dict(model=m, site=s, seed=seed, sample=k, score=sc, top=int(top), rmsd=v, main=float(r["rmsd_added"])))
    with open(f"{BM}/r37_samples.tsv", "w") as o:
        o.write("model\tsite\tseed\tsample\town_score\ttop_within_seed\trmsd_added\tmain_rmsd\n")
        for x in rows: o.write(f"{x['model']}\t{x['site']}\t{x['seed']}\t{x['sample']}\t{x['score']:.4f}\t{x['top']}\t{x['rmsd']}\t{x['main']}\n")
    for m in ("boltz", "chai", "af3"):
        by = {}
        for x in rows:
            if x["model"] == m and x["rmsd"] is not None: by.setdefault(x["site"], []).append(x)
        nseeds = {s: len({x["seed"] for x in v}) for s, v in by.items()}; full = [s for s in by if nseeds[s] == 5]
        top42 = {s: next(x["rmsd"] for x in by[s] if x["seed"] == 42 and x["top"]) for s in by}
        chk = sum(abs(top42[s] - by[s][0]["main"]) > 0.02 for s in by)
        cat = [s for s in by if top42[s] > 2]
        r5 = [s for s in cat if min(x["rmsd"] for x in by[s] if x["seed"] == 42) <= 1.0]
        r25 = [s for s in cat if min(x["rmsd"] for x in by[s]) <= 1.0]
        best25 = [min(x["rmsd"] for x in by[s]) for s in by]
        top25 = [max(by[s], key=lambda x: x["score"])["rmsd"] for s in by]
        f = 100 * len(r25) / len(cat) if cat else float("nan")
        v = "hukm yo'q (halokatli < 5)" if len(cat) < 5 else ("ranking problem" if f >= 50 else "sampling problem across seeds" if f <= 20 else "within the samples of one seed (oraliq)")
        SUM.append(dict(model=m, sites=len(by), sites_all_5_seeds=len(full), catastrophic_seed42=len(cat), rescued_5=len(r5), rescued_25=len(r25), rescued_25_pct=round(f, 1),
                        best25_median=round(float(np.median(best25)), 2), best25_catastrophic_pct=round(100 * float(np.mean(np.array(best25) > 2)), 1),
                        top25_median=round(float(np.median(top25)), 2), top25_catastrophic_pct=round(100 * float(np.mean(np.array(top25) > 2)), 1), verdict=v))
        L.append(f"[R37 {m}] sayt {len(by)} (5 seed to'liq: {len(full)}) | seed-42 top halokatli {len(cat)} | ≤1 Å namuna: 5 ta ichida {len(r5)}, 25 ta ichida {len(r25)} ({f:.0f} %) ⇒ {v} | "
                 f"best-of-25 median {np.median(best25):.2f} Å, halokatli {100*np.mean(np.array(best25) > 2):.0f} % | 25 ichida o'z bahosi bo'yicha top: median {np.median(top25):.2f} Å, "
                 f"halokatli {100*np.mean(np.array(top25) > 2):.0f} % | seed-42 top ≠ asosiy: {chk}")
    K = list(SUM[0])
    with open(f"{BM}/r37_summary.tsv", "w") as o:
        o.write("\t".join(K) + "\n")
        for x in SUM: o.write("\t".join(str(x[k]) for k in K) + "\n")
    open(f"{BM}/r37_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
