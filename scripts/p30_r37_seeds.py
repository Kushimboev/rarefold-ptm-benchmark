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
