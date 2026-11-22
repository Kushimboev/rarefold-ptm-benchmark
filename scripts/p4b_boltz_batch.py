#!/usr/bin/env python3
"""Boltz-2 — BATCH rejimi (2026-11-22). p4_boltz_pilot.py bilan AYNAN bir xil kirish (build()) va bayroqlar,
lekin model bir marta yuklanadi: hamma yetishmagan YAML bitta papkada, bitta `boltz predict` chaqiruvi.
Sabab: har chaqiruvda ~50-60 s model yuklash (13 qoldiqli peptid ham ~95 s). Natija p4 bilan bir xil joyga ko'chiriladi:
  benchmark/run_boltz/<site>/<kind>/boltz_results_<site>_<kind>/predictions/<site>_<kind>/...
Ishlatish:  p4b_boltz_batch.py prep   -> yaml'lar yasaydi, sonini aytadi
            p4b_boltz_batch.py run    -> boltz predict (bitta chaqiruv)
            p4b_boltz_batch.py collect-> tayyorlarini joyiga ko'chiradi (xavfsiz, qayta-qayta)"""
import os, sys, glob, json, shutil, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p4_boltz_pilot as P
BIN, BOUT = f"{P.OUT}/_batch_in", f"{P.OUT}/_batch_out"
FLAGS = P_FLAGS = ("--model boltz2 --use_potentials --no_kernels --diffusion_samples 1 "
                   "--sampling_steps 200 --recycling_steps 3 --output_format mmcif --seed 42 --override")
def done(s, k): return bool(glob.glob(f"{P.OUT}/{s}/{k}/boltz_results_*/predictions/*/*_model_0.cif"))
def todo():
    groups = json.load(open(f"{P.MSA}/groups2.json")); h_of = {s: h for h, ss in groups.items() for s in ss}
    valid = {l.split("\t")[0] for l in open(f"{P.BASE}/benchmark/target_verify.tsv").read().splitlines()[1:] if l.split("\t")[1] == "1"}
    out = [(s, k, h_of[s]) for s in sorted(valid) if h_of.get(s) and os.path.exists(f"{P.MSA}/{h_of[s]}.a3m")
           for k in ("mod", "canon") if not done(s, k)]
    return out
cmd = sys.argv[1]
if cmd == "prep":
    os.makedirs(BIN, exist_ok=True)
    for f in glob.glob(f"{BIN}/*.yaml"): os.remove(f)
    T = todo()
    for s, k, h in T:
        wd = f"{P.OUT}/{s}/{k}"
        for d in glob.glob(f"{wd}/boltz_results_*"): shutil.rmtree(d)   # yarim qolgan (predictions'siz) natijalar
        y = P.build(s, h, k, wd)
        shutil.copy(y, f"{BIN}/{s}_{k}.yaml")
    print(f"prep: {len(T)} yaml -> {BIN}")
elif cmd == "run":
    r = subprocess.run(["conda", "run", "--no-capture-output", "-n", P.ENV, "boltz", "predict", BIN, "--out_dir", BOUT] + FLAGS.split())
    print("BOLTZ_BATCH_RC", r.returncode, flush=True)
elif cmd == "collect":
    n = 0
    for d in glob.glob(f"{BOUT}/boltz_results__batch_in/predictions/*/"):
        name = os.path.basename(d.rstrip("/")); s, k = name.rsplit("_", 1)
        import time
        fs = glob.glob(f"{d}*")
        if not (glob.glob(f"{d}*_model_0.cif") and glob.glob(f"{d}plddt_*") and glob.glob(f"{d}confidence_*")) or done(s, k): continue
        if time.time() - max(os.path.getmtime(x) for x in fs) < 60: continue   # hali yozilayotgan bo'lishi mumkin
        dst = f"{P.OUT}/{s}/{k}/boltz_results_{name}/predictions/{name}"
        os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.move(d, dst); n += 1
    print(f"collect: {n} ko'chirildi; hammasi bo'lib tayyor: "
          f"{sum(done(s,k) for s in os.listdir(P.OUT) if not s.startswith('_') for k in ('mod','canon'))}")
