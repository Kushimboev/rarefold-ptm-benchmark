#!/usr/bin/env python3
"""R20 va R21 nazoratlari (tashqi taqriz #5; qoidalar REJA §5 da o'lchovdan OLDIN qotirilgan). Faqat Boltz-2, faqat `mod`.
  r21 : tier-3-SEEN oksidlanish saytlari (dataset/seen_reps.json), clean arm bilan AYNAN bir xil bayroqlar (1 namuna)
        -> benchmark/run_boltz_seen/<site>/mod/
  r20 : clean oksidlanish saytlari (R16 dan o'tgan), --diffusion_samples 5, qolgani o'sha
        -> benchmark/run_boltz_s5/<site>/mod/      (model_0 = Boltz'ning o'z tartibida eng yuqori confidence)
Ishlatish: p8_controls.py prep|run|collect r20|r21     (batch: model bir marta yuklanadi)"""
import os, sys, glob, json, shutil, subprocess, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p4_boltz_pilot as P
BASE = P.BASE
BASEFLAGS = "--model boltz2 --use_potentials --no_kernels --sampling_steps 200 --recycling_steps 3 --output_format mmcif --seed 42 --override"
cmd, exp = sys.argv[1], sys.argv[2]
if exp == "r21":
    OUT, SITES, NS = f"{BASE}/benchmark/run_boltz_seen", f"{BASE}/benchmark/sites_seen", 1
    groups = json.load(open(f"{P.MSA}/groups_seen.json"))
    sites = [r["site"] for r in json.load(open(f"{BASE}/dataset/seen_reps.json"))]
else:
    OUT, SITES, NS = f"{BASE}/benchmark/run_boltz_s5", P.SITES, 5
    groups = json.load(open(f"{P.MSA}/groups2.json"))
    valid = {l.split("\t")[0] for l in open(f"{BASE}/benchmark/target_verify.tsv").read().splitlines()[1:] if l.split("\t")[1] == "1"}
    ox = {r["site"] for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t") if r["chem_class"] == "oxidation"}
    sites = sorted((valid - ox) if os.environ.get("R20_SET") == "rest" else (valid & ox))   # R30: rest = qolgan 139 sayt
h_of = {s: h for h, ss in groups.items() for s in ss}
BIN, BOUT = f"{OUT}/_batch_in", f"{OUT}/_batch_out"
def done(s): return bool(glob.glob(f"{OUT}/{s}/mod/boltz_results_*/predictions/*/*_model_0.cif"))
if cmd == "prep":
    P.SITES = SITES; os.makedirs(BIN, exist_ok=True)
    for f in glob.glob(f"{BIN}/*.yaml"): os.remove(f)
    n = miss = 0
    for s in sites:
        if done(s): continue
        h = h_of.get(s)
        if not h or not os.path.exists(f"{P.MSA}/{h}.a3m"): miss += 1; continue
        y = P.build(s, h, "mod", f"{OUT}/{s}/mod"); shutil.copy(y, f"{BIN}/{s}_mod.yaml"); n += 1
    print(f"{exp}: {len(sites)} sayt · yaml {n} · MSA yo'q {miss}")
elif cmd == "run":
    flags = BASEFLAGS.split() + ["--diffusion_samples", str(NS)]
    r = subprocess.run(["conda", "run", "--no-capture-output", "-n", P.ENV, "boltz", "predict", BIN, "--out_dir", BOUT] + flags)
    print(f"CONTROL_{exp.upper()}_RC", r.returncode, flush=True)
elif cmd == "collect":
    n = 0
    for d in glob.glob(f"{BOUT}/boltz_results__batch_in/predictions/*/"):
        name = os.path.basename(d.rstrip("/")); s = name.rsplit("_", 1)[0]
        if not glob.glob(f"{d}*_model_0.cif") or done(s): continue
        dst = f"{OUT}/{s}/mod/boltz_results_{name}/predictions/{name}"
        os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.move(d, dst); n += 1
    print(f"{exp} collect: {n}; tayyor {sum(done(s) for s in sites)}/{len(sites)}")
