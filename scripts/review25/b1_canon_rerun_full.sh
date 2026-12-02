#!/bin/bash
set -u
export PATH=/home/md/miniconda3/condabin:/home/md/miniconda3/bin:$PATH
B=/home/md/Desktop/Shavkat_PhD/RareFold_PTM; S=${WORK:-/tmp/rfptm_review25}
PY=/home/md/miniconda3/bin/python3; CPY=/home/md/miniconda3/envs/chai1/bin/python
cd $B
OX=$(grep -E '^(CSO|CSD|OCS|MHO)_' $S/affected.txt | grep -v '^CSO_28ub_A_84$' | tr '\n' ' ')
for s in $(cat $S/affected.txt); do d=benchmark/run_boltz/$s/canon; [ -d $d ] && [ ! -d ${d}_bug_20261202 ] && mv $d ${d}_bug_20261202; done
for m in chai af3; do for s in $OX; do d=benchmark/run_$m/$s/canon; [ -d $d ] && [ ! -d ${d}_bug_20261202 ] && mv $d ${d}_bug_20261202; done; done
echo "=== BOLTZ $(date +%T)"; $PY scripts/p4_boltz_pilot.py all 2>&1 | grep -v ' bor$'
echo "=== AF3 $(date +%T)"; AF3_KINDS=canon $PY scripts/p13_af3.py prep sites $OX
(cd tools/alphafold3 && .venv/bin/python run_alphafold.py --input_dir=../../benchmark/run_af3/_in --output_dir=../../benchmark/run_af3/_out \
  --model_dir=/home/md/rarefold_db/af3_params --norun_data_pipeline --num_diffusion_samples=1 \
  --jax_compilation_cache_dir=/home/md/rarefold_db/af3_jax_cache 2>&1 | grep -E "Fold job|Error|error|Traceback|Done running")
DISABLE_PANDERA_IMPORT_WARNING=True AF3_KINDS=canon $CPY scripts/p13_af3.py collect
echo "=== CHAI $(date +%T)"; DISABLE_PANDERA_IMPORT_WARNING=True CHAI_KINDS=canon $CPY scripts/p9_chai.py run sites $OX 2>&1 | grep -E '^  (OK|XATO)|DONE'
echo "=== CHECK $(date +%T)"
$CPY - <<PYX
import sys, glob, gemmi; sys.path.insert(0,"scripts"); import p4_boltz_pilot as P
aff=open("$S/affected.txt").read().split(); ox=[s for s in aff if s[:3] in ("CSO","CSD","OCS","MHO")]
bad=[]; n=0
for m,ss in (("boltz",aff),("chai",ox),("af3",ox)):
    for s in ss:
        d=f"benchmark/run_{m}/{s}/canon"; q={"boltz":f"{d}/boltz_results_*/predictions/*/*_model_0.cif","chai":f"{d}/pred.model_idx_0.cif","af3":f"{d}/model.cif"}[m]
        g=glob.glob(q)
        if not g: bad.append((m,s,"missing")); continue
        canon,mods=P.parse_ncaa(P.read_fasta(f"{P.SITES}/{s}/{s}.fasta")); tgt=int(s.rsplit("_",1)[1]); names=[r.name for r in gemmi.read_structure(g[0])[0][0]]
        ok=names[tgt-1]==P.PARENT[s.split("_")[0]] and all(names[p-1]==c for p,c in mods if p!=tgt); n+=1
        if not ok: bad.append((m,s,"identity"))
print("CHECK predictions:",n,"bad:",bad)
PYX
echo FULL_DONE
