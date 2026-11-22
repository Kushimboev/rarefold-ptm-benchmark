#!/bin/bash
# R27: Chai-1 tugagach (chai_run.log da CHAI_CHAIN_DONE) 4090 da AlphaFold 3 v3.0.5: 35 sayt x (mod, canon), bitta run.
cd /home/md/Desktop/Shavkat_PhD/RareFold_PTM
until grep -q CHAI_CHAIN_DONE benchmark/chai_run.log 2>/dev/null || [ -f benchmark/run_af3/START_NOW ]; do sleep 60; done
echo "=== AF3 PREP $(date +%H:%M)"; /home/md/miniconda3/bin/python3 scripts/p13_af3.py prep
echo "=== AF3 RUN $(date +%H:%M)"
cd tools/alphafold3 && .venv/bin/python run_alphafold.py --input_dir=../../benchmark/run_af3/_in --output_dir=../../benchmark/run_af3/_out \
  --model_dir=/home/md/rarefold_db/af3_params --norun_data_pipeline --num_diffusion_samples=1 \
  --jax_compilation_cache_dir=/home/md/rarefold_db/af3_jax_cache 2>&1 | grep -E --line-buffered "Fold job|Error|error|Traceback|Done running"
cd ../..
echo "=== AF3 COLLECT $(date +%H:%M)"; DISABLE_PANDERA_IMPORT_WARNING=True /home/md/miniconda3/envs/chai1/bin/python scripts/p13_af3.py collect
echo AF3_CHAIN_DONE
