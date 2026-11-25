#!/bin/bash
# R37 (REJA §5): 4090 da AF3 (seed 1-4 x 5 namuna, 35 oksidlanish sayti) -> Boltz-2 (seed 1-4). Chai-1 — Dominator (yoki keyin shu yerda).
cd /home/md/Desktop/Shavkat_PhD/RareFold_PTM
P=/home/md/miniconda3/bin/python3
echo "=== AF3 SEEDS RUN $(date '+%F %H:%M')"
( cd tools/alphafold3 && .venv/bin/python run_alphafold.py --input_dir=../../benchmark/run_af3_s5_seeds/_in \
  --output_dir=../../benchmark/run_af3_s5_seeds/_out --model_dir=/home/md/rarefold_db/af3_params --norun_data_pipeline \
  --num_diffusion_samples=5 --jax_compilation_cache_dir=/home/md/rarefold_db/af3_jax_cache 2>&1 \
  | grep -E --line-buffered "Running fold job|Fold job .* done|Error|error|Traceback|Done running|Running model inference with seed .* took" )
echo "AF3_SEEDS_DONE $(date '+%H:%M') ranking_csv=$(ls benchmark/run_af3_s5_seeds/_out/*/*ranking_scores.csv 2>/dev/null | wc -l)/35"
for s in 1 2 3 4; do
  echo "=== BOLTZ SEED $s $(date '+%H:%M')"
  $P scripts/p30_r37_seeds.py boltz prep $s
  $P scripts/p30_r37_seeds.py boltz run $s 2>&1 | grep -E --line-buffered "R37_BOLTZ|Error|error|Traceback|Killed"
  $P scripts/p30_r37_seeds.py boltz collect $s
done
echo "R37_4090_DONE $(date '+%F %H:%M')"
