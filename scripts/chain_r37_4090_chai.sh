#!/bin/bash
# R37: 3090 Ti 17:15 da Xid 79 bilan tushdi -> Chai seed 4 shu 4090 da (AF3 + Boltz zanjiri tugagach). 33 oddiy sayt, keyin 9qxq gibrid ajratuvchi bilan.
cd /home/md/Desktop/Shavkat_PhD/RareFold_PTM
export RFPTM_BASE=$PWD CHAI_DOWNLOADS_DIR=/home/md/rarefold_db/chai_downloads DISABLE_PANDERA_IMPORT_WARNING=True
PY=/home/md/miniconda3/envs/chai1/bin/python
until grep -q R37_4090_DONE benchmark/r37_4090.log 2>/dev/null; do sleep 60; done
SITES=$(CHAI_NS=5 $PY -c "
import os,sys; sys.argv=['x','x']; src=open('scripts/p9_chai.py').read().split('cmd, sel')[0]; g={}; exec(src,g)
print(' '.join(s for s in g['SITES'] if '9qxq' not in s))")
echo "=== CHAI SEED 4 RUN $(date '+%F %T') ($(echo $SITES | wc -w) sayt)"
CHAI_NS=5 CHAI_SEED=4 $PY -u scripts/p9_chai.py run sites $SITES 2>&1 | grep --line-buffered -v -i warn | grep --line-buffered -E "  OK|XATO|GPU peak|CHAI_RUN_DONE| bor" | cut -c1-300
unset PYTORCH_CUDA_ALLOC_CONF
echo "=== CHAI SEED 4 9QXQ HYBRID $(date '+%F %T')"
CHAI_NS=5 CHAI_SEED=4 $PY -u $HOME/rf_ptm_hybrid/p9d_chai_hybrid_local.py CSO_9qxq_A_997 CSO_9qxq_A_844 2>&1 | grep --line-buffered -v -i warn | grep --line-buffered -E "allocator|  OK|XATO|GPU peak|CHAI_RUN_DONE" | cut -c1-300
echo "R37_4090_CHAI_DONE $(date '+%F %T')"
