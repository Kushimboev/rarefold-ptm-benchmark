#!/bin/bash
# R22: Boltz batch + R21/R20 tugagach (chain.log da CHAIN_DONE), 4090 da Chai-1: avval 5 saytlik pilot, keyin 35 sayt.
cd /home/md/Desktop/Shavkat_PhD/RareFold_PTM
export DISABLE_PANDERA_IMPORT_WARNING=True CHAI_DOWNLOADS_DIR=/home/md/rarefold_db/chai_downloads
PY=/home/md/miniconda3/envs/chai1/bin/python
until grep -q CHAIN_DONE benchmark/chain.log 2>/dev/null || [ -f benchmark/run_chai/START_NOW ]; do sleep 60; done
echo "=== PILOT $(date +%H:%M)"; $PY -u scripts/p9_chai.py run pilot 5 2>&1 | grep -v -i warn
echo "=== FULL $(date +%H:%M)";  $PY -u scripts/p9_chai.py run oxidation 2>&1 | grep -v -i warn
echo CHAI_CHAIN_DONE
