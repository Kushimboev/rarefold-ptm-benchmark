#!/bin/bash
# Asosiy Boltz batch tugagach: natijani joyiga ko'chirish, keyin R21 (seen) va R20 (5 namuna) nazoratlari, 4090 da ketma-ket.
cd /home/md/Desktop/Shavkat_PhD/RareFold_PTM
PY=/home/md/miniconda3/bin/python3
until grep -q BOLTZ_BATCH_RC benchmark/p4b_boltz_batch.log; do sleep 60; done
sleep 90; $PY scripts/p4b_boltz_batch.py collect
$PY scripts/p8_controls.py prep r21 && $PY -u scripts/p8_controls.py run r21 && sleep 90 && $PY scripts/p8_controls.py collect r21
$PY scripts/p8_controls.py prep r20 && $PY -u scripts/p8_controls.py run r20 && sleep 90 && $PY scripts/p8_controls.py collect r20
echo CHAIN_DONE
