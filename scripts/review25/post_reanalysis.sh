#!/bin/bash
# Foydalanish: post.sh <mod|canon>  — butun tahlilni qayta yurgizadi; benchmark/ va paper/supplement/ snapshot'ini S/snap_<gate>/ ga oladi
set -u; GATE=$1; export R18_GATE=$GATE
B=${RFPTM_BASE:-/home/md/Desktop/Shavkat_PhD/RareFold_PTM}; S=${WORK:-/tmp/rfptm_review25}
P=${PY:-/home/md/miniconda3/bin/python3}; C=${PY_GEMMI:-/home/md/miniconda3/envs/chai1/bin/python};   # PY: biopython bor python; PY_GEMMI: gemmi bor python
L=$S/post_$GATE; mkdir -p $L; cd $B   # v7: bu qator avval izoh ichida qolib ketgan edi (run() L ni topmasdi)
run(){ local name=$1; shift; "$@" > $L/$name.log 2>&1; echo "$name exit=$?"; }
for m in rarefold boltz chai af3 boltz_s5 chai_s5 af3_s5 boltz_seen; do run p5_$m $P scripts/p5_analyse.py $m; done
run p5b $P scripts/p5b_summary.py rarefold boltz chai af3
for MODE in 1s s5; do export RFPTM_MAIN=$MODE
  run p6b_$MODE $P scripts/p6b_sidechain_control.py rarefold boltz chai af3
  run p14_$MODE $P scripts/p14_r26_auroc.py
  run p15_$MODE $P scripts/p15_final_table.py
done; export RFPTM_MAIN=s5
run p11_calib_global_local $P scripts/p11_calib_global_local.py rarefold boltz chai af3   # S4: to'rtala model (sukut faqat 2 ta)
for s in p16_r28_clash p18_table1_ci p22_r30_allclass p26_filter_sensitivity p27_r34_matched_control p31_r38_ox_origin; do run $s $P scripts/$s.py; done
for s in p12_crystal_context p23_sampling_ranking p28_r35_density p29_r36_atom_plddt; do run $s $C scripts/$s.py; done   # gemmi -> chai1 muhiti
run p24_r32_methyl_origin $C scripts/p24_r32_methyl_origin.py
run p21_supplement_tables $P scripts/p21_supplement_tables.py
run p32_supp_r34_r38 $P scripts/p32_supp_r34_r38.py
run p41_r41_altloc $P scripts/p41_r41_altloc.py
run p35_supp_v4b $P scripts/p35_supp_v4b.py
run p42_r42_review_strata $P scripts/p42_r42_review_strata.py
run p43_supp_v5 $P scripts/p43_supp_v5.py
run p45_r43_llp_geometry $C scripts/p45_r43_llp_geometry.py
run p44_supp_v6 $P scripts/p44_supp_v6.py
rm -rf $S/snap_$GATE; mkdir -p $S/snap_$GATE; cp -r benchmark/*.tsv benchmark/*.txt benchmark/*.json $S/snap_$GATE/ 2>/dev/null; cp -r paper/supplement $S/snap_$GATE/supplement
echo "POST_DONE $GATE"
