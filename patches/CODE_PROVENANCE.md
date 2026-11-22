# Exactly which RareFold code this benchmark ran on

Pinned on **2026-11-21**, because the benchmark reports an "as published" arm. If the authors
release a corrected version later, these identifiers are what our numbers refer to.

## Repository
- Upstream: `https://github.com/patrickbryant1/RareFold.git`
- Commit: `9b43dca94f5d09a26563d182c33a99b8384172b7
https://github.com/patrickbryant1/RareFold.git`
- Commit date: 2026-02-01 17:15:16 +0100
  
- Cloned and run on: 3090_Dominator, `~/rf_ptm/RareFold`

## The one file that differs between the two arms
| arm | file | sha256 |
|---|---|---|
| as published | `src/predict_sc.py.orig` | `de8478f1add1be16ec08c8d4cd09248164ec4fa4b547eaa7338daa203795a1ec` |
| fixed | `src/predict_sc.py` | `57cd67ac584ef0172edd6c35c4ddc687f520be5afdada0a6bda2a19c98fd2ac7` |

The single change is in `get_int_seq()`: `int_protein_seq[i]` → `int_protein_seq[mi]`.
See `predict_sc_ncaa_index.patch` for the reasoning and the evidence.

## Weights
`/home/md/rarefold_db/params/{SHA256SUMS,PROVENANCE}.txt` on the 4090; the same two `.npy`
files were copied to 3090_Dominator and their sha256 verified on arrival.

## Inference settings
`num_recycles = 3`, MSA from the ColabFold MMseqs2 server (`mode=env`), fetched 2026-11-21.

## Per-box verification of predict_sc.py (added 2026-11-22)

Three of four boxes silently ran the unpatched file because the patch was applied by hand on
one machine and the others received an rsync of the unpatched source. Every box's hash is now
recorded, and must be re-checked after any redistribution of the code.

| box | sha256 of src/predict_sc.py | patched |
|---|---|---|
| 4090 (source) | `57cd67ac584ef017…` | yes |
| 3090_Dominator | `57cd67ac584ef017…` | yes |
| 4070Ti_1 | `afe6d167d449cf7d…` | yes |
| 4080super | `afe6d167d449cf7d…` | yes |
| 4070Ti_2 | `afe6d167d449cf7d…` | yes |

**Why two hashes:** the functional change is byte-identical on every box - `int_protein_seq[mi]`
on line 157. Only the trailing comment differs, because the 3090 was patched first with a longer
note and the other three later with a shorter one. Verified by reading the line on each box; the
grep column above is the authoritative check, not the hash.
