# RareFold_PTM — do PTM-aware structure predictors actually place modified residues correctly?

Independent benchmark: do structure predictors that advertise noncanonical / post-translationally
modified residues (RareFold's 49-letter alphabet, Boltz-2 via CCD codes) place those side chains
where crystallography says they are — and does their confidence know when they are wrong?

**Ground truth is experimental**: PDB crystal structures, not another model's numbers.
No wet lab, no GPU fine-tuning.

## The three questions
1. **Placement** — is the modified side chain in the right place (all-atom RMSD, χ angles),
   or does the model predict the canonical parent residue and graft the modification on?
2. **Calibration** — does per-residue confidence (plDDT / Boltz confidence) predict the error
   *at that residue*?
3. **Physics link** — does the WT → modified change in prediction/confidence track the
   destabilisation that MD measures? (A negative answer is a publishable result and useful to us:
   "sequence models do not see oxidation ⇒ MD is still required".)

## Reference lines measured before any model was run
These come from experiment alone, so they bound what any model can be credited with.

| line | what it is | median side-chain RMSD |
|---|---|---|
| noise floor | same UniProt site, two independent crystal structures | see `benchmark/noise_floor_summary.txt` |
| oracle rotamer | best member of a pre-cutoff rotamer library (chosen knowing the answer) | see `benchmark/baseline_summary.txt` |
| modal rotamer | largest χ1 bin's medoid — the standard model-free method | see `benchmark/baseline_summary.txt` |

The gap between *oracle* and *modal* is the benchmark's real question: a near-correct conformation
is almost always present in the library, so the task is **selection**. A model near the oracle is
computing geometry; a model near the modal line is guessing.

## Layout
```
decision_rules.tsv       every decision rule with the date it was fixed, before the matching number existed
scripts/p0_dataset.sh    PDBe harvest -> dataset/residues.tsv, counts.txt
scripts/p0b_pairs.py     matched pairs via SIFTS -> dataset/pairs.tsv
scripts/p0c_verify.sh    residue-name verification -> dataset/pairs_verified.tsv
scripts/p0e_inputs.py    per-site prediction inputs -> benchmark/sites/, manifest.tsv
scripts/p1a_msa.sh       MSA via local HHblits (superseded, see p1a2)
scripts/p1a2_msa_colabfold.py  MSA via the ColabFold MMseqs2 server (resumable)
scripts/p1b_geom.py      experimental geometry -> benchmark/geom_exp.tsv
scripts/p1d_noise.py     experimental noise floor -> benchmark/noise_floor*
scripts/p2a_baseline.py  model-free baselines -> benchmark/baseline*
```
Every decision rule was written **before** the corresponding number existed; `supplement_tables/S10_decision_rules.tsv`
lists each rule, the date it was fixed and its outcome.

## Not in this repo
Raw PDBe API dumps, MSAs, third-party code (`tools/`) and weights, and the source preprint PDF.
Weights live outside the project tree with `SHA256SUMS.txt` + `PROVENANCE.txt`; see `supplement_tables/S10_decision_rules.tsv`.
