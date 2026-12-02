# Model versions used in the benchmark (checked against upstream on 2026-11-22)
Rule (Shavkat, 2026-11-22): every model is run at its **latest official release**; versions are pinned and reported in Methods.

| model | version used | latest upstream (checked 2026-11-22) | weights | training data cutoff |
|---|---|---|---|---|
| RareFold | git `9b43dca9` (2026-02-01) + one-line index fix (`patches/predict_sc_ncaa_index.patch`) | HEAD = `9b43dca9`, no tagged releases | CC BY-NC; sha256 recorded with the project | 2021-09-30 |
| Boltz-2 | boltz **2.2.1** (PyPI) | v2.2.1 (2025-09-08), PyPI 2.2.1 | `boltz2_conf.ckpt` sha256 090e82ac8c92f5e9… | 2023-06-01 |
| Chai-1 | chai_lab **0.6.1** (PyPI) | v0.6.1 (2025-03-18), PyPI 0.6.1 | chai downloads (models_v2) | 2021-01-12 |
| AlphaFold 3 | **v3.0.5** release tag | v3.0.5 (2026-10-30); main has later untagged commits | `af3.bin` (storage last-modified 2026-06-04); sha256 recorded with the project; not redistributed | 2021-09-30 |

All cutoffs precede the hold-out release date (2025-07-01).
Newer *different* models (e.g. Protenix-v1) are out of scope by the four-predictor limit (REJA R27).

**Inference settings (identical across models):** seed 42, no templates, the same ColabFold MSA (`env` mode), monomer input.
Boltz-2, Chai-1 and AlphaFold 3: **five diffusion samples**, each model's own top-ranked sample analysed (Boltz-2 rank 0, Chai-1 highest
aggregate score, AlphaFold 3 highest ranking score); at the oxidation sites four further seeds (1–4) with five samples each (R37).
Unmodified-parent (`canon`) predictions: one sample. Boltz-2: `--diffusion_samples 5 --sampling_steps 200 --recycling_steps 3 --use_potentials`;
Chai-1: `num_diffn_samples=5, num_diffn_timesteps=200, num_trunk_recycles=3, low_memory=True, use_esm_embeddings=True`; AF3:
`--num_diffusion_samples=5 --norun_data_pipeline` (modelSeeds [42]); RareFold: `num_recycles=3` (deterministic).
Why five samples (R20, R29): with the atom-completeness rule R17c applied, Boltz-2 with five samples moved the oxidation median by
−0.47 Å (pre-registered threshold 0.30 Å), so the main analysis uses five samples for all three diffusion models; one-sample results are in Table S8.
Canon inputs were corrected on 2026-12-02 (target position, not the first residue of the same code; 86 predictions repeated).
