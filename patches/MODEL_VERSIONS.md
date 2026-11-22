# Model versions used in the benchmark (checked against upstream on 2026-11-22)
Rule (Shavkat, 2026-11-22): every model is run at its **latest official release**; versions are pinned and reported in Methods.

| model | version used | latest upstream (checked 2026-11-22) | weights | training data cutoff |
|---|---|---|---|---|
| RareFold | git `9b43dca9` (2026-02-01) + one-line index fix (`patches/predict_sc_ncaa_index.patch`) | HEAD = `9b43dca9`, no tagged releases | CC BY-NC; sha256 in `/home/md/rarefold_db/params/SHA256SUMS.txt` | 2021-09-30 |
| Boltz-2 | boltz **2.2.1** (PyPI) | v2.2.1 (2025-09-08), PyPI 2.2.1 | `boltz2_conf.ckpt` sha256 090e82ac8c92f5e9… | 2023-06-01 |
| Chai-1 | chai_lab **0.6.1** (PyPI) | v0.6.1 (2025-03-18), PyPI 0.6.1 | chai downloads (models_v2) in `/home/md/rarefold_db/chai_downloads` | 2021-01-12 |
| AlphaFold 3 | **v3.0.5** release tag | v3.0.5 (2026-10-30); main has later untagged commits | `af3.bin` (storage last-modified 2026-06-04); sha256 in `/home/md/rarefold_db/af3_params/SHA256SUMS.txt`; not redistributed | 2021-09-30 |

All cutoffs precede the hold-out release date (2025-07-01).
Newer *different* models (e.g. Protenix-v1) are out of scope by the four-predictor limit (REJA R27).
