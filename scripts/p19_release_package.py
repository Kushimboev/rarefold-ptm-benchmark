#!/usr/bin/env python3
"""Zenodo ma'lumot paketi: release/RareFold_PTM_data_v1/ (+ .tar.xz).
Kiradi: hold-out/seen ro'yxatlari, kirishlar (FASTA/YAML/JSON), ColabFold MSA, 4 model bashoratlari (native fayl + ishonch),
natija jadvallari, Supplement, skriptlar, patch va versiyalar, qoidalar (REJA §5).
KIRMAYDI: model vaznlari (AF3 vaznlari — hech qachon), PDB xom fayllari (qayta yuklanadi), shaxsiy reja/muhokamalar."""
import os, glob, shutil, json, re, sys, tarfile, hashlib
B = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{B}/benchmark"
REL = os.environ.get("RFPTM_REL", "v2")   # v1 publish qilingan (2026-11-26); v2 — tashqi taqrizdan keyin (2026-12-02)
OUT = f"{B}/release/RareFold_PTM_data_{REL}"
BUG = "canon_bug_"
import csv as _csv
# 2-raund (2026-12-02): Chai-1/AF3 1-namunali run'lar faqat oksidlanish saytlarida ishlatiladi (Methods 2.3); qolganlari paketga kirmaydi
OXS = {r["site"] for r in _csv.DictReader(open(f"{B}/dataset/holdout_sites_annot.tsv"), delimiter="\t") if r["chem_class"] == "oxidation"}   # 2026-12-02: eski (bug'li) canon chiqishlari — paketga KIRMAYDI
if os.path.exists(OUT): shutil.rmtree(OUT)
def cp(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.copy2(src, dst)
n = {}
# 1. dataset
for f in ("holdout_sites.tsv", "holdout_sites_annot.tsv", "target_reps.json", "seen_reps.json", "pairs_verified.tsv", "noise_sites.tsv", "chain_lengths.json", "site_qc.tsv"):
    if os.path.exists(f"{B}/dataset/{f}"): cp(f"{B}/dataset/{f}", f"{OUT}/dataset/{f}")
for f in ("leakage_tier3.tsv", "leakage.tsv", "noise_floor.tsv", "noise_floor_cell.tsv", "baseline_trivial.tsv", "baseline_trivial_pairs.tsv", "invalid_mod_sites.json", "manifest.tsv", "target_verify.tsv", "r40_holdout_leakage.tsv"):
    if os.path.exists(f"{BM}/{f}"): cp(f"{BM}/{f}", f"{OUT}/dataset/{f}")
# 2. kirishlar
for d in ("sites", "sites_seen", "sites2"):
    for f in glob.glob(f"{BM}/{d}/*/*.fasta"): cp(f, f"{OUT}/inputs/rarefold_fasta/{d}/" + os.path.relpath(f, f"{BM}/{d}"))
for sub, pat in (("boltz_yaml", "run_boltz/*/*/*.yaml"), ("boltz_yaml_5samples", "run_boltz_s5/*/*/*.yaml"), ("chai_fasta", "run_chai/*/*/*.fasta"),
                 ("chai_fasta_5samples", "run_chai_s5/*/*/*.fasta")):
    for f in glob.glob(f"{BM}/{pat}"):
        if BUG in f or (sub == "chai_fasta" and f.split("/run_chai/")[1].split("/")[0] not in OXS): continue
        cp(f, f"{OUT}/inputs/{sub}/{os.path.basename(f)}")
for f in glob.glob(f"{BM}/run_boltz_seeds/seed*/*/*/*.yaml"): cp(f, f"{OUT}/inputs/boltz_yaml_seeds/{f.split('/run_boltz_seeds/')[1].split('/')[0]}/{os.path.basename(f)}")
for sd in glob.glob(f"{BM}/run_chai_seeds/seed*/[A-Z]*/"):   # seed FASTA = 5-namunali mod FASTA (ketma-ketlik bir xil); yo'q bo'lsa o'sha bilan to'ldiriladi
    seed = sd.split("/run_chai_seeds/")[1].split("/")[0]; s = os.path.basename(sd.rstrip("/"))
    src = glob.glob(f"{sd}mod/*.fasta") or glob.glob(f"{BM}/run_chai_s5/{s}/mod/*.fasta")
    if src: cp(src[0], f"{OUT}/inputs/chai_fasta_seeds/{seed}/{s}_mod.fasta")
# AlphaFold 3 JSON butun MSA ni o'z ichiga oladi (har biri bir necha MB) — paketga kirmaydi; `p13_af3.py prep` bilan msa/ va sites2/ dan aynan qayta yasaladi
# 3. MSA (a3m + fasta + guruh xaritalari)
for f in glob.glob(f"{BM}/msa/*.a3m") + glob.glob(f"{BM}/msa/*.fasta") + glob.glob(f"{BM}/msa/*.json"):
    cp(f, f"{OUT}/msa/{os.path.basename(f)}")
# 4. bashoratlar
def put(model, site, kind, files):
    for f in files: cp(f, f"{OUT}/predictions/{model}/{site}/{kind}/{os.path.basename(f)}")
    n[model] = n.get(model, 0) + (1 if files else 0)
for sd in sorted(glob.glob(f"{BM}/run_rarefold/*/")):
    s = os.path.basename(sd.rstrip("/"))
    for k in ("mod", "canon"): put("rarefold", s, k, glob.glob(f"{sd}{k}/*_pred.pdb"))
for tag, root in (("boltz2", "run_boltz"), ("boltz2_seen_control", "run_boltz_seen"), ("boltz2_5samples", "run_boltz_s5")):
    for f in glob.glob(f"{BM}/{root}/**/predictions/*", recursive=True):
        m = re.match(r"(.+)_(mod|canon)$", os.path.basename(f))
        if not m or not os.path.isdir(f) or BUG in f: continue
        fs = [x for x in glob.glob(f"{f}/*") if not x.endswith(".p5.pdb") and not os.path.basename(x).startswith(("pae_", "pde_"))]
        put(tag, m.group(1), m.group(2), fs)
for sd in sorted(glob.glob(f"{BM}/run_chai/*/")):
    s = os.path.basename(sd.rstrip("/"))
    if s.startswith("_") or s not in OXS: continue
    for k in ("mod", "canon"): put("chai1", s, k, glob.glob(f"{sd}{k}/pred.model_idx_0.cif") + glob.glob(f"{sd}{k}/scores.model_idx_0.npz"))
for sd in sorted(glob.glob(f"{BM}/run_chai_s5/*/")):          # R29: hamma 5 namuna + ballar + tanlov
    s = os.path.basename(sd.rstrip("/"))
    if s.startswith("_"): continue
    put("chai1_5samples", s, "mod", [x for x in glob.glob(f"{sd}mod/*") if x.endswith((".cif", ".npz", "selected.json"))])
for sd in sorted(glob.glob(f"{BM}/run_af3_s5/*/")):           # R29: yuqori namuna + ranking_scores.csv (5 namuna ballari)
    s = os.path.basename(sd.rstrip("/"))
    if s.startswith("_"): continue
    put("alphafold3_5samples", s, "mod", [x for x in glob.glob(f"{sd}mod/{s}_mod_*") if not x.endswith("_data.json")])
for sd in sorted(glob.glob(f"{BM}/run_af3_s5/_samples/*_mod/")):   # R31: AF3 ning 5 namunasi (model.cif + summary_confidences)
    s = os.path.basename(sd.rstrip("/"))[:-4]
    for smp in sorted(glob.glob(f"{sd}seed-*_sample-*/")):
        put("alphafold3_5samples", s, "mod/" + os.path.basename(smp.rstrip("/")),
            [x for x in glob.glob(f"{smp}*") if x.endswith(("_model.cif", "summary_confidences.json"))])
for sd in sorted(glob.glob(f"{BM}/run_af3/*/")):
    s = os.path.basename(sd.rstrip("/"))
    if s.startswith("_") or s not in OXS: continue
    for k in ("mod", "canon"):
        put("alphafold3", s, k, [x for x in glob.glob(f"{sd}{k}/{s}_{k}_*") if not x.endswith("_data.json")])
# R37: qo'shimcha seedlar 1-4 (har biri 5 namuna; seed 42 = yuqoridagi *_5samples)
for sd in sorted(glob.glob(f"{BM}/run_boltz_seeds/seed*/[A-Z]*/mod/boltz_results_*/predictions/*/")):
    seed = sd.split("/run_boltz_seeds/")[1].split("/")[0]; s = os.path.basename(sd.rstrip("/"))[:-4]
    put(f"boltz2_seeds/{seed}", s, "mod", [x for x in glob.glob(f"{sd}*") if not x.endswith(".p5.pdb") and not os.path.basename(x).startswith(("pae_", "pde_"))])
for sd in sorted(glob.glob(f"{BM}/run_chai_seeds/seed*/[A-Z]*/")):
    seed = sd.split("/run_chai_seeds/")[1].split("/")[0]; s = os.path.basename(sd.rstrip("/"))
    put(f"chai1_seeds/{seed}", s, "mod", [x for x in glob.glob(f"{sd}mod/*") if x.endswith((".cif", ".npz", "selected.json"))])
for sd in sorted(glob.glob(f"{BM}/run_af3_s5_seeds/_out/*_mod/")):
    s = os.path.basename(sd.rstrip("/"))[:-4]
    put("alphafold3_seeds", s, "mod", glob.glob(f"{sd}*_ranking_scores.csv"))
    for smp in sorted(glob.glob(f"{sd}seed-*_sample-*/")):
        put("alphafold3_seeds", s, "mod/" + os.path.basename(smp.rstrip("/")),
            [x for x in glob.glob(f"{smp}*") if x.endswith(("_model.cif", "summary_confidences.json"))])
# 5. natijalar, supplement, kod, versiyalar, qoidalar
for f in glob.glob(f"{BM}/results_*.tsv") + glob.glob(f"{BM}/r33_*.tsv") + glob.glob(f"{BM}/r41_*.tsv") + glob.glob(f"{BM}/r43_*.tsv") + glob.glob(f"{BM}/r43_*.json") + glob.glob(f"{BM}/r42_*.json") + glob.glob(f"{BM}/neighbors_*.tsv") + glob.glob(f"{BM}/r26_*.tsv") + glob.glob(f"{BM}/r28_clash*.tsv") + glob.glob(f"{BM}/final_table_oxidation*.tsv") + glob.glob(f"{BM}/table1_ci*.tsv") + [f"{BM}/{x}" for x in ("calib_global_local.tsv", "lattice_contacts.tsv", "r30_allclass.tsv", "r31_samples.tsv", "r32_methyl_origin.tsv")] + glob.glob(f"{BM}/r3[4-9]_*.tsv") + glob.glob(f"{BM}/r3[4-9]_summary.txt"):
    if os.path.exists(f): cp(f, f"{OUT}/results/{os.path.basename(f)}")
for f in [x for x in glob.glob(f"{B}/paper/supplement/*") if os.path.isfile(x) and not os.path.basename(x).startswith("captions")] + [f"{B}/paper/supplement/captions_v7.json", f"{B}/paper/RareFold_PTM_supplement_v7.docx"]: cp(f, f"{OUT}/supplement/{os.path.basename(f)}")
for f in [x for x in glob.glob(f"{B}/paper/figures/*") if os.path.isfile(x) and not re.search(r"_1s\.|fig[1-4]_(modelfree|failure_modes|overconfidence|anatomy|data)\.", x)]: cp(f, f"{OUT}/figures/{os.path.basename(f)}")
shutil.copytree(f"{B}/paper/figures/anatomy", f"{OUT}/figures/anatomy")
if os.path.isdir(f"{B}/paper/figures/render"): shutil.copytree(f"{B}/paper/figures/render", f"{OUT}/figures/render")   # Fig. 3C/D renders (fig3_render.py)
for f in glob.glob(f"{BM}/site_profile_*.tsv"): cp(f, f"{OUT}/results/{os.path.basename(f)}")   # Fig. 3C profile (p51)
shutil.copy(f"{B}/paper/ZENODO_README.md", f"{OUT}/README.md")
SKIP_SCRIPTS = {"p37_public_export.py", "p38_clean_sources.py", "sync.sh", "drive_sync.sh", "watch_run.sh",   # ichki/infratuzilma
                "p19_release_package.py", "p25_zenodo.py", "p36_biorxiv_build.py", "p39_overview_doc.py", "chain_r37_4090.sh", "chain_r37_4090_chai.sh",
                "fig1_modelfree.py", "fig2_failure_modes.py", "fig3_overconfidence.py", "fig4_anatomy.py"}   # 2-raund: paketga kirmaydi (eski v1 figuralari ham)  # ichki/infratuzilma, relizga kirmaydi
for f in glob.glob(f"{B}/scripts/*.py") + glob.glob(f"{B}/scripts/*.sh"):
    if os.path.basename(f) not in SKIP_SCRIPTS: cp(f, f"{OUT}/code/scripts/{os.path.basename(f)}")
for f in glob.glob(f"{B}/scripts/review25/*"): cp(f, f"{OUT}/code/scripts/review25/{os.path.basename(f)}")
# ichki klaster yo'llari o'rniga belgi (kod mantig'i o'zgarmaydi)
_p3 = f"{OUT}/code/scripts/p3_run_rarefold.py"
if os.path.exists(_p3):
    s3 = open(_p3).read().replace('FLEET = "/home/md/Desktop/Shavkat_PhD/Fleet"', 'FLEET = os.environ.get("RFPTM_CLUSTER_TOOLS", "<cluster-tools>")').replace('"~/.ssh/' + 'farmi' + '_fleet"', '"~/.ssh/<cluster_key>"')
    assert ('farmi' + '_fleet') not in s3; open(_p3, "w").write(s3)
for f in glob.glob(f"{B}/patches/*"):
    if os.path.isfile(f): cp(f, f"{OUT}/code/patches/{os.path.basename(f)}")
os.makedirs(f"{OUT}/decision_rules", exist_ok=True)
cp(f"{B}/paper/decision_rules.md", f"{OUT}/decision_rules/decision_rules.md")
# 6. R44 mustaqil takrorlash to'plami (2026-12-03): replication_r44/ — o'sha skriptlar RFPTM_BASE=<replication_r44 papkasi> bilan
RB = f"{B}/r44"; RO = f"{OUT}/replication_r44"
RS = {d for d in os.listdir(f"{RB}/benchmark/sites2") if not d.startswith("_")}   # 61 tasdiqlangan sayt; chiqarilganlar (sites2_dropped) paketga kirmaydi
for f in glob.glob(f"{RB}/dataset/*"):
    if os.path.isfile(f) and not os.path.islink(f) and not f.endswith("pilot_sites.json"): cp(f, f"{RO}/dataset/{os.path.basename(f)}")
for f in ("target_verify.tsv", "target_verify_full.tsv", "noise_floor.tsv", "noise_floor_cell.tsv", "baseline_trivial.tsv", "baseline_summary.txt", "lattice_contacts.tsv"):
    if os.path.exists(f"{RB}/benchmark/{f}"): cp(f"{RB}/benchmark/{f}", f"{RO}/dataset/{f}")
for f in sorted(glob.glob(f"{RB}/benchmark/*.tsv") + glob.glob(f"{RB}/benchmark/*.json") + glob.glob(f"{RB}/benchmark/*summary*.txt")):
    b_ = os.path.basename(f)
    if b_ in ("target_verify.tsv", "target_verify_full.tsv", "noise_floor.tsv", "noise_floor_cell.tsv", "baseline_trivial.tsv", "baseline_summary.txt", "lattice_contacts.tsv", "r40_cache.json"): continue
    if sum(1 for _ in open(f)) <= 1: continue                                   # bo'sh (faqat sarlavha) jadvallar: bir namunali run'lar qilinmagan
    cp(f, f"{RO}/results/{b_}")
for f in glob.glob(f"{B}/r44/p47_equivalence_test_primary_oxidation*"): cp(f, f"{RO}/results/{os.path.basename(f)}")
for f in glob.glob(f"{RB}/benchmark/sites2/[A-Z]*/*.fasta"): cp(f, f"{RO}/inputs/fasta/" + os.path.relpath(f, f"{RB}/benchmark/sites2"))
for f in [x for x in glob.glob(f"{RB}/benchmark/run_boltz_s5/*/mod/*.yaml") if x.split("/run_boltz_s5/")[1].split("/")[0] in RS]: cp(f, f"{RO}/inputs/boltz_yaml_5samples/{os.path.basename(f)}")
for f in [x for x in glob.glob(f"{RB}/benchmark/run_chai_s5/*/mod/*.fasta") if x.split("/run_chai_s5/")[1].split("/")[0] in RS]: cp(f, f"{RO}/inputs/chai_fasta_5samples/{os.path.basename(f)}")
for f in glob.glob(f"{RB}/benchmark/msa/*.a3m") + glob.glob(f"{RB}/benchmark/msa/*.fasta") + glob.glob(f"{RB}/benchmark/msa/*.json"):
    cp(f, f"{RO}/msa/{os.path.basename(f)}")
def rput(model, site, kind, files):
    if site not in RS: return
    for f in files: cp(f, f"{RO}/predictions/{model}/{site}/{kind}/{os.path.basename(f)}")
    n["r44_" + model] = n.get("r44_" + model, 0) + (1 if files else 0)
for f in glob.glob(f"{RB}/benchmark/run_boltz_s5/*/mod/boltz_results_*/predictions/*_mod"):
    rput("boltz2_5samples", os.path.basename(f)[:-4], "mod", [x for x in glob.glob(f"{f}/*") if not x.endswith(".p5.pdb") and not os.path.basename(x).startswith(("pae_", "pde_"))])
for sd in sorted(glob.glob(f"{RB}/benchmark/run_chai_s5/*/")):
    s = os.path.basename(sd.rstrip("/"))
    if s.startswith("_"): continue
    rput("chai1_5samples", s, "mod", [x for x in glob.glob(f"{sd}mod/*") if x.endswith((".cif", ".npz", "selected.json"))])
for sd in sorted(glob.glob(f"{RB}/benchmark/run_af3_s5/*/")):
    s = os.path.basename(sd.rstrip("/"))
    if s.startswith("_"): continue
    rput("alphafold3_5samples", s, "mod", [x for x in glob.glob(f"{sd}mod/{s}_mod_*") if not x.endswith("_data.json")])
for sd in sorted(glob.glob(f"{RB}/benchmark/run_af3_s5/_out/*_mod/")):
    s = os.path.basename(sd.rstrip("/"))[:-4]
    for smp in sorted(glob.glob(f"{sd}seed-*_sample-*/")):
        rput("alphafold3_5samples", s, "mod/" + os.path.basename(smp.rstrip("/")),
             [x for x in glob.glob(f"{smp}*") if x.endswith(("_model.cif", "summary_confidences.json"))])
# AF3 Output Terms §5: har AF3 papkasida shartlar nusxasi + "Legally Binding Terms of Use" matni
LBT = ("By using this information, you agree to AlphaFold 3 Output Terms of Use found at\n"
       "https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md.\n\n"
       "To request access to the AlphaFold 3 model parameters, follow the process set out at https://github.com/google-deepmind/alphafold3. "
       "You may only use these if received directly from Google. Use is subject to terms of use available at\n"
       "https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md.\n")
for d in glob.glob(f"{OUT}/predictions/alphafold3*") + glob.glob(f"{OUT}/replication_r44/predictions/alphafold3*"):
    shutil.copy(f"{B}/tools/alphafold3/OUTPUT_TERMS_OF_USE.md", f"{d}/OUTPUT_TERMS_OF_USE.md")
    open(f"{d}/Legally_Binding_Terms_of_Use.txt", "w").write(LBT)
# xavfsizlik: vazn fayllari yo'qligini tekshir
bad = [p for p in glob.glob(f"{OUT}/**/*", recursive=True) if re.search(r"(?i)\.(bin|ckpt|pt|safetensors|zst)$|af3_params|params", p)]
assert not bad, bad
print("bashoratlar (sayt×tur):", n)
tot = 0; cnt = 0
for p in glob.glob(f"{OUT}/**/*", recursive=True):
    if os.path.isfile(p): tot += os.path.getsize(p); cnt += 1
print(f"fayllar {cnt}, hajm {tot/1e6:.0f} MB")
# arxiv + sha256 (Zenodo'ga shu uchta fayl yuklanadi: README.md, .tar.gz, .sha256)
import subprocess
TGZ = f"{OUT}.tar.gz"
subprocess.run(["tar", "-C", os.path.dirname(OUT), "-czf", TGZ, os.path.basename(OUT)], check=True)
h = hashlib.sha256()
with open(TGZ, "rb") as fh:
    for chunk in iter(lambda: fh.read(1 << 20), b""): h.update(chunk)
open(f"{TGZ}.sha256", "w").write(f"{h.hexdigest()}  {os.path.basename(TGZ)}\n")
print(f"arxiv {os.path.getsize(TGZ)/1e6:.0f} MB, sha256 {h.hexdigest()[:12]}")
