#!/usr/bin/env python3
"""R44b — run'dan oldingi altloc QC (tashqi taqriz 39, #6): nishon qoldiq kristallda konformer '.', '?' yoki 'A' da aynan shu kod bilan bormi
(p5_analyse.exp_res bilan bir xil mantiq: auth_asym_id + label_seq_id). Yo'q bo'lsa — p5 baribir tashlaydi; GPU sarflamaslik uchun oldindan
target_verify.tsv da ok=0 (sabab bilan). Chiqish: r44/dataset/site_qc_altloc.tsv"""
import os, gzip, csv, collections
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
BASE = os.environ.get("RFPTM_BASE"); CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
rows = list(csv.DictReader(open(f"{BASE}/dataset/holdout_sites.tsv"), delimiter="\t"))
out = []
for r in rows:
    with gzip.open(f"{CIF}/{r['pdb']}.cif.gz", "rt", errors="replace") as fh: d = MMCIF2Dict(fh)
    alts = collections.defaultdict(set)
    for ch, ls, cm, alt in zip(d["_atom_site.auth_asym_id"], d["_atom_site.label_seq_id"], d["_atom_site.label_comp_id"], d["_atom_site.label_alt_id"]):
        if ch == r["chain"] and ls == r["res_num"]: alts[cm].add(alt)
    a = alts.get(r["code"], set())
    ok = bool(a & {".", "?", "A"})
    out.append(dict(site=r["site"], code=r["code"], alts_mod=",".join(sorted(a)) or "-", other=";".join(f"{k}:{','.join(sorted(v))}" for k, v in alts.items() if k != r["code"]) or "-", qc_ok=int(ok)))
with open(f"{BASE}/dataset/site_qc_altloc.tsv", "w") as o:
    o.write("site\tcode\talts_mod\tother_comp\tqc_ok\n")
    for x in out: o.write(f"{x['site']}\t{x['code']}\t{x['alts_mod']}\t{x['other']}\t{x['qc_ok']}\n")
bad = [x for x in out if not x["qc_ok"]]; multi = [x for x in out if x["alts_mod"] not in (".", "?", "-", "A")]
print(f"sayt {len(out)} · QC o'tdi {len(out)-len(bad)} · faqat B/C konformerda (chiqariladi): {[x['site'] for x in bad]}")
print("ko'p konformerli (A bor):", [(x["site"], x["alts_mod"], x["other"]) for x in multi if x["qc_ok"]])
