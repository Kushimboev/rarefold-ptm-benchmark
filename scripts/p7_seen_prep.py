#!/usr/bin/env python3
"""R21 uchun kirishlar: tier-3-SEEN oksidlanish saytlari (tashqi taqriz #5). Clean to'plam bilan AYNAN bir xil quvur:
- har (UniProt, pozitsiya, kod) uchun bitta vakil, eng yaxshi rezolyutsiya (clean target_reps qoidasi);
- p2i_inputs_full.build() bilan to'rt FASTA -> benchmark/sites_seen/<site>/;
- R16: nishon pozitsiyasidagi monomer aynan shu kod bo'lishi shart, aks holda tashlanadi;
- MSA: sha1(X-ketma-ketlik)[:12] xeshi (p1b qoidasi); a3m bor bo'lsa qayta ishlatiladi, yo'q bo'lsa jobs.txt ga qo'shiladi.
Chiqish: benchmark/sites_seen/, benchmark/msa/groups_seen.json, dataset/seen_reps.json"""
import os, csv, json, hashlib, collections
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
src = open(f"{BASE}/scripts/p2i_inputs_full.py").read().split("rows, seen, man = [], set(), []")[0]
src = src.replace('os.makedirs(f"{OUT}/sites2", exist_ok=True)', "")
exec(src)
M = f"{BASE}/benchmark/msa"; SD = f"{BASE}/benchmark/sites_seen"
ann = [r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")
       if r["leak"] == "seen" and r["chem_class"] == "oxidation"]
best = {}
for r in ann:
    k = (r["acc"], r["unp_pos"], r["code"])
    if k not in best or (float(r["resol"] or 9), r["pdb"]) < (float(best[k]["resol"] or 9), best[k]["pdb"]): best[k] = r
print(f"seen oksidlanish qoldiqlari {len(ann)} -> mustaqil sayt {len(best)} ({len({k[0] for k in best})} UniProt)")
jobs = [l.strip() for l in open(f"{M}/jobs.txt") if l.strip()]; js = set(jobs)
groups, reps, bad = collections.defaultdict(list), [], collections.Counter()
for (acc, pos, code), r in sorted(best.items()):
    pdb, ch, rn = r["pdb"], r["chain"], int(r["res_num"])
    try: seq = poly_seq(pdb).get(ch) or []
    except Exception: seq = []
    mon = dict(seq).get(rn)
    if mon != code: bad[f"R16: nishonda {mon}"] += 1; continue
    out = [build(seq, rn, m)[0] for m in ("ncaa", "x", "canon", "canonx")]
    if None in out: bad["pozitsiya topilmadi"] += 1; continue
    site = f"{code}_{pdb}_{ch}_{rn}"; d = f"{SD}/{site}"; os.makedirs(d, exist_ok=True)
    for suf, s in zip(("", "_X", "_canon", "_canonX"), out): open(f"{d}/{site}{suf}.fasta", "w").write(f">{site}{suf}\n{s}\n")
    h = hashlib.sha1(out[1].encode()).hexdigest()[:12]; groups[h].append(site)
    if h not in js:
        open(f"{M}/{h}.fasta", "w").write(f">{h}\n{out[1]}\n"); jobs.append(h); js.add(h)
    reps.append(dict(site=site, pdb=pdb, chain=ch, res_num=rn, code=code, acc=acc, unp_pos=pos, chain_len=len(seq), resol=r["resol"]))
open(f"{M}/jobs.txt", "w").write("\n".join(jobs) + "\n")
json.dump(groups, open(f"{M}/groups_seen.json", "w"), indent=1)
json.dump(reps, open(f"{BASE}/dataset/seen_reps.json", "w"), indent=1)
need = [h for h in groups if not os.path.exists(f"{M}/{h}.a3m")]
print(f"kirish yasalgan: {len(reps)} sayt · tashlangan: {dict(bad)} · MSA kerak: {len(need)}/{len(groups)}")
print("zanjir uzunligi:", sorted(r["chain_len"] for r in reps))
