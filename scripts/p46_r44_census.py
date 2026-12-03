#!/usr/bin/env python3
"""R44 / R44a — mustaqil takrorlash to'plami census'i va model kirishlari (REJA §5 R44a; review/35, 37).

Asosiy quvur bilan AYNAN bir xil qoidalar (p2e tier-3, p2i/p7 kirish yasash, R16 nishon tekshiruvi, MSA xeshi), farqi faqat:
  - oyna: X-ray, rezolyutsiya <= 2.0 A, relize LO..HI (sukut 2024-01-02 .. 2025-06-30), vakil faqat oyna ichidan;
  - tier-3 tozaligi LO ga nisbatan (shu modifikatsiya shu UniProt pozitsiyada LO dan oldin hech bir yozuvda bo'lmagan);
  - asosiy to'plamning toza kalitlari (dataset/holdout_sites.tsv, clean=1) chiqariladi;
  - kodlar: CSO CSD OCS MHO (oksidlanish) va LLP.
Chiqish (alohida BASE, asosiy natijalarga tegilmaydi): r44/dataset/{target_reps.json,holdout_sites.tsv,census_summary.txt},
  r44/benchmark/sites2/<site>/, r44/benchmark/msa/{jobs.txt,groups2.json,<h>.fasta[, <h>.a3m — asosiyda bo'lsa nusxa]}.
Keyingi qadamlar RFPTM_BASE=<r44> bilan: p1a2 (MSA), p2j (tekshiruv), p2f (SASA/sinf), keyin model run'lari."""
import os, sys, gzip, json, glob, shutil, hashlib, collections, urllib.request, time
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
R44 = os.environ.get("R44_BASE", f"{BASE}/r44")
CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
SIFTS = os.environ.get("RFPTM_SIFTS", "/home/md/rarefold_db/sifts/uniprot_segments_observed.tsv.gz")
LO, HI = int(os.environ.get("R44_LO", "20240102")), int(os.environ.get("R44_HI", "20250630"))
CODES = set("CSO CSD OCS MHO LLP".split()); MAXRES = 2.0
UA = "RareFoldPTM-benchmark/0.1"
for d in (f"{R44}/dataset", f"{R44}/benchmark/sites2", f"{R44}/benchmark/msa"): os.makedirs(d, exist_ok=True)
if not os.path.exists(f"{R44}/scripts"): os.symlink(f"{BASE}/scripts", f"{R44}/scripts")

# 1) qoldiqlar, eksperiment usuli
allres = []
with open(f"{BASE}/dataset/residues.tsv") as f:
    h = f.readline().rstrip("\n").split("\t")
    for l in f:
        r = dict(zip(h, l.rstrip("\n").split("\t")))
        # R44b: SIFTS va poly_seq auth_asym_id bo'yicha kalitlangan — label asym ("chain") emas (tashqi taqriz 39: 7os5 chain=A, auth=AAA)
        try: allres.append((r["pdb_id"], r.get("auth_chain") or r["chain"], int(r["res_num"]), r["code"], int(r["release"]), float(r["res"])))
        except (ValueError, KeyError): pass
meth = {}
for fp in glob.glob(f"{BASE}/dataset/raw/b_*.experiment.json"):
    try: d = json.load(open(fp))
    except Exception: continue
    for k, v in d.items():
        if v: meth[k.lower()] = (v[0].get("experimental_method") or "")
# 2) SIFTS (p2e bilan bir xil)
seg = collections.defaultdict(list)
with gzip.open(SIFTS, "rt", errors="replace") as f:
    for line in f:
        if line.startswith("#") or line.startswith("PDB\t"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9: continue
        try: rb, re_, sb, se = int(p[3]), int(p[4]), int(p[7]), int(p[8])
        except ValueError: continue
        seg[(p[0].lower(), p[1])].append((p[2], rb, re_, sb, se))
def to_unp(pdb, ch, rn):
    for acc, rb, re_, sb, se in seg.get((pdb, ch), []):
        if rb <= rn <= re_: return acc, sb + (rn - rb)
    return None, None
# 3) tier-3 (LO ga nisbatan) va asosiy to'plam kalitlari
pre = set()
for pdb, ch, rn, code, rel, res in allres:
    if rel < LO:
        acc, pos = to_unp(pdb, ch, rn)
        if acc: pre.add((acc, pos, code))
primary = set()
with open(f"{BASE}/dataset/holdout_sites.tsv") as f:
    h = f.readline().rstrip("\n").split("\t")
    for l in f:
        r = dict(zip(h, l.rstrip("\n").split("\t")))
        if r.get("clean") == "1" and r.get("acc"): primary.add((r["acc"], int(r["unp_pos"]), r["code"]))
best, drop = {}, collections.Counter()
for x in allres:
    pdb, ch, rn, code, rel, res = x
    if code not in CODES or res > MAXRES or not (LO <= rel <= HI): continue
    if "x-ray" not in meth.get(pdb, "").lower(): drop["X-ray emas"] += 1; continue
    acc, pos = to_unp(pdb, ch, rn)
    if not acc: drop["UniProt mapping yo'q"] += 1; continue
    k = (acc, pos, code)
    if k in pre: drop["tier-3: LO dan oldin ko'rilgan"] += 1; continue
    if k in primary: drop["asosiy to'plamda"] += 1; continue
    if k not in best or (res, pdb) < (best[k][5], best[k][0]): best[k] = x
print(f"oyna {LO}..{HI}: vakil {len(best)} ({len({k[0] for k in best})} UniProt) · qoldiq darajasida tashlangan {dict(drop)}", flush=True)

# 4) CIF yuklash (yo'qlari)
need = sorted({x[0] for x in best.values() if not os.path.exists(f"{CIF}/{x[0]}.cif.gz")})
for i, pdb in enumerate(need):
    for attempt in range(4):
        try:
            req = urllib.request.Request(f"https://files.rcsb.org/download/{pdb}.cif.gz", headers={"User-Agent": UA})
            data = urllib.request.urlopen(req, timeout=120).read()
            tmp = f"{CIF}/{pdb}.cif.gz.part"; open(tmp, "wb").write(data); os.replace(tmp, f"{CIF}/{pdb}.cif.gz"); break
        except Exception: time.sleep(5 * (attempt + 1))
print(f"CIF: kerak {len(need)}, yuklandi {sum(os.path.exists(f'{CIF}/{p}.cif.gz') for p in need)}", flush=True)

# 5) kirishlar (p7_seen_prep bilan bir xil: p2i build/poly_seq, R16, MSA xeshi)
src = open(f"{BASE}/scripts/p2i_inputs_full.py").read().split("rows, seen, man = [], set(), []")[0]
src = src.replace('os.makedirs(f"{OUT}/sites2", exist_ok=True)', "")
g = {"__name__": "p2i_head"}; exec(src, g); poly_seq, build = g["poly_seq"], g["build"]
M, SD, MAIN_MSA = f"{R44}/benchmark/msa", f"{R44}/benchmark/sites2", f"{BASE}/benchmark/msa"
groups, reps, bad, jobs = collections.defaultdict(list), [], collections.Counter(), []
grp = lambda c: "boshqa" if c == "LLP" else "oksid Cys/Met"
rows = []
for (acc, pos, code), (pdb, ch, rn, _c, rel, res) in sorted(best.items()):
    try: seq = poly_seq(pdb).get(ch) or []
    except Exception: seq = []
    mon = dict(seq).get(rn)
    if mon != code: bad[f"R16: nishonda {mon}"] += 1; continue
    out = [build(seq, rn, m)[0] for m in ("ncaa", "x", "canon", "canonx")]
    if None in out: bad["pozitsiya topilmadi"] += 1; continue
    site = f"{code}_{pdb}_{ch}_{rn}"; d = f"{SD}/{site}"; os.makedirs(d, exist_ok=True)
    for suf, s in zip(("", "_X", "_canon", "_canonX"), out): open(f"{d}/{site}{suf}.fasta", "w").write(f">{site}{suf}\n{s}\n")
    hh = hashlib.sha1(out[1].encode()).hexdigest()[:12]; groups[hh].append(site)
    if hh not in jobs:
        jobs.append(hh); open(f"{M}/{hh}.fasta", "w").write(f">{hh}\n{out[1]}\n")
        if os.path.exists(f"{MAIN_MSA}/{hh}.a3m") and not os.path.exists(f"{M}/{hh}.a3m"): shutil.copy(f"{MAIN_MSA}/{hh}.a3m", f"{M}/{hh}.a3m")
    reps.append(dict(site=site, pdb=pdb, chain=ch, res_num=str(rn), code=code, group=grp(code), chain_len=str(len(seq)), resol=str(res), acc=acc, unp_pos=str(pos)))
    rows.append(dict(site=site, pdb=pdb, chain=ch, res_num=rn, code=code, group=grp(code), release=rel, resol=res, acc=acc, unp_pos=pos,
                     chain_len=len(seq), le256=int(len(seq) <= 256), leak="clean", clean=1))
# R44b: yangi census da yo'q eski sayt papkalari sites2_dropped/ ga ko'chiriladi (p2j sites2 ni to'liq o'qiydi)
keep = {r["site"] for r in rows}
for d0 in sorted(os.listdir(SD)):
    if d0 not in keep:
        os.makedirs(f"{R44}/benchmark/sites2_dropped", exist_ok=True); shutil.move(f"{SD}/{d0}", f"{R44}/benchmark/sites2_dropped/{d0}"); print("  chiqarildi:", d0)
open(f"{M}/jobs.txt", "w").write("\n".join(jobs) + "\n")
json.dump(groups, open(f"{M}/groups2.json", "w"), indent=1)
json.dump(reps, open(f"{R44}/dataset/target_reps.json", "w"), indent=1)
cols = "site pdb chain res_num code group release resol acc unp_pos chain_len le256 leak clean".split()
with open(f"{R44}/dataset/holdout_sites.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")
byc = collections.Counter(r["code"] for r in rows); byp = collections.defaultdict(set)
for r in rows: byp["CSO+CSD+MHO" if r["code"] in ("CSO", "CSD", "MHO") else r["code"]].add(r["acc"])
L = [f"R44 census (oyna {LO}..{HI}, X-ray <= {MAXRES} A, tier-3 @ {LO}, asosiy kalitlarsiz)",
     f"vakil {len(best)} -> kirish yasalgan {len(rows)}; tashlangan: {dict(bad)}",
     "kod: " + ", ".join(f"{c} {n}" for c, n in sorted(byc.items())),
     "oqsil: " + ", ".join(f"{k} {len(v)}" for k, v in sorted(byp.items())),
     f"MSA: guruh {len(groups)}, asosiydan qayta ishlatilgan a3m {sum(os.path.exists(f'{M}/{h}.a3m') for h in groups)}, so'raladi {sum(not os.path.exists(f'{M}/{h}.a3m') for h in groups)}"]
open(f"{R44}/dataset/census_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L)); print("R44_CENSUS_DONE")
