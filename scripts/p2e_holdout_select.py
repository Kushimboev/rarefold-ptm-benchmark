#!/usr/bin/env python3
"""Bosqich B-7 — JOYLASHTIRISH benchmarki uchun yakuniy sayt ro'yxati.

NEGA BU KERAK: 212 ta sayt `matched pair` talabidan kelgan — har sayt uchun WT juftlik
bo'lishi shart edi, chunki markaziy figura Δ (WT→mod) ga asoslangandi. R5 o'sha figurani
yordamchi darajaga tushirdi (Δ shovqin polida, signal yo'q). Joylashtirish tahliliga
(R2c/R6 — maqolaning yangi o'qi) WT juftlik KERAK EMAS.

Shu sababli nishon to'plam to'liq hold-out dan qayta quriladi va ikki majburiy filtr
qo'llanadi (ikkalasi ham tashqi taqrizdan keldi va qabul qilindi):

  R7  — zanjir uzunligi. Mualliflarning o'z bayonoti (RareFoldGPCR preprinti, 3-bet):
        "RareFold, originally trained on proteins limited to 256 residues, has limited
        performance on larger structures such as GPCRs."
        ⇒ natijalar ≤256 / 257–600 / >600 kesimida beriladi; asosiy taqqoslash ≤256 da.
  TIER-3 leakage — aynan shu modifikatsiya, aynan shu UniProt saytda, cutoff'dan OLDIN
        PDB da bormi. Sana cutoff'i yetarli emas: 212 saytning 88% ida o'sha OQSILNING
        eski yozuvi bor. Muhimi — modelning shu MODIFIKATSIYALANGAN konformatsiyani
        yodlab olgani, shuning uchun hukm shu daraja bo'yicha chiqariladi.

Chiqish: dataset/holdout_sites.tsv (har sayt uchun ikkala bayroq) + counts
"""
import os, gzip, collections, json, urllib.request, time

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
SIFTS = os.environ.get("RFPTM_SIFTS", "/home/md/rarefold_db/sifts/uniprot_segments_observed.tsv.gz")
CUT = 20250701
MAXRES = 2.0
UA = "RareFoldPTM-benchmark/0.1"
OX = set("CSO CSD CSS OCS CSX CME YCM CAS CAF MHO".split())
PH = set("SEP TPO PTR".split()); ML = set("MLY M3L MLZ ALY".split())
def grp(c): return "oksid Cys/Met" if c in OX else ("fosfo" if c in PH else ("metil/atsetil" if c in ML else "boshqa"))

# ---------- 1. barcha modifikatsiyalangan qoldiqlar ----------
allres = []   # (pdb, chain, res_num, code, release, resol)
with open(f"{BASE}/dataset/residues.tsv") as f:
    h = f.readline().rstrip("\n").split("\t")
    for l in f:
        r = dict(zip(h, l.rstrip("\n").split("\t")))
        try: rel = int(r["release"]); res = float(r["res"])
        except (ValueError, KeyError): continue
        allres.append((r["pdb_id"], r["chain"], int(r["res_num"]), r["code"], rel, res))
print(f"residues.tsv: {len(allres)} qoldiq", flush=True)

holdout = [x for x in allres if x[5] <= MAXRES and x[4] >= CUT]
print(f"hold-out (res<={MAXRES}, relize>={CUT}): {len(holdout)} qoldiq, "
      f"{len({x[0] for x in holdout})} yozuv", flush=True)

# ---------- 2. SIFTS: (pdb,chain,res_num) -> (acc, unp_pos) ----------
seg = collections.defaultdict(list)
with gzip.open(SIFTS, "rt", errors="replace") as f:
    for line in f:
        if line.startswith("#") or line.startswith("PDB\t"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9: continue
        try: rb, re_, sb, se = int(p[3]), int(p[4]), int(p[7]), int(p[8])
        except ValueError: continue
        seg[(p[0].lower(), p[1])].append((p[2], rb, re_, sb, se))
print(f"SIFTS: {len(seg)} zanjir", flush=True)

def to_unp(pdb, ch, rn):
    for acc, rb, re_, sb, se in seg.get((pdb, ch), []):
        if rb <= rn <= re_:
            return acc, sb + (rn - rb)
    return None, None

# ---------- 3. TIER-3: (acc,pos,code) cutoff'dan oldin bormi ----------
pre_sites = set()
for pdb, ch, rn, code, rel, res in allres:
    if rel >= CUT: continue
    acc, pos = to_unp(pdb, ch, rn)
    if acc: pre_sites.add((acc, pos, code))
print(f"cutoff'dan oldingi (acc,pos,code) saytlar: {len(pre_sites)}", flush=True)

# ---------- 4. zanjir uzunligi (PDBe molecules API, batch) ----------
pdbs = sorted({x[0] for x in holdout})
lens = {}   # (pdb, chain) -> length
API = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/molecules/"
cache_f = f"{BASE}/dataset/chain_lengths.json"
if os.path.exists(cache_f):
    lens = {tuple(k.split("|")): v for k, v in json.load(open(cache_f)).items()}
    print(f"uzunliklar keshdan: {len(lens)}", flush=True)
else:
    B = 200
    for i in range(0, len(pdbs), B):
        chunk = pdbs[i:i+B]
        for attempt in range(4):
            try:
                req = urllib.request.Request(API, data=",".join(chunk).encode(),
                                             headers={"User-Agent": UA,
                                                      "Content-Type": "application/x-www-form-urlencoded"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    d = json.loads(r.read().decode())
                for pdb, mols in d.items():
                    for m in mols:
                        if m.get("molecule_type", "").lower().find("polypeptide") < 0: continue
                        n = m.get("length") or len(m.get("sequence") or "")
                        for c in (m.get("in_chains") or []):
                            lens[(pdb.lower(), c)] = n
                break
            except Exception:
                time.sleep(5 * (attempt + 1))
        print(f"  uzunlik {min(i+B,len(pdbs))}/{len(pdbs)}", flush=True)
    json.dump({f"{k[0]}|{k[1]}": v for k, v in lens.items()}, open(cache_f, "w"))

# ---------- 5. yakuniy ro'yxat ----------
rows = []
for pdb, ch, rn, code, rel, res in holdout:
    acc, pos = to_unp(pdb, ch, rn)
    n = lens.get((pdb, ch))
    # ⚠ UCH HOLAT, ikki emas. Avval `clean = (tier3==0)` edi va UniProt mapping YO'Q bo'lgan
    # qoldiqlar avtomatik "toza" bo'lib qolardi — bu NOTO'G'RI: mapping yo'q = NOMA'LUM.
    # 546 qoldiqda mapping yo'q (ko'pi sintetik peptidlar, masalan kollagen HYP takrorlari),
    # va ularni "toza" deb hisoblash asosiy to'plamni soxta kattalashtirardi (2026-11-22 da topildi).
    if not acc:
        leak = "unknown"
    elif (acc, pos, code) in pre_sites:
        leak = "seen"
    else:
        leak = "clean"
    rows.append(dict(site=f"{code}_{pdb}_{ch}_{rn}", pdb=pdb, chain=ch, res_num=rn, code=code,
                     group=grp(code), release=rel, resol=res, acc=acc or "", unp_pos=pos or "",
                     chain_len=n if n else "", le256=int(bool(n) and n <= 256),
                     leak=leak, clean=int(leak == "clean")))
cols = "site pdb chain res_num code group release resol acc unp_pos chain_len le256 leak clean".split()
with open(f"{BASE}/dataset/holdout_sites.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")

# ---------- 6. hisobot ----------
def uniq(rs):
    """Mustaqil kuzatuvlar soni: unikal UniProt sayt; mapping yo'q bo'lsa unikal (pdb,chain)."""
    u = set()
    for r in rs:
        u.add((r["acc"], r["unp_pos"], r["code"]) if r["acc"] else ("pdb", r["pdb"], r["chain"], r["code"]))
    return len(u)

lk = collections.Counter(r["leak"] for r in rows)
L = [f"hold-out qoldiq: {len(rows)} ({len({r['pdb'] for r in rows})} yozuv)",
     f"UniProt mapping: topilgan {sum(1 for r in rows if r['acc'])} · yo'q {sum(1 for r in rows if not r['acc'])}",
     f"zanjir uzunligi topilgan: {sum(1 for r in rows if r['chain_len'] != '')}",
     f"leakage holati: clean {lk['clean']} · seen {lk['seen']} · unknown {lk['unknown']}", "",
     "⚠ 'unknown' = UniProt mapping yo'q ⇒ leakage ANIQLAB BO'LMAYDI. Bular asosiy to'plamga",
     "  KIRMAYDI (avval xato bilan 'toza' deb hisoblanardi).",
     "⚠ 'uniq' ustuni = mustaqil kuzatuv soni (unikal UniProt sayt). Qoldiq soni aldaydi:",
     "  masalan HYP da 167 qoldiq bor, lekin ular 6 ta kollagen peptididan (median uzunlik 26).", "",
     f"{'guruh':16} {'qoldiq':>7} {'uniq':>6} {'<=256':>7} {'clean':>7} {'IKKISI':>7} {'uniq!':>6}", "-" * 62]
for g in ["oksid Cys/Met", "fosfo", "metil/atsetil", "boshqa"]:
    sub = [r for r in rows if r["group"] == g]
    if not sub: continue
    both = [r for r in sub if r["le256"] and r["clean"]]
    L.append(f"{g:16} {len(sub):7} {uniq(sub):6} {sum(r['le256'] for r in sub):7} "
             f"{sum(r['clean'] for r in sub):7} {len(both):7} {uniq(both):6}")
allboth = [r for r in rows if r["le256"] and r["clean"]]
L.append(f"{'HAMMASI':16} {len(rows):7} {uniq(rows):6} {sum(r['le256'] for r in rows):7} "
         f"{sum(r['clean'] for r in rows):7} {len(allboth):7} {uniq(allboth):6}")
L += ["", f"{'kod':6} {'qoldiq':>7} {'<=256':>7} {'clean':>7} {'IKKISI':>7} {'uniq!':>6} {'yozuv!':>7}"]
bc = collections.defaultdict(list)
for r in rows: bc[r["code"]].append(r)
for c, rs in sorted(bc.items(), key=lambda x: -len(x[1])):
    both = [r for r in rs if r["le256"] and r["clean"]]
    L.append(f"{c:6} {len(rs):7} {sum(r['le256'] for r in rs):7} {sum(r['clean'] for r in rs):7} "
             f"{len(both):7} {uniq(both):6} {len({r['pdb'] for r in both}):7}")
L += ["", "⚠ 'IKKISI' ustuni = R7 (<=256) VA tier-3-toza — asosiy taqqoslash shu to'plamda.",
      "   Qolgan saytlar tashlanmaydi: ular alohida qatlam sifatida hisobot qilinadi,",
      "   shunda uzunlik effekti va leakage effekti alohida ko'rinadi."]
open(f"{BASE}/dataset/holdout_counts.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L), flush=True)
print("HOLDOUT_SELECT_DONE", flush=True)
