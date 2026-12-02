#!/usr/bin/env python3
"""Phase 0e — bashorat kirishlarini yasash.
Har tasdiqlangan sayt uchun modifikatsiyalangan strukturaning TO'LIQ entity ketma-ketligini
_pdbx_poly_seq_scheme dan quradi (kuzatilmagan qoldiqlar ham kiradi) va RareFold talab qilgan
ikki FASTA ni yozadi:
  <id>.fasta    — NCAA uch harfli kod bilan, defis orqali:  ...K-SEP-I...
  <id>_X.fasta  — NCAA o'rnida X (HHblits MSA qidiruvi uchun)
Qo'shimcha: kanonik nazorat (NCAA -> ota-qoldiq) — "model modifikatsiyani sezadimi?" testi uchun.
Chiqish: benchmark/sites/<site_id>/ va benchmark/manifest.tsv
"""
import os, gzip, sys, collections
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
CIF, OUT = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif"), f"{BASE}/benchmark"
CODES = set("MHO CSO CSD OCS CSX CSS CME YCM SEP TPO PTR MLZ M3L MLY ALY HYP KCX CGU PCA LLP HIC YOF PFF FTR CAS CAF CMH".split())
PARENT = dict(MHO="MET", CSO="CYS", CSD="CYS", OCS="CYS", CSX="CYS", CSS="CYS", CME="CYS", YCM="CYS",
              SEP="SER", TPO="THR", PTR="TYR", MLZ="LYS", M3L="LYS", MLY="LYS", ALY="LYS", KCX="LYS",
              LLP="LYS", HYP="PRO", CGU="GLU", PCA="GLN", HIC="HIS", YOF="TYR", PFF="PHE", FTR="TRP",
              CAS="CYS", CAF="CYS", CMH="CYS")
THREE2ONE = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G", HIS="H",
                 ILE="I", LEU="L", LYS="K", MET="M", PHE="F", PRO="P", SER="S", THR="T", TRP="W",
                 TYR="Y", VAL="V")
os.makedirs(f"{OUT}/sites2", exist_ok=True)

def poly_seq(pdb):
    """auth_chain -> [(label_seq_id:int, mon_id:str)] (entity ketma-ketligi tartibida)"""
    f = os.path.join(CIF, f"{pdb}.cif.gz")
    with gzip.open(f, "rt", errors="replace") as fh: d = MMCIF2Dict(fh)
    keys = ("_pdbx_poly_seq_scheme.pdb_strand_id", "_pdbx_poly_seq_scheme.seq_id",
            "_pdbx_poly_seq_scheme.mon_id", "_pdbx_poly_seq_scheme.asym_id")
    if not all(k in d for k in keys): return {}
    ch, sq, mon, asym = (d[k] if isinstance(d[k], list) else [d[k]] for k in keys)
    out = collections.defaultdict(list)
    for c, s, m, a in zip(ch, sq, mon, asym):
        try: out[c].append((int(s), m))
        except ValueError: pass
    # ⚠ MIKROHETEROGENLIK: ba'zi yozuvlarda bitta seq_id da IKKI monomer bo'ladi — kristallda
    # modifikatsiyalangan va modifikatsiyasiz variant birga modellashtirilgan (masalan 9h17 B 53:
    # KCX va LYS). Dedupe bo'lmasa ketma-ketlik bir qoldiqqa uzun chiqadi va model kirishiga
    # '-LYS-' kabi yaroqsiz "NCAA kodi" tushadi (2026-11-21 da topilgan; 212 saytdan 1 tasi).
    # Qoida: har seq_id uchun bitta monomer — agar variantlardan biri bizning 29 kodimizda bo'lsa
    # shuni olamiz (sayt aynan shu modifikatsiya uchun tanlangan), aks holda birinchisini.
    for c in out:
        best = {}
        for sid, m in out[c]:
            if sid not in best or (m in CODES and best[sid] not in CODES):
                best[sid] = m
        out[c] = sorted(best.items())
    return out

def build(seq, target_seq_id, mode):
    """mode: 'ncaa' | 'x' | 'canon' | 'canonx'.

    To'rt fayl kerak, chunki RareFold ikki xil kirish oladi: MSA FEATURES uchun oddiy
    ketma-ketlik (NCAA lar 'X'), MODEL uchun uch harfli kodli ketma-ketlik.
      ncaa   -> model kirishi, MODIFIKATSIYA e'lon qilingan   (nishon '-CSO-')
      x      -> features kirishi, mod uchun                   (nishon va boshqa NCAA lar 'X')
      canon  -> model kirishi, NAZORAT                        (nishon ota-qoldiq harfi, boshqa NCAA lar '-KOD-')
      canonx -> features kirishi, nazorat uchun               (nishon OTA-QOLDIQ HARFI, boshqa NCAA lar 'X')

    ⚠ 'canonx' 2026-11-21 pilotida qo'shildi. Avval nazorat uchun 'canon' fayli to'g'ridan-to'g'ri
    make_msa_seq_feats.py ga berilgan edi va u uch harfli kodlardagi '-' ni ko'rib
    `ValueError: Invalid character in the sequence: -` bergan. Zanjirida boshqa NCAA bor
    114/212 saytda nazorat shu sababli ishlamagan bo'lardi.

    Dizayn tanlovi (ataylab): nazoratda FAQAT NISHON o'zgaradi, zanjirdagi boshqa NCAA lar
    e'lon qilingan holda qoladi. Shunda mod va canon o'rtasidagi yagona farq — nishon qoldiqning
    identligi; MSA ham ikkisida bir xil a3m dan keladi."""
    parts, hit, other_ncaa, unsupported = [], False, 0, 0
    for sid, mon in seq:
        is_t = (sid == target_seq_id)
        if is_t: hit = True
        if mode in ("x", "canonx"):
            if is_t and mode == "canonx":
                parts.append(THREE2ONE.get(PARENT.get(mon, ""), "X"))
            else:
                parts.append("X" if (mon in CODES or mon not in THREE2ONE) else THREE2ONE[mon])
                if not is_t and mon in CODES: other_ncaa += 1
            continue
        if is_t:
            parts.append(f"-{mon}-" if mode == "ncaa" else THREE2ONE.get(PARENT.get(mon, ""), "X"))
        elif mon in CODES:
            parts.append(f"-{mon}-"); other_ncaa += 1
        elif mon in THREE2ONE:
            parts.append(THREE2ONE[mon])
        else:
            parts.append("X"); unsupported += 1
    return (("".join(parts), other_ncaa, unsupported) if hit else (None, other_ncaa, unsupported))

rows, seen, man = [], set(), []
# ⚠ MANBA: matched-pair to'plami emas, TO'LIQ HOLD-OUT ning clean vakillari (R5 dan keyin
# joylashtirish tahliliga WT juftlik kerak emas — taqriz javobi §3).
import json
for r in json.load(open(f"{BASE}/dataset/target_reps.json")):
    rows.append(dict(mod_pdb=r["pdb"], mod_chain=r["chain"], mod_res=str(r["res_num"]), code=r["code"],
                     acc=r.get("acc",""), unp_pos=str(r.get("unp_pos","")), parent=""))
cache = {}
for r in rows:
    key = (r["acc"], r["unp_pos"], r["code"])
    if key in seen and r["acc"]: continue
    seen.add(key)
    pdb, ch, rn, code = r["mod_pdb"], r["mod_chain"], int(r["mod_res"]), r["code"]
    if pdb not in cache:
        try: cache[pdb] = poly_seq(pdb)
        except Exception as e: cache[pdb] = {}; print("CIF XATO", pdb, str(e)[:60])
    seq = cache[pdb].get(ch) or []
    if not seq: man.append(dict(site="", pdb=pdb, chain=ch, code=code, n="", res_num=rn, other_ncaa=0, unsupported=0, status="poly_seq yo'q")); continue
    (f3, other, unsup), (fx, _, _), (fc, _, _), (fcx, _, _) = (
        build(seq, rn, "ncaa"), build(seq, rn, "x"), build(seq, rn, "canon"), build(seq, rn, "canonx"))
    if f3 is None: man.append(dict(site="", pdb=pdb, chain=ch, code=code, n=len(seq), res_num=rn, other_ncaa=0, unsupported=0, status="pozitsiya topilmadi")); continue
    site = f"{code}_{pdb}_{ch}_{rn}"
    dd = f"{OUT}/sites2/{site}"; os.makedirs(dd, exist_ok=True)
    open(f"{dd}/{site}.fasta", "w").write(f">{site}\n{f3}\n")
    open(f"{dd}/{site}_X.fasta", "w").write(f">{site}\n{fx}\n")
    open(f"{dd}/{site}_canon.fasta", "w").write(f">{site}_canon\n{fc}\n")
    open(f"{dd}/{site}_canonX.fasta", "w").write(f">{site}_canonX\n{fcx}\n")
    man.append(dict(site=site, pdb=pdb, chain=ch, code=code, n=len(seq), res_num=rn,
                    other_ncaa=other, unsupported=unsup, status="OK"))
cols = "site pdb chain code n res_num other_ncaa unsupported status".split()
with open(f"{OUT}/manifest2.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for m in man: o.write("\t".join(str(m[c]) for c in cols) + "\n")
ok = [m for m in man if m["status"] == "OK"]
ln = sorted(m["n"] for m in ok)
def pc(p): return ln[int(len(ln)*p)] if ln else 0
L = [f"sayt (unikal)\t{len(seen)}", f"kirish yasalgan\t{len(ok)}",
     f"muammoli\t{len(man)-len(ok)}", "",
     f"zanjir uzunligi: min {ln[0] if ln else 0} · median {pc(0.5)} · p75 {pc(0.75)} · p90 {pc(0.9)} · max {ln[-1] if ln else 0}",
     f"<=300 qoldiq\t{sum(1 for x in ln if x<=300)}", f"<=400\t{sum(1 for x in ln if x<=400)}",
     f"<=600\t{sum(1 for x in ln if x<=600)}", f">600\t{sum(1 for x in ln if x>600)}", "",
     "kod\tsayt (kirish yasalgan)"]
bc = collections.Counter(m["code"] for m in ok)
L += [f"{c}\t{n}" for c, n in bc.most_common()]
L += ["", f"zanjirida BOSHQA NCAA ham bor sayt\t{sum(1 for m in ok if m.get('other_ncaa'))}",
      f"qo'llab-quvvatlanmaydigan qoldiq (X) bor sayt\t{sum(1 for m in ok if m.get('unsupported'))}"]
open(f"{OUT}/inputs_counts.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L))
print("INPUTS_DONE")
