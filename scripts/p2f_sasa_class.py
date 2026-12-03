#!/usr/bin/env python3
"""Bosqich B-8 — SASA (ko'milgan/sirtda) va kimyoviy sinf. Model kerak emas, GPU kerak emas.

NEGA (tashqi taqrizdan, 2026-11-22 — talqin xatosidan saqlaydi):
Oqsil ichiga KO'MILGAN modifikatsiya qo'shni qoldiqlar bilan qamalgan — model uning yo'nalishini
cho'ntak geometriyasidan hisoblay oladi. SIRTDAGI modifikatsiyaning esa eritmada bitta aniq
rotameri YO'Q; kristalldagi holatini ko'pincha qo'shni simmetrik molekula (crystal packing)
belgilaydi, va yakka zanjirni bashorat qilayotgan model buni **tamoyil jihatidan** bila olmaydi.
SASA ni tekshirmasdan "model 1.8 Å xato qildi" desak, taqrizchi haqli ravishda
"siz modelni kristallashish artefaktini topa olmaganlikda ayblayapsiz" deydi.

Ikkinchi o'lcham — KIMYOVIY SINF. "Oksidlangan Cys" bir jinsli emas:
  oxidation  CSO (sulfen) · CSD (sulfin) · OCS (sulfon) · MHO (Met sulfoksid)  <- haqiqiy oksidlanish
  adduct     CME, YCM, CAS, CAF  <- bufer/reagent qo'shilmasi (CME = beta-merkaptoetanol!)
  persulfide CSS
Ularni bitta qozonda medianlash noto'g'ri. Natijalar sinf bo'yicha va **kod bo'yicha makro-o'rtacha**
bilan beriladi (R11), aks holda eng ko'p sonli kod qolganlarini yutib yuboradi.

Chiqish: dataset/holdout_sites_annot.tsv (SASA, RSA, sinf ustunlari qo'shilgan)
"""
import os, gzip, collections, warnings
import numpy as np
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
RSA_CUT = 0.20          # RSA < 20% = ko'milgan (standart chegara)

# Gly-X-Gly tripeptiddagi maksimal ASA (Tien et al. 2013, theoretical) — ota qoldiq bo'yicha
MAXASA = dict(ALA=129, ARG=274, ASN=195, ASP=193, CYS=167, GLN=225, GLU=223, GLY=104,
              HIS=224, ILE=197, LEU=201, LYS=236, MET=224, PHE=240, PRO=159, SER=155,
              THR=172, TRP=285, TYR=263, VAL=174)
PARENT = dict(MHO="MET", CSO="CYS", CSD="CYS", OCS="CYS", CSX="CYS", CSS="CYS", CME="CYS",
              YCM="CYS", CAS="CYS", CAF="CYS", SEP="SER", TPO="THR", PTR="TYR", MLZ="LYS",
              M3L="LYS", MLY="LYS", ALY="LYS", KCX="LYS", LLP="LYS", HYP="PRO", CGU="GLU",
              PCA="GLN", HIC="HIS", YOF="TYR", PFF="PHE", FTR="TRP", MSE="MET")
CLASS = {}
for c in "CSO CSD OCS MHO".split(): CLASS[c] = "oxidation"
for c in "CME YCM CAS CAF".split(): CLASS[c] = "adduct"
CLASS["CSS"] = "persulfide"; CLASS["CSX"] = "oxidation?"
for c in "SEP TPO PTR".split(): CLASS[c] = "phospho"
for c in "MLY M3L MLZ".split(): CLASS[c] = "methyl"
CLASS["ALY"] = "acetyl"; CLASS["KCX"] = "carbamyl"; CLASS["MSE"] = "SeMet(control)"

rows = []
with open(f"{BASE}/dataset/holdout_sites.tsv") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    for l in f: rows.append(dict(zip(hdr, l.rstrip("\n").split("\t"))))
by_pdb = collections.defaultdict(list)
for r in rows: by_pdb[r["pdb"]].append(r)
print(f"sayt {len(rows)} · yozuv {len(by_pdb)}", flush=True)

sr = ShrakeRupley()
parser = MMCIFParser(QUIET=True)
done = 0
for pdb, rs in sorted(by_pdb.items()):
    f = os.path.join(CIF, f"{pdb}.cif.gz")
    if not os.path.exists(f):
        for r in rs: r["sasa"] = r["rsa"] = ""; r["buried"] = ""
        continue
    try:
        with gzip.open(f, "rt", errors="replace") as fh:
            st = parser.get_structure(pdb, fh)
        model = next(st.get_models())
        # ⚠ SASA faqat shu MODEL (biologik birlik emas) ustida: kristall qo'shnilar
        # hisobga olinmaydi. Ya'ni "sirtda" = shu zanjir+qo'shnilari ichida ochiq.
        sr.compute(model, level="R")
    except Exception as e:
        for r in rs: r["sasa"] = r["rsa"] = ""; r["buried"] = ""
        continue
    # R44b/blind audit (2026-12-03): Biopython qoldiqlari auth_seq_id bo'yicha; bizdagi res_num = label_seq_id. Avval auth==label deb faraz
    # qilinib, topilmasa shu koddagi BIRINCHI qoldiq olinardi (noto'g'ri qoldiq). Endi _atom_site dan aniq xarita, zaxira yo'q.
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    with gzip.open(f, "rt", errors="replace") as fh: dd = MMCIF2Dict(fh)
    amap = {}
    for c_, ls_, as_, ic_ in zip(dd["_atom_site.auth_asym_id"], dd["_atom_site.label_seq_id"], dd["_atom_site.auth_seq_id"], dd.get("_atom_site.pdbx_PDB_ins_code", ["?"] * len(dd["_atom_site.auth_asym_id"]))):
        if ls_ in (".", "?"): continue
        try: amap[(c_, int(ls_))] = (int(as_), " " if ic_ in ("?", ".") else ic_)
        except ValueError: pass
    for r in rs:
        r["sasa"] = r["rsa"] = ""; r["buried"] = ""
        try:
            ch = model[r["chain"]]
        except KeyError:
            continue
        key = amap.get((r["chain"], int(r["res_num"])))
        cand = None
        if key:
            for res in ch:
                if res.id[1] == key[0] and res.id[2] == key[1] and res.get_resname().strip() == r["code"]: cand = res; break
        if cand is None or not hasattr(cand, "sasa"): continue
        a = float(cand.sasa)
        mx = MAXASA.get(PARENT.get(r["code"], ""), 0)
        r["sasa"] = round(a, 1)
        if mx:
            rsa = a / mx
            r["rsa"] = round(rsa, 3)
            r["buried"] = int(rsa < RSA_CUT)
    done += 1
    if done % 100 == 0: print(f"  {done}/{len(by_pdb)}", flush=True)

for r in rows: r["chem_class"] = CLASS.get(r["code"], "other")
cols = hdr + ["sasa", "rsa", "buried", "chem_class"]
with open(f"{BASE}/dataset/holdout_sites_annot.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

def uniq(rs):
    u = set()
    for r in rs: u.add((r["acc"], r["unp_pos"], r["code"]) if r["acc"] else ("p", r["pdb"], r["chain"], r["code"]))
    return len(u)
main = [r for r in rows if r["clean"] == "1"]
L = [f"SASA hisoblangan: {sum(1 for r in rows if r['rsa'] != '')}/{len(rows)}",
     f"RSA chegarasi: < {RSA_CUT} = komilgan (buried)", "",
     "⚠ SASA faqat asimmetrik birlik modeli ustida — kristall qo'shnilari KIRMAYDI.",
     "  Ya'ni 'sirtda' = shu modelda ochiq; haqiqiy kristall kontaktini tekshirish uchun",
     "  biologik birlik/simmetriya kerak (preprintdan keyin).", "",
     "=== clean to'plam: kimyoviy sinf × ko'milganlik (mustaqil sayt) ===",
     f"{'sinf':16} {'jami':>5} {'komilgan':>10} {'sirtda':>7} {'SASA yoq':>10}"]
bycl = collections.defaultdict(list)
for r in main: bycl[r["chem_class"]].append(r)
for cl, rs in sorted(bycl.items(), key=lambda x: -uniq(x[1])):
    b = [r for r in rs if str(r["buried"]) == "1"]; e = [r for r in rs if str(r["buried"]) == "0"]
    n = [r for r in rs if str(r["buried"]) == ""]
    L.append(f"{cl:16} {uniq(rs):5} {uniq(b):10} {uniq(e):7} {uniq(n):10}")
L += ["", "=== clean to'plam: kod bo'yicha (mustaqil sayt) ===",
      f"{'kod':6} {'sinf':14} {'jami':>5} {'komilgan':>10} {'sirtda':>7}"]
byc = collections.defaultdict(list)
for r in main: byc[r["code"]].append(r)
for c, rs in sorted(byc.items(), key=lambda x: -uniq(x[1])):
    if uniq(rs) < 2: continue
    b = [r for r in rs if str(r["buried"]) == "1"]; e = [r for r in rs if str(r["buried"]) == "0"]
    L.append(f"{c:6} {CLASS.get(c,'other'):14} {uniq(rs):5} {uniq(b):10} {uniq(e):7}")
open(f"{BASE}/dataset/sasa_summary.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L), flush=True)
print("SASA_DONE", flush=True)
