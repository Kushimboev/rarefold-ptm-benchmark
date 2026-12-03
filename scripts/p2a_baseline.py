#!/usr/bin/env python3
"""Bosqich B-2 — TRIVIAL BASELINE (R2 ning nol gipotezasi). Model KERAK EMAS, GPU KERAK EMAS.

SAVOL: hech qanday model ishlatmasdan — faqat (a) eksperimental backbone va (b) qoldiq turini
bilgan holda — modifikatsiyalangan yon zanjirni qanchalik to'g'ri joylash mumkin?
Bu R2 uchun zarur: "model shu baseline'dan >= 0.3 A yaxshi bo'lmasa, model NCAA uchun
qo'shimcha qiymat bermaydi" degan xulosani faqat shu raqam bilan yozish mumkin.

USUL
  1. Lokal backbone ramkasi: markaz CA; e1 = norm(N-CA); e2 = norm(C-CA ning e1 ga ortogonal qismi);
     e3 = e1 x e2. Yon zanjir atomlari shu ramkada ifodalanadi => backbone superpoziciyasi shart emas.
  2. Har modifikatsiya kodi uchun KUTUBXONA: res <= 2.0 A va relize < 2025-07-01 bo'lgan
     strukturalardan olingan konformatsiyalar (lokal CIF bor bo'lganlar).
     ⚠ HALOLLIK: kutubxona faqat cutoff'dan OLDINGI strukturalardan — ya'ni baseline'ga berilgan
     ma'lumot modelga berilganidan ko'p emas. Nishonning o'z PDB yozuvi va o'sha UniProt saytining
     boshqa yozuvlari ham chiqarib tashlanadi (noise_sites.tsv + pairs_verified wt_pdb bo'yicha).
  3. Ikki o'lchov:
       medoid — kutubxonaning markaziy a'zosi (boshqalarga o'rtacha RMSD'si eng kichik) =>
                "bitta rotamer" baseline, modelsiz real erishiladigan natija.
       oracle — kutubxonadagi ENG YAXSHI a'zo (nishonni bilgan holda tanlangan) =>
                rotamer-kutubxona usullari uchun QUYI chegara (model bundan yaxshi bo'lsa,
                u haqiqatan geometriyani hisoblayapti, kutubxonadan ko'chirmayapti).
  ⚠ SUPERPOZICIYA KONVENSIYASI: bu yerda yon zanjir NISHONNING O'Z backbone ramkasiga qo'yiladi
     (N,CA,C bilan aniq moslashtirilgan), chunki baseline backbone'ni bashorat qilmaydi — u berilgan.
     Shovqin poli (noise_floor) esa ikki TURLI strukturani +-5 qoldiqli backbone oynasi bo'yicha
     moslashtiradi. Ikki konvensiya farqi kichik (oyna backbone RMSD medianasi 0.11 A), lekin
     maqolada aytilishi kerak. Model bashoratlari shovqin poli bilan bir xil (oyna) usulda o'lchanadi.
  4. RMSD umumiy atom nomlari bo'yicha; alohida ustunda faqat KANONIK OTA qoldiqning atomlari
     (masalan CSO uchun CYS: CB, SG) — "model hech bo'lmasa ota qoldiqni to'g'ri joylaydimi?"

Chiqish: benchmark/baseline_trivial.tsv · benchmark/baseline_summary.txt
"""
import os, sys, gzip, math, collections, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geom_common as G
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
CIF  = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
OUT  = f"{BASE}/benchmark"
BB   = {"N", "CA", "C", "O", "OXT"}
GAMMA = ["CG", "CG1", "OG", "OG1", "SG", "CG2"]
CUTOFF = int(os.environ.get("P2A_CUTOFF", "20250701"))   # hold-out sanasi (REJA §3); R44a: P2A_CUTOFF=20240102 (takrorlash oynasidan oldingi kutubxona)
MAXRES = 2.0
LIBCAP = 120               # kod bo'yicha kutubxona a'zolari chegarasi (tezlik uchun)
random.seed(0)

# kanonik qoldiqlarning yon zanjir atomlari (backbone'siz)
PARENT_SC = {
 "ALA":"CB", "ARG":"CB CG CD NE CZ NH1 NH2", "ASN":"CB CG OD1 ND2", "ASP":"CB CG OD1 OD2",
 "CYS":"CB SG", "GLN":"CB CG CD OE1 NE2", "GLU":"CB CG CD OE1 OE2", "GLY":"",
 "HIS":"CB CG ND1 CD2 CE1 NE2", "ILE":"CB CG1 CG2 CD1", "LEU":"CB CG CD1 CD2",
 "LYS":"CB CG CD CE NZ", "MET":"CB CG SD CE", "PHE":"CB CG CD1 CD2 CE1 CE2 CZ",
 "PRO":"CB CG CD", "SER":"CB OG", "THR":"CB OG1 CG2",
 "TRP":"CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2", "TYR":"CB CG CD1 CD2 CE1 CE2 CZ OH",
 "VAL":"CB CG1 CG2",
}
PARENT_SC = {k: set(v.split()) for k, v in PARENT_SC.items()}

# ---------- CIF ----------
def read_cif(pdb):
    with gzip.open(os.path.join(CIF, f"{pdb}.cif.gz"), "rt", errors="replace") as fh:
        d = MMCIF2Dict(fh)
    need = ["_atom_site.auth_asym_id", "_atom_site.label_seq_id", "_atom_site.label_atom_id",
            "_atom_site.label_comp_id", "_atom_site.Cartn_x", "_atom_site.Cartn_y",
            "_atom_site.Cartn_z", "_atom_site.occupancy", "_atom_site.label_alt_id"]
    if not all(k in d for k in need): return {}, {}
    cols = [d[k] if isinstance(d[k], list) else [d[k]] for k in need]
    at = collections.defaultdict(dict); comp = {}
    for ch, ls, an, cm, x, y, z, oc, alt in zip(*cols):
        if ls in (".", "?"): continue
        if alt not in (".", "?", "A"): continue
        try: key = (ch, int(ls)); xyz = np.array([float(x), float(y), float(z)])
        except ValueError: continue
        at[key][an] = xyz
        comp[key] = cm
    return at, comp

cache = collections.OrderedDict()
def get(pdb):
    if pdb in cache:
        cache.move_to_end(pdb); return cache[pdb]
    if not os.path.exists(os.path.join(CIF, f"{pdb}.cif.gz")): return None
    try: v = read_cif(pdb)
    except Exception: v = ({}, {})
    cache[pdb] = v
    if len(cache) > 120: cache.popitem(last=False)
    return v

# ---------- geometriya ----------
def frame(res):
    """Lokal ortonormal ramka (markaz CA). Qaytaradi (CA, 3x3 bazis) yoki None."""
    if not all(a in res for a in ("N", "CA", "C")): return None
    ca = res["CA"]
    v1 = res["N"] - ca; n1 = np.linalg.norm(v1)
    if n1 < 1e-6: return None
    e1 = v1 / n1
    v2 = res["C"] - ca
    v2 = v2 - np.dot(v2, e1) * e1; n2 = np.linalg.norm(v2)
    if n2 < 1e-6: return None
    e2 = v2 / n2
    e3 = np.cross(e1, e2)
    return ca, np.vstack([e1, e2, e3])

def local(res):
    """Yon zanjir atomlari lokal ramkada (umumiy moduldan)."""
    return G.local_sc(res)

_CUR_CODE = [None]   # joriy modifikatsiya kodi (simmetriya guruhini tanlash uchun)

def rmsd(A, B, names=None):
    """SIMMETRIYA-TUZATILGAN RMSD (R6a): kimyoviy ekvivalent atomlar bo'yicha minimal.
    Busiz OD1/OD2 o'rni almashgan TO'G'RI konformatsiyaga 1.5-2.5 A soxta xato yoziladi."""
    return G.sym_rmsd(A, B, _CUR_CODE[0] or "", names)

def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n; w = b2 - np.dot(b2, b1n) * b1n
    nv, nw = np.linalg.norm(v), np.linalg.norm(w)
    if nv < 1e-6 or nw < 1e-6: return None
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w) / (nv * nw), np.dot(v, w) / (nv * nw)))

def chi1_of(res):
    for g in GAMMA:
        if all(a in res for a in ("N", "CA", "CB")) and g in res:
            return dihedral(res["N"], res["CA"], res["CB"], res[g])
    return None

# ---------- nishon saytlar (212 unikal) ----------
targets = {}
with open(f"{BASE}/dataset/pairs_verified.tsv") as f:
    h = f.readline().rstrip("\n").split("\t")
    for line in f:
        r = dict(zip(h, line.rstrip("\n").split("\t")))
        sid = f"{r['code']}_{r['mod_pdb']}_{r['mod_chain']}_{r['mod_res']}"
        t = targets.setdefault(sid, dict(r, wt_pdbs=set()))
        t["wt_pdbs"].add(r["wt_pdb"])
print(f"nishon sayt: {len(targets)}", flush=True)
# 2026-12-02 (3-raund): avval baseline pairs_verified dagi 212 saytda hisoblangan (yakuniy 176 bilan 49 tasi umumiy).
# P2A_TARGETS=holdout (sukut) -> yakuniy 176 hold-out saytning o'zida; P2A_TARGETS=pairs -> eski 212 sayt, chiqish *_pairs fayllarga.
TMODE = os.environ.get("P2A_TARGETS", "holdout")   # 2026-12-02: sukut = yakuniy hold-out saytlar; eski usul P2A_TARGETS=pairs
SUF = "" if TMODE in ("holdout", "verified") else "_pairs"
if TMODE in ("holdout", "verified"):
    # R44b: "verified" — saytlar target_verify.tsv dan (ok=1), p5 dan OLDIN yurishi uchun (r44 bazasi); "holdout" — avvalgidek
    fin = ({l.split("\t")[0] for l in open(f"{BASE}/benchmark/results_boltz_s5.tsv").read().splitlines()[1:]} if TMODE == "holdout" else
           {l.split("\t")[0] for l in open(f"{BASE}/benchmark/target_verify.tsv").read().splitlines()[1:] if l.split("\t")[1] == "1"})
    targets = {}
    with open(f"{BASE}/dataset/holdout_sites_annot.tsv") as f:
        h = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(h, line.rstrip("\n").split("\t")))
            if r["site"] not in fin: continue
            targets[r["site"]] = dict(code=r["code"], parent=G.PARENT.get(r["code"], ""), mod_pdb=r["pdb"], mod_chain=r["chain"],
                                      mod_res=r["res_num"], acc=r["acc"], unp_pos=r["unp_pos"], wt_pdbs=set())
    print(f"nishon sayt (holdout): {len(targets)}", flush=True)

# o'sha UniProt saytining boshqa PDB yozuvlari (leakage uchun chiqariladi)
same_site = collections.defaultdict(set)
with open(f"{BASE}/dataset/noise_sites.tsv") as f:
    f.readline()
    for line in f:
        acc, pos, code, pdbs = line.rstrip("\n").split("\t")
        same_site[(acc, pos, code)] |= set(pdbs.split(","))

# ---------- kutubxona poolи ----------
have = {f[:-7] for f in os.listdir(CIF) if f.endswith(".cif.gz")}
tgt_pdbs = {t["mod_pdb"] for t in targets.values()}
codes = sorted({t["code"] for t in targets.values()})
pool = collections.defaultdict(list)       # kod -> [(res_float, pdb, chain, resnum)]
with open(f"{BASE}/dataset/residues.tsv") as f:
    h = f.readline().rstrip("\n").split("\t")
    for line in f:
        r = dict(zip(h, line.rstrip("\n").split("\t")))
        if r["code"] not in codes: continue
        if r["pdb_id"] not in have or r["pdb_id"] in tgt_pdbs: continue
        try:
            if float(r["res"]) > MAXRES: continue
            if int(r["release"]) >= CUTOFF: continue
        except ValueError: continue
        pool[r["code"]].append((float(r["res"]), r["pdb_id"], r.get("auth_chain") or r["chain"], int(r["res_num"])))   # blind audit 2026-12-03: read_cif auth_asym_id bo'yicha

# kod bo'yicha eng yaxshi rezolyutsiyadan LIBCAP ta
LIB = {}
EXPECT = {}   # kod -> kutilgan atom to'plami
for c in codes:
    _CUR_CODE[0] = c
    cand = sorted(pool.get(c, []))[: LIBCAP * 3]
    random.shuffle(cand)
    seen_pdb = collections.Counter(); sel = []
    for item in sorted(cand, key=lambda x: x[0]):          # rezolyutsiya bo'yicha
        if seen_pdb[item[1]] >= 3: continue                # bir yozuvdan ko'pi bilan 3 ta
        sel.append(item); seen_pdb[item[1]] += 1
        if len(sel) >= LIBCAP: break
    conf = []
    for resol, pdb, ch, rn in sel:
        g = get(pdb)
        if not g: continue
        res = g[0].get((ch, rn))
        if not res: continue
        if g[1].get((ch, rn)) != c: continue               # qoldiq nomi tasdiqlansin
        L = local(res)
        if L and len(L) >= 2:
            conf.append(dict(pdb=pdb, chain=ch, rn=rn, resol=resol, loc=L, chi1=chi1_of(res)))
    # ⚠ TO'LIQLIK FILTRI (2026-11-22 da topilgan xato): medoid "boshqalarga o'rtacha RMSD'si
    # eng kichik a'zo" deb tanlanadi, RMSD esa UMUMIY atomlar bo'yicha hisoblanadi. Atomi
    # yetishmaydigan konformatsiya kamroq atomda solishtiriladi, RMSD'si sun'iy kichik chiqadi
    # va MEDOID BO'LIB G'OLIB KELADI. Natijada medoid baseline'i tizimli ravishda nuqsonli
    # konformatsiyalarni tanlardi va qo'shilgan atomlar bo'yicha umuman o'lchab bo'lmasdi
    # (CSO da 34/34 saytda n_added=0). Yechim: kodning kutilgan atom to'plamini a'zolarning
    # >=70% ida uchraydigan atomlar deb olamiz va to'liq bo'lmagan a'zolarni chiqaramiz.
    if conf:
        cnt = collections.Counter(a for x in conf for a in x["loc"])
        need = {a for a, n in cnt.items() if n >= 0.7 * len(conf)}
        full = [x for x in conf if need <= set(x["loc"])]
        dropped = len(conf) - len(full)
        if full: conf = full
        EXPECT[c] = need
    else:
        dropped = 0; EXPECT[c] = set()
    LIB[c] = conf
    print(f"  kutubxona {c}: {len(conf)} konformatsiya ({len({x['pdb'] for x in conf})} PDB)"
          f" · to'liqmas tashlandi {dropped} · kutilgan atomlar {sorted(EXPECT[c])}", flush=True)

# ---------- medoid (kod bo'yicha, bir marta) ----------
MEDOID = {}
for c, conf in LIB.items():
    _CUR_CODE[0] = c
    if len(conf) < 3: MEDOID[c] = None; continue
    best, bi = None, None
    for i, a in enumerate(conf):
        vals = [rmsd(a["loc"], b["loc"])[0] for j, b in enumerate(conf) if j != i]
        vals = [v for v in vals if v is not None]
        if len(vals) < 2: continue
        m = float(np.mean(vals))
        if best is None or m < best: best, bi = m, i
    MEDOID[c] = dict(conf[bi], mean_rmsd=round(best, 3)) if bi is not None else None
    if MEDOID[c]:
        print(f"  medoid {c}: {conf[bi]['pdb']} ({conf[bi]['chain']},{conf[bi]['rn']}) "
              f"o'rtacha RMSD {best:.2f} A", flush=True)

# ---------- modal rotamer (standart rotamer-kutubxona usuli) ----------
# Medoid multimodal taqsimotning MARKAZIDA qolib ketadi (chi1 uchun g+/t/g- uch modi bor),
# shuning uchun u haqiqiy "rotamer-kutubxona" usulini vakil qilmaydi va taqrizchi uni
# straw man deb ataydi. To'g'ri trivial baseline: chi1 ni uch kanonik binga bo'lib
# (g+ ~ -60, t ~ 180, g- ~ +60), ENG KO'P a'zoli binni olish va ichidan medoid tanlash.
BINS = [("g+", -60.0), ("t", 180.0), ("g-", 60.0)]
def chi1_bin(c):
    if c is None: return None
    best, bn = None, None
    for nm, ctr in BINS:
        d = abs(c - ctr) % 360; d = min(d, 360 - d)
        if best is None or d < best: best, bn = d, nm
    return bn

def pick_modal(conf):
    """Eng ko'p a'zoli chi1 bini -> ichidagi medoid. Qaytaradi (a'zo, bin nomi, bin ulushi)."""
    byb = collections.defaultdict(list)
    for x in conf:
        b = chi1_bin(x.get("chi1"))
        if b: byb[b].append(x)
    if not byb: return None, "", ""
    bn, mem = max(byb.items(), key=lambda kv: len(kv[1]))
    frac = round(len(mem) / sum(len(v) for v in byb.values()), 2)
    if len(mem) == 1: return mem[0], bn, frac
    best, bi = None, None
    for i, a in enumerate(mem):
        vals = [rmsd(a["loc"], b["loc"])[0] for j, b in enumerate(mem) if j != i]
        vals = [v for v in vals if v is not None]
        if not vals: continue
        m = float(np.mean(vals))
        if best is None or m < best: best, bi = m, i
    return (mem[bi] if bi is not None else mem[0]), bn, frac

MODAL = {}
for c, conf in LIB.items():
    _CUR_CODE[0] = c
    m, bn, fr = pick_modal(conf)
    MODAL[c] = (m, bn, fr)
    if m: print(f"  modal {c}: bin {bn} (ulush {fr}) <- {m['pdb']}", flush=True)

# ---------- baseline har nishon sayt uchun ----------
rows = []
for sid, t in sorted(targets.items()):
    code, parent = t["code"], t["parent"]
    _CUR_CODE[0] = code
    g = get(t["mod_pdb"])
    rec = dict(site=sid, code=code, parent=parent)
    if not g: rows.append(dict(rec, status="CIF yo'q")); continue
    key = (t["mod_chain"], int(t["mod_res"]))
    res = g[0].get(key)
    if not res: rows.append(dict(rec, status="atom yo'q")); continue
    if g[1].get(key) != code: rows.append(dict(rec, status=f"kod mos emas ({g[1].get(key)})")); continue
    exp = local(res)
    if not exp: rows.append(dict(rec, status="ramka yo'q")); continue

    # leakage: o'sha UniProt saytining boshqa yozuvlari va WT juftlari chiqariladi
    ban = set(t["wt_pdbs"]) | same_site.get((t["acc"], t["unp_pos"], code), set()) | {t["mod_pdb"]}
    lib = [x for x in LIB.get(code, []) if x["pdb"] not in ban]
    if len(lib) < 3: rows.append(dict(rec, status="kutubxona kichik", n_lib=len(lib))); continue

    pset = PARENT_SC.get(parent)
    med = MEDOID.get(code)
    med_ok = med is not None and med["pdb"] not in ban
    if not med_ok:                                   # medoid taqiqlangan bo'lsa qayta hisoblanadi
        best, bi = None, None
        for i, a in enumerate(lib):
            vals = [rmsd(a["loc"], b["loc"])[0] for j, b in enumerate(lib) if j != i]
            vals = [v for v in vals if v is not None]
            if len(vals) < 2: continue
            m = float(np.mean(vals))
            if best is None or m < best: best, bi = m, i
        med = lib[bi] if bi is not None else None
    if med is None: rows.append(dict(rec, status="medoid yo'q")); continue

    mod, mbin, mfrac = MODAL.get(code, (None, "", ""))
    if mod is not None and mod["pdb"] in ban:
        mod, mbin, mfrac = pick_modal(lib)
    r_mod = rmsd(mod["loc"], exp)[0] if mod else None
    c1mod = mod.get("chi1") if mod else None

    r_med, n_med = rmsd(med["loc"], exp)
    # R6e: ota va qo'shilgan atomlar ALOHIDA (lokal ramkada CB deyarli qimirlamaydi va
    # umumiy RMSD ni sun'iy pasaytiradi; qo'shilgan atomlar yelkasi uzunroq)
    _par, _add = G.split_atoms(code, set(exp))
    # nishonning o'zida qo'shilgan atom yetishmasa, uni qo'shilgan-atom metrikasida ishlatib
    # bo'lmaydi — jim o'tkazib yubormasdan belgilab qo'yamiz
    _exp_need = EXPECT.get(code, set())
    _tgt_full = int(bool(_exp_need) and _exp_need <= set(exp))
    r_med_par, n_mp = rmsd(med["loc"], exp, _par)
    r_med_add, n_ma = rmsd(med["loc"], exp, _add)
    r_mod_add = rmsd(mod["loc"], exp, _add)[0] if mod else None
    r_orc_add = None
    r_medp, n_medp = rmsd(med["loc"], exp, pset) if pset else (None, 0)
    allv = [(rmsd(x["loc"], exp)[0], x) for x in lib]
    allv = [(v, x) for v, x in allv if v is not None]
    r_orc, orc = min(allv, key=lambda z: z[0]) if allv else (None, None)
    adv = [rmsd(x["loc"], exp, _add)[0] for x in lib]
    adv = [v for v in adv if v is not None]
    r_orc_add = min(adv) if adv else None

    c1e = chi1_of(res)
    # medoid chi1: lokal ramkada N/CA/CB ni qayta tiklash mumkin emas -> medoid manbasidan olinadi
    gm = get(med["pdb"]); mres = gm[0].get((med["chain"], med["rn"])) if gm else None
    c1m = chi1_of(mres) if mres else None
    d1 = ""
    if c1e is not None and c1m is not None:
        d = abs(c1e - c1m) % 360; d1 = round(min(d, 360 - d), 1)

    d1m = ""
    if c1e is not None and c1mod is not None:
        d = abs(c1e - c1mod) % 360; d1m = round(min(d, 360 - d), 1)
    c1o = orc.get("chi1") if orc else None
    d1o = ""
    if c1e is not None and c1o is not None:
        d = abs(c1e - c1o) % 360; d1o = round(min(d, 360 - d), 1)

    rows.append(dict(rec, status="OK", n_lib=len(lib), n_atom_cmp=n_med,
                     rmsd_modal=(round(r_mod, 3) if r_mod is not None else ""),
                     modal_bin=mbin, modal_frac=mfrac, dchi1_modal=d1m, dchi1_oracle=d1o,
                     rmsd_medoid_added=(r_med_add if r_med_add is not None else ""),
                     rmsd_modal_added=(r_mod_add if r_mod_add is not None else ""),
                     rmsd_oracle_added=(r_orc_add if r_orc_add is not None else ""),
                     rmsd_medoid_parentonly=(r_med_par if r_med_par is not None else ""),
                     n_added=n_ma, n_parent_at=n_mp, tgt_full=_tgt_full,
                     rmsd_medoid=round(r_med, 3),
                     rmsd_medoid_parent=(round(r_medp, 3) if r_medp is not None else ""),
                     n_parent=n_medp,
                     rmsd_oracle=round(r_orc, 3) if r_orc is not None else "",
                     medoid_src=f"{med['pdb']}_{med['chain']}_{med['rn']}",
                     oracle_src=f"{orc['pdb']}_{orc['chain']}_{orc['rn']}" if orc else "",
                     chi1_exp=(round(c1e, 1) if c1e is not None else ""),
                     chi1_medoid=(round(c1m, 1) if c1m is not None else ""), dchi1=d1))

cols = ("site code parent status n_lib n_atom_cmp rmsd_modal modal_bin modal_frac rmsd_medoid "
        "rmsd_medoid_parent n_parent rmsd_oracle medoid_src oracle_src chi1_exp chi1_medoid "
        "dchi1 dchi1_modal dchi1_oracle rmsd_modal_added rmsd_medoid_added rmsd_oracle_added "
        "rmsd_medoid_parentonly n_added n_parent_at tgt_full").split()
with open(f"{OUT}/baseline_trivial{SUF}.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

# ---------- xulosa ----------
ok = [r for r in rows if r["status"] == "OK"]
def q(a, p): return sorted(a)[int(len(a) * p)] if a else float("nan")
GRP = {"oksidlangan Cys/Met": {"CSO","CSD","CSS","OCS","CSX","CME","YCM","CAS","CAF","MHO"},
       "fosfo": {"SEP","TPO","PTR"},
       "metil/atsetil-Lys": {"MLY","M3L","MLZ","ALY"}}
L = [f"nishon sayt\t{len(rows)}", f"baseline hisoblangan\t{len(ok)}",
     f"tashlangan\t{dict(collections.Counter(r['status'] for r in rows if r['status']!='OK'))}",
     f"kutubxona: res<={MAXRES} A, relize<{CUTOFF}, kod bo'yicha <= {LIBCAP} konformatsiya", ""]
if ok:
    med = [r["rmsd_medoid"] for r in ok]
    orc = [r["rmsd_oracle"] for r in ok if r["rmsd_oracle"] != ""]
    par = [r["rmsd_medoid_parent"] for r in ok if r["rmsd_medoid_parent"] != ""]
    dch = [r["dchi1"] for r in ok if r["dchi1"] != ""]
    mdl = [r["rmsd_modal"] for r in ok if r["rmsd_modal"] != ""]
    dmd = [r["dchi1_modal"] for r in ok if r["dchi1_modal"] != ""]
    dor = [r["dchi1_oracle"] for r in ok if r["dchi1_oracle"] != ""]
    def within(a, t=30.0): return 100.0 * sum(1 for x in a if x <= t) / len(a) if a else float("nan")
    L += ["=== TRIVIAL BASELINE (yon zanjir RMSD, A) ===",
          "Uch mos yozuv chizig'i — maqolaning markaziy ramkasi:",
          f"  [1] modal rotamer (standart, modelsiz): median {q(mdl,.5):.2f} · p75 {q(mdl,.75):.2f} · p90 {q(mdl,.9):.2f}",
          f"  [2] medoid (bitta markaziy rotamer):    median {q(med,.5):.2f} · p75 {q(med,.75):.2f} · p90 {q(med,.9):.2f}",
          f"  [3] oracle (kutubxonadagi eng yaxshisi): median {q(orc,.5):.2f} · p75 {q(orc,.75):.2f} · p90 {q(orc,.9):.2f}",
          f"  medoid, faqat OTA qoldiq atomlari:      median {q(par,.5):.2f} · p90 {q(par,.9):.2f}",
          "",
          f"|dchi1| (gradus):  modal median {q(dmd,.5):.1f} · medoid {q(dch,.5):.1f} · oracle {q(dor,.5):.1f}",
          f"chi1 30° ichida (%): modal {within(dmd):.0f}% · medoid {within(dch):.0f}% · oracle {within(dor):.0f}%",
          "",
          "O'QILISHI: oracle ~ shovqin poliga yaqin => kutubxonada DEYARLI DOIM to'g'riga yaqin",
          "konformatsiya BOR. Modelsiz usul uni TANLAY OLMAYDI (modal/medoid ~2-3 A). Demak",
          "benchmarkning haqiqiy savoli: model to'g'ri rotamerni TANLAY OLADIMI? Model [3] ga",
          "yaqin chiqsa — haqiqatan geometriya hisoblayapti; [1]-[2] atrofida bo'lsa — taxmin qilyapti.",
          "",
          "guruh\tsayt\tmodal median\tmedoid median\toracle median"]
    for gname, cs in GRP.items():
        sub = [r for r in ok if r["code"] in cs]
        if not sub: continue
        m = [r["rmsd_medoid"] for r in sub]
        dd = [r["rmsd_modal"] for r in sub if r["rmsd_modal"] != ""]
        o_ = [r["rmsd_oracle"] for r in sub if r["rmsd_oracle"] != ""]
        f1 = f"{q(dd,.5):.2f}" if dd else "-"; f3 = f"{q(o_,.5):.2f}" if o_ else "-"
        L.append(f"{gname}\t{len(sub)}\t{f1}\t{q(m,.5):.2f}\t{f3}")
    L += ["", "kod\tsayt\tmodal median\tmedoid median\toracle median\tmodal bin\tn_lib median"]
    bc = collections.defaultdict(list)
    for r in ok: bc[r["code"]].append(r)
    for c, rs in sorted(bc.items(), key=lambda x: -len(x[1])):
        m = [r["rmsd_medoid"] for r in rs]; o_ = [r["rmsd_oracle"] for r in rs if r["rmsd_oracle"]!=""]
        dd = [r["rmsd_modal"] for r in rs if r["rmsd_modal"] != ""]
        nl = [r["n_lib"] for r in rs]
        om = f"{q(o_,.5):.2f}" if o_ else "-"; dm = f"{q(dd,.5):.2f}" if dd else "-"
        bn = collections.Counter(r["modal_bin"] for r in rs if r["modal_bin"]).most_common(1)
        L.append(f"{c}\t{len(rs)}\t{dm}\t{q(m,.5):.2f}\t{om}\t{bn[0][0] if bn else '-'}\t{q(nl,.5)}")
    L += ["", "R2 uchun: modelning median yon zanjir RMSD'si bu medoid qiymatidan kamida 0.3 A",
          "kichik bo'lishi kerak, aks holda 'model NCAA uchun qo'shimcha qiymat bermaydi'.",
          "R2b uchun: shovqin poli benchmark/noise_floor_summary.txt da."]
open(f"{OUT}/baseline_summary{SUF}.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L), flush=True)
print("BASELINE_DONE", flush=True)
