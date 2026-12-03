#!/usr/bin/env python3
"""R44b hukmi (REJA §5 R44b (2)–(6)) — mustaqil takrorlash to'plami tahlili. Natija ochilishidan OLDIN yozilgan va asosiy to'plamda sinalgan.
Ta'riflar asosiy quvurdan AYNAN olinadi: p27 (R34a: delta+ qo'shnilar, cl_boot), p6b (butun yon zanjirli qo'shnilar), main_sel (main_ok, mod bashorat).
Ishlatish:  RFPTM_BASE=<r44 yoki asosiy> P47_CODES="CSO CSD" P47_TAG=cc python3 scripts/p47_r44_analyse.py
Chiqish: <BASE>/benchmark/r44_<TAG>_sites.tsv, r44_<TAG>_summary.txt"""
import os, csv, collections, numpy as np
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"
CODES = set(os.environ.get("P47_CODES", "CSO CSD").split()); TAG = os.environ.get("P47_TAG", "cc")
PRIMARY = os.environ.get("P47_PRIMARY", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
SENS = os.environ.get("P47_SENS", "1") == "1"
# --- asosiy quvur funksiyalari (p27 boshi: p6b funksiyalari, plddt_by_res, main_sel, DPLUS, neighbours, cl_boot)
src = open(f"{BASE}/scripts/p27_r34_matched_control.py").read().split("L = []; sites_rows = []")[0]
g = {"__name__": "p27_head"}; exec(src, g)
ann, neighbours, cl_boot, MS, G6 = g["ann"], g["neighbours"], g["cl_boot"], g["MS"], g["g"]
site_score = G6["site_score"]
MODELS = {"boltz": "boltz_s5", "chai": "chai_s5", "af3": "af3_s5"}
# LLP: 100 % bir xil ketma-ketlikli juft bitta oqsil (R44b (6))
ALIAS = {}
if "LLP" in CODES:
    a = {s: ann[s]["acc"] for s in ("LLP_9ijl_A_193", "LLP_9ive_A_193") if s in ann}
    if len(a) == 2: ALIAS[a["LLP_9ive_A_193"]] = a["LLP_9ijl_A_193"]
acc_of = lambda s: ALIAS.get(ann[s]["acc"], ann[s]["acc"])
def umed(items, key):
    by = collections.defaultdict(list)
    for x in items:
        if x.get(key) is not None and not np.isnan(x[key]): by[x["acc"]].append(x[key])
    return float(np.median([np.median(v) for v in by.values()])) if by else np.nan
# --- oracle (uzluksiz): tasdiqlangan saytlar bo'yicha rmsd_oracle_added medianasi
base = [r for r in csv.DictReader(open(f"{BM}/baseline_trivial.tsv"), delimiter="\t") if r.get("status") == "OK" and r.get("code") in CODES]
verified = {l.split("\t")[0] for l in open(f"{BM}/target_verify.tsv").read().splitlines()[1:] if l.split("\t")[1] == "1"}
orc = [float(r["rmsd_oracle_added"]) for r in base if r.get("rmsd_oracle_added") not in ("", None, "None") and r.get("site", r.get("sid", "")) in verified] \
      or [float(r["rmsd_oracle_added"]) for r in base if r.get("rmsd_oracle_added") not in ("", None, "None")]
ORACLE = float(np.median(orc)) if orc else np.nan
per_code_oracle = {c: float(np.median([float(r["rmsd_oracle_added"]) for r in base if r["code"] == c and r.get("rmsd_oracle_added") not in ("", None, "None")]))
                   for c in sorted({r["code"] for r in base})}
# --- har model
SITES = {}
for m, t in MODELS.items():
    rows = [r for r in csv.DictReader(open(f"{BM}/results_{t}.tsv"), delimiter="\t") if MS.main_ok(r) and r["code"] in CODES]
    out = []
    for r in rows:
        s = r["site"]; x = dict(site=s, code=r["code"], acc=acc_of(s), added=float(r["rmsd_added"]), nbw=np.nan, dplus=np.nan, d=np.nan,
                                plddt=float(r["plddt_mod"]) if r.get("plddt_mod") not in ("", None) else np.nan, rsa=float(ann[s].get("rsa") or np.nan))
        p, ch = MS.neighbour_pred(m, s)
        try:
            v, n = site_score(p, ch, ann[s]); x["nbw"] = v if v is not None else np.nan
        except Exception: pass
        try:
            nb = neighbours(m, s)
            if nb: x["dplus"] = float(np.median([v for _, v, _, _ in nb])); x["d"] = x["added"] - x["dplus"]
        except Exception: pass
        out.append(x)
    SITES[m] = out
def stats(S):
    Sd = [x for x in S if not np.isnan(x["d"])]
    md = float(np.median([x["d"] for x in Sd])) if Sd else np.nan
    lo, hi = cl_boot(Sd, "acc", lambda q: float(np.median([x["d"] for x in q])), 10000) if Sd else (np.nan, np.nan)
    cat = float(np.mean([x["added"] > 2 for x in S])) if S else np.nan
    clo, chi = cl_boot(S, "acc", lambda q: float(np.mean([x["added"] > 2 for x in q])), 10000, seed=3) if S else (np.nan, np.nan)
    return dict(sites=len(S), prot=len({x["acc"] for x in S}), added_site=float(np.median([x["added"] for x in S])) if S else np.nan,
                added_u=umed(S, "added"), nbw_u=umed(S, "nbw"), nbw_site=float(np.nanmedian([x["nbw"] for x in S])) if S else np.nan,
                d=md, d_lo=float(lo), d_hi=float(hi), n_d=len(Sd), cat=cat, cat_lo=float(clo), cat_hi=float(chi))
def verdict(st, oracle=None):
    oracle = ORACLE if oracle is None else oracle
    if any(st[m]["prot"] < 10 for m in MODELS): return "NOANIQ (< 10 oqsil kamida bitta modelda)"
    i = {m: st[m]["d_lo"] > 0 for m in MODELS}
    a = {m: st[m]["added_u"] > 2 * oracle for m in MODELS}; nbr = {m: st[m]["nbw_u"] <= 0.50 for m in MODELS}
    ii = {m: a[m] and nbr[m] for m in MODELS}
    if not all(i.values()):
        f = [m for m in MODELS if not i[m]]
        return f"TAKRORLANMADI — (i) o'tmagan: {', '.join(f)} ({len(f)} model); (ii) {'o`tgan' if all(ii.values()) else 'o`tmagan: ' + ', '.join(m for m in MODELS if not ii[m])}"
    if all(ii.values()): return "TAKRORLANDI"
    A = any(not a[m] for m in MODELS); B = any(not nbr[m] for m in MODELS)
    return "QISMAN-" + ("AB" if A and B else ("A" if A else "B")) + " — (ii) o'tmagan: " + ", ".join(m for m in MODELS if not ii[m])
L = [f"R44b tahlili · BASE={BASE} · kodlar {sorted(CODES)} · oracle (uzluksiz, tasdiqlangan saytlar) {ORACLE:.3f} Å ⇒ 2×oracle {2*ORACLE:.3f} Å · kod bo'yicha {per_code_oracle}"]
def block(label, SS, oracle=None):
    oracle = ORACLE if oracle is None else oracle
    st = {m: stats(SS[m]) for m in MODELS}
    L.append(f"\n== {label} ==")
    for m in MODELS:
        s = st[m]
        L.append(f"{m:6} sayt {s['sites']:3} ({s['prot']} oqsil) | qo'shilgan: sayt-median {s['added_site']:.2f}, UniProt-median {s['added_u']:.2f} "
                 f"{'>' if s['added_u'] > 2*oracle else '≤'} {2*oracle:.2f} | qo'shnilar (butun YZ) UniProt {s['nbw_u']:.2f} (sayt {s['nbw_site']:.2f}) | "
                 f"d median {s['d']:+.2f} [{s['d_lo']:+.2f}, {s['d_hi']:+.2f}] (n={s['n_d']}) | >2 Å {100*s['cat']:.0f}% [{100*s['cat_lo']:.0f}–{100*s['cat_hi']:.0f}]")
    v = verdict(st, oracle); L.append("HUKM: " + v)
    BLOCKS.append(dict(label=label, oracle=oracle, verdict=v, models={m: {k: (None if isinstance(x, float) and np.isnan(x) else x) for k, x in st[m].items()} for m in MODELS}))   # SI uchun (faqat chiqish)
    return st
BLOCKS = []
main = block("BIRLAMCHI", SITES)
if SENS:
    common = set.intersection(*[{x["site"] for x in SITES[m]} for m in MODELS])
    block(f"sezgirlik: uch model umumiy kesishmasi ({len(common)} sayt)", {m: [x for x in SITES[m] if x["site"] in common] for m in MODELS})
    block("sezgirlik: faqat ko'milgan (RSA < 0.20)", {m: [x for x in SITES[m] if x["rsa"] < 0.20] for m in MODELS})
    for c in sorted(CODES):
        if sum(x["code"] == c for x in SITES["chai"]) >= 3: block(f"sezgirlik: faqat {c} (kod oracle {per_code_oracle.get(c, ORACLE):.3f})", {m: [x for x in SITES[m] if x["code"] == c] for m in MODELS}, oracle=per_code_oracle.get(c, ORACLE))
    # asosiy oksidlanish oqsillariga < 40 % identlik (faqat BASE asosiy bo'lmasa)
    if os.path.realpath(BASE) != os.path.realpath(PRIMARY):
        from Bio import Align
        from Bio.Align import substitution_matrices
        al = Align.PairwiseAligner(); al.mode = "global"; al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score, al.extend_gap_score = -10, -0.5
        rd = lambda f: "".join(l.strip() for l in open(f) if not l.startswith(">"))
        pa = {r["site"]: r for r in csv.DictReader(open(f"{PRIMARY}/dataset/holdout_sites_annot.tsv"), delimiter="\t") if (r["chem_class"] == "oxidation" if CODES <= {"CSO", "CSD", "OCS", "MHO"} else r["code"] in CODES)}   # R44b (5): oksidlanish uchun — asosiyning barcha oksidlanish oqsillari
        pseq = {}
        for s in pa:
            f = f"{PRIMARY}/benchmark/sites2/{s}/{s}_canonX.fasta"
            if os.path.exists(f): pseq[pa[s]["acc"]] = rd(f)
        def ident(a, b):
            aln = al.align(a, b)[0]; c = aln.counts(); return c.identities / min(len(a), len(b))
        maxid = {}
        for s in {x["site"] for m in MODELS for x in SITES[m]}:
            q = rd(f"{BM}/sites2/{s}/{s}_canonX.fasta"); maxid[s] = max(ident(q, p) for p in pseq.values())
        nr = {s for s, v in maxid.items() if v < 0.40}
        L.append(f"\nasosiy oksidlanish oqsillariga maksimal identlik ≥ 40 %: {sorted((s, round(v, 3)) for s, v in maxid.items() if v >= 0.40)}")
        block(f"sezgirlik: asosiyga < 40 % identlik ({len(nr)} sayt)", {m: [x for x in SITES[m] if x["site"] in nr] for m in MODELS})
        # POST HOC (v7, tashqi taqriz): oldindan yozilgan o'lchov (identik / qisqa zanjir) global tekislashda qisqa peptid (38 aa) va juda uzun zanjirlar bilan
        # o'xshashlikni sun'iy oshiradi; standart o'lchov — identik pozitsiyalar / tekislash ustunlari. Hukmni almashtirmaydi.
        def ident_cols(a, b):
            aln = al.align(a, b)[0]; c = aln.counts(); return c.identities / aln.length
        maxid2 = {}
        for s in {x["site"] for m in MODELS for x in SITES[m]}:
            q = rd(f"{BM}/sites2/{s}/{s}_canonX.fasta"); maxid2[s] = max(ident_cols(q, p) for p in pseq.values())
        nr2 = {s for s, v in maxid2.items() if v < 0.40}
        L.append(f"\npost hoc: identik / tekislash ustunlari bo'yicha ≥ 40 %: {sorted((s, round(v, 3)) for s, v in maxid2.items() if v >= 0.40)}")
        block(f"post hoc: asosiyga < 40 % identlik, identik / tekislash ustunlari ({len(nr2)} sayt)", {m: [x for x in SITES[m] if x["site"] in nr2] for m in MODELS})
with open(f"{BM}/r44_{TAG}_sites.tsv", "w") as o:
    K = ["site", "code", "acc", "added", "nbw", "dplus", "d", "plddt", "rsa"]
    o.write("model\t" + "\t".join(K) + "\n")
    for m in MODELS:
        for x in SITES[m]: o.write(m + "\t" + "\t".join(f"{x[k]:.3f}" if isinstance(x[k], float) else str(x[k]) for k in K) + "\n")
open(f"{BM}/r44_{TAG}_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
import json; json.dump(dict(codes=sorted(CODES), oracle=ORACLE, per_code_oracle=per_code_oracle, blocks=BLOCKS), open(f"{BM}/r44_{TAG}_stats.json", "w"), indent=1, default=float)
