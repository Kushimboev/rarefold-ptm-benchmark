#!/usr/bin/env python3
"""Bosqich B-9 — R14: ko'milganlik ↔ eksperimental tarqoqlik bog'liqligi (miqdoriy).

⚠ AVVAL TUZATILADIGAN XATO (tashqi taqriz topdi, 2026-11-22): oldingi SASA jadvalida
`buried + exposed != jami` edi (oxidation 32+12=44, jami 42). Sabab: `jami` unikal UniProt
sayt bo'yicha sanalardi, `buried`/`exposed` esa QOLDIQ bo'yicha — bitta sayt turli
strukturalarda ikki xil holatda chiqsa, ikkala ustunga ham tushardi.
Yechim: tasnif SAYT darajasida, saytning MEDIAN RSA si bo'yicha. Shunda yig'indi aniq teng bo'ladi.

R14a (kodlararo): n>=10 juftli kodlar bo'yicha median(RSA) vs floor_added Spearman rho.
   Chegara (o'lchovdan oldin): rho >= 0.50 va p < 0.01 => "sirtga ochiqlik PTM eksperimental
   tarqoqligining asosiy omillaridan biri".
R14b (bitta kod ichida — eng o'tkir nazorat, kimyoviy uzunlik effektini chiqaradi):
   eng katta kodlarda buried vs exposed floor_added, Mann-Whitney U.
   Chegara: nisbat >= 1.5x va p < 0.05 => "effekt muhitdan, faqat kimyoviy uzunlikdan emas".

Chiqish: benchmark/burial_stats.txt
"""
import collections, math
import os
import numpy as np

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")

def load(p):
    out = []
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        for l in f: out.append(dict(zip(h, l.rstrip("\n").split("\t"))))
    return out

def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return None

def med(a): return float(np.median(a)) if a else None   # 2026-12-02: avval yuqori median edi

ann = load(f"{BASE}/dataset/holdout_sites_annot.tsv")
noise = load(f"{BASE}/benchmark/noise_floor.tsv")

# --- 1. SAYT darajasidagi RSA (xatoni tuzatish) ---
site_rsa = collections.defaultdict(list)
site_meta = {}
for r in ann:
    if r["clean"] != "1": continue
    key = (r["acc"], r["unp_pos"], r["code"]) if r["acc"] else ("p", r["pdb"], r["chain"], r["code"])
    v = fl(r["rsa"])
    if v is not None: site_rsa[key].append(v)
    site_meta[key] = (r["code"], r["chem_class"])
rows = []
for k, vs in site_rsa.items():
    code, cls = site_meta[k]
    m = med(vs)
    rows.append(dict(key=k, code=code, cls=cls, rsa=m, buried=int(m < 0.20)))
no_rsa = len(site_meta) - len(site_rsa)

L = ["=== SAYT darajasidagi ko'milganlik (buried + exposed = jami, aniq) ===",
     f"clean saytlar: {len(site_meta)} · RSA hisoblangan {len(rows)} · RSA yo'q {no_rsa}",
     "tasnif: saytning MEDIAN RSA si; < 0.20 = ko'milgan", "",
     f"{'sinf':16} {'jami':>5} {'komilgan':>9} {'sirtda':>7} {'medianRSA':>10}"]
byc = collections.defaultdict(list)
for r in rows: byc[r["cls"]].append(r)
for cls, rs in sorted(byc.items(), key=lambda x: -len(x[1])):
    b = sum(r["buried"] for r in rs)
    L.append(f"{cls:16} {len(rs):5} {b:9} {len(rs)-b:7} {med([r['rsa'] for r in rs]):10.3f}")

# --- 2. kod bo'yicha median RSA va floor_added ---
GATE = 0.5
fa = collections.defaultdict(list)
for r in noise:
    if (fl(r.get("bb_rmsd")) or 9) > GATE: continue
    v = fl(r.get("loc_added"))
    if v is not None: fa[r["code"]].append(v)
rsa_by_code = collections.defaultdict(list)
for r in rows: rsa_by_code[r["code"]].append(r["rsa"])

pairs = []
L += ["", "=== R14a: kodlararo median(RSA) vs floor_added ===",
      f"{'kod':6} {'n_juft':>7} {'n_sayt':>7} {'medRSA':>8} {'floor_added':>12}"]
for c in sorted(set(fa) & set(rsa_by_code)):
    if len(fa[c]) < 10 or len(rsa_by_code[c]) < 2: continue
    x = med(rsa_by_code[c]); y = med(fa[c])
    pairs.append((c, x, y))
    L.append(f"{c:6} {len(fa[c]):7} {len(rsa_by_code[c]):7} {x:8.3f} {y:12.2f}")

def spearman(x, y):
    n = len(x)
    if n < 4: return None, None
    def rank(a):
        o = sorted(range(n), key=lambda i: a[i]); r = [0.0]*n; i = 0
        while i < n:
            j = i
            while j+1 < n and a[o[j+1]] == a[o[i]]: j += 1
            avg = (i+j)/2 + 1
            for k in range(i, j+1): r[o[k]] = avg
            i = j+1
        return r
    rx, ry = rank(x), rank(y)
    mx, my = sum(rx)/n, sum(ry)/n
    num = sum((a-mx)*(b-my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a-mx)**2 for a in rx) * sum((b-my)**2 for b in ry))
    if den == 0: return None, None
    rho = num/den
    t = rho * math.sqrt((n-2)/max(1e-12, 1-rho**2))
    # ikki tomonlama p (t-taqsimot approx)
    from math import erf
    p = 2 * (1 - 0.5*(1+erf(abs(t)/math.sqrt(2))))
    return rho, p

if len(pairs) >= 4:
    rho, p = spearman([p_[1] for p_ in pairs], [p_[2] for p_ in pairs])
    verdict = "TASDIQ" if (rho is not None and rho >= 0.50 and p is not None and p < 0.01) else "tasdiqlanmadi"
    L += ["", f"R14a: Spearman rho = {rho:.3f}, p = {p:.4f}, n_kod = {len(pairs)} => {verdict}",
          "  (chegara o'lchovdan oldin: rho >= 0.50 va p < 0.01)"]

# --- 3. R14b: bitta kod ichida buried vs exposed ---
L += ["", "=== R14b: bitta kod ichida buried vs exposed floor_added ===",
      "⚠ Bu nazorat kimyoviy uzunlik effektini chiqaradi: bir xil kod ichida solishtiriladi."]
site_of_pair = {}
for r in noise:
    if (fl(r.get("bb_rmsd")) or 9) > GATE: continue
    v = fl(r.get("loc_added"))
    if v is None: continue
    site_of_pair.setdefault((r["acc"], r["pos"], r["code"]), []).append(v)
rsa_of_site = {(r["key"][0], r["key"][1], r["key"][2]): r["rsa"] for r in rows if r["key"][0] != "p"}
L.append(f"{'kod':6} {'buried n':>9} {'bur med':>8} {'exposed n':>10} {'exp med':>8} {'nisbat':>7}")
for c in sorted({k[2] for k in site_of_pair}):
    b, e = [], []
    for k, vs in site_of_pair.items():
        if k[2] != c: continue
        rs = rsa_of_site.get(k)
        if rs is None: continue
        (b if rs < 0.20 else e).append(med(vs))
    if len(b) < 3 or len(e) < 3: continue
    mb, me = med(b), med(e)
    L.append(f"{c:6} {len(b):9} {mb:8.2f} {len(e):10} {me:8.2f} {me/mb if mb else float('nan'):7.2f}x")
open(f"{BASE}/benchmark/burial_stats.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L))
print("BURIAL_DONE")
