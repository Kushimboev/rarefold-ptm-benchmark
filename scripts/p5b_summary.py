#!/usr/bin/env python3
"""Bosqich C-2 — XULOSA JADVALI (R6 zinapoyasi, R15, R17, R18, R3a/R3b) va boshma-bosh taqqoslash.
Ishlatish: p5b_summary.py rarefold [boltz]
Qoidalar REJA.md §5 da raqamlardan OLDIN qotirilgan; bu skript faqat ularni qo'llaydi.
Sinf qatori: darvozadan (R18) o'tgan saytlar bo'yicha per-sayt qiymatlarning medianasi.
Ikki model berilsa: IKKALASIDA HAM darvozadan o'tgan umumiy saytlarda juftlik taqqoslovi (Wilcoxon)."""
import sys, collections
import os
import numpy as np
from scipy.stats import spearmanr, wilcoxon
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")

def load(m):
    with open(f"{BASE}/benchmark/results_{m}.tsv") as f:
        h = f.readline().rstrip("\n").split("\t")
        return [dict(zip(h, l.rstrip("\n").split("\t"))) for l in f]
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return None
def med(a): a = [x for x in a if x is not None]; return float(np.median(a)) if a else None
def f2(x, d=2): return "—" if x is None else f"{x:.{d}f}"

def ladder(m, floor, orc, modal, S):
    if None in (m, floor, orc, modal): return "—"
    if m <= 1.5 * floor: return "R6a"
    if m <= 2.0 * orc and (S or 0) >= 0.85: return "R6b-strong"
    if m < modal - 0.3: return "R6b-weak"
    return "R6c"

def summary(model):
    R = [r for r in load(model) if r["status"] == "OK"]
    print(f"\n=== {model.upper()} — tahlil qilingan {len(R)} sayt")
    comp = [int(r["complete"]) for r in R]
    print(f"R17 atom to'liqligi: {sum(comp)}/{len(comp)} ({100*sum(comp)/len(comp):.0f} %)")
    inc = collections.Counter(r["code"] for r in R if r["complete"] != "1")
    if inc: print("   to'liq emas:", dict(inc))
    G = [r for r in R if r["bb_gate"] == "1" and r.get("complete", "1") == "1"]
    print(f"R18 backbone darvozasi: {len(G)}/{len(R)} ({100*len(G)/len(R):.0f} %)")
    print(f"{'sinf':12} {'n':>3} {'pol':>5} {'oracle':>6} {'MODEL':>6} {'modelsiz':>8} {'S':>6} "
          f"{'muvaff':>6} {'halok':>6}  hukm")
    by = collections.defaultdict(list)
    for r in G: by[r["chem"]].append(r)
    for c in sorted(by, key=lambda c: -len(by[c])):
        rs = by[c]; n = len(rs)
        if n < 5:
            print(f"{c:12} {n:>3}   (n<5, hukm berilmaydi)"); continue
        fa, oa, ma = med([fl(r["floor_added"]) for r in rs]), med([fl(r["oracle_added"]) for r in rs]), med([fl(r["modal_added"]) for r in rs])
        m, S = med([fl(r["rmsd_added"]) for r in rs]), med([fl(r["skill"]) for r in rs])
        ra = [(fl(r["rmsd_added"]), fl(r["floor_added"])) for r in rs if fl(r["rmsd_added"]) is not None]
        succ = 100 * np.mean([a <= 1.5 * f for a, f in ra if f is not None]) if ra else float("nan")
        cat = 100 * np.mean([a > 2.0 for a, _ in ra]) if ra else float("nan")
        print(f"{c:12} {n:>3} {f2(fa):>5} {f2(oa):>6} {f2(m):>6} {f2(ma):>8} {f2(S):>6} "
              f"{succ:5.0f}% {cat:5.0f}%  {ladder(m, fa, oa, ma, S)}")
    mc = med([fl(r["mod_vs_canon_parent"]) for r in G])
    print(f"mod vs canon (ota atomlar, darvozadan o'tganlar): median {f2(mc)} Å  (R6d chegarasi < 0.25)")
    print("R3a — kod ichida Spearman(plDDT_mod, RMSD_added), n >= 10:")
    bc = collections.defaultdict(list)
    for r in G:
        p, a = fl(r["plddt_mod"]), fl(r["rmsd_added"])
        if p is not None and a is not None: bc[r["code"]].append((p, a))
    for c in sorted(bc, key=lambda c: -len(bc[c])):
        if len(bc[c]) < 10: continue
        x, y = zip(*bc[c]); rho, p = spearmanr(x, y)
        print(f"   {c:5} rho={rho:+.3f} p={p:.2f} n={len(x)}")
    d = [fl(r["dplddt"]) for r in G if fl(r["dplddt"]) is not None]
    print(f"R3b — ΔplDDT (canon − mod) median {f2(med(d),1)} ball (n={len(d)}; chegara > 15)")
    return {r["site"]: r for r in G}

if __name__ == "__main__":
    models = sys.argv[1:] or ["rarefold"]
    gs = {m: summary(m) for m in models}
    if len(models) == 2:
        a, b = models; common = sorted(set(gs[a]) & set(gs[b]))
        pairs = [(fl(gs[a][s]["rmsd_added"]), fl(gs[b][s]["rmsd_added"])) for s in common]
        pairs = [p for p in pairs if None not in p]
        print(f"\n=== BOSHMA-BOSH: ikkala modelda ham darvozadan o'tgan {len(pairs)} umumiy sayt (RMSD_added)")
        if len(pairs) >= 5:
            x, y = map(np.array, zip(*pairs))
            print(f"   median {a} {np.median(x):.2f} Å · {b} {np.median(y):.2f} Å · "
                  f"{b} yaxshiroq {int((y < x).sum())}/{len(x)} saytda · Wilcoxon p={wilcoxon(x, y).pvalue:.3g}")
            print(f"   halokatli (>2 Å): {a} {100*(x>2).mean():.0f} % · {b} {100*(y>2).mean():.0f} %")
