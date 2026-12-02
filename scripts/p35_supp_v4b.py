#!/usr/bin/env python3
"""Supplement v4b (2026-11-26, tashqi taqriz 23): S12 va S18 ni per-sayt jadvaldan ixcham xulosa jadvaliga
almashtiradi (xom qatorlar Zenodo paketida qoladi), S10 ga R33 (og'ish) qatorini qo'yadi, 'Tables S14-S18'
-> 'S14-S19' tuzatadi. Idempotent. Ishlatish: python3 scripts/p35_supp_v4b.py && NODE_PATH=... node paper/build_supplement_v4.js"""
import csv, json, os, collections, statistics as st

P = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(os.path.dirname(P), "paper", "supplement")
rd = lambda f: list(csv.DictReader(open(os.path.join(S, f)), delimiter="\t"))
def wr(f, head, rows):
    with open(os.path.join(S, f), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(head); w.writerows(rows)

# ---- S12: metil kelib chiqishi (R32) ----
r = rd("S12_methyl_origin.tsv"); n = len(r)
lab = collections.Counter(x["label (R32)"] for x in r)
rm = sum(1 for x in r if x["reductive-methylation text"] not in ("–", "-", "", "NA"))
frac = collections.defaultdict(list)
for x in r: frac[x["UniProt"]].append(float(x["fraction of Lys methylated"]))
chem = {k: st.median(v) for k, v in frac.items() if st.median(v) >= 0.5}
nu = len(frac)
wr("S12_methyl_origin_summary.tsv", ["level", "category", "n", "note"], [
 [f"site (n = {n})", "chemical: ≥ 50 % of the lysines of the chain methylated", lab["chemical"], "criterion (i)"],
 [f"site (n = {n})", "chemical: entry text mentions reductive methylation", rm, "criterion (ii)"],
 [f"site (n = {n})", "biological: UniProt annotates methylation at the position", lab["biological"], "every such annotation carries ECO:0007829 (imported from PDB structures)"],
 [f"site (n = {n})", "undetermined", lab["undetermined"], "neither criterion met"],
 [f"protein (n = {nu})", "chemical by the pre-specified criterion", len(chem), ", ".join(f"{k}, methylated lysine fraction {v:.2f}" for k, v in chem.items())],
 [f"protein (n = {nu})", "evidence of biological methylation independent of the PDB", 0, "–"]])

# ---- S18: oksidlanish kelib chiqishi (R38) ----
r2 = rd("S18_oxidation_origin.tsv"); n2 = len(r2)
l2 = collections.Counter(x["label (R38)"] for x in r2)
pu = collections.defaultdict(set)
for x in r2: pu[x["UniProt"]].add(x["label (R38)"])
p_ann = sum(1 for v in pu.values() if v == {"PDB/automatic only"}); p_none = sum(1 for v in pu.values() if v == {"none"})
wr("S18_oxidation_origin_summary.tsv", ["level", "category", "n"], [
 [f"site (n = {n2})", "UniProt modified-residue annotation present, evidence ECO:0007829 only (imported from PDB)", l2["PDB/automatic only"]],
 [f"site (n = {n2})", "no modified-residue annotation at the mapped UniProt position", l2["none"]],
 [f"protein (n = {len(pu)})", "annotation present, PDB-derived evidence only", p_ann],
 [f"protein (n = {len(pu)})", "no annotation", p_none],
 [f"protein (n = {len(pu)})", "evidence for the oxidation independent of the PDB", 0]])

# ---- captions.json: ixcham jadvallar + S14-S19 ----
C = os.path.join(S, "captions.json"); d = json.load(open(C))
cap12 = ("Origin of methylation for the methyl-lysine class (R32), from deposited metadata only, summarised. A site counts as chemical if "
 "≥ 50 % of the lysines of its chain are methylated or the entry text mentions reductive methylation, and as biological if UniProt annotates "
 "methylation at that position. Every UniProt annotation found carries evidence code ECO:0007829 (imported from PDB structures), so the "
 "biological label is not independent of the deposited structures and the class is described as deposited. One of the six proteins meets the "
 f"chemical criterion. Per-site rows for all {n} sites: r32_methyl_origin.tsv in the data package.")
cap18 = ("UniProt annotation of the oxidised Cys/Met sites (R38), summarised. ECO:0007829 marks annotations imported from PDB structures. No "
 f"protein has evidence for the oxidation that is independent of the PDB. Per-site rows for all {n2} sites, with the mapped UniProt position, entry "
 f"type and evidence code: r38_ox_origin.tsv in the data package.")
for t in d["tables"]:
    if t["file"].startswith("S12_"): t["file"], t["caption"], t["widths"] = "S12_methyl_origin_summary.tsv", cap12, [1.5, 4.2, 0.6, 3.7]
    if t["file"].startswith("S18_"): t["file"], t["caption"], t["widths"] = "S18_oxidation_origin_summary.tsv", cap18, [1.5, 6.4, 0.6]
d["intro"] = [x.replace("Tables S14–S18", "Tables S14–S19") for x in d["intro"]] if isinstance(d["intro"], list) else d["intro"].replace("Tables S14–S18", "Tables S14–S19")
json.dump(d, open(C, "w"), ensure_ascii=False, indent=1)

# ---- S10: R33 (og'ish) qatori ----
F = os.path.join(S, "S10_decision_rules.tsv"); rows = [l.rstrip("\n").split("\t") for l in open(F)]
if not any(x[0] == "R33" for x in rows):
    r33 = ["R33", "2026-11-25",
     "Deviation, not a pre-registered rule: the three site filters named in the plan (occupancy 1.0 at the modified residue, residue B-factor below "
     "twice the structure median, chain ≤ 800 residues) were found, while the manuscript was being prepared, not to have been implemented when the "
     "site list was rebuilt from the full hold-out; the sensitivity analysis on the subset meeting all three was specified before it was run",
     "Strict subset 21–24 oxidation sites in 13–16 proteins: added-atom medians 3.14 (RareFold), 1.95 (Boltz-2), 1.39 (Chai-1), 1.05 Å "
     "(AlphaFold 3); every verdict unchanged (Table S13)"]
    i = next(k for k, x in enumerate(rows) if x[0] == "R34"); rows.insert(i, r33)
    with open(F, "w", newline="") as fh: csv.writer(fh, delimiter="\t").writerows(rows)

# ---- build_supplement_v4.js kirish matni ----
J = os.path.join(os.path.dirname(S), "build_supplement_v4.js"); js = open(J).read()
if "Tables S14–S18" in js: open(J, "w").write(js.replace("Tables S14–S18", "Tables S14–S19"))
print(f"S12 summary: sites {n} (chem {lab['chemical']}, bio {lab['biological']}, undet {lab['undetermined']}, rm-text {rm}), proteins {nu}, chemical {len(chem)}")
print(f"S18 summary: sites {n2} (ann {l2['PDB/automatic only']}, none {l2['none']}), proteins {len(pu)} (ann {p_ann}, none {p_none}), independent 0")
print("S10 rows:", len(rows), "| R33", "present" if any(x[0] == 'R33' for x in rows) else "MISSING")
