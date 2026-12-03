#!/usr/bin/env python3
"""v7: R44 (independent replication set) Supporting Information tables and key numbers for the text.
Sources: r44/ (p46 census, p48 altloc check, p5, p47 verdict statistics JSON, p40 novelty, p12 contacts, p28 density, p41 altloc, p45 LLP geometry, p27 R34 points)
and, for the pooled comparison, the primary benchmark/ (results_*_s5, r34_points_*).
Output: paper/supplement/S24_r44_census.tsv, S25_r44_verdict.tsv, S26_pooled_primary_r44.tsv, S27_r44_controls.tsv, benchmark/r44_keynumbers.json"""
import os, csv, json, collections, numpy as np
B = os.environ.get("RFPTM_MAIN_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); R = f"{B}/r44"; SUP = f"{B}/paper/supplement"
T = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
NAME = {"boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}; TAGM = {"boltz": "boltz_s5", "chai": "chai_s5", "af3": "af3_s5"}
ok = lambda r: r["status"] == "OK" and r["bb_gate"] == "1" and r.get("complete", "1") == "1" and r["rmsd_added"] not in ("", "None")
f2 = lambda x: "—" if x is None else f"{x:.2f}"; pc = lambda x: "—" if x is None else f"{100*x:.0f}"
ann = {r["site"]: r for r in T(f"{R}/dataset/holdout_sites_annot.tsv")}
ver = {r["site"]: r for r in T(f"{R}/benchmark/target_verify.tsv")}
qc = {r["site"]: r for r in T(f"{R}/dataset/site_qc_altloc.tsv")}
res = {m: {r["site"]: r for r in T(f"{R}/benchmark/results_{TAGM[m]}.tsv")} for m in NAME}
nov = {r["site"]: r for r in T(f"{R}/benchmark/r40_holdout_leakage.tsv")}
con = {r["site"]: r["contacts_5A"] for r in T(f"{R}/benchmark/lattice_contacts.tsv")}
stratum = lambda c: "CSO+CSD (primary)" if c in ("CSO", "CSD") else ("OCS (secondary)" if c == "OCS" else "LLP (secondary)")
NOV = ("same protein or ≥ 90 % identical before cut-off", "homologue 30–90 % only", "no homologue ≥ 30 %")   # Table S22 rule
def novelty(s, m):
    r = nov.get(s)
    if not r: return ""
    mx = float(r.get(f"maxid_{m}") or 0)
    return NOV[0] if r.get(f"seen_exact_{m}") == "1" or mx >= 0.90 else (NOV[1] if mx >= 0.30 else NOV[2])
CON = {"none": "none", "lattice": "crystal lattice only", "other_chain": "other chain", "ligand": "ligand", "metal": "metal"}
def gate(m, s):
    if ver.get(s, {}).get("ok") != "1": return "excluded"
    r = res[m].get(s)
    if r is None: return "not run (memory)"
    if r.get("complete") != "1": return "incomplete (OD2 omitted)" if s.startswith("OCS") else "incomplete"
    return "pass" if r.get("bb_gate") == "1" else "fail"
# ---------- S24: census ----------
K24 = ["site", "stratum", "UniProt", "released", "resolution (Å)", "relative accessibility", "included", "backbone gate: Boltz-2", "Chai-1", "AlphaFold 3",
       "contacts within 5 Å", "novelty vs AlphaFold 3 cut-off"]
with open(f"{SUP}/S24_r44_census.tsv", "w") as o:
    o.write("\t".join(K24) + "\n")
    for s in sorted(ann, key=lambda x: (stratum(ann[x]["code"]), x)):
        a = ann[s]; v = ver.get(s, {}); q = qc.get(s, {})
        inc = "yes" if v.get("ok") == "1" else ("no: modification only in alternate conformer B or C" if q.get("qc_ok") == "0" else "no")
        rel = a["release"]; rel = f"{rel[:4]}-{rel[4:6]}-{rel[6:]}" if len(rel) == 8 else rel
        o.write("\t".join([s, stratum(a["code"]), a["acc"], rel, a["resol"], a.get("rsa", ""), inc, gate("boltz", s), gate("chai", s), gate("af3", s),
                           ", ".join(CON.get(c_, c_) for c_ in con.get(s, "").split(",")) if con.get(s, "") else "", novelty(s, "af3")]) + "\n")
# ---------- S25: verdict statistics ----------
ST = {t: json.load(open(f"{R}/benchmark/r44_{t}_stats.json")) for t in ("cc", "ocs", "llp")}
K25 = ["stratum / analysis", "model", "sites (proteins)", "added atoms, site median (Å)", "added atoms, UniProt median (Å)", "2 × oracle (Å)",
       "neighbours (whole side chain), UniProt median (Å)", "d, median [95 % CI] (Å)", "> 2 Å, % [95 % CI]", "verdict (pre-set rule)"]
LAB = [("BIRLAMCHI", "primary"), ("sezgirlik: uch model umumiy kesishmasi", "sensitivity: sites common to all three models"),
       ("sezgirlik: faqat ko'milgan (RSA < 0.20)", "sensitivity: buried only (RSA < 0.20)"), ("sezgirlik: faqat CSD", "sensitivity: CSD only (CSD oracle)"),
       ("sezgirlik: faqat CSO", "sensitivity: CSO only (CSO oracle)"), ("sezgirlik: asosiyga < 40 % identlik", "sensitivity: < 40 % identity to primary oxidation proteins (pre-set measure: identical / shorter chain)"),
       ("post hoc: asosiyga < 40 % identlik, identik / tekislash ustunlari", "post hoc: < 40 % identity to primary oxidation proteins (identical / aligned columns)")]
def VER(v):
    for a, b in (("TAKRORLANMADI", "not replicated"), ("TAKRORLANDI", "replicated"), ("QISMAN", "partial"), ("NOANIQ", "inconclusive"),
                 ("(< 10 oqsil kamida bitta modelda)", "(< 10 proteins in at least one model)"), ("(ii) o'tmagan", "(ii) not met"), ("(i) o'tmagan", "(i) not met"),
                 ("o`tgan", "met"), ("o`tmagan", "not met"), ("chai", "Chai-1"), ("af3", "AlphaFold 3"), ("boltz", "Boltz-2")):
        v = v.replace(a, b)
    return v
STR = {"cc": "CSO+CSD (primary stratum)", "ocs": "OCS (secondary)", "llp": "LLP (secondary)"}
with open(f"{SUP}/S25_r44_verdict.tsv", "w") as o:
    o.write("\t".join(K25) + "\n")
    for t in ("cc", "ocs", "llp"):
        for b in ST[t]["blocks"]:
            lab = next((v for k, v in LAB if b["label"].startswith(k)), b["label"])
            if t != "cc": lab = "all sites"
            for m in NAME:
                x = b["models"][m]; vv = VER(b["verdict"]) if m == "boltz" and t == "cc" else ""
                if not x["sites"]: o.write(f"{STR[t]} — {lab}\t{NAME[m]}\t0\t—\t—\t{f2(2*b['oracle'])}\t—\t—\t—\t{vv}\n"); continue
                o.write("\t".join([f"{STR[t]} — {lab}", NAME[m], f"{x['sites']} ({x['prot']})", f2(x["added_site"]), f2(x["added_u"]), f2(2 * b["oracle"]), f2(x["nbw_u"]),
                                   f"{x['d']:+.2f} [{x['d_lo']:+.2f}, {x['d_hi']:+.2f}]", f"{pc(x['cat'])} [{pc(x['cat_lo'])}–{pc(x['cat_hi'])}]", vv]) + "\n")
# ---------- S26: primary, replication and pooled ----------
def cl_boot(items, key, stat, n, seed):
    rng = np.random.default_rng(seed); by = collections.defaultdict(list)
    for x in items: by[x[key]].append(x)
    ks = list(by); vals = []
    for _ in range(n):
        smp = [x for k in rng.choice(ks, len(ks)) for x in by[k]]; v = stat(smp)
        if v is not None and not np.isnan(v): vals.append(v)
    return np.percentile(vals, [2.5, 97.5]) if vals else (np.nan, np.nan)
pann = {r["site"]: r for r in T(f"{B}/dataset/holdout_sites_annot.tsv")}
OXALL = ("CSO", "CSD", "OCS", "MHO"); CC = ("CSO", "CSD")
def sites(base, a, m, codes):
    return [dict(acc=a[r["site"]]["acc"], y=float(r["rmsd_added"]) > 2) for r in T(f"{base}/benchmark/results_{TAGM[m]}.tsv") if ok(r) and r["code"] in codes]
def pts(base, m, codes):
    return [dict(x, acc=x["uniprot"]) for x in T(f"{base}/benchmark/r34_points_{m}.tsv") if x.get("code") in codes]
SETS = [("primary: all oxidised Cys/Met", [(B, pann, OXALL)]), ("replication: CSO+CSD", [(R, ann, CC)]), ("replication: all oxidised Cys/Met", [(R, ann, OXALL)]),
        ("pooled A: all oxidised Cys/Met in both sets", [(B, pann, OXALL), (R, ann, OXALL)]),
        ("pooled B: primary all oxidised + replication CSO+CSD", [(B, pann, OXALL), (R, ann, CC)]),
        ("pooled C: CSO+CSD in both sets", [(B, pann, CC), (R, ann, CC)])]
K26 = ["set", "model", "sites (proteins)", "> 2 Å, % [95 % CI]", "pLDDT ≥ 90: PTM > 2 Å, % (n)", "pLDDT ≥ 90: matched distal canonical > 2 Å, % (n)", "ratio [95 % CI]"]
KEY = {"pooled": {}}
def ratio(q):
    a_ = [x["y"] for x in q if x["k"] == "p"]; b_ = [x["y"] for x in q if x["k"] == "c"]
    if not a_ or not b_: return np.nan
    fb = np.mean(b_); return np.mean(a_) / fb if fb > 0 else np.inf
with open(f"{SUP}/S26_pooled_primary_r44.tsv", "w") as o:
    o.write("\t".join(K26) + "\n")
    for lab, parts in SETS:
        for m in NAME:
            S = [x for base, a, codes in parts for x in sites(base, a, m, codes)]
            if not S: continue
            cat = float(np.mean([x["y"] for x in S])); lo, hi = cl_boot(S, "acc", lambda q: float(np.mean([x["y"] for x in q])), 10000, 3)
            if lab.startswith("primary: all"):   # the primary rows repeat Table 1: take its interval (p18, seed 42) so both tables print the same numbers
                T1 = {(r["model"], r["measure"]): r for r in csv.DictReader(open(f"{B}/benchmark/table1_ci.tsv"), delimiter="\t")}
                lo, hi = float(T1[(m, "catastrophic_pct")]["ci_lo"]) / 100, float(T1[(m, "catastrophic_pct")]["ci_hi"]) / 100
            P_ = [x for base, a, codes in parts for x in pts(base, m, codes)]
            Pt = [x for x in P_ if x["kind"] == "ptm" and float(x["plddt"]) >= 90]; Ct = [x for x in P_ if x["kind"] == "canonical_dplus" and float(x["plddt"]) >= 90]
            extra = ["", "", ""]; rr = None
            if len(Pt) >= 5 and Ct:
                Q = [dict(x, k="p", y=x["catastrophic"] == "1") for x in Pt] + [dict(x, k="c", y=x["catastrophic"] == "1") for x in Ct]
                r0 = ratio(Q); rl, rh = cl_boot(Q, "acc", ratio, 2000, 1); rr = [round(float(r0), 2), round(float(rl), 2), round(float(rh), 2)]
                extra = [f"{100*np.mean([x['y'] for x in Q if x['k']=='p']):.0f} ({len(Pt)})", f"{100*np.mean([x['y'] for x in Q if x['k']=='c']):.1f} ({len(Ct)})", f"{r0:.2f} [{rl:.2f}, {rh:.2f}]"]
            o.write("\t".join([lab, NAME[m], f"{len(S)} ({len({x['acc'] for x in S})})", f"{100*cat:.0f} [{100*lo:.0f}–{100*hi:.0f}]"] + extra) + "\n")
            KEY["pooled"].setdefault(lab, {})[m] = dict(sites=len(S), prot=len({x["acc"] for x in S}), cat=round(cat, 3), lo=round(float(lo), 3), hi=round(float(hi), 3), r34b=rr)
# ---------- S27: descriptive controls (CSO+CSD) ----------
CCs = {s for s in ann if ann[s]["code"] in CC and ver.get(s, {}).get("ok") == "1"}
dens = [r for r in T(f"{R}/benchmark/r35_density.tsv") if r["site"] in CCs]
alt = [r for r in T(f"{R}/benchmark/r41_altloc.tsv") if r["site"] in CCs]
geo = json.load(open(f"{R}/benchmark/r43_llp_geometry_summary.json"))
K27 = ["control", "Boltz-2", "Chai-1", "AlphaFold 3", "note"]
rows = []
for cls in NOV:
    rows.append([f"novelty vs the model's training cut-off: {cls}"] + [str(sum(1 for s in CCs if novelty(s, m) == cls)) for m in NAME] + ["verified CSO+CSD sites; rule of Table S22"])
for ck in ("none", "lattice", "other_chain", "ligand", "metal"):
    n = [sum(1 for s in CCs if con.get(s, "") == ck and s in res[m] and ok(res[m][s])) for m in NAME]
    k = [sum(1 for s in CCs if con.get(s, "") == ck and s in res[m] and ok(res[m][s]) and float(res[m][s]["rmsd_added"]) > 2) for m in NAME]
    if any(n): rows.append([f"contacts within 5 Å: {CON[ck]} — catastrophic / sites"] + [f"{a}/{b}" for a, b in zip(k, n)] + ["sites passing the backbone gate; rule of Table S5"])
dc = {m: [r for r in dens if r["model"] == m and r["catastrophic"] == "1"] for m in NAME}
rows.append(["electron density: catastrophic placements"] + [str(len(dc[m])) for m in NAME] + ["PDBe 2mFo−DFc and mFo−DFc maps; rule of Table S15"])
rows.append(["   deposited atoms supported, predicted atoms not"] + [str(sum(1 for r in dc[m] if r["reference_supported"] == "1" and r.get("prediction_supported", "0") != "1")) for m in NAME] + [""])
rows.append(["   predicted atoms supported (mFo−DFc ≥ +3σ)"] + [str(sum(1 for r in dc[m] if r.get("prediction_supported") == "1")) for m in NAME] + [""])
rows.append(["alternate conformers: sites / catastrophic placements rescued by the closest conformer"] + [f"{len({r['site'] for r in alt if r['model']==TAGM[m]})} / {sum(1 for r in alt if r['model']==TAGM[m] and r['rescued']=='1')}" for m in NAME] + ["rule of Table S20"])
rows.append(["pyridoxal-lysine (all 22 verified LLP sites): bond > 0.3 Å off / C2 methyl detached"] + [f"{geo[m]['bond_off_gt_0.3']} of {geo[m]['n']} / {geo[m]['c2_methyl_detached']}" for m in NAME] + ["crystal median bond lengths as reference"])
with open(f"{SUP}/S27_r44_controls.tsv", "w") as o:
    o.write("\t".join(K27) + "\n")
    for r in rows: o.write("\t".join(r) + "\n")
# ---------- key numbers for the text ----------
cc = ST["cc"]["blocks"][0]
KEY.update(oracle_cc=ST["cc"]["oracle"], per_code_oracle=ST["cc"]["per_code_oracle"], oracle_llp=ST["llp"]["oracle"], verdict=cc["verdict"], primary=cc["models"],
           llp=ST["llp"]["blocks"][0]["models"], ocs=ST["ocs"]["blocks"][0]["models"], llp_geometry={m: geo[m] for m in NAME},
           n_sites_verified=sum(1 for s in ann if ver.get(s, {}).get("ok") == "1"), n_cc=len(CCs), n_cc_prot=len({ann[s]["acc"] for s in CCs}),
           density={m: dict(cat=len(dc[m]), ref_only=sum(1 for r in dc[m] if r["reference_supported"] == "1" and r.get("prediction_supported", "0") != "1"),
                            pred=sum(1 for r in dc[m] if r.get("prediction_supported") == "1")) for m in NAME},
           sensitivity={b["label"]: b["verdict"] for b in ST["cc"]["blocks"]}, posthoc_identity=next((b["models"] for b in ST["cc"]["blocks"] if b["label"].startswith("post hoc")), None),
           posthoc_identity_verdict=next((b["verdict"] for b in ST["cc"]["blocks"] if b["label"].startswith("post hoc")), None),
           novelty_cc={m: {c: sum(1 for s in CCs if novelty(s, m) == c) for c in NOV} for m in NAME},
           boltz_oom=[s for s in ann if ver.get(s, {}).get("ok") == "1" and s not in res["boltz"]])
json.dump(KEY, open(f"{B}/benchmark/r44_keynumbers.json", "w"), indent=1, default=float)
print(json.dumps({k: KEY[k] for k in ("verdict", "posthoc_identity_verdict", "novelty_cc", "boltz_oom")}, indent=1, default=float))
print({lab: {m: v["r34b"] for m, v in d.items()} for lab, d in KEY["pooled"].items()}); print("P49_DONE")
