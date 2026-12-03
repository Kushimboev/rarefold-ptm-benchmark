#!/usr/bin/env python3
"""v7: R44 (mustaqil takrorlash to'plami) uchun Supporting Information jadvallari va matn uchun asosiy raqamlar.
Manba: r44/ (p46 census, p48 altloc QC, p5, p47 hukm statistikasi JSON, p40 yangilik, p12 kontaktlar, p28 zichlik, p41 altloc, p45 LLP geometriya)
va birlashtirilgan (asosiy + R44) taqqoslash uchun asosiy benchmark/ (results_*_s5, r34_points_*).
Chiqish: paper/supplement/S24_r44_census.tsv, S25_r44_verdict.tsv, S26_pooled_primary_r44.tsv, S27_r44_controls.tsv, benchmark/r44_keynumbers.json"""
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
# ---------- S24: census ----------
K24 = ["site", "stratum", "code", "uniprot", "pdb", "chain", "label_seq", "released", "resolution_A", "rsa", "input_verified", "altloc_qc",
       "gate_boltz2", "gate_chai1", "gate_af3", "contacts_5A", "same_protein_before_cutoff_af3", "class_af3"]
with open(f"{SUP}/S24_r44_census.tsv", "w") as o:
    o.write("\t".join(K24) + "\n")
    for s in sorted(ann, key=lambda x: (stratum(ann[x]["code"]), x)):
        a = ann[s]; v = ver.get(s, {}); q = qc.get(s, {})
        g = lambda m: ("excl." if v.get("ok") != "1" else ("incomplete" if res[m].get(s, {}).get("complete") != "1" else ("pass" if res[m].get(s, {}).get("bb_gate") == "1" else "fail")))
        row = [s, stratum(a["code"]), a["code"], a["acc"], a["pdb"], a["chain"], a["res_num"], a["release"], a["resol"], a.get("rsa", ""),
               "yes" if v.get("ok") == "1" else f"no ({v.get('reason','')})", "pass" if q.get("qc_ok") == "1" else "excluded (modification only in alt B/C)",
               g("boltz"), g("chai"), g("af3"), con.get(s, ""), nov.get(s, {}).get("seen_exact_af3", ""), nov.get(s, {}).get("class_af3", "")]
        o.write("\t".join(str(x) for x in row) + "\n")
# ---------- S25: hukm statistikasi ----------
ST = {t: json.load(open(f"{R}/benchmark/r44_{t}_stats.json")) for t in ("cc", "ocs", "llp")}
K25 = ["stratum / analysis", "model", "sites (proteins)", "added atoms, site median (Å)", "added atoms, UniProt median (Å)", "2 × oracle (Å)",
       "neighbours whole side chain, UniProt median (Å)", "d = added − distal δ+ neighbours, median [95 % CI] (Å)", "> 2 Å, % [95 % CI]", "verdict (pre-registered rule)"]
LAB = {"BIRLAMCHI": "primary", "sezgirlik: uch model umumiy kesishmasi": "sensitivity: common to all three models", "sezgirlik: faqat ko'milgan (RSA < 0.20)": "sensitivity: buried only (RSA < 0.20)",
       "sezgirlik: faqat CSD": "sensitivity: CSD only (per-code oracle)", "sezgirlik: faqat CSO": "sensitivity: CSO only (per-code oracle)",
       "sezgirlik: asosiyga < 40 % identlik": "sensitivity: < 40 % identity to primary oxidation proteins"}
VER = lambda v: (v.replace("TAKRORLANDI", "replicated").replace("QISMAN", "partial").replace("TAKRORLANMADI", "not replicated").replace("NOANIQ", "inconclusive")
                 .replace("(ii) o'tmagan", "(ii) not met").replace("(i) o'tmagan", "(i) not met").replace("(< 10 oqsil kamida bitta modelda)", "(< 10 proteins in at least one model)")
                 .replace("chai", "Chai-1").replace("af3", "AlphaFold 3").replace("boltz", "Boltz-2").replace("o`tgan", "met").replace("model)", "model(s))"))
with open(f"{SUP}/S25_r44_verdict.tsv", "w") as o:
    o.write("\t".join(K25) + "\n")
    for t, pre in (("cc", "CSO+CSD"), ("ocs", "OCS"), ("llp", "LLP")):
        for b in ST[t]["blocks"]:
            lab = next((v for k, v in LAB.items() if b["label"].startswith(k)), b["label"])
            for m in NAME:
                x = b["models"][m]
                if not x["sites"]: o.write(f"{pre} — {lab}\t{NAME[m]}\t0\t—\t—\t{f2(2*b['oracle'])}\t—\t—\t—\t{VER(b['verdict']) if m == 'boltz' else ''}\n"); continue
                o.write("\t".join([f"{pre} — {lab}", NAME[m], f"{x['sites']} ({x['prot']})", f2(x["added_site"]), f2(x["added_u"]), f2(2 * b["oracle"]), f2(x["nbw_u"]),
                                   f"{x['d']:+.2f} [{x['d_lo']:+.2f}, {x['d_hi']:+.2f}]", f"{pc(x['cat'])} [{pc(x['cat_lo'])}–{pc(x['cat_hi'])}]",
                                   VER(b["verdict"]) if m == "boltz" else ""]) + "\n")
# ---------- S26: birlashtirilgan (asosiy + R44) ----------
rng0 = lambda seed: np.random.default_rng(seed)
def cl_boot(items, key, stat, n, seed):
    rng = rng0(seed); by = collections.defaultdict(list)
    for x in items: by[x[key]].append(x)
    ks = list(by); vals = []
    for _ in range(n):
        smp = [x for k in rng.choice(ks, len(ks)) for x in by[k]]; v = stat(smp)
        if v is not None and not np.isnan(v): vals.append(v)
    return np.percentile(vals, [2.5, 97.5]) if vals else (np.nan, np.nan)
pann = {r["site"]: r for r in T(f"{B}/dataset/holdout_sites_annot.tsv")}
def sites(base, a, m, codes):
    return [dict(acc=a[r["site"]]["acc"], y=float(r["rmsd_added"]) > 2) for r in T(f"{base}/benchmark/results_{TAGM[m]}.tsv") if ok(r) and r["code"] in codes]
K26 = ["set", "model", "sites (proteins)", "> 2 Å, % [95 % CI]", "pLDDT ≥ 90: PTM > 2 Å, % (n)", "pLDDT ≥ 90: matched distal canonical > 2 Å, % (n)", "ratio [95 % CI]"]
KEY = {"pooled": {}}
def r34(base, m):
    return [x for x in T(f"{base}/benchmark/r34_points_{m}.tsv") if x["chem"] == "oxidation"]
with open(f"{SUP}/S26_pooled_primary_r44.tsv", "w") as o:
    o.write("\t".join(K26) + "\n")
    for lab, codes in (("CSO+CSD", ("CSO", "CSD")), ("all oxidised Cys/Met", ("CSO", "CSD", "OCS", "MHO"))):
        for setn, parts in (("primary", [(B, pann)]), ("R44", [(R, ann)]), ("pooled", [(B, pann), (R, ann)])):
            for m in NAME:
                S = [x for base, a in parts for x in sites(base, a, m, codes)]
                if not S: continue
                cat = float(np.mean([x["y"] for x in S])); lo, hi = cl_boot(S, "acc", lambda q: float(np.mean([x["y"] for x in q])), 10000, 3)
                extra = ["", "", ""]
                if lab == "all oxidised Cys/Met":
                    pts = [dict(x, acc=x["uniprot"]) for base, a in parts for x in r34(base, m)]
                    Pt = [x for x in pts if x["kind"] == "ptm" and float(x["plddt"]) >= 90]; Ct = [x for x in pts if x["kind"] == "canonical_dplus" and float(x["plddt"]) >= 90]
                    if len(Pt) >= 5 and Ct:
                        Q = [dict(x, k="p", y=x["catastrophic"] == "1") for x in Pt] + [dict(x, k="c", y=x["catastrophic"] == "1") for x in Ct]
                        def ratio(q):
                            a_ = [x["y"] for x in q if x["k"] == "p"]; b_ = [x["y"] for x in q if x["k"] == "c"]
                            if not a_ or not b_: return np.nan
                            fb = np.mean(b_); return np.mean(a_) / fb if fb > 0 else np.inf
                        r0 = ratio(Q); rl, rh = cl_boot(Q, "acc", ratio, 2000, 1)
                        extra = [f"{100*np.mean([x['y'] for x in Q if x['k']=='p']):.0f} ({len(Pt)})", f"{100*np.mean([x['y'] for x in Q if x['k']=='c']):.1f} ({len(Ct)})", f"{r0:.1f} [{rl:.1f}, {rh:.1f}]"]
                        KEY["pooled"].setdefault(setn, {})[m + "_r34b"] = [round(r0, 2), round(float(rl), 2), round(float(rh), 2)]
                o.write("\t".join([lab, setn, NAME[m], f"{len(S)} ({len({x['acc'] for x in S})})", f"{100*cat:.0f} [{100*lo:.0f}–{100*hi:.0f}]"] + extra).replace(f"{lab}\t{setn}", f"{lab} — {setn}") + "\n")
                KEY["pooled"].setdefault(setn, {}).setdefault(lab, {})[m] = dict(sites=len(S), prot=len({x["acc"] for x in S}), cat=round(cat, 3), lo=round(float(lo), 3), hi=round(float(hi), 3))
# ---------- S27: tavsifiy nazoratlar (CSO+CSD) ----------
CC = {s for s in ann if ann[s]["code"] in ("CSO", "CSD") and ver.get(s, {}).get("ok") == "1"}
dens = [r for r in T(f"{R}/benchmark/r35_density.tsv") if r["site"] in CC]
alt = [r for r in T(f"{R}/benchmark/r41_altloc.tsv") if r["site"] in CC]
geo = json.load(open(f"{R}/benchmark/r43_llp_geometry_summary.json"))
K27 = ["control", "Boltz-2", "Chai-1", "AlphaFold 3", "note"]
rows = []
for cls in ("seen_exact", "homolog", "novel"):
    rows.append([f"novelty vs training cut-off: {cls}"] + [str(sum(1 for s in CC if nov.get(s, {}).get(f"class_{m}") == cls)) for m in NAME] + ["CSO+CSD verified sites (p40, same rule as Table S22)"])
for cc_ in ("none", "lattice", "other_chain", "ligand", "metal"):
    n = [sum(1 for s in CC if con.get(s, "").startswith(cc_) and ok(res[m].get(s, {"status": ""}) if s in res[m] else {"status": ""})) for m in NAME]
    k = [sum(1 for s in CC if con.get(s, "").startswith(cc_) and s in res[m] and ok(res[m][s]) and float(res[m][s]["rmsd_added"]) > 2) for m in NAME]
    if any(n): rows.append([f"contacts within 5 Å: {cc_} — catastrophic / sites"] + [f"{a}/{b}" for a, b in zip(k, n)] + ["gate-passing CSO+CSD sites (p12 rule)"])
for m in NAME:
    pass
dc = {m: [r for r in dens if r["model"] == m and r["catastrophic"] == "1"] for m in NAME}
rows.append(["density: catastrophic placements"] + [str(len(dc[m])) for m in NAME] + ["PDBe 2mFo−DFc / mFo−DFc maps (p28, R35 rule)"])
rows.append(["  deposited atoms supported, predicted not"] + [str(sum(1 for r in dc[m] if r["reference_supported"] == "1" and r.get("prediction_supported", "0") != "1")) for m in NAME] + [""])
rows.append(["  prediction supported (mFo−DFc ≥ +3σ)"] + [str(sum(1 for r in dc[m] if r.get("prediction_supported") == "1")) for m in NAME] + [""])
rows.append(["altloc: sites with alternate conformers / catastrophic rescued by closest conformer"] + [f"{len({r['site'] for r in alt if r['model']==TAGM[m]})} / {sum(1 for r in alt if r['model']==TAGM[m] and r['rescued']=='1')}" for m in NAME] + ["p41 (R41 rule)"])
for m in NAME:
    pass
rows.append(["LLP covalent geometry: residues with a bond > 0.3 Å off / C2 methyl detached"] + [f"{geo[m]['bond_off_gt_0.3']}/{geo[m]['n']} / {geo[m]['c2_methyl_detached']}" for m in NAME] + ["p45 (R43 rule), reference: crystal median bond lengths"])
with open(f"{SUP}/S27_r44_controls.tsv", "w") as o:
    o.write("\t".join(K27) + "\n")
    for r in rows: o.write("\t".join(r) + "\n")
# ---------- matn uchun asosiy raqamlar ----------
cc = ST["cc"]["blocks"][0]
KEY.update(oracle_cc=ST["cc"]["oracle"], per_code_oracle=ST["cc"]["per_code_oracle"], verdict=cc["verdict"], primary=cc["models"],
           llp=ST["llp"]["blocks"][0]["models"], ocs=ST["ocs"]["blocks"][0]["models"], llp_geometry={m: geo[m] for m in NAME},
           n_sites_verified=sum(1 for s in ann if ver.get(s, {}).get("ok") == "1"), n_cc=len(CC), n_cc_prot=len({ann[s]["acc"] for s in CC}),
           density={m: dict(cat=len(dc[m]), ref_only=sum(1 for r in dc[m] if r["reference_supported"] == "1" and r.get("prediction_supported", "0") != "1"),
                            pred=sum(1 for r in dc[m] if r.get("prediction_supported") == "1")) for m in NAME},
           sensitivity={b["label"]: b["verdict"] for b in ST["cc"]["blocks"]})
json.dump(KEY, open(f"{B}/benchmark/r44_keynumbers.json", "w"), indent=1, default=float)
print(json.dumps({k: KEY[k] for k in ("verdict", "n_sites_verified", "n_cc", "n_cc_prot", "density")}, indent=1, default=float)); print("P49_DONE")
