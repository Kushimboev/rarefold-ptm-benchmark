#!/usr/bin/env python3
"""Phase 0b v2 — matched pair izlash (SIFTS flat fayl bilan).
Juft = bir xil UniProt oqsilning (A) modifikatsiyalangan qoldiqli strukturasi va
(B) o'sha UniProt pozitsiyasini qoplab turgan, lekin u yerda modifikatsiya YO'Q strukturasi.
Mapping offline: /home/md/rarefold_db/sifts/uniprot_segments_observed.tsv.gz (PDBe res_num <-> UniProt pozitsiya).
API faqat sheriklar uchun: /entry/experiment (rezolyutsiya) va /entry/modified_AA_or_NA (batch POST ishlaydi).
"""
import json, os, gzip, collections, subprocess

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
D, R2 = f"{BASE}/dataset", f"{BASE}/dataset/raw2"
SIFTS = os.environ.get("RFPTM_SIFTS", "/home/md/rarefold_db/sifts/uniprot_segments_observed.tsv.gz")
API = "https://www.ebi.ac.uk/pdbe/api"
MAXRES, MINDATE, CAP = 2.5, "20250701", 12
os.makedirs(R2, exist_ok=True)
CODES = set("MHO CSO CSD OCS CSX CSS CME YCM SEP TPO PTR MLZ M3L MLY ALY HYP KCX CGU PCA LLP HIC YOF PFF FTR CAS CAF CMH".split())
PARENT = dict(MHO="MET", CSO="CYS", CSD="CYS", OCS="CYS", CSX="CYS", CSS="CYS", CME="CYS", YCM="CYS",
              SEP="SER", TPO="THR", PTR="TYR", MLZ="LYS", M3L="LYS", MLY="LYS", ALY="LYS", KCX="LYS",
              LLP="LYS", HYP="PRO", CGU="GLU", PCA="GLN", HIC="HIS", YOF="TYR", PFF="PHE", FTR="TRP",
              CAS="CYS", CAF="CYS", CMH="CYS")

def batch_post(ep, ids, tag, size=200):
    res, ids = {}, sorted(set(ids))
    for i in range(0, len(ids), size):
        c = f"{R2}/{tag}_{ep}_{i//size:04d}.json"
        if os.path.exists(c) and os.path.getsize(c) > 2:
            try: res.update({k.lower(): v for k, v in json.load(open(c)).items() if v}); continue
            except Exception: pass
        out = subprocess.run(["curl", "-s", "--retry", "3", "--max-time", "240", "-X", "POST",
                              "--data-binary", ",".join(ids[i:i+size]), f"{API}/pdb/entry/{ep}/"],
                             capture_output=True, timeout=300).stdout
        try: d = json.loads(out)
        except Exception: d = {}
        open(c, "w").write(json.dumps(d))
        res.update({k.lower(): v for k, v in d.items() if v})
        if (i//size) % 25 == 0: print(f"  {ep} batch {i//size}", flush=True)
    return res

# --- 1. SIFTS indeks
seg_by_chain = collections.defaultdict(list)   # (pdb,chain) -> [(acc,rb,re,sb,se)]
seg_by_acc = collections.defaultdict(list)     # acc -> [(pdb,chain,rb,re,sb,se)]
with gzip.open(SIFTS, "rt") as f:
    for line in f:
        if line.startswith("#") or line.startswith("PDB\t"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9: continue
        pdb, ch, acc = p[0].lower(), p[1], p[2]
        try: rb, re_, sb, se = int(p[3]), int(p[4]), int(p[7]), int(p[8])
        except ValueError: continue
        seg_by_chain[(pdb, ch)].append((acc, rb, re_, sb, se))
        seg_by_acc[acc].append((pdb, ch, rb, re_, sb, se))
print(f"SIFTS: {len(seg_by_chain)} zanjir, {len(seg_by_acc)} UniProt", flush=True)

# --- 2. anchorlar (hold-out)
anchors = []
with open(f"{D}/residues.tsv") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    for line in f:
        r = dict(zip(hdr, line.rstrip("\n").split("\t")))
        if r["code"] not in CODES: continue
        try: res, rn = float(r["res"]), int(r["res_num"])
        except Exception: continue
        if res > MAXRES or not r["release"] or r["release"] < MINDATE: continue
        for acc, rb, re_, sb, se in seg_by_chain.get((r["pdb_id"], r["auth_chain"]), []):
            if rb <= rn <= re_:
                anchors.append(dict(acc=acc, unp=sb + (rn - rb), code=r["code"], pdb=r["pdb_id"],
                                    chain=r["auth_chain"], rn=rn, resol=res, rel=r["release"]))
sites = {(a["acc"], a["unp"], a["code"]): a for a in anchors}
print(f"anchor: {len(anchors)} | unikal sayt: {len(sites)} | unikal UniProt: {len(set(a['acc'] for a in anchors))}", flush=True)

# --- 3. sherik nomzodlar (offline), saytga CAP ta
cand = collections.defaultdict(list)
for key, a in sites.items():
    for pdb, ch, rb, re_, sb, se in seg_by_acc.get(a["acc"], []):
        if pdb == a["pdb"]: continue
        if sb <= a["unp"] <= se:
            cand[key].append((pdb, ch, rb + (a["unp"] - sb)))
tot = sum(len(v) for v in cand.values())
for k in cand: cand[k] = sorted(cand[k])[:CAP]
pids = {p for v in cand.values() for p, c, r in v}
print(f"sherik nomzod (hammasi {tot}, saytga <= {CAP} => {sum(len(v) for v in cand.values())}) | unikal struktura: {len(pids)}", flush=True)

# --- 4. sheriklar metadata
p_exp = batch_post("experiment", pids, "B")
p_mod = batch_post("modified_AA_or_NA", pids, "B")
p_sum = batch_post("summary", pids, "B")
p_res = {}
for k, v in p_exp.items():
    try: p_res[k] = float(v[0].get("resolution"))
    except Exception: pass

# --- 5. juftlash
pairs = []
for key, a in sites.items():
    for pdb, ch, rn in cand.get(key, []):
        qr = p_res.get(pdb)
        if qr is None or qr > MAXRES: continue
        if any(m.get("chem_comp_id") in CODES and str(m.get("chain_id")) == str(ch)
               and m.get("residue_number") == rn for m in (p_mod.get(pdb) or [])): continue
        pairs.append(dict(acc=a["acc"], unp_pos=a["unp"], code=a["code"], parent=PARENT.get(a["code"], "?"),
                          mod_pdb=a["pdb"], mod_chain=a["chain"], mod_res=a["rn"], mod_resol=a["resol"],
                          mod_release=a["rel"], wt_pdb=pdb, wt_chain=ch, wt_res=rn, wt_resol=qr,
                          wt_release=str((p_sum.get(pdb) or [{}])[0].get("release_date") or "")))
cols = "acc unp_pos code parent mod_pdb mod_chain mod_res mod_resol mod_release wt_pdb wt_chain wt_res wt_resol wt_release".split()
with open(f"{D}/pairs.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for p in sorted(pairs, key=lambda x: (x["code"], x["acc"], x["unp_pos"], x["wt_resol"])):
        o.write("\t".join(str(p[c]) for c in cols) + "\n")

us = set((p["acc"], p["unp_pos"], p["code"]) for p in pairs)
bc = collections.Counter(p["code"] for p in pairs)
bcs = collections.Counter(c for a, u, c in us)
OX = set("MHO CSO CSD OCS CSX CSS CME YCM".split()); PH = set("SEP TPO PTR".split())
L = [f"juft (hamma kombinatsiya)\t{len(pairs)}",
     f"UNIKAL SAYT (acc+pozitsiya+kod) = R1b mezoni\t{len(us)}",
     f"  shundan oksidlangan Cys/Met\t{sum(n for c,n in bcs.items() if c in OX)}",
     f"  shundan fosfo\t{sum(n for c,n in bcs.items() if c in PH)}",
     f"unikal modifikatsiyalangan struktura\t{len(set(p['mod_pdb'] for p in pairs))}",
     f"unikal WT struktura\t{len(set(p['wt_pdb'] for p in pairs))}",
     "", "kod\tunikal sayt\tjuft"] + [f"{c}\t{bcs[c]}\t{bc[c]}" for c in sorted(bcs, key=lambda x: -bcs[x])]
open(f"{D}/pairs_counts.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L), flush=True)
print("PAIRS_DONE", flush=True)
