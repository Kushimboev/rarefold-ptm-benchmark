#!/usr/bin/env python3
"""R40 (POST HOC — tashqi taqriz 2026-12-02, M1): 176 hold-out sayt uchun har modelning O'Z o'quv cut-off'i bo'yicha leakage.
  seen_exact — o'sha UniProt'ning cut-off'dan oldin relize bo'lgan PDB yozuvi bor (SIFTS + PDBe relize sanasi);
  maxid      — cut-off'dan oldingi har qanday PDB polimer entity'siga eng katta ketma-ketlik identligi (RCSB sequence search,
               MMseqs2, identity ≥ 0.30, e ≤ 0.1); hit bo'lmasa 0.
  sinf: seen_exact | homolog (seen_exact emas, maxid ≥ 0.30) | novel.
Eslatma: p2d_leakage.py dagi "88 %" hold-out cut-off'i (2025-07-01) bo'yicha va 212 juftlik saytida edi — o'quv cut-off'i emas.
Chiqish: benchmark/r40_holdout_leakage.tsv, benchmark/r40_strata.tsv"""
import os, sys, gzip, json, csv, time, collections, urllib.request
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); sys.path.insert(0, f"{BASE}/scripts")
import p4_boltz_pilot as P
SIFTS = os.environ.get("RFPTM_SIFTS", "/home/md/rarefold_db/sifts/uniprot_segments_observed.tsv.gz"); UA = "RareFoldPTM-benchmark/0.1"
CUT = {"rarefold": 20210930, "boltz": 20230601, "chai": 20210112, "af3": 20210930}
CACHE = f"{BASE}/benchmark/r40_cache.json"
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {"rel": {}, "seq": {}}
valid = {r["site"] for r in csv.DictReader(open(f"{BASE}/benchmark/target_verify.tsv"), delimiter="\t") if r["ok"] == "1"}
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t") if r["site"] in valid}
def post(url, data, ctype):
    for a in range(5):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": UA, "Content-Type": ctype})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.status, r.read().decode()
        except urllib.error.HTTPError as e:
            if e.code in (204, 404, 400): return e.code, ""   # 400: juda qisqa ketma-ketlik (masalan 11 qoldiq) — hit yo'q deb olinadi
            time.sleep(4 * (a + 1))
        except Exception: time.sleep(4 * (a + 1))
    raise RuntimeError(url)
def release_dates(ids):
    need = sorted({i.lower() for i in ids} - set(cache["rel"]))
    for i in range(0, len(need), 200):
        st, txt = post("https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/", ",".join(need[i:i+200]).encode(), "application/x-www-form-urlencoded")
        d = json.loads(txt) if txt else {}
        for k in need[i:i+200]:
            try: cache["rel"][k] = int(str(d[k][0]["release_date"])[:8])
            except Exception: cache["rel"][k] = 99999999
    return {i.lower(): cache["rel"][i.lower()] for i in ids}
# 1) seen_exact (SIFTS)
accs = {a["acc"] for a in ann.values()}; acc2pdb = collections.defaultdict(set)
with gzip.open(SIFTS, "rt", errors="replace") as fh:
    fh.readline()
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[2] in accs: acc2pdb[p[2]].add(p[0].lower())
rel = release_dates({p for v in acc2pdb.values() for p in v})
# 2) gomologlar (RCSB sequence search, eng kech cut-off'dan oldingi hamma entity)
seqs = {}
for s in ann:
    canon, _ = P.parse_ncaa(P.read_fasta(f"{P.SITES}/{s}/{s}.fasta")); seqs[s] = canon
for k, sq in enumerate(sorted(set(seqs.values()))):
    if sq in cache["seq"]: continue
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "sequence", "parameters": {"evalue_cutoff": 0.1, "identity_cutoff": 0.3, "sequence_type": "protein", "value": sq}},
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.initial_release_date", "operator": "less", "value": "2023-06-01"}}]},
         "return_type": "polymer_entity", "request_options": {"paginate": {"start": 0, "rows": 10000}, "results_content_type": ["experimental"], "scoring_strategy": "sequence", "results_verbosity": "verbose"}}
    st, txt = post("https://search.rcsb.org/rcsbsearch/v2/query", json.dumps(q).encode(), "application/json")
    hits = []
    if txt:
        for r in json.loads(txt).get("result_set", []):
            ids = [m.get("sequence_identity", 0) for sv in r.get("services", []) for n in sv.get("nodes", []) for m in n.get("match_context", [])]
            hits.append((r["identifier"].split("_")[0].lower(), max(ids) if ids else 0))
    cache["seq"][sq] = hits
    if k % 20 == 0: json.dump(cache, open(CACHE, "w")); print(f"  seq {k}", flush=True)
json.dump(cache, open(CACHE, "w"))
hrel = release_dates({h[0] for v in cache["seq"].values() for h in v}); json.dump(cache, open(CACHE, "w"))
# 3) sayt jadvali
cols = ["site", "code", "chem_class", "acc"] + [f"{x}_{m}" for m in CUT for x in ("seen_exact", "maxid", "class")]
rows = []
for s, a in sorted(ann.items()):
    r = {"site": s, "code": s.split("_")[0], "chem_class": a["chem_class"], "acc": a["acc"]}
    for m, c in CUT.items():
        se = any(rel.get(p, 99999999) < c for p in acc2pdb.get(a["acc"], ()) if p != a["pdb"].lower())
        mx = max([i for p, i in cache["seq"].get(seqs[s], []) if hrel.get(p, 99999999) < c] or [0])
        r[f"seen_exact_{m}"] = int(se); r[f"maxid_{m}"] = f"{mx:.2f}"; r[f"class_{m}"] = "seen_exact" if se else ("homolog" if mx >= 0.30 else "novel")
    rows.append(r)
with open(f"{BASE}/benchmark/r40_holdout_leakage.tsv", "w") as o:
    o.write("\t".join(cols) + "\n"); [o.write("\t".join(str(r[c]) for c in cols) + "\n") for r in rows]
for m in CUT:
    c = collections.Counter(r[f"class_{m}"] for r in rows); cx = collections.Counter(r[f"class_{m}"] for r in rows if r["chem_class"] == "oxidation")
    print(f"{m:9} cut-off {CUT[m]}: all {dict(c)} · oxidation {dict(cx)}")
