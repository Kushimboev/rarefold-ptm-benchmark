"""R32 (REJA §5, o'lchovdan oldin yozilgan 2026-11-24): metil sinfi saytlari — kimyoviy (reduktiv) vs biologik metillash.
Ishlatish: envs/chai1/bin/python scripts/p24_r32_methyl_origin.py -> benchmark/r32_methyl_origin.tsv + hukm"""
import os, sys, csv, gzip, re, json, statistics, urllib.request, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import main_sel as M
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
BASE = M.BASE; BM = M.BM; CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
METH = {"MLY", "MLZ", "M3L"}
RX = re.compile(r"reductive(ly)?\s+(di)?methylat\w*|methylated\s+lysines?", re.I)
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
# to'plam: kamida bitta all-atom modelda main_ok bo'lgan metil saytlar
rows = {m: {r["site"]: r for r in M.results_rows(m)} for m in ("boltz", "chai", "af3")}
sites = sorted({s for m in rows for s, r in rows[m].items() if r["code"] in METH and M.main_ok(r)})
def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "rfptm-benchmark/1.0"})
    with urllib.request.urlopen(req, timeout=60) as f: return f.read().decode()
def L(d, k):
    v = d.get(k, []); return v if isinstance(v, list) else [v]
_unp = {}
def unp_mods(acc):
    if acc not in _unp:
        try:
            j = json.loads(get(f"https://rest.uniprot.org/uniprotkb/{acc}.json"))
            _unp[acc] = {f["location"]["start"]["value"]: f.get("description", "") for f in j.get("features", [])
                         if f.get("type") == "Modified residue" and "methyl" in f.get("description", "").lower()}
        except Exception as e: _unp[acc] = None; print("UniProt xato", acc, e)
    return _unp[acc]
_cif = {}
def entry(pdb, chain):
    if pdb not in _cif:
        with gzip.open(f"{CIF}/{pdb}.cif.gz", "rt", errors="replace") as fh: _cif[pdb] = MMCIF2Dict(fh)
    d = _cif[pdb]; seen = {}
    for ch, ls, cm, alt in zip(d["_atom_site.auth_asym_id"], d["_atom_site.label_seq_id"], d["_atom_site.label_comp_id"], d["_atom_site.label_alt_id"]):
        if ch == chain and ls not in (".", "?"): seen[int(ls)] = cm
    lys = [c for c in seen.values() if c in METH | {"LYS"}]
    frac = sum(c in METH for c in lys) / len(lys) if lys else float("nan")
    txt = " ".join(L(d, "_struct.title") + L(d, "_struct_keywords.text") + L(d, "_exptl_crystal_grow.pdbx_details") + L(d, "_citation.title"))
    pm = [p for p in L(d, "_citation.pdbx_database_id_PubMed") if p not in ("?", ".", "")]
    abst = ""
    for p in pm[:1]:
        try: abst = get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={p}&rettype=abstract&retmode=text")
        except Exception as e: print("PubMed xato", p, e)
    hit = RX.search(txt + " " + abst)
    return frac, len(lys), (hit.group(0) if hit else ""), ",".join(pm)
out = []
for s in sites:
    a = ann[s]; code, pdb, chain, _ = s.split("_", 3)
    frac, nlys, hit, pm = entry(pdb, chain)
    mods = unp_mods(a["acc"]); pos = int(a["unp_pos"]) if a["unp_pos"].isdigit() else None
    bio = bool(mods and pos in mods)
    chem = (frac >= 0.5) or bool(hit)
    lab = "CHEMICAL" if chem else ("BIOLOGICAL" if bio else "UNDETERMINED")
    med_added = {m: rows[m][s]["rmsd_added"] for m in rows if s in rows[m] and M.main_ok(rows[m][s])}
    out.append(dict(site=s, code=code, pdb=pdb, acc=a["acc"], unp_pos=a["unp_pos"], n_lys=nlys, frac_lys_methylated=f"{frac:.3f}",
                    text_hit=hit, pmid=pm, uniprot_methyl=mods.get(pos, "") if mods else ("NA" if mods is None else ""),
                    label=lab, conflict=int(chem and bio), **{f"added_{m}": med_added.get(m, "") for m in rows}))
w = csv.DictWriter(open(f"{BM}/r32_methyl_origin.tsv", "w"), fieldnames=list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
byu = collections.defaultdict(list)
for r in out: byu[r["acc"]].append(r["label"])
ulab = {u: ("CHEMICAL" if sum(x == "CHEMICAL" for x in v) / len(v) >= 0.5 else
            ("BIOLOGICAL" if "BIOLOGICAL" in v else "UNDETERMINED")) for u, v in byu.items()}
print(f"saytlar {len(out)}; yorliqlar", collections.Counter(r["label"] for r in out), "ziddiyat", sum(r["conflict"] for r in out))
for u, v in sorted(byu.items(), key=lambda x: -len(x[1])):
    fr = [float(r["frac_lys_methylated"]) for r in out if r["acc"] == u]
    print(f"  {u:12} n={len(v):3} -> {ulab[u]:12} Lys-ulush median {statistics.median(fr):.2f}; matn {sum(bool(r['text_hit']) for r in out if r['acc']==u)}; UniProt-bio {sum(r['label']=='BIOLOGICAL' or r['conflict']==1 for r in out if r['acc']==u)}")
k = sum(x == "CHEMICAL" for x in ulab.values()); n = len(ulab)
print(f"R32 HUKM: KIMYOVIY UniProt {k}/{n} = {100*k/n:.0f} % ->", "sinf 'chemically dimethylated surface lysines'" if k / n >= 0.5 else "k/n izoh sifatida")
for m in rows:
    c = [float(r[f"added_{m}"]) for r in out if r[f"added_{m}"] and r["label"] == "CHEMICAL"]
    o = [float(r[f"added_{m}"]) for r in out if r[f"added_{m}"] and r["label"] != "CHEMICAL"]
    print(f"  tavsifiy {m}: KIMYOVIY n={len(c)} median {statistics.median(c) if c else float('nan'):.2f} | boshqa n={len(o)} median {statistics.median(o) if o else float('nan'):.2f}")
