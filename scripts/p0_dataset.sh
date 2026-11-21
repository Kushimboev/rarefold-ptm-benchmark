#!/usr/bin/env bash
# Phase 0 — RareFold/PTM benchmark dataset.
# Manba: PDBe REST. in_pdb -> nomzod yozuvlar; modified_AA_or_NA -> QOLDIQ darajasida (zanjir+raqam+kod, faqat polimer);
# summary -> release_date; experiment -> rezolyutsiya. Struktura fayllari yuklanmaydi, faqat metadata.
set -u
P=/home/md/Desktop/Shavkat_PhD/RareFold_PTM; D=$P/dataset; R=$D/raw
mkdir -p "$R"
CODES="MHO CSO CSD OCS CSX CSS CME YCM SEP TPO PTR MLZ M3L MLY ALY HYP KCX CGU PCA LLP HIC SAH YOF PFF FTR CAS CAF CMH MSE"
echo "[1/4] in_pdb ro'yxatlari (kesh)"
for c in $CODES; do
  f=$R/in_pdb_$c.json
  if [ ! -s "$f" ]; then curl -s --retry 3 --max-time 90 "https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/$c" -o "$f"; sleep 0.2; fi
done
echo "[2/4] nomzod ID lar"
python3 - "$R" "$D" <<'PY2'
import sys,json,os,glob
R,D=sys.argv[1],sys.argv[2]
ids=set(); bad=[]
for f in sorted(glob.glob(os.path.join(R,"in_pdb_*.json"))):
    code=os.path.basename(f)[7:-5]
    try: d=json.load(open(f))
    except Exception as e: bad.append((code,"json:"+str(e)[:40])); continue
    for v in d.values():
        if not isinstance(v,list): bad.append((code,"shakl:"+str(type(v).__name__))); continue
        for rec in v:
            if isinstance(rec,dict): pid=rec.get("pdb_id")
            else: bad.append((code,"element:str")); pid=None
            if pid: ids.add(pid.lower())
open(os.path.join(D,"candidate_ids.txt"),"w").write("\n".join(sorted(ids))+"\n")
print("nomzod yozuv:",len(ids),"| muammoli kod:",sorted(set(b[0] for b in bad)) or "yo'q")
PY2
echo "[3/4] batch metadata (summary / experiment / modified_AA_or_NA)"
rm -f "$R"/b_*
split -l 300 -d -a 4 "$D/candidate_ids.txt" "$R/b_"
n=0
for b in "$R"/b_[0-9]*; do
  [ -f "$b" ] || continue
  for ep in summary experiment modified_AA_or_NA; do
    out="$b.$ep.json"
    [ -s "$out" ] || paste -sd, "$b" | curl -s --retry 3 --max-time 240 -X POST --data-binary @- \
        "https://www.ebi.ac.uk/pdbe/api/pdb/entry/$ep/" -o "$out"
  done
  n=$((n+1)); [ $((n%10)) -eq 0 ] && echo "  ...$n batch"
done
echo "  batch jami: $n"
echo "[4/4] qoldiq jadvali + sonlar"
python3 - "$R" "$D" <<'PY3'
import sys,json,glob,os,collections
R,D=sys.argv[1],sys.argv[2]
CODES=set("MHO CSO CSD OCS CSX CSS CME YCM SEP TPO PTR MLZ M3L MLY ALY HYP KCX CGU PCA LLP HIC SAH YOF PFF FTR CAS CAF CMH MSE".split())
def load(ep):
    out={}
    for f in glob.glob(os.path.join(R,f"b_*.{ep}.json")):
        try: d=json.load(open(f))
        except Exception: continue
        for k,v in d.items():
            if v: out[k.lower()]=v
    return out
summ,expr,modr = load("summary"), load("experiment"), load("modified_AA_or_NA")
rel={k:str(v[0].get("release_date") or "") for k,v in summ.items()}
res={}
for k,v in expr.items():
    r=v[0].get("resolution")
    if r is not None:
        try: res[k]=float(r)
        except Exception: pass
rows=[]
for pid,lst in modr.items():
    for m in lst:
        c=m.get("chem_comp_id")
        if c not in CODES: continue
        rows.append(dict(pdb_id=pid, code=c, chain=m.get("struct_asym_id") or m.get("chain_id"),
                         auth_chain=m.get("chain_id"), res_num=m.get("residue_number"),
                         auth_res=m.get("author_residue_number"), entity=m.get("entity_id"),
                         alt=m.get("alternate_conformers"), desc=(m.get("description") or "")[:60],
                         release=rel.get(pid,""), res=res.get(pid,"")))
cols="pdb_id code chain auth_chain res_num auth_res entity alt release res desc".split()
with open(os.path.join(D,"residues.tsv"),"w") as o:
    o.write("\t".join(cols)+"\n")
    for r in sorted(rows,key=lambda x:(x["pdb_id"],str(x["chain"]),str(x["res_num"]))):
        o.write("\t".join(str(r[c]) for c in cols)+"\n")

OX=set("MHO CSO CSD OCS CSX CSS CME YCM".split()); PH=set("SEP TPO PTR".split()); ME=set("MLZ M3L MLY ALY".split())
L=[]
L.append(f"nomzod yozuv (in_pdb)\t{len(open(os.path.join(D,'candidate_ids.txt')).read().split())}")
L.append(f"modified_AA_or_NA javob bergan yozuv\t{len(modr)}")
L.append(f"polimerdagi modifikatsiyalangan qoldiq (bizning 29 kod)\t{len(rows)}")
L.append(f"shundan unikal yozuv\t{len(set(r['pdb_id'] for r in rows))}")
def cnt(sub,maxres,date=None):
    s=set()
    for r in sub:
        if not isinstance(r["res"],float) or r["res"]>maxres: continue
        if date and (not r["release"] or r["release"]<date): continue
        s.add(r["pdb_id"])
    return len(s)
L.append("")
L.append("guruh\tfiltr\tsana\tunikal yozuv\tqoldiq soni")
for lab,g in [("oksidlangan Cys/Met",OX),("fosfo",PH),("metil/atsetil-Lys",ME),("hammasi (MSE siz)",CODES-{"MSE"})]:
    sub=[r for r in rows if r["code"] in g]
    for mr in (2.0,2.5):
        for dt,dl in [(None,"hamma"),("20250701","2025-07-01+"),("20260101","2026-01-01+")]:
            nres=sum(1 for r in sub if isinstance(r["res"],float) and r["res"]<=mr and (not dt or (r["release"] and r["release"]>=dt)))
            L.append(f"{lab}\tres<={mr}\t{dl}\t{cnt(sub,mr,dt)}\t{nres}")
L.append("")
L.append("--- kod bo'yicha: unikal yozuv (res<=2.0A) / qoldiq soni ---")
by=collections.defaultdict(lambda:[set(),0])
for r in rows:
    if isinstance(r["res"],float) and r["res"]<=2.0:
        by[r["code"]][0].add(r["pdb_id"]); by[r["code"]][1]+=1
for c,(e,n) in sorted(by.items(),key=lambda x:-len(x[1][0])): L.append(f"{c}\t{len(e)}\t{n}")
open(os.path.join(D,"counts.txt"),"w").write("\n".join(L)+"\n")
print("\n".join(L[:12]))
PY3
echo DONE
