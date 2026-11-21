#!/usr/bin/env bash
# Phase 0c — juftlarni tasdiqlash: residue_listing dan qoldiq nomini o'qib,
# WT tomonda kanonik ota-qoldiq, modifikatsiyalangan tomonda aynan o'sha kod turishini tekshirish.
set -u
P=/home/md/Desktop/Shavkat_PhD/RareFold_PTM; D=$P/dataset; R3=$D/raw3
mkdir -p "$R3"
awk -F'\t' 'NR>1{print $5"\n"$10}' "$D/pairs.tsv" | sort -u > "$R3/need_ids.txt"
echo "[1/2] residue_listing yuklash: $(wc -l < "$R3/need_ids.txt") struktura (parallel 6)"
export R3
cat "$R3/need_ids.txt" | xargs -P 6 -I{} bash -c '
  f="$R3/rl_{}.json"
  [ -s "$f" ] || curl -s --retry 3 --max-time 120 "https://www.ebi.ac.uk/pdbe/api/pdb/entry/residue_listing/{}" -o "$f"
'
echo "  yuklangan: $(ls "$R3"/rl_*.json 2>/dev/null | wc -l)"
echo "[2/2] tekshirish"
python3 - "$D" "$R3" <<'PY'
import sys, json, os, collections
D, R3 = sys.argv[1], sys.argv[2]
PARENT = dict(MHO="MET", CSO="CYS", CSD="CYS", OCS="CYS", CSX="CYS", CSS="CYS", CME="CYS", YCM="CYS",
              SEP="SER", TPO="THR", PTR="TYR", MLZ="LYS", M3L="LYS", MLY="LYS", ALY="LYS", KCX="LYS",
              LLP="LYS", HYP="PRO", CGU="GLU", PCA="GLN", HIC="HIS", YOF="TYR", PFF="PHE", FTR="TRP",
              CAS="CYS", CAF="CYS", CMH="CYS")
cache = {}
def resname(pdb, chain, rnum):
    if pdb not in cache:
        f = os.path.join(R3, f"rl_{pdb}.json")
        m = {}
        try: d = json.load(open(f))
        except Exception: d = {}
        for pid, v in d.items():
            for mol in v.get("molecules", []):
                for ch in mol.get("chains", []):
                    cid = str(ch.get("chain_id"))
                    for r in ch.get("residues", []):
                        m[(cid, r.get("residue_number"))] = r.get("residue_name")
        cache[pdb] = m
    return cache[pdb].get((str(chain), rnum))

rows = []
with open(os.path.join(D, "pairs.tsv")) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    for line in f: rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
ok, rej = [], collections.Counter()
for r in rows:
    mn = resname(r["mod_pdb"], r["mod_chain"], int(r["mod_res"]))
    wn = resname(r["wt_pdb"], r["wt_chain"], int(r["wt_res"]))
    if mn is None or wn is None: rej["ma'lumot yo'q"] += 1; continue
    if mn != r["code"]: rej[f"mod tomon {r['code']} emas ({mn})"] += 1; continue
    exp = PARENT.get(r["code"])
    if wn != exp: rej[f"WT tomon {exp} emas ({wn})"] += 1; continue
    r["mod_name"], r["wt_name"] = mn, wn
    ok.append(r)
cols = hdr + ["mod_name", "wt_name"]
with open(os.path.join(D, "pairs_verified.tsv"), "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in sorted(ok, key=lambda x: (x["code"], x["acc"], int(x["unp_pos"]), float(x["wt_resol"]))):
        o.write("\t".join(str(r[c]) for c in cols) + "\n")
us = set((r["acc"], r["unp_pos"], r["code"]) for r in ok)
bcs = collections.Counter(c for a, u, c in us)
OX = set("MHO CSO CSD OCS CSX CSS CME YCM".split()); PH = set("SEP TPO PTR".split())
L = [f"tekshirilgan juft\t{len(rows)}", f"TASDIQLANGAN juft\t{len(ok)}",
     f"TASDIQLANGAN UNIKAL SAYT\t{len(us)}",
     f"  oksidlangan Cys/Met\t{sum(n for c,n in bcs.items() if c in OX)}",
     f"  fosfo\t{sum(n for c,n in bcs.items() if c in PH)}",
     f"unikal mod struktura\t{len(set(r['mod_pdb'] for r in ok))}",
     f"unikal WT struktura\t{len(set(r['wt_pdb'] for r in ok))}", "", "kod\tsayt"]
L += [f"{c}\t{bcs[c]}" for c in sorted(bcs, key=lambda x: -bcs[x])]
L += ["", "--- rad etish sabablari ---"] + [f"{k}\t{v}" for k, v in rej.most_common(12)]
open(os.path.join(D, "pairs_verified_counts.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
PY
echo VERIFY_DONE
