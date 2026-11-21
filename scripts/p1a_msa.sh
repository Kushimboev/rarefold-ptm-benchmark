#!/usr/bin/env bash
# Bosqich B-1 — MSA yasash (HHblits, FAQAT CPU; GPU ga tegmaydi).
# Dedupe: bir xil X-ketma-ketlikka bitta MSA, keyin boshqa saytlarga ko'chiriladi.
# Parallellik ataylab past (3 ish x 4 thread = 12/48) — GROMACS uchun CPU qoldiriladi.
set -u
P=/home/md/Desktop/Shavkat_PhD/RareFold_PTM
HH=$P/tools/hh-suite/build/bin/hhblits
DB=/home/md/rarefold_db/uniclust30/uniclust30_2018_08/uniclust30_2018_08
M=$P/benchmark/msa; mkdir -p "$M"
[ -x "$HH" ] || { echo "XATO: hhblits yo'q ($HH)"; exit 1; }
ls "$DB"_*.ff* >/dev/null 2>&1 || { echo "XATO: uniclust30 DB topilmadi ($DB)"; exit 1; }

/home/md/miniconda3/bin/python3 - "$P" "$M" <<'PY'
import os,sys,hashlib,collections,json
P,M=sys.argv[1],sys.argv[2]
B=f"{P}/benchmark/sites"
g=collections.defaultdict(list)
for s in sorted(os.listdir(B)):
    f=os.path.join(B,s,f"{s}_X.fasta")
    if not os.path.exists(f): continue
    seq="".join(l.strip() for l in open(f) if not l.startswith(">"))
    g[hashlib.sha1(seq.encode()).hexdigest()[:12]].append(s)
os.makedirs(M,exist_ok=True)
jobs=[]
for h,sites in g.items():
    rep=sorted(sites)[0]
    src=os.path.join(B,rep,f"{rep}_X.fasta")
    dst=os.path.join(M,f"{h}.fasta")
    if not os.path.exists(dst):
        seq="".join(l.strip() for l in open(src) if not l.startswith(">"))
        open(dst,"w").write(f">{h}\n{seq}\n")
    jobs.append(h)
json.dump({h:sorted(v) for h,v in g.items()},open(os.path.join(M,"groups.json"),"w"),indent=1)
open(os.path.join(M,"jobs.txt"),"w").write("\n".join(sorted(jobs))+"\n")
print(f"MSA ish: {len(jobs)} (saytlar: {sum(len(v) for v in g.values())})")
PY

echo "[hhblits] boshlandi $(date +%H:%M) — 3 ish x 4 thread"
cat "$M/jobs.txt" | xargs -P 3 -I{} bash -c '
  M='"$M"'; HH='"$HH"'; DB='"$DB"'
  a="$M/{}.a3m"
  if [ ! -s "$a" ]; then
    "$HH" -i "$M/{}.fasta" -d "$DB" -E 0.001 -all -n 2 -oa3m "$a" -cpu 4 -maxmem 8 > "$M/{}.hhlog" 2>&1 \
      || { echo "XATO: {}"; rm -f "$a"; }
  fi
'
done=$(ls "$M"/*.a3m 2>/dev/null | wc -l); tot=$(wc -l < "$M/jobs.txt")
echo "[hhblits] tugadi $(date +%H:%M) — $done/$tot"
# a3m ni guruh a'zolariga tarqatish
/home/md/miniconda3/bin/python3 - "$P" "$M" <<'PY'
import os,sys,json,shutil
P,M=sys.argv[1],sys.argv[2]
g=json.load(open(os.path.join(M,"groups.json")))
n=0
for h,sites in g.items():
    a=os.path.join(M,f"{h}.a3m")
    if not os.path.exists(a): continue
    for s in sites:
        d=os.path.join(P,"benchmark","sites",s,f"{s}.a3m")
        if not os.path.exists(d): shutil.copyfile(a,d); n+=1
print("tarqatilgan a3m:",n)
PY
echo MSA_DONE
