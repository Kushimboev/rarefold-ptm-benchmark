#!/usr/bin/env python3
"""Bosqich B-11 — Boltz-2 pilot (4090 da). MSA PARITETI bilan.

NEGA PARITET (tashqi taqriz, majburiy): Boltz-2 ga o'zining ichki MSA serverini bermaymiz —
RareFold ishlatgan AYNAN O'SHA ColabFold a3m fayllari beriladi. Aks holda modelni emas,
MSA chuqurligini solishtirgan bo'lamiz.

KIRISH DIZAYNI (RareFold bilan bir xil mantiq):
  sequence     — KANONIK ketma-ketlik (hamma NCAA ota-qoldiq harfi bilan)
  modifications— CCD kodlari bilan e'lon qilinadi:
                   mod   -> zanjirdagi HAMMA NCAA (nishon ham) e'lon qilinadi
                   canon -> nishondan BOSHQA NCAA lar e'lon qilinadi, nishon kanonik qoladi
                 => mod va canon o'rtasidagi yagona farq — nishon qoldiqning identligi,
                    xuddi RareFold armidagidek.
  msa          — o'sha a3m; query satri berilgan `sequence` bilan almashtiriladi
                 (ustunlar o'zgarmaydi, ya'ni alignment aynan o'sha; faqat validatsiya uchun).

Chiqish: benchmark/run_boltz/<site>/{mod,canon}/
"""
import os, time, sys, json, subprocess, shutil, collections

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
SITES, MSA = f"{BASE}/benchmark/sites2", f"{BASE}/benchmark/msa"
OUT = f"{BASE}/benchmark/run_boltz"
ENV = "boltz2"
THREE2ONE = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G",
                 HIS="H", ILE="I", LEU="L", LYS="K", MET="M", PHE="F", PRO="P", SER="S",
                 THR="T", TRP="W", TYR="Y", VAL="V")
PARENT = dict(MHO="MET", CSO="CYS", CSD="CYS", OCS="CYS", CSX="CYS", CSS="CYS", CME="CYS",
              YCM="CYS", CAS="CYS", CAF="CYS", SEP="SER", TPO="THR", PTR="TYR", MLZ="LYS",
              M3L="LYS", MLY="LYS", ALY="LYS", KCX="LYS", LLP="LYS", HYP="PRO", CGU="GLU",
              PCA="GLN", HIC="HIS", YOF="TYR", PFF="PHE", FTR="TRP", MSE="MET")

def read_fasta(p):
    return "".join(l.strip() for l in open(p) if not l.startswith(">"))

def parse_ncaa(mod_fasta):
    """'-CSO-' kodli ketma-ketlikdan: (kanonik_ketma_ketlik, [(pozitsiya1, kod)])."""
    seq, mods, i, pos = [], [], 0, 0
    s = mod_fasta
    while i < len(s):
        if s[i] == "-":
            j = s.index("-", i + 1)
            code = s[i+1:j]
            pos += 1
            seq.append(THREE2ONE.get(PARENT.get(code, ""), "X"))
            mods.append((pos, code))
            i = j + 1
        else:
            pos += 1; seq.append(s[i]); i += 1
    return "".join(seq), mods

def write_a3m(src, dst, query):
    """a3m ni ko'chiradi, faqat BIRINCHI ketma-ketlikni `query` ga almashtiradi."""
    lines = open(src).read().split("\n")
    out, replaced = [], False
    for k, l in enumerate(lines):
        if not replaced and l and not l.startswith(">") and k > 0:
            out.append(query); replaced = True
        else:
            out.append(l)
    open(dst, "w").write("\n".join(out))

def build(site, h, kind, workdir):
    d = f"{SITES}/{site}"
    canon_seq, mods = parse_ncaa(read_fasta(f"{d}/{site}.fasta"))
    tgt = int(site.rsplit("_", 1)[1])
    code = site.split("_")[0]
    # 2026-12-02 tuzatish (tashqi taqriz C1): avval shu koddagi BIRINCHI modifikatsiya olinardi — bir xil kodli
    # ko'p saytli zanjirlarda (72 sayt) canon nishonni emas, boshqa saytni kanonik qilardi. Endi nishon = sayt nomidagi pozitsiya.
    tgt_pos = tgt
    assert (tgt_pos, code) in mods, f"{site}: nishon {tgt_pos} {code} modifikatsiyalar ro'yxatida yo'q"
    use = mods if kind == "mod" else [(p, c) for p, c in mods if p != tgt_pos]
    os.makedirs(workdir, exist_ok=True)
    a3m = f"{workdir}/{site}.a3m"
    write_a3m(f"{MSA}/{h}.a3m", a3m, canon_seq)
    y = [f"# {site} · {kind} · MSA pariteti: RareFold bilan bir xil a3m",
         "version: 1", "sequences:", "  - protein:", "      id: A",
         f"      sequence: {canon_seq}", f"      msa: {a3m}"]
    if use:
        y.append("      modifications:")
        for p, c in use:
            y += [f"        - position: {p}", f"          ccd: {c}"]
    p = f"{workdir}/{site}_{kind}.yaml"
    open(p, "w").write("\n".join(y) + "\n")
    return p

if __name__ == "__main__":
    # `all` (2026-11-22): R16 dan o'tgan HAMMA 176 sayt (RareFold armi bilan bir xil to'plam).
    ALL = len(sys.argv) > 1 and sys.argv[1] == "all"
    n = 10**6 if ALL else (int(sys.argv[1]) if len(sys.argv) > 1 else 10)
    groups = json.load(open(f"{MSA}/groups2.json"))
    h_of = {s: h for h, ss in groups.items() for s in ss}
    OXC = {"CSO", "CSD", "OCS", "MHO"}
    valid = {l.split("\t")[0] for l in open(f"{BASE}/benchmark/target_verify.tsv").read().splitlines()[1:]
             if l.split("\t")[1] == "1"}
    cand = [s for s in sorted(os.listdir(SITES))
            if (s in valid if ALL else s.split("_")[0] in OXC) and h_of.get(s)
            and os.path.exists(f"{MSA}/{h_of[s]}.a3m")]
    def clen(s): return len(read_fasta(f"{SITES}/{s}/{s}_X.fasta"))
    cand.sort(key=clen)
    pick = cand[:n]
    print(f"Boltz-2: {len(pick)} sayt ({'R16 dan otgan hammasi' if ALL else 'oksidlanish sinfi, eng qisqalari'}, qisqasidan uzuniga)", flush=True)
    os.makedirs(OUT, exist_ok=True)
    FLAGS = ("--model boltz2 --use_potentials --no_kernels --diffusion_samples 1 "
             "--sampling_steps 200 --recycling_steps 3 --output_format mmcif --seed 42 --override")
    ok = bad = 0
    for s in pick:
        for kind in ("mod", "canon"):
            wd = f"{OUT}/{s}/{kind}"
            res = f"{wd}/boltz_results_{s}_{kind}"
            if os.path.isdir(res) and os.listdir(res):
                print(f"  {s} {kind} bor", flush=True); continue
            try: y = build(s, h_of[s], kind, wd)
            except Exception as e:
                print(f"  XATO {s} {kind} (yaml): {e}", flush=True); bad += 1; continue
            cmd = ["conda", "run", "-n", ENV, "boltz", "predict", y, "--out_dir", wd] + FLAGS.split()
            t0 = time.time()
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode == 0: print(f"  OK {s} {kind} L={clen(s)} {time.time()-t0:.0f}s", flush=True); ok += 1
            else:
                print(f"  XATO {s} {kind}: {r.stderr.strip().splitlines()[-1][:160] if r.stderr.strip() else '?'}", flush=True)
                bad += 1
    print(f"=== BOLTZ PILOT TUGADI — ok {ok} · xato {bad}", flush=True)
    print("BOLTZ_PILOT_DONE", flush=True)
