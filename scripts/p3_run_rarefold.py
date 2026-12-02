#!/usr/bin/env python3
"""Bosqich B-10 — TO'LIQ RUN: RareFold bashoratlari, flot bo'ylab tarqatilgan.

Har sayt uchun ikki bashorat (bir xil a3m dan, R6 uchun):
  mod   — modifikatsiya e'lon qilingan (NCAA uch harfli kod bilan)
  canon — nishon kanonik ota-qoldiq (NAZORAT); features canonX-fasta dan
Model: TUZATILGAN predict_sc.py (int_protein_seq[mi]); kod versiyasi CODE_PROVENANCE.md da.

Tarqatish: MSA si tayyor saytlar boxlarga navbat bilan beriladi; har box o'z ro'yxatini
ketma-ket bajaradi. Resume: natija fayli bor bo'lsa o'tkazib yuboriladi.
Yangi MSA tayyor bo'lgan sayri qayta yugurtirilsa, faqat qolganlari ketadi.
"""
import os, sys, json, hashlib, subprocess, collections, time

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
FLEET = "/home/md/Desktop/Shavkat_PhD/Fleet"
M, S = f"{BASE}/benchmark/msa", f"{BASE}/benchmark/sites2"
OUT = f"{BASE}/benchmark/run_rarefold"
KEY = os.path.expanduser("~/.ssh/farmi_fleet")
KH = f"{os.path.expanduser('~')}/.ssh/known_hosts {FLEET}/tools/known_hosts"

def boxes():
    """(nom, ssh_target) — 3090 marshruti dom_connect.sh dan."""
    out = []
    dom = subprocess.run(["bash", f"{FLEET}/tools/dom_connect.sh"], capture_output=True, text=True)
    if dom.returncode == 0 and dom.stdout.strip():
        out.append(("3090_Dominator", dom.stdout.strip()))
    with open(f"{FLEET}/tools/boxes.tsv") as f:
        for line in f:
            if line.startswith("#") or not line.strip(): continue
            p = line.rstrip("\n").split("\t")
            if p[0] in ("4070Ti_1", "4080super", "4070Ti_2"): out.append((p[0], p[1]))
    return out

def ssh(target, cmd, timeout=120):
    return subprocess.run(["ssh", "-i", KEY, "-o", "BatchMode=yes", "-o", "ConnectTimeout=10",
                           "-o", f"UserKnownHostsFile={KH}", "-n", target, cmd],
                          capture_output=True, text=True, timeout=timeout)

def ready_sites():
    """MSA si tayyor saytlar: (site, a3m_hash)."""
    groups = json.load(open(f"{M}/groups2.json"))
    h_of = {}
    for h, sites in groups.items():
        for s in sites: h_of[s] = h
    out = []
    for s in sorted(os.listdir(S)):
        h = h_of.get(s)
        if not h: continue
        a3m = f"{M}/{h}.a3m"
        if os.path.exists(a3m) and os.path.getsize(a3m) > 0: out.append((s, h))
    return out

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    bs = boxes()
    print(f"boxlar: {[b[0] for b in bs]}", flush=True)
    sites = ready_sites()
    todo = [(s, h) for s, h in sites
            if not os.path.exists(f"{OUT}/{s}/canon/{s}_pred.pdb")]
    print(f"MSA si tayyor sayt: {len(sites)} · qilinadi: {len(todo)}", flush=True)
    if not todo: sys.exit(0)
    # uzun zanjirlar katta xotira talab qiladi -> 24 GB li boxga
    def chain_len(s):
        f = f"{S}/{s}/{s}_X.fasta"
        try: return sum(len(l.strip()) for l in open(f) if not l.startswith(">"))
        except Exception: return 0
    todo.sort(key=lambda x: -chain_len(x[0]))
    assign = collections.defaultdict(list)
    big = [b for b in bs if b[0] in ("3090_Dominator",)]
    for i, item in enumerate(todo):
        n = chain_len(item[0])
        if n > 600 and big: assign[big[0][0]].append(item)
        else: assign[bs[i % len(bs)][0]].append(item)
    for name, lst in assign.items():
        print(f"  {name}: {len(lst)} sayt", flush=True)
    json.dump({k: [s for s, _ in v] for k, v in assign.items()},
              open(f"{OUT}/assignment.json", "w"), indent=1)
    print("TARQATISH_TAYYOR", flush=True)
