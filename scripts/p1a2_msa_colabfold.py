#!/usr/bin/env python3
"""Bosqich B-1b — MSA ni ColabFold MMseqs2 serveridan olish (hhblits o'rniga).

Nega: lokal hhblits 137 ishdan 2 tasini bajarib to'xtab qoldi (17:29). Tekshirilgan:
RareFold MSA ni oddiy .a3m fayl sifatida oladi (make_msa_seq_feats.py) => Uniclust30 majburiy emas.

Xususiyatlari:
  - resume: <hash>.a3m bor bo'lsa o'tkazib yuboriladi
  - 3 ta ish parallel, RATELIMIT/MAINTENANCE da global backoff
  - har ish uchun ticket id saqlanadi (ct_<hash>.txt) => uzilsa qayta ulanadi
  - natija: benchmark/msa/<hash>.a3m  (uniref + envdb birlashtirilgan)
Methods uchun: server api.colabfold.com, mode=env (UniRef30 + ColabFoldDB), olingan sana logda.
"""
import os, sys, time, json, tarfile, random, threading, urllib.request, urllib.parse, urllib.error

M   = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM") + "/benchmark/msa"
HOST = "https://api.colabfold.com"
MODE = "env"
UA   = "RareFoldPTM-benchmark/0.1"
NWORK = 3

# ⚠ RLock (Lock EMAS): backoff() lock ni olib turib log() ni chaqiradi, log() esa o'sha
# lock ni yana oladi. Oddiy Lock reentrant bo'lmagani uchun bu DEADLOCK berardi —
# 2026-11-21 21:20 da aynan shu sodir bo'ldi (3 worker + main futex_wait da muzladi,
# a3m fayl yozilgan, lekin "OK" qatori logga chiqmagan). Tuzatildi.
_lock = threading.RLock()
_pause_until = [0.0]          # global backoff (RATELIMIT / MAINTENANCE)

def log(*a):
    with _lock:
        print(time.strftime("%H:%M:%S"), *a, flush=True)

def wait_global():
    while True:
        d = _pause_until[0] - time.time()
        if d <= 0: return
        time.sleep(min(d, 10))

def backoff(sec, why):
    hit = False
    with _lock:
        if _pause_until[0] < time.time() + sec:
            _pause_until[0] = time.time() + sec; hit = True
    if hit: log(f"  [backoff {sec}s] {why}")        # lock TASHQARISIDA

def req(url, data=None, raw=False, timeout=120):
    body = urllib.parse.urlencode(data).encode() if data else None
    r = urllib.request.Request(url, data=body, headers={"User-Agent": UA})
    with urllib.request.urlopen(r, timeout=timeout) as f:
        return f.read() if raw else json.loads(f.read().decode())

def submit(h, seq):
    """Ticket ochish (yoki saqlanganini qayta ishlatish)."""
    ctf = os.path.join(M, f"ct_{h}.txt")
    if os.path.exists(ctf):
        tid = open(ctf).read().strip()
        if tid: return tid
    q = f">{h}\n{seq}\n"
    for attempt in range(40):
        wait_global()
        try:
            out = req(f"{HOST}/ticket/msa", {"q": q, "mode": MODE})
        except urllib.error.HTTPError as e:
            backoff(60, f"{h} submit HTTP {e.code}"); continue
        except Exception as e:
            backoff(30, f"{h} submit {type(e).__name__}"); continue
        st = out.get("status")
        if st in ("PENDING", "RUNNING", "COMPLETE"):
            tid = out["id"]
            open(ctf, "w").write(tid + "\n")
            return tid
        if st == "RATELIMIT":  backoff(90, f"{h} RATELIMIT"); continue
        if st == "MAINTENANCE": backoff(300, f"{h} MAINTENANCE"); continue
        backoff(60, f"{h} submit status={st}")
    return None

def poll(h, tid):
    """COMPLETE bo'lguncha kutish."""
    t0 = time.time()
    while time.time() - t0 < 7200:
        wait_global()
        try:
            st = req(f"{HOST}/ticket/{tid}").get("status")
        except Exception as e:
            time.sleep(20); continue
        if st == "COMPLETE": return True
        if st in ("ERROR", "UNKNOWN"):
            log(f"  {h} ticket {st} -> ticket tashlanadi, qayta yuboriladi")
            try: os.remove(os.path.join(M, f"ct_{h}.txt"))
            except OSError: pass
            return False
        if st == "RATELIMIT":   backoff(90, f"{h} RATELIMIT"); continue
        if st == "MAINTENANCE": backoff(300, f"{h} MAINTENANCE"); continue
        if int(time.time() - t0) % 300 < 10:
            log(f"  {h} hali server navbatida ({int((time.time()-t0)/60)} daq)")
        time.sleep(6 + random.random() * 4)
    log(f"  {h} timeout (2 soat)")
    return False

def fetch(h, tid):
    """tar.gz yuklab, a3m larni birlashtirish."""
    tgz = os.path.join(M, f"{h}.tar.gz")
    for attempt in range(6):
        wait_global()
        try:
            blob = req(f"{HOST}/result/download/{tid}", raw=True, timeout=600)
            if len(blob) < 100: raise ValueError(f"bo'sh javob ({len(blob)} bayt)")
            open(tgz, "wb").write(blob); break
        except Exception as e:
            log(f"  {h} download urinish {attempt+1}: {type(e).__name__} {e}")
            time.sleep(30)
    else:
        return False
    parts = []
    try:
        with tarfile.open(tgz) as t:
            for name in sorted(t.getnames()):
                if not name.endswith(".a3m"): continue
                f = t.extractfile(name)
                if f: parts.append(f.read().decode("utf-8", "replace"))
    except Exception as e:
        log(f"  {h} tar xato: {e}"); return False
    if not parts:
        log(f"  {h} tar ichida .a3m yo'q"); return False
    # ⚠ mmseqs2 DB-yozuv terminatori: ColabFold tar'idagi har a3m qismi \x00 bilan tugaydi.
    # RareFold ning make_msa_seq_feats.py si uni qoldiq deb o'qib `KeyError: '\x00'` beradi
    # (2026-11-21 pilotida aynan shu yuz berdi). Shuning uchun NUL tashlanadi.
    txt = "".join(parts).replace("\x00", "")
    tmp = os.path.join(M, f"{h}.a3m.part")
    open(tmp, "w").write(txt)
    os.replace(tmp, os.path.join(M, f"{h}.a3m"))
    os.remove(tgz)
    n = txt.count(">")
    log(f"  OK {h}: {n} ketma-ketlik")
    return True

def work(h, seq):
    for cycle in range(3):
        tid = submit(h, seq)
        if not tid: continue
        if poll(h, tid) and fetch(h, tid): return True
        time.sleep(10)
    log(f"  XATO {h}: 3 urinishdan keyin ham bo'lmadi")
    return False

def main():
    jobs = [l.strip() for l in open(os.path.join(M, "jobs.txt")) if l.strip()]
    todo = []
    for h in jobs:
        a3m = os.path.join(M, f"{h}.a3m")
        if os.path.exists(a3m) and os.path.getsize(a3m) > 0: continue
        fa = os.path.join(M, f"{h}.fasta")
        if not os.path.exists(fa):
            log(f"  fasta yo'q: {h}"); continue
        seq = "".join(l.strip() for l in open(fa) if not l.startswith(">"))
        if seq: todo.append((h, seq))
    log(f"jami ish {len(jobs)} · tayyor {len(jobs)-len(todo)} · qilinadi {len(todo)}")
    log(f"server {HOST} mode={MODE} · {NWORK} parallel")
    q = list(todo); qi = [0]; ok = [0]; bad = [0]
    def runner(w):
        while True:
            with _lock:
                if qi[0] >= len(q): return
                i = qi[0]; qi[0] += 1
            h, seq = q[i]
            log(f"[{i+1}/{len(q)}] {h} ({len(seq)} aa)")
            r = work(h, seq)
            with _lock:
                if r: ok[0] += 1
                else: bad[0] += 1
    th = [threading.Thread(target=runner, args=(w,), daemon=True) for w in range(NWORK)]
    for t in th: t.start()
    for t in th: t.join()
    done = sum(1 for h in jobs if os.path.exists(os.path.join(M, f"{h}.a3m")))
    log(f"TUGADI — bu yugurishda ok {ok[0]} · xato {bad[0]} · jami a3m {done}/{len(jobs)}")
    print("MSA_COLABFOLD_DONE", flush=True)

if __name__ == "__main__":
    main()
