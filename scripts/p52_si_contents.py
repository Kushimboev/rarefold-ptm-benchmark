#!/usr/bin/env python3
"""Page numbers for the contents of the Supporting Information (2026-12-03): reads paper/RareFold_PTM_supplement_v7.pdf and writes
paper/supplement/contents_pages.json ({"Table S1": page, ..., "Figure S1": page, "Deviations": page}). Each caption is taken on the first page
where it begins a line with its period; the contents lines carry none. Exit status 1 when the numbers changed (build the SI again), 0 when stable."""
import os, re, json, subprocess, sys
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); PDF = f"{B}/paper/RareFold_PTM_supplement_v7.pdf"; OUT = f"{B}/paper/supplement/contents_pages.json"
n = int(re.search(r"Pages:\s+(\d+)", subprocess.run(["pdfinfo", PDF], capture_output=True, text=True).stdout).group(1))
pg = {}
for i in range(1, n + 1):
    txt = subprocess.run(["pdftotext", "-f", str(i), "-l", str(i), PDF, "-"], capture_output=True, text=True).stdout
    for l in txt.splitlines():
        m = re.match(r"\s*(Table S\d+|Figure S1)\.\s", l)          # a caption start; the contents lines carry no period
        if m: pg.setdefault(m.group(1), i)                                 # first occurrence: captions come in order, prose mentions later
        if re.match(r"\s*Deviations from the pre-specified analysis plan\s*$", l): pg.setdefault("Deviations", i)
old = json.load(open(OUT)) if os.path.exists(OUT) else {}
json.dump(pg, open(OUT, "w"), indent=1); print(len(pg), "entries;", "stable" if pg == old else "changed")
sys.exit(0 if pg == old else 1)
