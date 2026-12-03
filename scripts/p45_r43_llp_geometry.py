"""R43 (POST HOC, 3-raund mustaqil o'qish, 2026-12-02): pyridoxal-lysine (LLP) ning kovalent geometriyasi top-ranked bashoratlarda.
Mezon (tavsifiy): har bog' uzunligi o'sha saytlar kristallaridagi medianadan > 0.3 Å farq qilsa — buzilgan; C2–C2' > 2.0 Å — metil ajralgan.
Chiqish: benchmark/r43_llp_geometry.tsv (har model × sayt) va r43_llp_geometry_summary.json. gemmi -> chai1 muhiti."""
import os, csv, json, statistics as st
import gemmi
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"
CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
BONDS = [("P", "OP1"), ("P", "OP2"), ("P", "OP3"), ("P", "OP4"), ("OP4", "C5'"), ("C5'", "C5"), ("C2", "C2'"), ("C4", "C4'"), ("C4'", "NZ"), ("C2", "N1"), ("C3", "O3")]
sites = sorted({r["site"] for r in csv.DictReader(open(f"{BM}/results_af3_s5.tsv"), delimiter="\t") if r["code"] == "LLP"})
def chai_top(s):
    d = f"{BM}/run_chai_s5/{s}/mod"; i = json.load(open(f"{d}/selected.json"))["selected_idx"]; return f"{d}/pred.model_idx_{i}.cif"
PATHS = {"rarefold": lambda s: f"{BM}/run_rarefold/{s}/mod/{s}_pred.pdb",
         "boltz": lambda s: f"{BM}/run_boltz_s5/{s}/mod/boltz_results_{s}_mod/predictions/{s}_mod/{s}_mod_model_0.cif",
         "chai": chai_top, "af3": lambda s: f"{BM}/run_af3_s5/{s}/mod/{s}_mod_model.cif"}
def bonds(path, chain=None, num=None):
    out = []
    for ch in gemmi.read_structure(path)[0]:
        for res in ch:
            # v7 (tashqi audit): kristallda num = label_seq_id; zanjir auth (R44) yoki label asym (asosiy) bo'lishi mumkin
            if res.name == "LLP" and (num is None or ((ch.name == chain or res.subchain == chain) and res.label_seq == num)):
                a = {x.name: x.pos for x in res}; out.append({f"{x}-{y}": a[x].dist(a[y]) for x, y in BONDS if x in a and y in a})
    return out
xt = []
for s in sites:
    _, pdb, ch, rn = s.split("_")
    try: xt += bonds(f"{CIF}/{pdb}.cif.gz", ch, int(rn))
    except Exception: pass
REF = {k: st.median([d[k] for d in xt if k in d]) for k in xt[0]}
rows, summ = [], {"n_crystal_reference_residues": len(xt), "reference_bond_medians": {k: round(v, 3) for k, v in REF.items()}}
for m, f in PATHS.items():
    n = n_bad = n_det = 0; devs = []
    for s in sites:
        try: B = bonds(f(s))
        except Exception: continue
        # bashoratda zanjirda bir nechta LLP bo'lishi mumkin: eng katta og'ish emas, eng kichigi (nishon taxmini konservativ)
        if not B: continue
        dv = [max(abs(d[k] - REF[k]) for k in d if k in REF) for d in B]; j = dv.index(min(dv)); d = B[j]
        bad = dv[j] > 0.3; det = d.get("C2-C2'", 0) > 2.0
        n += 1; n_bad += bad; n_det += det; devs.append(dv[j])
        rows.append([m, s, f"{dv[j]:.2f}", f"{d.get('C2-C2' + chr(39), float('nan')):.2f}", int(bad), int(det)])
    summ[m] = {"n": n, "bond_off_gt_0.3": n_bad, "c2_methyl_detached": n_det, "max_dev": round(max(devs), 2) if devs else None}
with open(f"{BM}/r43_llp_geometry.tsv", "w") as o:
    o.write("model\tsite\tlargest_bond_deviation_A\tC2-C2'_A\tbond_off_gt_0.3A\tC2_methyl_detached\n"); [o.write("\t".join(map(str, r)) + "\n") for r in rows]
json.dump(summ, open(f"{BM}/r43_llp_geometry_summary.json", "w"), indent=1); print(json.dumps({k: v for k, v in summ.items() if k != "reference_bond_medians"}))
