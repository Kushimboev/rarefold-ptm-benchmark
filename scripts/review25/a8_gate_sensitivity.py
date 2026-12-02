# A8 (post hoc sezgirlik): R18 darvozasi baholanadigan `mod` bashorat bo'yicha vs hozirgi (canon) — repo'ga yozmaydi
import sys, os, glob, csv, collections
B="/home/md/Desktop/Shavkat_PhD/RareFold_PTM"; sys.path.insert(0,f"{B}/scripts"); os.chdir(f"{B}/scripts")
src=open(f"{B}/scripts/p5_analyse.py").read(); pre=src.split("\nrows = []")[0]
sys.argv=["p5","boltz"]; g={"__name__":"gs","__file__":f"{B}/scripts/p5_analyse.py"}; exec(pre,g)
OX={"CSO","CSD","OCS","MHO"}
def pm_path(model,s):
    if model=="rarefold": return f"{B}/benchmark/run_rarefold/{s}/mod/{s}_pred.pdb"
    if model in ("boltz","boltz_s5"):
        q=glob.glob(f"{B}/benchmark/run_{model}/{s}/mod/boltz_results_*/predictions/*/*_model_0.cif.p5.pdb"); return q[0] if q else None
    return f"{B}/benchmark/run_{model}/{s}/mod/"+{"chai":"pred.model_idx_0.cif.p5.pdb","af3":"model.cif.p5.pdb","chai_s5":"pred.top.cif.p5.pdb","af3_s5":"model.cif.p5.pdb"}[model]
out=[]
for model in ("rarefold","boltz_s5","chai_s5","af3_s5"):
    R=[r for r in csv.DictReader(open(f"{B}/benchmark/results_{model}.tsv"),delimiter="\t") if r.get("status")=="OK"]
    c=collections.Counter()
    for r in R:
        s=r["site"]; m=g["meta"][s]; p=pm_path(model,s)
        if not p or not os.path.exists(p): c["no_mod"]+=1; continue
        w,_=g["bb_window"](p,m["pdb"],m["chain"],int(m["res_num"]))
        gm=int(w is not None and w<=1.0); go=int(r["bb_gate"])
        ox=s.split("_")[0] in OX
        c[("all",go,gm)]+=1; ox and c.__setitem__(("ox",go,gm),c[("ox",go,gm)]+1)
        out.append((model,s,r["bb_window"],"" if w is None else f"{w:.3f}",go,gm))
    for sub in ("all","ox"):
        print(f"{model:9} {sub:3} canon-gate pass {c[(sub,1,1)]+c[(sub,1,0)]:3} · mod-gate pass {c[(sub,1,1)]+c[(sub,0,1)]:3} · lose {c[(sub,1,0)]:2} · gain {c[(sub,0,1)]:2}" + (f" · no_mod {c['no_mod']}" if sub=='all' and c['no_mod'] else ""))
with open(sys.argv[0].replace(".py",".tsv") if False else "${WORK:-/tmp/rfptm_review25}/gate_sens.tsv","w") as o:
    o.write("model\tsite\tbb_window_canon\tbb_window_mod\tgate_canon\tgate_mod\n"); [o.write("\t".join(map(str,x))+"\n") for x in out]
