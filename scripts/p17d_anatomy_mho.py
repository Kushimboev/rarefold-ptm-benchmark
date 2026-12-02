# Fig. 3C v4 (2026-11-25, R35 dan keyin tanlangan toza misol: MHO 9UBF A:67). PyMOL (pymol -cq) render: paper/figures/anatomy/<site>/ -> <site>.png. Ranglar: RareFold #eb6834, Boltz-2 #2a78d6, Chai-1 #1baf7a, AF3 #e87ba4.
# Ko'rinish: yon zanjir (CA-CB-SG-O*) tekisligiga perpendikulyar; faqat yon zanjirlar; qo'shilgan O atomlari sharcha.
from pymol import cmd
import os
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM") + "/paper/figures/anatomy"
COL = {"rarefold": "0xeb6834", "boltz": "0x2a78d6", "chai": "0x1baf7a", "af3": "0xe87ba4"}
SC = "name CA+CB+SG+OD+OD1+OD2+OD3+SD+CE+CG"
for site in ["MHO_9ubf_A_67"]:
    cmd.reinitialize(); d = f"{BASE}/{site}"
    cmd.bg_color("white"); cmd.set("ray_opaque_background", 1); cmd.set("antialias", 2); cmd.set("ray_trace_mode", 0)
    cmd.set("specular", 0.15); cmd.set("depth_cue", 0); cmd.set("sphere_scale", 0.28); cmd.set("stick_radius", 0.16)
    cmd.load(f"{d}/exp_context.pdb", "ctx"); cmd.load(f"{d}/exp_target.pdb", "exp")
    for m in COL:
        if os.path.exists(f"{d}/{m}.pdb"): cmd.load(f"{d}/{m}.pdb", m)
    cmd.hide("everything")
    cmd.show("lines", "(ctx and not name N+C+O) within 6.0 of (exp and " + SC + ")"); cmd.color("grey80", "ctx"); cmd.set("line_width", 1.2)
    cmd.show("sticks", "exp and " + SC); cmd.color("grey25", "exp"); cmd.set("stick_radius", 0.24, "exp")
    cmd.show("spheres", "exp and name OD+OD1+OD2+OD3"); cmd.color("red", "exp and elem O")
    for m, c in COL.items():
        if m in cmd.get_names():
            cmd.show("sticks", f"{m} and " + SC); cmd.color(c, m)
            cmd.show("spheres", f"{m} and name OD+OD1+OD2+OD3")
    cmd.orient("exp and name CA+CB+CG+SD+CE+OD1")
    cmd.turn("y", 90)   # kislorodlar ko'rinadigan burchak (6 variantdan tanlandi)
    cmd.zoom("exp and " + SC, 2.2)
    cmd.png(f"{BASE}/{site}.png", width=1200, height=1000, dpi=300, ray=1)
    print("rendered", site)
