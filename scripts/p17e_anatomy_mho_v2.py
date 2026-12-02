# Fig. 3C v5 (2026-12-02, 3-raund: Shavkat "rasm placement'ni to'liq ochib bermagan"). PyMOL (pymol -cq) render.
# Kristal yon zanjiri + 2mFo-DFc to'ri (1.0 sigma, PDBe xaritasi, kristal Oδ atrofida) + har modelning Sδ=Oδ si o'z rangida.
# Kontekst chiziqlari olib tashlandi; kristal atomlari nomlanadi; ikki ko'rinish (a: yon, b: 90° burilgan).
from pymol import cmd
import os
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM") + "/paper/figures/anatomy"; MAPS = os.environ.get("RFPTM_MAPS", "/home/md/rarefold_db/maps")
COL = {"rarefold": "0xeb6834", "boltz": "0x2a78d6", "chai": "0x1baf7a", "af3": "0xe87ba4"}
site = "MHO_9ubf_A_67"; d = f"{BASE}/{site}"
def scene():
    cmd.reinitialize()
    cmd.bg_color("white"); cmd.set("ray_opaque_background", 1); cmd.set("antialias", 2); cmd.set("ray_trace_mode", 0)
    cmd.set("specular", 0.15); cmd.set("depth_cue", 0); cmd.set("orthoscopic", 1)
    cmd.set("normalize_ccp4_maps", 1)
    cmd.load(f"{d}/exp_target.pdb", "exp")
    for m in COL:
        if os.path.exists(f"{d}/{m}.pdb"): cmd.load(f"{d}/{m}.pdb", m)
    cmd.load(f"{MAPS}/9ubf.ccp4", "map2")
    cmd.hide("everything")
    cmd.isomesh("mesh", "map2", 1.0, "exp and name OD1", carve=1.5)
    cmd.color("grey60", "mesh"); cmd.set("mesh_width", 0.9)
    sc = "name CA+CB+CG+SD+CE+OD1"
    cmd.show("sticks", "exp and " + sc); cmd.set("stick_radius", 0.20, "exp"); cmd.color("grey30", "exp")
    cmd.color("red", "exp and name OD1"); cmd.color("yellow", "exp and name SD")
    cmd.show("spheres", "exp and name OD1"); cmd.set("sphere_scale", 0.30, "exp")
    for m, c in COL.items():
        if m not in cmd.get_names(): continue
        cmd.show("sticks", f"{m} and name SD+OD1"); cmd.set("stick_radius", 0.10, m); cmd.color(c, m)
        cmd.show("spheres", f"{m} and name OD1"); cmd.set("sphere_scale", 0.24, m)
    cmd.set("label_size", 18); cmd.set("label_color", "black"); cmd.set("label_bg_color", "white"); cmd.set("label_bg_transparency", 0.15); cmd.set("label_font_id", 7); cmd.set("float_labels", 1)
    for a, t in (("CB", "Cβ"), ("CG", "Cγ"), ("SD", "Sδ"), ("CE", "Cε"), ("OD1", "Oδ")):
        cmd.label(f"exp and name {a}", f'"{t}"')
    cmd.set("label_position", (0.0, 0.55, 2.0))
    cmd.orient("exp and name CB+CG+SD+CE+OD1")
for v, turn, tx in (("", 30, 20),):
    scene(); cmd.turn("y", turn); cmd.turn("x", tx); cmd.zoom("exp and name CB+CG+SD+CE+OD1", 2.4)
    cmd.png(f"{BASE}/{site}_v5{v}.png", width=1200, height=1000, dpi=300, ray=1); print("rendered", v)
