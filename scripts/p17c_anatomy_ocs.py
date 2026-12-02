# Panel (b): OCS_9ubf_A_46 — eksperiment (kulrang) + Boltz-2 (ko'k, OD2 YO'Q) + AF3 (pushti, OD1-OD3 bor); ko'rinish SO3 tekisligiga perpendikulyar.
import os
from pymol import cmd
d = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM") + "/paper/figures/anatomy/OCS_9ubf_A_46"
cmd.bg_color("white"); cmd.set("ray_opaque_background", 1); cmd.set("antialias", 2); cmd.set("specular", 0.15)
cmd.set("sphere_scale", 0.26); cmd.set("stick_radius", 0.15); cmd.set("label_size", 22); cmd.set("label_color", "black"); cmd.set("label_font_id", 7); cmd.set("label_bg_color", "white"); cmd.set("label_bg_transparency", 0.15)   # 2026-12-02: qizil shar ustida o'qiladigan yorliq
for n in ("exp_target", "boltz", "af3"): cmd.load(f"{d}/{n}.pdb", n)
cmd.hide("everything"); SC = "name CB+SG+OD1+OD2+OD3"
cmd.show("sticks", "exp_target and " + SC); cmd.color("grey35", "exp_target"); cmd.set("stick_radius", 0.22, "exp_target")
cmd.show("spheres", "exp_target and name OD1+OD2+OD3"); cmd.color("red", "exp_target and elem O")
cmd.show("sticks", "boltz and " + SC); cmd.show("spheres", "boltz and name OD1+OD2+OD3"); cmd.color("0x2a78d6", "boltz")
cmd.show("sticks", "af3 and " + SC); cmd.show("spheres", "af3 and name OD1+OD2+OD3"); cmd.color("0xe87ba4", "af3")
cmd.label("exp_target and name OD1+OD2+OD3", "name"); cmd.set("label_position", (0.0, 0.9, 1.5))
cmd.orient("exp_target and name SG+OD1+OD2+OD3"); cmd.zoom("exp_target and " + SC, 1.6)
cmd.png(d.replace("/OCS_9ubf_A_46", "") + "/OCS_9ubf_A_46_b.png", width=1000, height=1000, dpi=300, ray=1); print("rendered b")
