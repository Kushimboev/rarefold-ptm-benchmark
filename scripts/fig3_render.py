# Fig. 3C/D renders (v7, 2026-12-03). Run: pymol -cq scripts/fig3_render.py   (density mesh on the deposited map grid: finer grids read as a solid patch at print size)
# C: AlphaFold 3 model of 9UBF coloured by pLDDT inside its transparent molecular surface, MHO 67 as spheres (overview), and a zoom on
#    MHO 67 in the crystal: transparent surface of the surroundings, neighbouring side chains, the crystal side chain with its 2mFo-DFc
#    density (1 sigma), carved the same way around the crystal side chain and every predicted oxygen, hydrogen bonds of the crystal oxygen to
#    Thr 64, and the superposed side chains of the three all-atom models (grey carbons, oxygen in the model colour)
#    (paper/figures/anatomy, +-5-residue backbone superposition, p17_anatomy_prep).
# D: OCS 46 of the same crystal with its three oxygens in density, against Boltz-2 (two oxygens) and AlphaFold 3, viewed down Cbeta-Sgamma.
from pymol import cmd
import numpy as np, itertools, json, os
B = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); OUT = os.environ.get("FIG3_RENDER_OUT", f"{B}/paper/figures/render"); AN = f"{B}/paper/figures/anatomy"
MESH_DOUBLE = int(os.environ.get("MESH_DOUBLE", "0")); MESH_SKIP = int(os.environ.get("MESH_SKIP", "0"))   # density mesh: grid refinement and line skipping
CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif"); MAPS = os.environ.get("RFPTM_MAPS", "/home/md/rarefold_db/maps")
COL = {"boltz": "0x1F4E9C", "chai": "0x2CA25F", "af3": "0xB03A84"}
AF3 = f"{B}/benchmark/run_af3_s5/MHO_9ubf_A_67/mod/model.cif.p5.pdb"
def base(trace=1):
    cmd.reinitialize(); cmd.bg_color("white"); cmd.set("ray_opaque_background", 1); cmd.set("antialias", 2); cmd.set("ray_shadow", 0)
    cmd.set("ray_trace_mode", trace); cmd.set("ray_trace_color", "grey35"); cmd.set("ray_trace_gain", 0.1)
    cmd.set("specular", 0.15); cmd.set("ambient", 0.4); cmd.set("depth_cue", 0); cmd.set("orthoscopic", 1)
    cmd.set("surface_quality", 1); cmd.set("transparency_mode", 1); cmd.set("normalize_ccp4_maps", 1)
    cmd.set("label_font_id", 7); cmd.set("label_color", "0x1f1f1e"); cmd.set("float_labels", 1)
    cmd.set("cif_use_auth", 0)   # label_seq numbering, as in the site names of the paper (MHO 67, OCS 46)
def view_down(z, up):
    y = up - np.dot(up, z) * z; y /= np.linalg.norm(y); x = np.cross(y, z); v = list(cmd.get_view()); v[0:9] = list(np.array([x, y, z]).flatten(order="F")); cmd.set_view(v)
def best_view(pts, keep_visible, others, apart=None):
    """Direction maximising the smallest projected distance among pts; keep_visible atoms must not be hidden by others; apart = (A, B):
    every atom of A must also project away from every atom of B (the predicted oxygens off the crystal side chain and its density)."""
    best = None
    for th in np.linspace(0, np.pi, 61):
        for ph in np.linspace(0, 2 * np.pi, 121):
            d = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]); pr = lambda p: p - np.dot(p, d) * d
            if any(np.dot(x - o, d) > 0 and np.linalg.norm(pr(x) - pr(o)) < 0.75 for o in keep_visible for x in others if np.linalg.norm(x - o) > 0.1): continue
            sc = min(np.linalg.norm(pr(a) - pr(b)) for a, b in itertools.combinations(pts, 2))
            if apart: sc = min(sc, min(np.linalg.norm(pr(a) - pr(b)) for a in apart[0] for b in apart[1]) - 0.6)
            if best is None or sc > best[0]: best = (sc, d)
    return best[1]
# ---------------- C, overview ----------------
base()
cmd.load(AF3, "m"); cmd.remove("m and hydro"); cmd.hide("everything")
cmd.show("cartoon", "m"); cmd.set("cartoon_transparency", 0.0)
for lo, hi, col in ((90, 101, "0x0053D6"), (70, 90, "0x65CBF3"), (50, 70, "0xFFDB13"), (0, 50, "0xFF7D45")): cmd.color(col, f"m and b > {lo - 0.001} and b < {hi}")
cmd.create("srf", "m"); cmd.hide("everything", "srf"); cmd.show("surface", "srf"); cmd.set("surface_color", "grey92", "srf"); cmd.set("transparency", 0.72, "srf")
cmd.show("spheres", "m and resi 67 and not name N+C+O")   # the site keeps its own pLDDT colour (93: > 90), so the picture shows a confident site
cmd.set("sphere_scale", 0.9, "m and resi 67")
cmd.orient("m and b > 70"); cmd.turn("x", -20)
cmd.png(f"{OUT}/mho67_overview.png", width=1500, height=1500, dpi=300, ray=1)
v = cmd.get_view()
base(0); cmd.set("antialias", 0); cmd.load(AF3, "m"); cmd.hide("everything"); cmd.show("spheres", "m and resi 67 and not name N+C+O"); cmd.color("0xFF00FF", "m"); cmd.set_view(v)
cmd.png(f"{OUT}/mho67_overview_mask.png", width=1500, height=1500, dpi=300, ray=1)
# ---------------- C, zoom ----------------
base()
cmd.load(f"{CIF}/9ubf.cif.gz", "xtal"); cmd.remove("xtal and (hydro or solvent or not polymer)"); cmd.remove("xtal and not alt ''+A"); cmd.alter("xtal", "alt=''")
SITE = "byres (xtal within 0.4 of (exp and name CA))"
cmd.load(f"{AN}/MHO_9ubf_A_67/exp_target.pdb", "exp")
for m in COL: cmd.load(f"{AN}/MHO_9ubf_A_67/{m}.pdb", m)
cmd.load(f"{MAPS}/9ubf.ccp4", "map2")
for _ in range(MESH_DOUBLE): cmd.map_double("map2")
cmd.set("mesh_skip", MESH_SKIP); cmd.hide("everything")
cmd.create("env", f"xtal and not ({SITE}) and byres (xtal within 11 of exp)"); cmd.hide("everything", "env")
cmd.show("surface", "env"); cmd.set("surface_color", "grey90", "env"); cmd.set("transparency", 0.78, "env")
nb = f"(xtal and not ({SITE}) and byres (xtal within 4.6 of (exp and not name N+C+O+CA)))"
cmd.show("sticks", f"({nb}) and not name N+C+O"); cmd.show("sticks", f"(xtal and resi 64 and name N+CA) and (bychain ({SITE}))"); cmd.set("stick_radius", 0.11, "xtal"); cmd.color("grey70", "xtal"); cmd.set("stick_transparency", 0.15, "xtal")
# density carved the same way around the crystal side chain and every predicted oxygen
cmd.create("carvezone", "(exp and not name N+C+O+CA) or ((" + " or ".join(COL) + ") and name OD1)"); cmd.hide("everything", "carvezone")   # one object: PyMOL does not carve across objects
cmd.isomesh("dens", "map2", 1.0, "carvezone", carve=1.7); cmd.color("0x555555", "dens"); cmd.set("mesh_width", 0.7)
cmd.show("sticks", "exp and not name N+C+O"); cmd.set("stick_radius", 0.24, "exp"); cmd.color("grey30", "exp and elem C"); cmd.color("yellow", "exp and elem S"); cmd.color("0xd62728", "exp and elem O")
cmd.show("spheres", "exp and name OD1"); cmd.set("sphere_scale", 0.34, "exp")
for m, c in COL.items():
    cmd.show("sticks", f"{m} and name CG+SD+CE+OD1"); cmd.set("stick_radius", 0.12, m); cmd.color("grey60", m); cmd.color("yellow", f"{m} and elem S"); cmd.color(c, f"{m} and name OD1")
    cmd.show("spheres", f"{m} and name OD1"); cmd.set("sphere_scale", 0.29, m)
X = {k: np.array(cmd.get_coords(s))[0] for k, s in (("Oe", "exp and name OD1"), ("S", "exp and name SD"), ("CB", "exp and name CB"), ("CE", "exp and name CE"))}
Om = [np.array(cmd.get_coords(f"{m} and name OD1"))[0] for m in COL]
others = [np.array(p) for p in cmd.get_coords(f"(exp or {' or '.join(COL)}) and not name N+C+O")]
sc_exp = [np.array(p_) for p_ in cmd.get_coords("exp and name CB+CG+SD+CE+OD1")]
d = best_view([X["Oe"]] + Om + [X["S"], X["CE"]], [X["Oe"]] + Om, others, apart=(Om, sc_exp))
cmd.orient("exp or " + " or ".join(COL)); view_down(d, X["CB"] - X["S"])
ctr = np.array(cmd.get_coords("exp and not name N+C+O+CA")).mean(0)
for r in cmd.get_model(nb + " and name CA").atom:     # label each neighbour at its atom nearest the site, so labels stay in frame
    at = min(cmd.get_model(f"xtal and resi {r.resi} and not name N+C+O").atom, key=lambda q: np.linalg.norm(np.array(q.coord) - ctr))
    if np.linalg.norm(np.array(at.coord) - ctr) > 5.0: continue      # far labels would fall off the frame
    cmd.label(f"xtal and resi {r.resi} and name {at.name}", f'"{r.resn.capitalize()} {r.resi}"')
cmd.set("label_size", 26)
cmd.zoom("(exp and not name N+C+O) or " + " or ".join(COL), 2.3)
for k, an in (("hbN", "N"), ("hbOG", "OG1")):
    cmd.distance(k, "exp and name OD1", f"(xtal and resi 64 and name {an}) and (bychain ({SITE}))"); cmd.hide("labels", k); cmd.color("0x333333", k)
cmd.set("dash_gap", 0.25); cmd.set("dash_length", 0.18); cmd.set("dash_radius", 0.05)
dd = {an: cmd.get_distance("exp and name OD1", f"(xtal and resi 64 and name {an}) and (bychain ({SITE}))") for an in ("N", "OG1")}
cmd.png(f"{OUT}/mho67_zoom.png", width=1500, height=1500, dpi=300, ray=1)
json.dump({"hbond_N": round(dd["N"], 2), "hbond_OG1": round(dd["OG1"], 2)}, open(f"{OUT}/mho67_zoom_hbonds.json", "w"))
v = cmd.get_view(); cmd.hide("everything"); cmd.set("ray_trace_mode", 0); cmd.set("antialias", 0)
for s_, col in (("exp", "0xFF0000"), ("boltz", "0x00FF00"), ("chai", "0x0000FF"), ("af3", "0xFF00FF")):
    cmd.show("spheres", f"{s_} and name OD1"); cmd.color(col, f"{s_} and name OD1")
cmd.set("ambient", 1.0); cmd.set("direct", 0.0); cmd.set("reflect", 0.0); cmd.set("specular", 0.0); cmd.set("light_count", 1); cmd.set_view(v)
cmd.png(f"{OUT}/mho67_zoom_mask.png", width=1500, height=1500, dpi=300, ray=1)
# ---------------- D, OCS 46: crystal, Boltz-2 and AlphaFold 3 separately, same orientation ----------------
for m in ("exp", "boltz", "af3"):
    base()
    for k in ("exp", "boltz", "af3"): cmd.load(f"{AN}/OCS_9ubf_A_46/{'exp_target' if k == 'exp' else k}.pdb", k)
    cmd.hide("everything")
    col = {"exp": "0xd62728", "boltz": COL["boltz"], "af3": COL["af3"]}[m]
    cmd.show("sticks", f"{m} and name CA+CB+SG+OD1+OD2+OD3"); cmd.set("stick_radius", 0.22, m)
    cmd.color("grey30", f"{m} and elem C"); cmd.color("yellow", f"{m} and elem S"); cmd.color(col, f"{m} and elem O")
    cmd.show("spheres", f"{m} and name OD1+OD2+OD3"); cmd.set("sphere_scale", 0.34, m)
    CB = np.array(cmd.get_coords("exp and name CB"))[0]; SG = np.array(cmd.get_coords("exp and name SG"))[0]; CA = np.array(cmd.get_coords("exp and name CA"))[0]
    z = (CB - SG) / np.linalg.norm(CB - SG); z = np.cos(np.radians(52)) * z + np.sin(np.radians(52)) * np.cross(z, (CA - CB) / np.linalg.norm(CA - CB)); z /= np.linalg.norm(z)
    cmd.orient("exp"); view_down(z, CA - CB); cmd.zoom("exp or boltz or af3", 0.8)
    cmd.png(f"{OUT}/ocs46_{m}.png", width=800, height=800, dpi=300, ray=1)
print("renders written to", OUT)
