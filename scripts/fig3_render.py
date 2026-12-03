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
# ---------------- C, zoom (redrawn 2026-12-03 for legibility: no surface, one neighbour, model S–O only, labels drawn in matplotlib) ----------------
base()
cmd.load(f"{CIF}/9ubf.cif.gz", "xtal"); cmd.remove("xtal and (hydro or solvent or not polymer)"); cmd.remove("xtal and not alt ''+A"); cmd.alter("xtal", "alt=''")
SITE = "byres (xtal within 0.4 of (exp and name CA))"
cmd.load(f"{AN}/MHO_9ubf_A_67/exp_target.pdb", "exp")
for m in COL: cmd.load(f"{AN}/MHO_9ubf_A_67/{m}.pdb", m)
cmd.load(f"{MAPS}/9ubf.ccp4", "map2")
for _ in range(MESH_DOUBLE): cmd.map_double("map2")
cmd.set("mesh_skip", MESH_SKIP); cmd.hide("everything")
T64 = f"(xtal and resi 64) and (bychain ({SITE}))"                       # the hydrogen-bond partner of the crystal oxygen, the only neighbour drawn
cmd.show("sticks", f"{T64} and name N+CA+CB+OG1"); cmd.set("stick_radius", 0.10, "xtal"); cmd.color("grey70", "xtal")
cmd.color("0x7f9ccf", f"{T64} and name N"); cmd.color("0xd98c8c", f"{T64} and name OG1")   # the two H-bond partners, backbone N and side-chain Oγ1, in muted element colours
# density carved the same way around the crystal side chain and every predicted oxygen (one helper object: PyMOL does not carve across objects)
cmd.create("carvezone", "(exp and not name N+C+O+CA) or ((" + " or ".join(COL) + ") and name OD1)"); cmd.hide("everything", "carvezone")
ZDENS = os.environ.get("ZDENS", "cloud")
if ZDENS == "mesh":
    cmd.isomesh("dens", "map2", 1.0, "carvezone", carve=1.6); cmd.color("0x8c8c8c", "dens"); cmd.set("mesh_width", 0.6)
else:            # translucent 1-sigma isosurface computed by scripts/fig3_density_surface.py (same carve), drawn as a CGO
    from pymol.cgo import BEGIN, TRIANGLES, END, NORMAL, VERTEX, COLOR, ALPHA
    S_ = np.load(f"{OUT}/mho67_density_surface.npz"); rgb = [int(os.environ.get("CLOUD", "9EBFE3")[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    obj = [ALPHA, float(os.environ.get("CALPHA", "0.30")), BEGIN, TRIANGLES, COLOR] + rgb
    for tri, nr in zip(S_["tri"], S_["nrm"]):
        for v__, n__ in zip(tri, nr): obj += [NORMAL] + [float(x) for x in n__] + [VERTEX] + [float(x) for x in v__]
    obj.append(END); cmd.load_cgo(obj, "dens"); cmd.set("two_sided_lighting", 1); cmd.set("cgo_transparency", 0)
cmd.show("sticks", "exp and not name N+C+O"); cmd.set("stick_radius", 0.20, "exp"); cmd.color("grey35", "exp and elem C"); cmd.color("yellow", "exp and elem S"); cmd.color("0xd62728", "exp and elem O")
cmd.show("spheres", "exp and name OD1"); cmd.set("sphere_scale", 0.32, "exp")
for m, c in COL.items():          # each model: only its S–O bond and oxygen; its carbons lie on the crystal ones and only add clutter
    cmd.show("sticks", f"{m} and name SD+OD1"); cmd.set("stick_radius", 0.09, m); cmd.color(c, m)
    cmd.show("spheres", f"{m} and name OD1+SD"); cmd.set("sphere_scale", 0.30, m)
    cmd.set("sphere_scale", 0.17, f"{m} and name SD")   # the model's own sulfur as a small bead: its S–O bond starts there, not at the crystal S
X = {k: np.array(cmd.get_coords(s))[0] for k, s in (("Oe", "exp and name OD1"), ("S", "exp and name SD"), ("CB", "exp and name CB"), ("CE", "exp and name CE"))}
Om = [np.array(cmd.get_coords(f"{m} and name OD1"))[0] for m in COL]
others = [np.array(p) for p in cmd.get_coords(f"(exp or {' or '.join(COL)}) and not name N+C+O")]
sc_exp = [np.array(p_) for p_ in cmd.get_coords("exp and name CB+CG+SD+CE+OD1")]
d = best_view([X["Oe"]] + Om + [X["S"], X["CE"]], [X["Oe"]] + Om, others, apart=(Om, sc_exp))
cmd.orient("exp or " + " or ".join(COL)); view_down(d, X["CB"] - X["S"])
cmd.zoom(f"(exp and not name N+C+O) or ((" + " or ".join(COL) + f") and name OD1) or ({T64} and name N+CA+CB+OG1)", 4.0)
# a wide frame at high resolution; the figure scripts crop it from the pixels (scripts/zoom_crop.py), so the framing is exact
for k, an in (("hbN", "N"), ("hbOG", "OG1")):
    cmd.distance(k, "exp and name OD1", f"{T64} and name {an}"); cmd.hide("labels", k); cmd.color("0x333333", k)
cmd.set("dash_gap", 0.22); cmd.set("dash_length", 0.16); cmd.set("dash_radius", 0.045)
dd = {an: cmd.get_distance("exp and name OD1", f"{T64} and name {an}") for an in ("N", "OG1")}
cmd.png(f"{OUT}/mho67_zoom.png", width=2600, height=2600, dpi=300, ray=1)
json.dump({"hbond_N": round(dd["N"], 2), "hbond_OG1": round(dd["OG1"], 2)}, open(f"{OUT}/mho67_zoom_hbonds.json", "w"))
v = cmd.get_view(); cmd.hide("everything"); cmd.set("ray_trace_mode", 0); cmd.set("antialias", 0)
for s_, col in (("exp", "0xFF0000"), ("boltz", "0x00FF00"), ("chai", "0x0000FF"), ("af3", "0xFF00FF")):
    cmd.show("spheres", f"{s_} and name OD1"); cmd.color(col, f"{s_} and name OD1")
cmd.show("spheres", f"{T64} and name CB"); cmd.color("0x00FFFF", f"{T64} and name CB")     # anchor for the Thr 64 label
cmd.set("ambient", 1.0); cmd.set("direct", 0.0); cmd.set("reflect", 0.0); cmd.set("specular", 0.0); cmd.set("light_count", 1); cmd.set_view(v)
cmd.png(f"{OUT}/mho67_zoom_mask.png", width=2600, height=2600, dpi=300, ray=1)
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
