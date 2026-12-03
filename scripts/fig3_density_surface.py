#!/usr/bin/env python3
"""Fig. 3C density 'cloud' (2026-12-03). PyMOL 2.5 builds no triangles for map isosurfaces in headless mode, so the 2mFo-DFc isosurface is
computed here and drawn by scripts/fig3_render.py as a translucent surface. The PDBe 2mFo-DFc map (value / header RMS = sigma, as in p28) is
sampled on a STEP grid around the crystal side chain (beyond CA) and the oxygen of every model; the same carve as before (CARVE Å around
those atoms, the predicted oxygens included, so a missing cloud there means missing density) is applied smoothly, the LEVEL isosurface is
traced by marching tetrahedra, and vertex normals come from the density gradient. No dependency beyond numpy and gemmi.
Run: ~/miniconda3/envs/chai1/bin/python scripts/fig3_density_surface.py  ->  paper/figures/render/mho67_density_surface.npz"""
import os, numpy as np, gemmi
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AN = f"{B}/paper/figures/anatomy/MHO_9ubf_A_67"; OUT = f"{B}/paper/figures/render"
MAPS = os.environ.get("RFPTM_MAPS", "/home/md/rarefold_db/maps")
LEVEL, CARVE, SOFT, STEP = 1.0, 1.6, 0.4, 0.2
def atoms(path, keep):
    st = gemmi.read_structure(path); return [np.array(a.pos.tolist()) for r in st[0][0] for a in r if keep(a.name)]
pts = atoms(f"{AN}/exp_target.pdb", lambda n: n not in ("N", "C", "O", "CA"))
for m in ("boltz", "chai", "af3"): pts += atoms(f"{AN}/{m}.pdb", lambda n: n == "OD1")
pts = np.array(pts)
OXY = {"crystal": atoms(f"{AN}/exp_target.pdb", lambda n: n == "OD1")[0]}; OXY.update({m: atoms(f"{AN}/{m}.pdb", lambda n: n == "OD1")[0] for m in ("boltz", "chai", "af3")})
mp = gemmi.read_ccp4_map(f"{MAPS}/9ubf.ccp4"); mp.setup(float("nan")); g, rms = mp.grid, mp.header_float(55)
lo = pts.min(0) - CARVE - SOFT - 2 * STEP; n = np.ceil((pts.max(0) + CARVE + SOFT + 2 * STEP - lo) / STEP).astype(int) + 1
ix = np.stack(np.meshgrid(*[np.arange(k) for k in n], indexing="ij"), -1); P = lo + ix * STEP
rho = np.array([g.interpolate_value(gemmi.Position(*p)) for p in P.reshape(-1, 3)]).reshape(n) / rms
d = np.min(np.linalg.norm(P[..., None, :] - pts[None, None, None, :, :], axis=-1), axis=-1)
F = rho - 4.0 * np.clip((d - CARVE) / SOFT, 0, 1)            # smooth carve: density beyond CARVE is pushed below the level within SOFT Å
G = np.stack(np.gradient(F, STEP), -1)
# marching tetrahedra: each grid cube split into six tetrahedra along its main diagonal
C = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
TET = [(0, 6, 1, 2), (0, 6, 2, 3), (0, 6, 3, 7), (0, 6, 7, 4), (0, 6, 4, 5), (0, 6, 5, 1)]
base = np.stack(np.meshgrid(*[np.arange(k - 1) for k in n], indexing="ij"), -1).reshape(-1, 3)
tris, nrm = [], []
def edge(a, b, fa, fb):
    t = ((LEVEL - fa) / (fb - fa))[:, None]; pa, pb = lo + a * STEP, lo + b * STEP
    ga, gb = G[tuple(a.T)], G[tuple(b.T)]
    return pa + t * (pb - pa), -(ga + t * (gb - ga))
for tet in TET:
    V = [base + C[k] for k in tet]; f = np.stack([F[tuple(v.T)] for v in V], 1); inside = f >= LEVEL; ni = inside.sum(1)
    for case in (1, 3):                                  # one corner on its own: one triangle
        sel = np.where(ni == case)[0]
        if not len(sel): continue
        lone = np.argmax(inside[sel] if case == 1 else ~inside[sel], axis=1)
        for k in range(4):
            s = sel[lone == k]
            if not len(s): continue
            others = [j for j in range(4) if j != k]
            pv = [edge(V[k][s], V[j][s], f[s, k], f[s, j]) for j in others]
            tris.append(np.stack([p for p, _ in pv], 1)); nrm.append(np.stack([q for _, q in pv], 1))
    sel = np.where(ni == 2)[0]                           # two corners inside: a quad, two triangles
    for a_, b_ in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
        s = sel[inside[sel][:, a_] & inside[sel][:, b_]]
        if not len(s): continue
        c_, d_ = [j for j in range(4) if j not in (a_, b_)]
        e = [edge(V[x][s], V[y][s], f[s, x], f[s, y]) for x, y in ((a_, c_), (a_, d_), (b_, d_), (b_, c_))]
        for q in ((0, 1, 2), (0, 2, 3)):
            tris.append(np.stack([e[i][0] for i in q], 1)); nrm.append(np.stack([e[i][1] for i in q], 1))
T = np.concatenate(tris); N = np.concatenate(nrm); N /= np.linalg.norm(N, axis=-1, keepdims=True) + 1e-9
# keep the connected pieces that hold at least MINFRAC of the triangles: crumbs cut off at the carve edge are not drawn (count reported)
key = np.round(T.reshape(-1, 3) / (STEP * 1e-3)).astype(np.int64); _, vid = np.unique(key, axis=0, return_inverse=True); vid = vid.reshape(-1, 3)
par = np.arange(vid.max() + 1)
def root(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for a_, b_, c_ in vid:
    for u, w in ((a_, b_), (a_, c_)):
        ru, rw = root(u), root(w)
        if ru != rw: par[ru] = rw
comp = np.array([root(v) for v in vid[:, 0]]); cid, cnt = np.unique(comp, return_counts=True)
MINFRAC = 0.05; big = set(cid[cnt >= MINFRAC * len(T)])
keep = np.array([c in big for c in comp]); print(f"pieces {len(cid)}: kept {len(big)} ({keep.sum()} triangles), dropped {len(cid) - len(big)} ({(~keep).sum()} triangles)")
for c in cid[cnt < MINFRAC * len(T)]:      # where each dropped crumb lies relative to the oxygens
    ctr = T[comp == c].reshape(-1, 3).mean(0); dO = {k: round(float(np.linalg.norm(ctr - o)), 2) for k, o in OXY.items()}
    print(f"  dropped piece: {(comp == c).sum()} triangles, distance to oxygens (Å) {dO}")
T, N = T[keep], N[keep]
np.savez_compressed(f"{OUT}/mho67_density_surface.npz", tri=T.astype(np.float32), nrm=N.astype(np.float32), level=LEVEL, carve=CARVE)
print(f"grid {tuple(n)}, {len(T)} triangles at {LEVEL} sigma, carve {CARVE} Å")
