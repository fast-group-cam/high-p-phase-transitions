"""Write an xyz + VMD Tcl scene (atoms, bonds, |psi|^2 isosurface mesh of the
Gamma-point VBM) from data/vbm_gamma_explicit.npz into renders/.

The data hold a 2x2 in-plane supercell; it is tiled periodically and
clipped to the rectangular window X_WIN x Y_WIN (a periodic window: 3a x (2b - a)).

Water is kept as whole molecules (O inside the window, with its own H), and
each isosurface triangle follows its nearest O, so the window edges do not
slice molecules or lobes.

view "side" rotates the coordinates (x, y, z) -> (x, z, -y), so VMD's default
camera (looking down -z) sees the slab edge-on with z up; "top" keeps them.
(VMD text mode does not reliably keep a rotated view, hence no camera rotation.)

rot_z_deg turns the tiled scene about the wall normal before it is clipped to
the window (so the window edges stay clean); 30 deg looks along a lattice vector.

Bonds: C-C 1.65, C-F 1.35 A; O-H cutoff 1.22 A: every O has 2 H at <= 1.16 A
and a third at 1.28 A, so any cutoff in between gives C_OH = 3.

usage: python3 make_scene.py <z_lo> <z_hi> <tag> [y_frac] [top|side] [rot_z_deg]
"""
import os, sys
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(HERE, "renders")
z_lo, z_hi = float(sys.argv[1]), float(sys.argv[2])
tag = sys.argv[3]
y_frac = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
view = sys.argv[5] if len(sys.argv) > 5 else "top"
rot_z = np.radians(float(sys.argv[6]) if len(sys.argv) > 6 else 0.0)
RZ = np.array([[np.cos(rot_z), -np.sin(rot_z), 0], [np.sin(rot_z), np.cos(rot_z), 0], [0, 0, 1]])
ROT = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]]) if view == "side" else np.eye(3)

d = np.load(os.path.join(HERE, "data", "vbm_gamma_explicit.npz"))
SUPER = (d["supercell_a"], d["supercell_b"])   # periodicity of the data
A1, A2 = 0.5 * SUPER[0], 0.5 * SUPER[1]        # primitive in-plane vectors
X0 = 0.6
X_WIN = (X0, X0 + 3 * np.linalg.norm(A1[:2]))
Y_WIN = (0.05, 0.05 + y_frac * np.linalg.norm((2 * A2 - A1)[:2]))
EPS = 1e-3

shifts = [i * SUPER[0] + j * SUPER[1] for i in range(-2, 3) for j in range(-2, 3)]


def inside(p):
    return ((X_WIN[0] - EPS <= p[..., 0]) & (p[..., 0] < X_WIN[1] - EPS)
            & (Y_WIN[0] - EPS <= p[..., 1]) & (p[..., 1] < Y_WIN[1] - EPS))


def tiled(el):
    xyz = d[el]
    xyz = xyz[(xyz[:, 2] >= z_lo) & (xyz[:, 2] <= z_hi)]
    return np.vstack([xyz + s for s in shifts]) @ RZ.T


atoms = []
for el in ("C", "F"):
    p = tiled(el)
    atoms += [(el, q) for q in p[inside(p)]]
O_all, H_all = tiled("O"), tiled("H")
o_tree = cKDTree(O_all)
o_keep = inside(O_all)
atoms += [("O", q) for q in O_all[o_keep]]
h_owner = o_tree.query(H_all)[1]
atoms += [("H", q) for q in H_all[o_keep[h_owner]]]
os.makedirs(OUT_DIR, exist_ok=True)
with open(os.path.join(OUT_DIR, f"{tag}.xyz"), "w") as f:
    f.write(f"{len(atoms)}\n{tag}\n")
    for el, p in atoms:
        q = ROT @ p
        f.write(f"{el} {q[0]:.5f} {q[1]:.5f} {q[2]:.5f}\n")

# bonds (minimum image not needed: window edges just cut bonds)
cut = {("C", "C"): 1.65, ("C", "F"): 1.35, ("H", "O"): 1.22}
els = np.array([a[0] for a in atoms])
pos = np.array([a[1] for a in atoms])
bonds = []
for i in range(len(atoms)):
    dist = np.linalg.norm(pos[i + 1:] - pos[i], axis=1)
    for jj in np.nonzero(dist < 1.65)[0]:
        j = i + 1 + jj
        c = cut.get(tuple(sorted((els[i], els[j]))))
        if c and dist[jj] < c:
            bonds.append((ROT @ pos[i], ROT @ pos[j]))


# mesh (tiled, triangles kept if their centroid is in the window) + vertex normals
V0 = d["mesh_vertices"]
T0 = d["mesh_triangles"]
fn = np.cross(V0[T0[:, 1]] - V0[T0[:, 0]], V0[T0[:, 2]] - V0[T0[:, 0]])
N0 = np.zeros_like(V0)
for c in range(3):
    np.add.at(N0, T0[:, c], fn)
N0 /= np.linalg.norm(N0, axis=1, keepdims=True) + 1e-12
N0 = N0 @ RZ.T

tris = []
for s in shifts:
    V = (V0 + s) @ RZ.T
    cen = V[T0].mean(axis=1)
    dist, owner = o_tree.query(cen)
    keep = np.where(dist < 2.5, o_keep[owner], inside(cen))
    tris += [(V[t] @ ROT.T, N0[t] @ ROT.T) for t in T0[keep]]

with open(os.path.join(OUT_DIR, f"{tag}_draw.tcl"), "w") as f:
    f.write("proc draw_scene_bonds {} {\n  draw color black\n  draw material AOShiny\n")
    for a, b in bonds:
        f.write("  draw cylinder {%.4f %.4f %.4f} {%.4f %.4f %.4f} radius $::BOND_RADIUS resolution 50 filled yes\n" % (*a, *b))
    f.write("}\n")
    f.write("proc draw_scene_mesh {} {\n  draw color $::ISO_COLOR_ID\n  draw material $::ISO_MATERIAL\n")
    for v, n in tris:
        f.write("  draw trinorm {%.4f %.4f %.4f} {%.4f %.4f %.4f} {%.4f %.4f %.4f} "
                "{%.4f %.4f %.4f} {%.4f %.4f %.4f} {%.4f %.4f %.4f}\n" % (*v.ravel(), *n.ravel()))
    f.write("}\n")
print(f"{tag}: {len(atoms)} atoms, {len(bonds)} bonds, {len(tris)} triangles, "
      f"window {X_WIN[1]-X_WIN[0]:.2f} x {Y_WIN[1]-Y_WIN[0]:.2f} A")
