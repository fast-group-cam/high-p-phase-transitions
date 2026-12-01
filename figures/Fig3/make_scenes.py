#!/usr/bin/env python3
"""Side + top view scenes of the diamond anvil cell for Fig. 3 panel a.

Usage: python3 make_scenes.py [side|top] <tag> [options via env]
(called by render_all.sh, which sets the options used in the figure)

VMD text mode ignores camera rotations, so the coordinates are rotated here and
VMD renders with the default camera (screen x right, y up, z towards viewer).

side : along +x, y to the left, z up, tilted by TILT_DEG about screen x, 1x1 cell wrapped in-plane, anvils cut
       to whole C bilayers between SIDE_Z_LO and SIDE_Z_HI.
top  : looking down -z, screen right = -y (same as the side view), up = +x.
       Water bilayer only, periodic window y in [0, |b_y|), x in [TOP_X0, TOP_X0 + TOP_H).

Writes renders/<tag>.xyz (O of the lower/upper layer named O1/O2) and
renders/<tag>_draw.tcl with the bonds (and optional in-layer O-O lattice lines).
"""
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
CELL = os.path.join(HERE, "structures", "diamond-anvil-cell.xyz")
OUT_DIR = os.path.join(HERE, "renders")

TILT_DEG = float(os.environ.get("TILT_DEG", -3.0))
SIDE_Z_LO = float(os.environ.get("SIDE_Z_LO", 4.5))
SIDE_Z_HI = float(os.environ.get("SIDE_Z_HI", 20.7))
TOP_X0 = float(os.environ.get("TOP_X0", 4.0))
TOP_H = float(os.environ.get("TOP_H", 9.0))
LATTICE = os.environ.get("LATTICE", "none")      # none | upper | both
OO_CUT = float(os.environ.get("OO_CUT", 2.35))
OH_BONDS = os.environ.get("OH_BONDS", "1") == "1"   # 0: no O-H sticks (top view)
Z_SPLIT = 12.6                                   # between the two O layers

CUT = {("C", "C"): 1.60, ("C", "F"): 1.35, ("H", "O"): 1.15,
       ("C", "H"): 1.20, ("F", "H"): 1.20}


def read_cell():
    lines = open(CELL).read().splitlines()
    n = int(lines[0])
    lat = lines[1].split('Lattice="')[1].split('"')[0].split()
    lat = np.array(lat, float).reshape(3, 3)
    sp = np.array([l.split()[0] for l in lines[2:2 + n]])
    xyz = np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2 + n]])
    return sp, xyz, lat


def rot(axis, deg):
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    return {"x": np.array([[1, 0, 0], [0, c, -s], [0, s, c]]),
            "y": np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]),
            "z": np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])}[axis]


def wrap_xy(xyz, a, b):
    m = np.array([[a[0], b[0]], [a[1], b[1]]])
    f = np.linalg.solve(m, xyz[:, :2].T).T
    f -= np.floor(f)
    out = xyz.copy()
    out[:, :2] = f @ m.T
    return out


def bonds(sp, xyz):
    tree = cKDTree(xyz)
    pairs = []
    for i, j in tree.query_pairs(max(CUT.values())):
        key = tuple(sorted((sp[i][0], sp[j][0])))
        if key == ("H", "O") and not OH_BONDS:
            continue
        if key in CUT and np.linalg.norm(xyz[i] - xyz[j]) <= CUT[key]:
            pairs.append((i, j))
    return pairs


def lattice_lines(sp, xyz):
    names = {"upper": ["O2"], "both": ["O1", "O2"]}.get(LATTICE, [])
    lines = {}
    for nm in names:
        idx = np.where(sp == nm)[0]
        tree = cKDTree(xyz[idx])
        lines[nm] = [(idx[i], idx[j]) for i, j in tree.query_pairs(OO_CUT)]
    return lines


def label_layers(sp, xyz_orig):
    sp = sp.astype("<U2")
    o = sp == "O"
    sp[o & (xyz_orig[:, 2] < Z_SPLIT)] = "O1"
    sp[o & (xyz_orig[:, 2] >= Z_SPLIT)] = "O2"
    return sp


def side_scene(sp, xyz, lat):
    xyz = wrap_xy(xyz, lat[0], lat[1])
    keep = (sp != "C") | ((xyz[:, 2] > SIDE_Z_LO) & (xyz[:, 2] < SIDE_Z_HI))
    keep &= (sp != "F") | ((xyz[:, 2] > SIDE_Z_LO) & (xyz[:, 2] < SIDE_Z_HI))
    sp, xyz = sp[keep], xyz[keep]
    sp = label_layers(sp, xyz)
    # camera: rotate y 90, x TILT, z 90 (applied in screen frame)
    m = rot("z", 90) @ rot("x", TILT_DEG) @ rot("y", 90)
    return sp, xyz, m


def top_scene(sp, xyz, lat):
    a, b = lat[0], lat[1]
    w = (sp == "O") | ((sp == "H") & (os.environ.get("TOP_H_ATOMS", "1") == "1"))
    sp, xyz = sp[w], xyz[w]
    shifts = [i * a + j * b for i in range(-2, 3) for j in range(-2, 3)]
    sp_t = np.concatenate([sp] * len(shifts))
    xyz_t = np.concatenate([xyz + s for s in shifts])
    o = sp_t == "O"
    in_win = (xyz_t[:, 1] >= 0) & (xyz_t[:, 1] < b[1]) & \
             (xyz_t[:, 0] >= TOP_X0) & (xyz_t[:, 0] < TOP_X0 + TOP_H)
    keep_o = np.where(o & in_win)[0]
    h_idx = np.where(~o)[0]
    if len(h_idx) == 0:
        h_idx = np.zeros(0, int)
    near = d_all = d_kept = np.zeros(0)
    if len(h_idx):
        _, near = cKDTree(xyz_t[keep_o]).query(xyz_t[h_idx])
        d_all, _ = cKDTree(xyz_t[o]).query(xyz_t[h_idx])
        d_kept = np.linalg.norm(xyz_t[h_idx] - xyz_t[keep_o][near], axis=1)
    keep_h = h_idx[np.isclose(d_kept, d_all)]     # H whose nearest O is kept
    keep = np.r_[keep_o, keep_h]
    sp, xyz = sp_t[keep], xyz_t[keep]
    sp = label_layers(sp, xyz)
    m = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], float)   # right=-y, up=+x
    return sp, xyz, m


def main():
    view, tag = sys.argv[1], sys.argv[2]
    sp, xyz, lat = read_cell()
    sp, xyz, m = (side_scene if view == "side" else top_scene)(sp, xyz, lat)
    r = xyz @ m.T
    # fixed reference so both views share one scale: centre the bounding box
    r -= 0.5 * (r.min(0) + r.max(0))
    elem = np.array([s[0] for s in sp])

    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, f"{tag}.xyz"), "w") as f:
        f.write(f"{len(sp)}\n{view} scene\n")
        for s, p in zip(sp, r):
            f.write(f"{s} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")

    def cyl(fh, i, j, rad):
        p, q = r[i], r[j]
        fh.write(f"draw cylinder {{{p[0]:.5f} {p[1]:.5f} {p[2]:.5f}}} "
                 f"{{{q[0]:.5f} {q[1]:.5f} {q[2]:.5f}}} radius {rad} filled yes resolution 50\n")

    bl = bonds(elem, r)
    ll = lattice_lines(sp, r)
    with open(os.path.join(OUT_DIR, f"{tag}_draw.tcl"), "w") as f:
        f.write("proc draw_scene {} {\n  draw delete all\n  draw color black\n")
        for i, j in bl:
            cyl(f, i, j, "$::BOND_RADIUS")
        for nm, pairs in ll.items():
            f.write(f"  draw color $::LATTICE_COLOR_{nm}\n  draw material $::LATTICE_MATERIAL\n")
            for i, j in pairs:
                cyl(f, i, j, "$::LATTICE_RADIUS")
        f.write("}\n")
    ext = r.max(0) - r.min(0)
    print(f"{tag}: {len(sp)} atoms ({dict(zip(*np.unique(sp, return_counts=True)))}), "
          f"{len(bl)} bonds, {sum(map(len, ll.values()))} lattice lines, extent {ext[0]:.2f} x {ext[1]:.2f} A")


if __name__ == "__main__":
    main()
