# Figure 4 – Band gap under implicit and explicit confinement

- **a** Band gap vs lateral pressure P∥: the implicit phases (0 K), a-Rh-BI
  at 1250 K, the explicit diamond-anvil cell, and reference values at 500 GPa.
  Arrows give the gap differences at 500 GPa.
- **b** DOS (total and O-projected) at 500 GPa: implicit a-Rh-BI | explicit cell.
- **c** GAMMA-point VBM of the explicit cell: the |psi|^2 isosurface enclosing 50 %.
  Top view of the water layer, side view with the anvils.

## Reproducing the figure

Requirements: [VMD](https://www.ks.uiuc.edu/Research/vmd/),
[ImageMagick](https://imagemagick.org), and Python => 3.9 with `numpy`,
`scipy` and `matplotlib`. From this folder:

```bash
./render_all.sh        # 1. VMD: panel c renders -> renders/vbm_{top,side}.{png,pdf}
python make_fig4.py    # 2. assemble the figure -> Fig4.pdf + Fig4.png (1200 dpi)
```

`render_all.sh` finds VMD as in Fig. 1 (`$VMD`, then `vmd`, then
`/Applications/VMD*.app`). Use `PYTHON=...` to choose the Python it runs.

## Files

| File                                | Content |
|-------------------------------------|---------|
| `data/implicit.json`                | Implicit confinement: band gaps per phase vs P_parallel, a-Rh-BI at 1250 K (mean \pm s.e.), a-Rh-BI DOS at 500 GPa (a, b) |
| `data/gap_explicit.dat`             | Band gap of the explicit cell vs P∥ (a) |
| `data/gap_bulk_water.dat`           | Bulk H₂O at 500 GPa, from PNAS 109, 745 (2012) (a) |
| `data/gap_bulk_diamond.dat`         | Bulk diamond at 500 GPa (a) |
| `data/gap_F_terminated_diamond.dat` | F-terminated diamond anvils without water at 500 GPa (a) |
| `data/dos_explicit_500GPa.dat`      | DOS of the explicit cell at 500 GPa, Gaussian-smoothed (b) |
| `data/vbm_gamma_explicit.npz`       | Atoms and VBM isosurface mesh of the explicit cell (c) |
| `make_scene.py`                     | Tiles, clips and rotates the cell; writes atoms, bonds and mesh for VMD |
| `render_state.tcl`                  | VMD rendering of one view |
| `render_all.sh`                     | Runs both steps for both views |
| `make_fig4.py`                      | Assembles the figure |
