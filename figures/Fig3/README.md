# Figure 3 – Water between F-terminated diamond (111) anvils

- **a** Side view of the diamond anvil cell and top view of the O lattice of
  the water bilayer (VMD renders, same scale).
- **b, c** Free-energy profiles F − F_min of the O–H ... O hydrogens at 1250 K
  along delta and phi. Each curve is shifted to its own minimum.
- **d** Proton conductivity σ vs pressure (300–1250 K).
- **e** O–H coordination C_OH vs pressure.

## Reproducing the figure

Requirements: [VMD](https://www.ks.uiuc.edu/Research/vmd/) (with its Tachyon
renderer), [ImageMagick](https://imagemagick.org), and Python => 3.9 with
`numpy`, `scipy` and `matplotlib`. From this folder:

```bash
./render_all.sh        # 1. VMD: panel a renders -> renders/{side,top}.{png,pdf}
python make_fig3.py    # 2. assemble the figure -> Fig3.pdf + Fig3.png (600 dpi)
```

`render_all.sh` finds VMD the same way as in Fig. 1 (`$VMD`, then `vmd`,
then `/Applications/VMD*.app`).

## Files

| File                                | Content |
|-------------------------------------|---------|
| `structures/diamond-anvil-cell.xyz` | Diamond anvil cell with the water bilayer (panel a) |
| `data/fe_profiles_1250K.npz`        | F(delta), F(phi) at 1250 K for 50/100/200/500 GPa (b, c) |
| `data/cond_coord_<T>K.txt`          | C_OH and σ per pressure (block averages with errors) at T = 300, 750, 1000, 1250 K (d, e) |
| `data/cond_coord_750K-init1250K.txt`| 750 K runs started from 1250 K; they replace the 750 K points at the same pressures |
| `make_scenes.py`                    | Cuts and rotates the structure for the two views; writes the bonds and O–O lattice lines |
| `render_scene.tcl`                  | VMD + Tachyon rendering of one view |
| `render_all.sh`                     | Runs both steps for both views |
| `make_fig3.py`                      | Assembles the figure |
