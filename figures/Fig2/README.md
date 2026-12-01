# Figure 2 – Energetics and proton dynamics across the transition

- **a** Relative enthalpy deltaH of the candidate phases vs lateral pressure P_parallel.
- **b** Proton conductivity sigma from MD (300–1250 K).
- **c** Bond-centre hopping of H, drawn on the a-Rh-BI ice structure at 500 GPa.
- **d** O–H coordination C_OH.
- **e** g_OH(r) at 500 GPa.

## Reproducing the figure

Needs Python => 3.9 with `numpy` and `matplotlib`. From this folder:

```bash
python make_fig2.py    # -> Fig2.pdf (vector) + Fig2.png (600 dpi)
```

## Data

| File                        | Panels  | Content |
|-----------------------------|---------|---------|
| `data/enthalpy.dat`         | a       | deltaH(P∥) per phase |
| `data/md_coh_sigma_goh.dat` | b, d, e | C_OH and σ (block averages with errors) per P∥ and T; g_OH(r) at 500 GPa |
| `data/a-Rh-BI_500GPa.xyz`   | c       | a-Rh-BI ice structure at 500 GPa (extended XYZ) |
