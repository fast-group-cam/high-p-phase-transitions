# Figures

This folder contains the scripts and input data used to create the figures
of the main text (Figs. 1–4) and the Supplementary Information
(Figs. S1–S20).

Each figure has its own folder with a `README.md` that describes what is
shown, which data it is built from, and how to regenerate it.

## Overview

| Folder           | Figure                                              | Tools                    |
|------------------|-----------------------------------------------------|--------------------------|
| [`Fig1/`](Fig1)  | Phase sequence of confined water under lateral pressure: schematic oxygen networks and atom-resolved top and side views | VMD, ImageMagick, Python |
| [`Fig2/`](Fig2)  | Enthalpy, conductivity, O–H coordination, g_OH(r) and the H hopping mechanism across the molecular -> atomic transition | Python |
| [`Fig3/`](Fig3)  | Water between F-terminated diamond anvils: structure, free-energy profiles, conductivity and O–H coordination | VMD, ImageMagick, Python |
| [`Fig4/`](Fig4)  | Band gap under implicit and explicit confinement, DOS and the GAMMA-point VBM of the diamond-anvil cell | VMD, ImageMagick, Python |
| [`FigS1/`](FigS1) | Validation of the MACE potential: DFT vs. MACE energies and forces (train and validation sets) | Python |
| [`FigS2/`](FigS2) | Low-pressure monolayer phases (0–25 GPa): relative enthalpy | Python |
| [`FigS4/`](FigS4) | Intermediate-pressure quasi-bilayer phases (50–90 GPa): relative enthalpy | Python |
| [`FigS7/`](FigS7) | vDOS and zero-point energy of a-Ch-BI and a-Rh-BI at 500 GPa (MACE phonons) | Python |
| [`FigS8/`](FigS8) | Free energy F(delta) along the proton-transfer coordinate at 1250 K (100, 300, 500 GPa) | Python |
| [`FigS9/`](FigS9) | Free energy F(phi) along the O–H azimuthal angle at 1250 K (100, 300, 500 GPa) | Python |
| [`FigS10/`](FigS10) | 2D free energy F(delta, r_OO) of a-Rh-BI at 500 GPa and 1250 K | Python |
| [`FigS11/`](FigS11) | O–O and O–H radial distribution functions at 300–1250 K (100, 300, 500 GPa) | Python |
| [`FigS12/`](FigS12) | Diamond-anvil-cell geometry: water bilayer between F-terminated diamond (111) slabs | VMD, ImageMagick |
| [`FigS13/`](FigS13) | Species-projected band structure and DOS of the diamond-anvil cell with ice at 500 GPa | Python |
| [`FigS14/`](FigS14) | Nearest-neighbour O–O distance vs pressure under explicit (diamond-anvil) confinement, with ice X reference | Python |
| [`FigS15/`](FigS15) | Nearest-neighbour O–O distance vs pressure under implicit confinement | Python |
| [`FigS16/`](FigS16) | Volume per H2O vs pressure under explicit confinement, with ice X equation of state | Python |
| [`FigS17/`](FigS17) | HSE06 band gap vs pressure and DOS at 725 GPa of a-Rh-BI | Python |
| [`FigS19/`](FigS19) | GAMMA-point band edges vs pressure, DOS and band structure at 500 GPa, and Wannier functions of a-Rh-BI | Python |
| [`FigS20/`](FigS20) | Basis-set convergence (light / intermediate / tight) of the PBE band gap of a-Rh-BI | Python |

### Structure pictures (Figs. S3, S5, S6)

Figs. S3, S5 and S6 only show atomistic top and side views of ice
phases, so they have no folder here. All structures are in
[`ice-structures/`](../ice-structures) (extended XYZ). They can be rendered
the same way as the atomistic views of Fig. 1 (see
[`Fig1/render_atomistic.tcl`](Fig1/render_atomistic.tcl)):

| Figure | Phases | Folder |
|--------|--------|--------|
| S3 | f-Rh, f-Sq, Cairo-tiling (CT), hexagonal | `ice-structures/low-pressure/` |
| S5 | atomic, buckled and molecular b-ZZ-qBI, atomic centered hexagonal-qBI | `ice-structures/intermediate-pressure/` |
| S6 | d-c-fSq-BI, m-Rh-BI | `ice-structures/high-pressure/` |

### Wannier functions (Fig. S18)

Fig. S18 is not provided here. It is a VMD rendering of
the Gaussian cube files that Wannier90 writes for the valence MLWFs of
a-Rh-BI at 500 GPa. The SIESTA and Wannier90 inputs that produce these
cube files are in [`Wannier/`](../Wannier).

## Reproducing a figure

Every figure folder is self-contained: the scripts only use paths relative
to their own folder, and all inputs are either stored there or taken from
elsewhere in this repository. After cloning:

```bash
cd figures/Fig1        # or any other FigN / FigSN
./render_all.sh        # structure renders with VMD (only if the figure has any)
python make_fig1.py    # assemble the figure -> Fig1.pdf, Fig1.png
```

The exact steps and software requirements are listed in each figure's
`README.md`.

## Conventions

- **One script per figure** assembles the final panel layout
  (`make_figN.py`); its main output is a PDF with vector text and
  graphics, plus a PNG for quick viewing.
- **Settings live in one place.** Where a figure has many parameters (e.g.
  Fig. 1), they are collected in a single configuration file
  (`figN_config.json`) that all scripts of that figure read.
- **Generated images are not stored.** The only images kept are inputs
  that no script here can regenerate, in an `images/` folder (e.g. the
  Wannier-function views of Fig. S19).
