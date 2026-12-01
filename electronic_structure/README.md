# Electronic Structure

This folder contains input files for the electronic-structure calculations used in this work.

The calculations serve two purposes:

1. Band-gap, band-structure and density-of-states calculations, for which FHI-aims is used.
2. DFT relabelling calculations used to train and validate the MACE model, performed with cp2k.

## FHI-aims Calculations

The `control.in` file provides the FHI-aims input template.
Band gaps, band structures and density of states were computed using PBE and HSE06 exchange-correlation functionals. The calculations use scalar-relativistic atomic ZORA corrections and the intermediate FHI-aims basis settings.

## CP2K Relabelling Calculations

The `revPBE.inp` and `revPBE0.inp` files provide CP2K input templates for DFT single-point calculations. Here the wave function output of the revPBE calculation is used as a starting point for the hybrid one.

The final relabelling calculations are performed at the revPBE0-D3 level of theory.
