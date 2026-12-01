# Wannier Analysis

This folder contains the input files used to construct maximally localised Wannier functions for the atomic rhombic phase.

The workflow combines SIESTA and Wannier90. SIESTA is used to compute the electronic structure and to generate the Wannier90 interface files, while Wannier90 is used to obtain the Wannier functions and the corresponding real-space tight-binding Hamiltonian.

## Files

- `input.fdf`  
  SIESTA input file for the atomic rhombic bilayer structure. The calculation uses PBE, a TZDP basis set, a `5 x 5 x 1` k-point grid and writes the files required by Wannier90.

- `input.win`  
  Wannier90 input file. It defines the number of bands, number of Wannier functions, k-point grid, band path, projection orbitals and disentanglement windows.
