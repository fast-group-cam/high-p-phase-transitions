# From molecular to atomic superionic water under extreme confinement and pressure

This repository contains input files, scripts, structures and the machine-learning potential used to generate the data reported in `arXiv:2611.41780`.

The calculations combine random structure searches, machine-learning-potential molecular dynamics, single-point DFT energy computations and band-structure calculations of confined-water phases under pressure.

## Repository Structure

- `ice-structures/`  
  Representative ice structures discussed in the main text and Supplementary Information, provided as extended XYZ files.

- `RSS/`  
  Random structure search inputs and relaxation scripts used to generate and rank candidate confined-water phases.

- `MD/`  
  LAMMPS input scripts for finite-temperature molecular dynamics simulations using the MACE model and implicit wall potentials.

- `model/`  
  Final MACE machine-learning potential, corresponding training script and EDDPs.

- `electronic_structure/`  
  Input templates for DFT relabelling calculations, band-gap calculations, band structures and density of states.

- `wall_potential/`  
  Tabulated implicit graphene wall potentials for hydrogen and oxygen atoms.

- `library/`  
  Helper routines used to evaluate the tabulated wall potentials and their force contributions.

- `diamond_anvil/`  
  Workflows for constructing diamond-anvil-cell-confined ice structures and running finite-temperature *ab initio* molecular dynamics simulations.

- `Wannier/`  
  SIESTA and Wannier90 input files used to construct Wannier functions and real-space tight-binding Hamiltonians for the metallic high-pressure phase.

- `figures/`  
  Data and scripts to reproduce the figures of the main text and Supplementary Information, one folder per figure.

Each folder contains a separate `README.md` with more detailed information.
