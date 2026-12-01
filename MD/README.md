# Molecular Dynamics

This folder contains the LAMMPS input script used to run molecular dynamics simulations with the MACE model employed in this work.

The simulations use implicit graphene confining potentials. The corresponding tabulated wall potentials are provided in `wall_potential/`.

All reported dynamical quantities are obtained from NPT simulations with a time step of 1 fs. Hydrogen atoms are assigned the mass of deuterium to enable faster sampling times.
