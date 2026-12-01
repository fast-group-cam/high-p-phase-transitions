# Diamond Anvil Cell Simulations

This repository contains workflows for generating diamond-anvil-cell-confined ice structures at
\(T = 0~\mathrm{K}\), followed by finite-temperature *ab initio* molecular dynamics simulations.

## Structure

### `ice_structure/`

Workflow for constructing and relaxing the confined ice structure inside a fluorine-terminated
diamond slit.

The workflow proceeds in several stages:

- `10_dry_loose/`  
  Starts from a diamond cell containing an empty slit. The diamond surfaces are fluorine terminated,
  and the dry structure is relaxed using a light basis set. During this relaxation, only the
  fluorine atoms and the first two carbon layers adjacent to the slit are allowed to move.

- `20_water_loose/`  
  Introduces a bilayer water sheet into the slit and performs a second geometry relaxation using
  the same loose settings.

- `30_water_tight/`  
  Refines the relaxed water-containing structure using tighter convergence criteria.

- `40_dos_intermediate/`  
  Performs final electronic-structure and density-of-states calculations using an intermediate
  basis set.

### `ab-initio-MD/`

Finite-temperature *ab initio* molecular dynamics simulations starting from the relaxed structure
generated in `ice_structure/`.

The simulations use CP2K in the NVT ensemble and are performed at different temperatures.
The input structure is provided as `structure.xyz`. To keep the computational cost manageable, only the water and the first few layers of the diamond framework are allowed to move, while the remaining atoms are held fixed.
