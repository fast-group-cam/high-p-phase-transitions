# AIRSS Structure Search

This folder contains the input files used for random structure searches with AIRSS.

The `water.cell` file defines the structure-generation parameters used by AIRSS to generate the initial random candidate structures.

The generated structures are subsequently relaxed with `relax.py`. During this relaxation, confinement is imposed through the tabulated wall potentials provided in `wall_potential/`. The same script also computes the lateral-pressure enthalpies used to rank the candidate phases.
