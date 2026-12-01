from ase import Atoms
from ase.filters import ExpCellFilter
from ase.filters import UnitCellFilter
import ase.io
import time
import os
from ase.optimize import BFGSLineSearch
import numpy as np
np.seterr(over='raise', invalid='raise')
from ase.calculators.mixing import SumCalculator
import sys, pathlib
lib_path = pathlib.Path("/work/e898/e898/bandgap/library")

# Add to sys.path if not already there
if str(lib_path) not in sys.path:
    sys.path.append(str(lib_path))
from tab_calculator import ConfiningPotentialTabulatedCalculator
from symmetrix import Symmetrix
import sys 

to_eV_per_A3 = 1.0 / 160.2177 # from GPa

conf_width = @@width@@
z_height = @@zheight@@
shift = @@shift@@

assert abs(z_height - 2.0 * shift) < 1e-5

#------------------------------------------------

# Collect command line input and load random structure
pressure = float(sys.argv[1])
seed = sys.argv[2]
atoms = ase.io.read(seed + '.cell')
atoms.set_pbc((True, True, True))   # or (True, True, False) for a slab with non-periodic z
atoms.wrap()

print(f"[{seed}] DEALING WITH THAT SEED", file=sys.stderr, flush=True)

# Relax cell using MACE
mace_calc = Symmetrix('/work/e898/e898/bandgap/models/MACE_model_confined_water_V15_stagetwo-1-8.json',  device='cpu', default_dtype='float64', use_kokkos=False)

z_low = shift - conf_width / 2
z_high = shift + conf_width / 2

wall_calc_O = ConfiningPotentialTabulatedCalculator(
        tablefile="/work/e898/e898/bandgap/library/O_graphene_EF.dat",
        atom_type="O",
        z_low=shift - conf_width / 2,  
        z_high=shift + conf_width / 2,  
)

wall_calc_H = ConfiningPotentialTabulatedCalculator(
        tablefile="/work/e898/e898/bandgap/library/H_graphene_EF.dat",
        atom_type="H",
        z_low=shift - conf_width / 2,
        z_high=shift + conf_width / 2,
)

atoms.calc = SumCalculator([mace_calc, wall_calc_O, wall_calc_H])

ecf = UnitCellFilter(atoms, mask=[1, 1, 0, 0, 0, 1], scalar_pressure=pressure*to_eV_per_A3)
optimizer = BFGSLineSearch(ecf) 

FMAX_ABORT = 750.0  # eV/Å – your explosion threshold
TIME_LIMIT = 900
STEP_LIMIT = 15

MIN_STEP_A = 1e-5   # Å
SMALL_STEP_STEPS = 50
small_step_counter = 0
prev_pos2 = None

STALL_STEPS = 30
DE_MAX = 1e-8          # eV (tight; tune if noisy)
DX_MAX = 1e-6          # Å
DF_MAX = 1e-6          # eV/Å

stall_counter = 0
prev_E = None
prev_pos = None
prev_fmax = None

def abort_if_stalled():
    global stall_counter, prev_E, prev_pos, prev_fmax

    # note: use the *real atoms* positions (not ecf positions proxy)
    pos = atoms.get_positions()
    E = atoms.get_potential_energy()
    f = atoms.get_forces()
    fmax = np.linalg.norm(f, axis=1).max()

    if prev_E is None:
        prev_E = E
        prev_pos = pos.copy()
        prev_fmax = fmax
        return

    dE = abs(E - prev_E)
    dX = np.linalg.norm(pos - prev_pos, axis=1).max()
    dF = abs(fmax - prev_fmax)

    if (dE < DE_MAX) and (dX < DX_MAX) and (dF < DF_MAX):
        stall_counter += 1
    else:
        stall_counter = 0

    prev_E, prev_pos, prev_fmax = E, pos.copy(), fmax

    if stall_counter >= STALL_STEPS:
        print(f"ABORTING: stalled for {STALL_STEPS} steps "
              f"(dE={dE:.2e} eV, dX={dX:.2e} Å, fmax={fmax:.4g} eV/Å)")
        try:
            ase.io.write(f"{seed}-stalled.xyz", atoms, 'extxyz')
        except Exception:
            pass
        os._exit(0)

def abort_if_steps_tiny():
    global small_step_counter, prev_pos2
    pos = atoms.get_positions()
    if prev_pos2 is None:
        prev_pos2 = pos.copy()
        return
    dX = np.linalg.norm(pos - prev_pos2, axis=1).max()
    prev_pos2 = pos.copy()
    if dX < MIN_STEP_A:
        small_step_counter += 1
    else:
        small_step_counter = 0
    if small_step_counter >= SMALL_STEP_STEPS:
        print(f"ABORTING: step size < {MIN_STEP_A} Å for {SMALL_STEP_STEPS} steps")
        os._exit(0)

def abort_if_forces_explode():
    # forces on "atoms-like" object ecf
    forces = ecf.get_forces()
    # norm per atom
    f_atom = np.linalg.norm(forces, axis=1)
    fmax_current = f_atom.max()
    if (not np.isfinite(fmax_current)) or (fmax_current > FMAX_ABORT):
        print(f"ABORTING: fmax = {fmax_current:.3e} eV/Å > {FMAX_ABORT} eV/Å "
              "(probably exploded)")
        # Optional: save the bad structure for inspection
        try:
            ase.io.write(f"{seed}-bad.xyz", atoms, 'extxyz')
        except Exception:
            pass
        # ### CHANGED: hard exit to avoid Symmetrix cleanup / segfaults
        os._exit(0)

start_time = time.time()

def abort_if_timeout():
    elapsed = time.time() - start_time
    if elapsed > TIME_LIMIT:
        print(f"ABORTING: optimisation exceeded time limit of {TIME_LIMIT} s "
              f"(elapsed ~ {elapsed:.1f} s)")
        try:
            ase.io.write(f"{seed}-timeout.xyz", atoms, 'extxyz')
        except Exception:
            pass
        # ### CHANGED: same brutal exit on timeout
        os._exit(0)

last_step_time = time.time()
def abort_if_step_slow():
    global last_step_time
    now = time.time()
    step_dt = now - last_step_time
    last_step_time = now
    if step_dt > STEP_LIMIT:
        print(f"ABORTING: single optimisation step took {step_dt:.1f} s "
              f"(> {STEP_LIMIT} s)")
        try:
            ase.io.write(f"{seed}-step_slow.xyz", atoms, 'extxyz')
        except Exception:
            pass
        os._exit(0)

# call this every step
optimizer.attach(abort_if_forces_explode, interval=1)
optimizer.attach(abort_if_stalled, interval=1)
conv = optimizer.run(2e-4, 1000)

# If converged, output final structure and fake castep file
if conv:
    ase.io.write(seed + '-out.xyz', atoms, 'extxyz')
    volume = atoms.get_volume()
    stress = atoms.get_stress()
    pressure_xy = -(stress[0] + stress[1]) / 2.0
    pressure_xy = (z_height / conf_width) * abs(pressure_xy) * 160.2177
    pv = pressure_xy * to_eV_per_A3 * volume / (z_height) * conf_width
    enthalpy = atoms.get_potential_energy() + pv
    with open(seed + '.castep', 'w') as f:
        f.write("Current cell volume = {:25.15f} A**3\n".format(volume))
        f.write("*  Pressure:   {:25.15f}\n".format(pressure_xy))
        f.write("Python: Final Enthalpy     = {:25.15f} eV\n".format(enthalpy))
