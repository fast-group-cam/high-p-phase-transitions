import numpy as np
from ase.calculators.calculator import Calculator, all_changes
from ase.stress import full_3x3_to_voigt_6_stress
import sys

class TabulatedWall1D:
    """
    1D tabulated wall potential: E(z), F(z) from a text file.

    File format:
        z[Ang]   E[eV]   Fz[eV/Ang]

    Interpolation:
      - linear inside the tabulated range
      - ERROR outside the range
    """

    def __init__(self, filename, z_col=0, e_col=1, f_col=2):
        data = np.loadtxt(filename, comments="#")

        z = data[:, z_col]
        E = data[:, e_col]
        F = data[:, f_col]

        # Ensure sorted by z
        idx = np.argsort(z)
        self.z = z[idx]
        self.E = E[idx]
        self.F = F[idx]

        self.z_min = float(self.z[0])
        self.z_max = float(self.z[-1])

    def _check_bounds(self, x):
        """
        Raise ValueError if x is outside tabulated range.
        Works with scalar or array input.
        """
        x_arr = np.asarray(x, dtype=float)

        if np.any(x_arr < self.z_min) or np.any(x_arr > self.z_max):
            raise SystemExit(
                f"Requested z = {x} Å is outside tabulated range "
                f"[{self.z_min}, {self.z_max}] Å"
            )
            sys.exit(1)

    def _interp_linear(self, x, x_grid, y_grid):
        """Linear interpolation with bound checking."""
        self._check_bounds(x)
        return np.interp(x, x_grid, y_grid)

    def energy(self, z):
        """Return E(z) in eV for scalar or array z [Å]."""
        return self._interp_linear(z, self.z, self.E)

    def force(self, z):
        """Return Fz(z) in eV/Å for scalar or array z [Å]."""
        return self._interp_linear(z, self.z, self.F)

    def __call__(self, z):
        """Returns (E(z), Fz(z))."""
        return self.energy(z), self.force(z)


def ConfiningPotentialTabulatedEnergetics(tabulated_wall, mask, positions):
    """
    Returns total energy (eV) + forces (eV/Å) for atoms relative to a tabulated wall.
    """
    positions = np.asarray(positions)
    mask = np.asarray(mask)

    z = positions[:, 2]        # distance from wall
    mask_z = mask[:, 2]        # 1 for affected atoms

    # Per-atom energies & forces
    E_per = tabulated_wall.energy(z)
    Fz_per = tabulated_wall.force(z)

    total_energy = np.sum(E_per * mask_z)

    forces = np.zeros_like(positions)
    forces[:, 2] = Fz_per * mask_z

    return total_energy, forces


class ConfiningPotentialTabulatedCalculator(Calculator):
    """ASE calculator wrapper for a 1D tabulated wall potential."""

    implemented_properties = ["energy", "forces", "stress"]
    default_parameters = {}
    nolabel = True

    def __init__(
        self,
        tablefile,
        atom_type,
        w=5.0,
        *,
        z_low=None,
        z_high=None,
        **kwargs,
    ):
        super().__init__(**kwargs)
        self.atom_type = atom_type

        # Wall geometry
        self.z_low = 0.0 if z_low is None else float(z_low)
        self.z_high = (self.z_low + float(w)) if z_high is None else float(z_high)
        self.w = self.z_high - self.z_low

        # Load tabulated wall
        self.wall = TabulatedWall1D(tablefile)

    def calculate(
        self,
        atoms=None,
        properties=["energy", "forces", "stress"],
        system_changes=all_changes,
    ):
        Calculator.calculate(self, atoms, properties, system_changes)

        # Mask: apply wall only to selected atom type
        mask = np.asarray(
            [[0.0, 0.0, float(s == self.atom_type)]
             for s in atoms.get_chemical_symbols()]
        )

        # Wall reference planes
        wall1 = atoms.positions * 0.0
        wall2 = atoms.positions * 0.0
        wall1[:, 2] = self.z_low
        wall2[:, 2] = self.z_high

        # Bottom wall energy & forces
        E1, F1 = ConfiningPotentialTabulatedEnergetics(
            self.wall, mask, atoms.positions - wall1
        )

        # Top wall energy & forces
        E2, F2 = ConfiningPotentialTabulatedEnergetics(
            self.wall, mask, wall2 - atoms.positions
        )

        total_energy = E1 + E2
        self.results["energy"] = total_energy
        self.results["free_energy"] = total_energy

        # Forces from both walls
        self.results["forces"] = F1 - F2

        # Stress disabled (matches your request)
        stress = np.zeros((3, 3))
        self.results["stress"] = full_3x3_to_voigt_6_stress(stress * 0.0)


def bracket_points(wall: TabulatedWall1D, z0: float):
    """Return two table rows bracketing z0: (z_lo,E_lo,F_lo), (z_hi,E_hi,F_hi)."""
    wall._check_bounds(z0)
    i = int(np.searchsorted(wall.z, z0, side="left"))
    if i == 0 or i == len(wall.z):
        raise ValueError("z0 is at/over the boundary; no strict lower+upper bracket.")
    lo = (float(wall.z[i-1]), float(wall.E[i-1]), float(wall.F[i-1]))
    hi = (float(wall.z[i]),   float(wall.E[i]),   float(wall.F[i]))
    return lo, hi

if __name__ == "__main__":
    H_wall = TabulatedWall1D("H_graphene_EF.dat")
    O_wall = TabulatedWall1D("O_graphene_EF.dat")
    for z0 in [0.8, 1.0, 3.0, 7.5]:
        for name, wall in [("H", H_wall), ("O", O_wall)]:
            (z_lo, E_lo, F_lo), (z_hi, E_hi, F_hi) = bracket_points(wall, z0)
            E0, F0 = wall(z0)

            print(f"{name} bracket for z={z0:.3f} Å:")
            print(f"  lo: z={z_lo:.6f}  E={E_lo:.6f}  F={F_lo:.6f}")
            print(f"  hi: z={z_hi:.6f}  E={E_hi:.6f}  F={F_hi:.6f}")
            print(f"  interp:           E={E0:.6f}  F={F0:.6f}")

            assert min(E_lo, E_hi) <= E0 <= max(E_lo, E_hi), f"{name}: E not bracketed"
            assert min(F_lo, F_hi) <= F0 <= max(F_lo, F_hi), f"{name}: F not bracketed"
            print(f"Passed both O and H test for z0 = {z0}")
    
    delta_1 = 2.5 + 0.9
    delta_2 = 2.5 - 0.9
    var_out_of_plane = H_wall(delta_1)[0] + H_wall(delta_2)[0]
    var_in_plane = 2 * H_wall(2.5)[0]

    print("Var out of plane (meV): ", var_out_of_plane * 1000)
    print("Var in plane (meV): ", var_in_plane * 1000)
    print(f"Being in plane is decreasing the energy by {(var_out_of_plane - var_in_plane) * 1000} meV")
    try: 
    # Should throw an error
        print("Testing out-of-range (expect error):")
        E_H, F_H = H_wall(-1.0)
    except Exception as e:
        print("Error:", e)
