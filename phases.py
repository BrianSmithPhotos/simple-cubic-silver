"""Compare candidate crystal structures of pure silver.

For each lattice (fcc, bcc, simple cubic) we let the lattice constant relax,
then report energy per atom relative to fcc. EMT (effective medium theory) is
a fast empirical potential that ASE ships with Ag parameters; it is crude but
good enough to show trends. Swap `make_calc` for a better model later.
"""

import os

from ase.build import bulk
from ase.calculators.emt import EMT
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS

# Starting guesses only; the relaxation finds the real minimum.
STRUCTURES = {"fcc": 4.09, "bcc": 3.25, "sc": 2.70}


def make_calc():
    """CALC=emt (default) or CALC=mace. MACE-MPA-0 is a machine-learned
    potential fitted to ~12M DFT (PBE) calculations across the periodic table,
    so unlike EMT it knows about iodine. float64 keeps relaxations smooth."""
    if os.environ.get("CALC", "emt") == "mace":
        from mace.calculators import mace_mp  # slow import; only when needed

        return mace_mp(model="medium-mpa-0", device="cpu", default_dtype="float64")
    return EMT()


def relaxed(structure: str, a0: float):
    """Build one unit cell and relax its volume. Cubic symmetry is kept
    because the cell has only one atom basis per lattice point."""
    atoms = bulk("Ag", structure, a=a0, cubic=True)
    atoms.calc = make_calc()
    # FrechetCellFilter lets the optimiser change the cell as well as positions.
    BFGS(FrechetCellFilter(atoms), logfile=None).run(fmax=1e-4)
    return atoms


def main():
    results = {}
    for name, a0 in STRUCTURES.items():
        atoms = relaxed(name, a0)
        e = atoms.get_potential_energy() / len(atoms)
        a = atoms.cell.lengths()[0]
        nn = min(atoms.get_distance(0, j, mic=True) for j in range(1, len(atoms))) if len(atoms) > 1 else a
        results[name] = (e, a, nn)

    e_fcc = results["fcc"][0]
    print(f"{'phase':6} {'a (A)':>7} {'NN (A)':>7} {'dE vs fcc (eV/atom)':>21}")
    for name, (e, a, nn) in results.items():
        print(f"{name:6} {a:7.3f} {nn:7.3f} {e - e_fcc:21.3f}")


if __name__ == "__main__":
    main()
