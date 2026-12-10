"""Compare candidate crystal structures of pure silver.

For each lattice (fcc, bcc, simple cubic) we let the lattice constant relax,
then report energy per atom relative to fcc. EMT (effective medium theory) is
a fast empirical potential that ASE ships with Ag parameters; it is crude but
good enough to show trends; CALC=mace swaps in MACE-MPA-0.
"""

from ase.build import bulk
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS

from silver.calculators import make_calc

# Starting guesses only; the relaxation finds the real minimum.
STRUCTURES = {"fcc": 4.09, "bcc": 3.25, "sc": 2.70}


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
