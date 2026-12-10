"""gamma-AgI: zincblende structure (like diamond, but Ag and I alternate).

Relax its lattice constant with the chosen calculator and compare to the
experimental 6.4995 A, so we know how much to trust MACE for this material.
"""

from ase.build import bulk
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS

from silver.calculators import make_calc

A_EXPT = 6.4995  # A, room temperature


def relaxed_agi():
    atoms = bulk("AgI", "zincblende", a=A_EXPT, cubic=True)  # 4 Ag + 4 I
    atoms.calc = make_calc()
    BFGS(FrechetCellFilter(atoms), logfile=None).run(fmax=1e-3)
    return atoms


def main():
    atoms = relaxed_agi()
    a = atoms.cell.lengths()[0]
    ag_ag = a / 2**0.5  # Ag sublattice is fcc, so nearest Ag-Ag is a/sqrt(2)
    ag_i = a * 3**0.5 / 4
    print(f"a = {a:.3f} A (expt {A_EXPT}, {100 * (a / A_EXPT - 1):+.1f}%)")
    print(f"Ag-I bond = {ag_i:.3f} A, Ag-Ag in AgI = {ag_ag:.3f} A")


if __name__ == "__main__":
    main()
