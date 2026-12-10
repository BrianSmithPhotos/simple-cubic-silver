"""Can strain stabilise sc-Ag? Softest phonon vs lattice constant.

Usage: CALC=mace uv run experiments/10_strain/strain.py

hydrostatic: all three edges scaled together (pressure, + = compressive)
biaxial:     two edges held (as by a substrate), the third relaxed to zero stress
For each strain, the softest phonon anywhere in the zone (experiment 09 found
-8.1 meV at M unstrained). Stable needs it >= 0.
"""

import numpy as np
from ase.build import bulk
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS
from ase.units import GPa

from silver.calculators import make_calc
from silver.paths import results_dir
from silver.phonons import phonons, softest_mode

A_SC = 2.766  # A, MACE-relaxed sc Ag (experiment 01)
STRAINS = (-0.08, -0.05, -0.03, -0.01, 0.0, 0.01, 0.03, 0.05)


def strained(eps: float, biaxial: bool):
    atoms = bulk("Ag", "sc", a=A_SC)
    atoms.set_cell(atoms.cell * (1 + eps), scale_atoms=True)
    atoms.calc = make_calc()
    if biaxial:  # let only c relax
        BFGS(FrechetCellFilter(atoms, mask=[0, 0, 1, 0, 0, 0]), logfile=None).run(fmax=1e-4)
    return atoms


def main():
    out = results_dir(__file__)
    print("mode         strain   c/a     P (GPa)  softest (meV)  at q")
    for biaxial in (False, True):
        mode = "biaxial" if biaxial else "hydrostatic"
        for eps in STRAINS:
            atoms = strained(eps, biaxial)
            p = -atoms.get_stress()[:3].mean() / GPa
            ca = atoms.cell[2, 2] / atoms.cell[0, 0]
            e, q = softest_mode(phonons(atoms, out / f"cache_{mode}_{eps:+.2f}"))
            print(f"{mode:11}  {eps:+5.0%}   {ca:5.3f}  {p:7.2f}   {e * 1000:7.2f}     "
                  f"({q[0]:.2f}, {q[1]:.2f}, {q[2]:.2f})", flush=True)


if __name__ == "__main__":
    main()
