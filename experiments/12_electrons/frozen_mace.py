"""Frozen M-point shuffle in a 2-atom cell, with MACE: the reference for the DFT runs.

Usage: CALC=mace uv run experiments/12_electrons/frozen_mace.py

The softest sc-Ag phonon (experiment 09, -8.07 meV at M) moves columns of
atoms along z, neighbouring columns in opposite directions (a checkerboard).
Two atoms, one per column, capture it exactly. Moving them +u and -u gives
E(u) = E0 + m w^2 u^2 for the two atoms, so the curvature gives the phonon
energy hbar*w (negative when the curvature is: an instability).
"""

import numpy as np
from ase import Atoms, units

from silver.calculators import make_calc

A_SC = 2.766  # A, MACE-relaxed sc Ag
U = (0.0, 0.02, 0.04, 0.06)  # A, displacement of each column
MASS = 107.8682  # amu, Ag
HBAR = units._hbar / units._e * units.second  # eV x ASE time units


def m_cell(a: float = A_SC) -> Atoms:
    """sc cell rotated 45 deg in xy: two columns, at (0,0) and (a,0)."""
    cell = [[a, a, 0], [a, -a, 0], [0, 0, a]]
    return Atoms("Ag2", positions=[(0, 0, 0), (a, 0, 0)], cell=cell, pbc=True)


def phonon_energy(us, energies) -> float:
    """Fit E = E0 + c2 u^2 + c4 u^4; hbar*w in meV, signed like the curvature."""
    c4, c2, e0 = np.polyfit(np.square(us), energies, 2)
    w2 = c2 / MASS  # E - E0 = m w^2 u^2 at small u
    return np.sign(w2) * HBAR * np.sqrt(abs(w2)) * 1000


def main():
    atoms = m_cell()
    atoms.calc = make_calc()
    energies = []
    for u in U:
        atoms.positions[:, 2] = [u, -u]
        energies.append(atoms.get_potential_energy())
        print(f"u = {u:.2f} A  E - E0 = {1000 * (energies[-1] - energies[0]):7.3f} meV")
    print(f"M-point phonon: {phonon_energy(U, energies):.2f} meV (experiment 09: -8.07)")


if __name__ == "__main__":
    main()
