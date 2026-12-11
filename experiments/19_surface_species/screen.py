"""Does water, hydroxide or the carbon support film make sc-Ag a local minimum?

Usage: CALC=mace uv run experiments/19_surface_species/screen.py none|oh|h2o|graphene [LAYERS]

The SI blames the oxygen it sees on H2O/O2 adsorbed on the carbon support film, so
the sc regions may carry OH or water and may rest on carbon. An 8 x 8 sc film,
LAYERS thick (default 3), in vacuum with:
  none      bare film, the control
  oh        OH in half the four-fold hollows (c2x2) of both faces, O 0.9 A above
            the surface (Ag-O 2.15 A), H straight up
  h2o       H2O on top of half the surface Ag (c2x2) of both faces, O 2.4 A up
  graphene  a graphene sheet 3.2 A below the film; 9 graphene cells match 8 sc
            cells along x (0.05%), along y the sheet is stretched 3.9% to fit
Every case is nudged by 0.02 A (a perfect film feels no force) and relaxed at 0 K
(FIRE, 0.01 eV/A, as in 18). If sc is not even a local minimum, MD would only show
it falling apart faster. Prints the film's Ag-Ag order (sc: f60 0, f90 0.80).
"""

import sys

import numpy as np
from ase import Atoms
from ase.neighborlist import neighbor_list
from ase.optimize import FIRE

from silver.calculators import make_calc

A_SC = 2.766  # A, MACE-relaxed sc Ag (experiment 01)
SIDE = 8
A_GRAPHENE = 2.46  # A
VACUUM = 12.0  # A
CUTOFF = 3.3  # A, Ag-Ag first-neighbour shell
FMAX = 0.01  # eV/A


def film(layers: int) -> Atoms:
    """sc film, SIDE x SIDE in-plane, bottom layer at z = 0, square cell."""
    pos = [(i * A_SC, j * A_SC, k * A_SC) for i in range(SIDE) for j in range(SIDE) for k in range(layers)]
    return Atoms(f"Ag{len(pos)}", positions=pos, cell=[SIDE * A_SC, SIDE * A_SC, 1], pbc=[True, True, False])


def c2x2(hollow: bool) -> list[tuple[float, float]]:
    """In-plane sites on half the lattice, checkerboard: hollows or atop Ag."""
    shift = 0.5 if hollow else 0.0
    return [((i + shift) * A_SC, (j + shift) * A_SC) for i in range(SIDE) for j in range(SIDE) if (i + j) % 2 == 0]


def faces(top: float, height: float) -> list[tuple[float, float]]:
    """(z, sign) for the bottom and top faces: sign points away from the film."""
    return [(-height, -1.0), (top + height, 1.0)]


def species(name: str, top: float) -> Atoms:
    """Adsorbates for both faces, or the graphene sheet below."""
    if name == "none":
        return Atoms()
    if name == "oh":
        out = [("O", (x, y, z)) for x, y in c2x2(True) for z, s in faces(top, 0.9)]
        out += [("H", (x, y, z + s * 0.97)) for x, y in c2x2(True) for z, s in faces(top, 0.9)]
    elif name == "h2o":
        out = []
        for x, y in c2x2(False):
            for z, s in faces(top, 2.4):
                out += [("O", (x, y, z)), ("H", (x + 0.76, y, z + s * 0.59)), ("H", (x - 0.76, y, z + s * 0.59))]
    elif name == "graphene":
        px, py = SIDE * A_SC / 9, SIDE * A_SC / 5  # rectangular cell, a x sqrt(3) a, fitted
        basis = [(0, 0), (px / 2, py / 6), (px / 2, py / 2), (0, 2 * py / 3)]
        out = [("C", (i * px + bx, j * py + by, -3.2)) for i in range(9) for j in range(5) for bx, by in basis]
    else:
        raise SystemExit(f"unknown species {name}")
    return Atoms([s for s, _ in out], positions=[p for _, p in out])


def film_order(atoms: Atoms) -> tuple[float, float, float]:
    """Ag-Ag coordination, and fractions of Ag-Ag-Ag angles near 60 and 90 deg."""
    is_ag = atoms.numbers == 47
    i, j, d, vec = neighbor_list("ijdD", atoms, CUTOFF)
    keep = is_ag[i] & is_ag[j]
    i, d, vec = i[keep], d[keep], vec[keep]
    cn = np.bincount(i, minlength=len(atoms))[is_ag].mean()
    angles = []
    for atom in np.unique(i):
        u = vec[i == atom] / d[i == atom, None]
        angles.append(np.degrees(np.arccos((u @ u.T)[np.triu_indices(len(u), 1)].clip(-1, 1))))
    angles = np.concatenate(angles)
    return cn, np.mean(np.abs(angles - 60) < 10), np.mean(np.abs(angles - 90) < 10)


def main():
    name = sys.argv[1]
    layers = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    atoms = film(layers)
    atoms += species(name, (layers - 1) * A_SC)
    atoms.center(vacuum=VACUUM, axis=2)
    atoms.rattle(0.02, seed=1)
    print(f"{name}, {layers} layers: {atoms.get_chemical_formula()}")
    print("start:          CN %.2f  f60 %.2f  f90 %.2f" % film_order(atoms))
    atoms.calc = make_calc()
    opt = FIRE(atoms, logfile=None)
    opt.run(fmax=FMAX, steps=3000)
    print(f"relaxed at 0 K ({opt.nsteps} steps): CN %.2f  f60 %.2f  f90 %.2f" % film_order(atoms))


if __name__ == "__main__":
    main()
