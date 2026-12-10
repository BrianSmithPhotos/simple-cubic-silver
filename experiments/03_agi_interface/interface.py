"""Does contact with gamma-AgI keep simple-cubic (sc) silver alive?

Two otherwise identical systems, same shake, same relaxation:
  sandwich: 4 sc Ag layers between I-terminated gamma-AgI (001) faces
  control : the same Ag film with the AgI replaced by vacuum
If AgI stabilises sc, the sandwich keeps ~5.5 Ag-Ag neighbours per atom
(6 inside, 5 at the faces) while the control collapses toward close packing.

Lattice match: 3 x AgI surface cells (3 * a/sqrt2) ~ 5 x sc Ag spacings.
Toy-model caveats: rigid in-plane cell fixed to AgI, excess iodine (both
faces I-terminated), no electron beam, 0 K.
"""

import warnings

import numpy as np
from ase import Atoms
from ase.filters import FrechetCellFilter
from ase.io import write
from ase.neighborlist import neighbor_list
from ase.optimize import FIRE

from silver.calculators import make_calc
from silver.paths import results_dir

MAX_STEPS = 3000

warnings.filterwarnings("ignore", message="logm result may be inaccurate")

A_AGI = 6.637  # MACE-relaxed gamma-AgI (agi.py); expt 6.4995
A_SC = 2.766  # MACE-relaxed sc Ag (phases.py)
N_AGI = 3  # AgI surface cells per side
N_SC = 5  # sc Ag atoms per side
AG_LAYERS = 4
AGI_PLANES = 9  # I,Ag,I,...,I: odd so both faces are iodine
GAP = 2.6  # A, first guess at I-plane to Ag-layer spacing; relaxation fixes it
CUTOFF = 3.3  # A, Ag-Ag first-neighbour shell


def agi_slab(a: float = A_AGI, n_planes: int = AGI_PLANES) -> Atoms:
    """gamma-AgI (001) slab in the 45-degree-rotated surface cell (a/sqrt2).
    Zincblende (001) planes alternate pure I / pure Ag every a/4, each plane
    shifted in-plane; there is one atom per plane in this small cell."""
    b1 = np.array([a / 2, a / 2, 0])
    b2 = np.array([-a / 2, a / 2, 0])
    # (element, in-plane cubic offset) for planes at z = 0, a/4, a/2, 3a/4,
    # starting from an iodine plane.
    pattern = [("I", (a / 4, a / 4)), ("Ag", (a / 2, 0)), ("I", (3 * a / 4, a / 4)), ("Ag", (0, 0))]
    symbols, positions = [], []
    for k in range(n_planes):
        el, (x, y) = pattern[k % 4]
        symbols.append(el)
        positions.append((x, y, k * a / 4))
    slab = Atoms(symbols, positions=positions, cell=[b1, b2, [0, 0, 1]], pbc=[True, True, False])
    slab.wrap()
    return slab * (N_AGI, N_AGI, 1)


def sc_film(cell_xy: np.ndarray, layers: int = AG_LAYERS, dz: float = A_SC) -> Atoms:
    """N_SC x N_SC sc Ag layers on the AgI in-plane cell (slightly stretched)."""
    frac = [(i / N_SC, j / N_SC) for i in range(N_SC) for j in range(N_SC)]
    pos = [f0 * cell_xy[0] + f1 * cell_xy[1] + [0, 0, k * dz] for k in range(layers) for f0, f1 in frac]
    return Atoms(f"Ag{len(pos)}", positions=pos)


def build_sandwich() -> tuple[Atoms, np.ndarray]:
    """Periodic in z: ...AgI | Ag film | AgI... Returns atoms and a mask of film atoms."""
    agi = agi_slab()
    film = sc_film(agi.cell[:2])
    agi_top = agi.positions[:, 2].max()
    film.positions[:, 2] += agi_top + GAP
    height = film.positions[:, 2].max() + GAP  # next AgI image starts here at z=0+height
    atoms = agi + film
    atoms.set_cell([agi.cell[0], agi.cell[1], [0, 0, height]])
    atoms.pbc = True
    is_film = np.r_[np.zeros(len(agi), bool), np.ones(len(film), bool)]
    return atoms, is_film


def build_control() -> Atoms:
    """Same film, same in-plane cell, AgI replaced by vacuum."""
    atoms, is_film = build_sandwich()
    film = atoms[is_film]
    film.cell[2] = [0, 0, 30]
    film.center(axis=2)
    film.pbc = [True, True, False]
    return film


def film_cn(atoms: Atoms, is_film: np.ndarray) -> float:
    """Mean number of film-Ag neighbours per film atom (ignores AgI atoms)."""
    i, j = neighbor_list("ij", atoms, CUTOFF)
    keep = is_film[i] & is_film[j]
    return np.bincount(i[keep], minlength=len(atoms))[is_film].mean()


def relax(atoms: Atoms, is_film: np.ndarray, name: str, relax_height: bool):
    """Shake the film, then relax. Only the cell height may change (in-plane
    is pinned to AgI), and only for the periodic sandwich."""
    shake = atoms.copy()
    shake.rattle(stdev=0.05, seed=1)
    atoms.positions[is_film] = shake.positions[is_film]  # AgI starts unshaken
    atoms.calc = make_calc()
    cn0 = film_cn(atoms, is_film)
    target = FrechetCellFilter(atoms, mask=[0, 0, 1, 0, 0, 0]) if relax_height else atoms
    opt = FIRE(target, logfile=None, trajectory=results_dir(__file__) / f"{name}.traj")
    opt.run(fmax=0.02, steps=MAX_STEPS)
    print(f"{name:9} CN {cn0:.2f} -> {film_cn(atoms, is_film):.2f}  ({opt.nsteps} steps)", flush=True)
    write(results_dir(__file__) / f"{name}_final.xyz", atoms)


def main():
    atoms, is_film = build_sandwich()
    control = build_control()
    relax(control, np.ones(len(control), bool), "control", relax_height=False)
    relax(atoms, is_film, "sandwich", relax_height=True)


if __name__ == "__main__":
    main()
