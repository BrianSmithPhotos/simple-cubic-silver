"""Can leftover gamma-AgI underneath hold a thin sc-Ag film at room temperature?

Usage: CALC=mace uv run experiments/18_film_on_agi/film.py FRACTION|free [LAYERS] [STEPS]

Free sc films collapse in under a picosecond (08, 16), and so does bulk sc. But the
video S2 sc domain also shows a weak 0.330 nm spot, near gamma-AgI (200) 0.325 nm,
so some AgI may lie under the sc. Here an sc film, LAYERS thick (default 3), sits
cube-on-cube on an iodine-terminated gamma-AgI(100) slab. 3 AgI cells (19.50 A)
match 7 sc cells (19.36 A) to 0.7%, so the film is barely strained. FRACTION of
the slab's free iodine is removed at random, as the beam would. The bottom two
atomic layers of the slab are fixed to stand in for the bulk crystal below.
The cell is fixed, which favours sc. Relaxed at 0 K first, then 300 K.
Control, FRACTION free: the same film in vacuum, nudged by 0.02 A so that, like
the substrate, something breaks its symmetry (a perfect film feels no force).
Prints the film's own Ag-Ag order: coordination and the fractions of Ag-Ag-Ag
angles near 60 and 90 deg (sc: 0 and 0.8; close packing: ~0.36 and ~0.18).
MACE only: EMT knows no iodine.
"""

import sys

import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms
from ase.md.nose_hoover_chain import NoseHooverChainNVT
from ase.md.velocitydistribution import Stationary, thermalize_momenta
from ase.neighborlist import neighbor_list
from ase.optimize import FIRE
from ase.spacegroup import crystal
from ase.units import fs

from silver.calculators import make_calc
from silver.paths import results_dir

A_AGI = 6.499  # A, gamma-AgI (zincblende), experiment
A_SC = 3 * A_AGI / 7  # A, 2.785: sc Ag strained 0.7% to fit 3 AgI cells
AGI_CELLS = (3, 3, 2)  # slab: 8 atomic layers, the top Ag layer is removed
GAP = 2.6  # A, first film layer above the top iodine layer
VACUUM = 12.0  # A, on each side
CUTOFF = 3.3  # A, Ag-Ag first-neighbour shell (as in 03, 08, 16, 17)
FMAX = 0.01  # eV/A: looser stops before a shallow instability has grown
REPORT = 100  # steps


def slab(fraction: float, seed: int = 1) -> Atoms:
    """Iodine-terminated gamma-AgI(100) slab, bottom two layers fixed, with a random
    fraction of the other iodine removed."""
    agi = crystal(["I", "Ag"], basis=[(0, 0, 0), (0.25, 0.25, 0.25)], spacegroup=216,
                  cellpar=[A_AGI] * 3 + [90] * 3) * AGI_CELLS
    z = agi.positions[:, 2]
    del agi[z > z.max() - 0.1]  # top Ag layer: leaves iodine on top
    z = agi.positions[:, 2]
    free_iodine = np.flatnonzero((agi.numbers == 53) & (z > A_AGI / 4 + 0.1))
    drop = np.random.default_rng(seed).choice(free_iodine, round(fraction * len(free_iodine)),
                                              replace=False)
    del agi[drop]
    return agi


def build(fraction: float | None, layers: int) -> tuple[Atoms, np.ndarray]:
    """AgI slab with the sc film on top (no slab if fraction is None, film nudged);
    also the mask of film atoms."""
    base = slab(fraction) if fraction is not None else Atoms(cell=[3 * A_AGI, 3 * A_AGI, 1])
    top = base.positions[:, 2].max() if len(base) else -GAP
    side = 7
    film = [(i * A_SC, j * A_SC, top + GAP + k * A_SC)
            for i in range(side) for j in range(side) for k in range(layers)]
    atoms = base + Atoms(f"Ag{len(film)}", positions=film)
    atoms.cell[2, 2] = 1
    atoms.pbc = [True, True, False]
    atoms.center(vacuum=VACUUM, axis=2)
    is_film = np.arange(len(atoms)) >= len(base)
    bottom = atoms.positions[:, 2] < atoms.positions[:, 2].min() + A_AGI / 4 + 0.1
    if fraction is None:
        atoms.rattle(0.02, seed=1)
    else:
        atoms.set_constraint(FixAtoms(mask=bottom))
    return atoms, is_film


def film_order(atoms: Atoms, is_film: np.ndarray) -> tuple[float, float, float]:
    """Ag-Ag coordination among film atoms, and fractions of their angles near 60 and 90."""
    i, j, d, vec = neighbor_list("ijdD", atoms, CUTOFF)
    keep = is_film[i] & is_film[j]
    i, d, vec = i[keep], d[keep], vec[keep]
    cn = np.bincount(i, minlength=len(atoms))[is_film].mean()
    angles = []
    for atom in np.unique(i):
        u = vec[i == atom] / d[i == atom, None]
        cos = (u @ u.T)[np.triu_indices(len(u), 1)]
        angles.append(np.degrees(np.arccos(cos.clip(-1, 1))))
    angles = np.concatenate(angles)
    return cn, np.mean(np.abs(angles - 60) < 10), np.mean(np.abs(angles - 90) < 10)


def main():
    fraction = None if sys.argv[1] == "free" else float(sys.argv[1])
    layers = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    steps = int(sys.argv[3]) if len(sys.argv) > 3 else 2500  # 2 fs each: 5 ps
    atoms, is_film = build(fraction, layers)
    print(f"iodine removed {sys.argv[1]}, {layers}-layer film: {atoms.get_chemical_formula()}")
    print("start:          CN %.2f  f60 %.2f  f90 %.2f" % film_order(atoms, is_film))
    atoms.calc = make_calc()
    FIRE(atoms, logfile=None).run(fmax=FMAX, steps=3000)
    print("relaxed at 0 K: CN %.2f  f60 %.2f  f90 %.2f" % film_order(atoms, is_film))
    thermalize_momenta(atoms, temperature_K=300, rng=np.random.default_rng(1))
    Stationary(atoms)
    traj = results_dir(__file__) / f"film_{sys.argv[1]}_{layers}L.traj"
    dyn = NoseHooverChainNVT(atoms, timestep=2 * fs, temperature_K=300,
                             tdamp=100 * fs, trajectory=str(traj), loginterval=10)

    def report():
        cn, a60, a90 = film_order(atoms, is_film)
        print(f"{dyn.get_time() / (1000 * fs):5.2f}  {cn:5.2f}  {a60:5.2f}  {a90:5.2f}"
              f"  {atoms.get_temperature():4.0f}", flush=True)

    print("t(ps)  Ag CN   f60   f90  T(K)")
    dyn.attach(report, interval=REPORT)
    dyn.run(steps)


if __name__ == "__main__":
    main()
