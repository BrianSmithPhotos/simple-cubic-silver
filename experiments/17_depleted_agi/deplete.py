"""Does gamma-AgI that has lost iodine pass through an sc arrangement of silver?

Usage: CALC=mace uv run experiments/17_depleted_agi/deplete.py FRACTION [STEPS]

Video S2 shows sc-Ag appearing as the beam strips iodine from gamma-AgI. Here a
3 x 3 x 3 block of gamma-AgI (108 Ag, 108 I, a = 6.499 A) loses FRACTION of its
iodine at random. Removing it all at once releases enough energy to heat the block
to ~1600 K, unlike the seconds-long stripping in the video, so the block is first
relaxed at 0 K (cell free), then run at 300 K with a free cell (as in experiment 11).
The leftover iodine framework might hold the silver in an sc-like order.
Ag-Ag-Ag bond angles tell the order apart: sc has only 90 and 180 deg, close
packing also 60 and 120 deg (a third of its angles are 60). MACE only.
"""

import sys

import numpy as np
from ase import Atoms
from ase.md.nose_hoover_chain import MTKNPT
from ase.md.velocitydistribution import Stationary, thermalize_momenta
from ase.neighborlist import neighbor_list
from ase.filters import FrechetCellFilter
from ase.optimize import FIRE
from ase.spacegroup import crystal
from ase.units import fs

from silver.calculators import make_calc
from silver.paths import results_dir

A_AGI = 6.499  # A, gamma-AgI (zincblende), experiment
REPEAT = 3
CUTOFF = 3.3  # A, Ag-Ag first-neighbour shell (as in 03, 08, 16)
REPORT = 100  # steps


def build(fraction: float, seed: int = 1) -> Atoms:
    """gamma-AgI block with a random fraction of the iodine removed."""
    agi = crystal(["I", "Ag"], basis=[(0, 0, 0), (0.25, 0.25, 0.25)], spacegroup=216,
                  cellpar=[A_AGI] * 3 + [90] * 3) * ((REPEAT,) * 3)
    iodine = np.flatnonzero(agi.numbers == 53)
    drop = np.random.default_rng(seed).choice(iodine, round(fraction * len(iodine)), replace=False)
    del agi[drop]
    return agi


def ag_order(atoms: Atoms) -> tuple[float, float, float, float]:
    """Ag-Ag coordination, mean Ag-Ag distance, and the fractions of Ag-Ag-Ag
    angles within 10 deg of 60 and of 90."""
    is_ag = atoms.numbers == 47
    i, j, d, vec = neighbor_list("ijdD", atoms, CUTOFF)
    keep = is_ag[i] & is_ag[j]
    i, d, vec = i[keep], d[keep], vec[keep]
    cn = np.bincount(i, minlength=len(atoms))[is_ag].mean()
    angles = []
    for atom in np.unique(i):
        u = vec[i == atom] / d[i == atom, None]
        cos = (u @ u.T)[np.triu_indices(len(u), 1)]
        angles.append(np.degrees(np.arccos(cos.clip(-1, 1))))
    angles = np.concatenate(angles) if angles else np.zeros(0)
    near = lambda x: np.mean(np.abs(angles - x) < 10) if len(angles) else 0.0  # noqa: E731
    return cn, (d.mean() if len(d) else 0.0), near(60), near(90)


def main():
    fraction = float(sys.argv[1])
    steps = int(sys.argv[2]) if len(sys.argv) > 2 else 2500  # 2 fs each: 5 ps
    atoms = build(fraction)
    print(f"iodine removed {fraction}: {atoms.get_chemical_formula()}")
    atoms.calc = make_calc()
    FIRE(FrechetCellFilter(atoms), logfile=None).run(fmax=0.05, steps=1000)
    cn, dist, a60, a90 = ag_order(atoms)
    print(f"relaxed at 0 K: Ag CN {cn:.2f}, d {dist:.3f} A, f60 {a60:.2f}, f90 {a90:.2f}, "
          f"a {atoms.cell.cellpar()[:3].mean() / REPEAT:.3f} A")
    thermalize_momenta(atoms, temperature_K=300, rng=np.random.default_rng(1))
    Stationary(atoms)
    dyn = MTKNPT(atoms, timestep=2 * fs, temperature_K=300, pressure_au=0.0,
                 tdamp=100 * fs, pdamp=1000 * fs, loginterval=10,
                 trajectory=str(results_dir(__file__) / f"deplete_{fraction:.2f}.traj"))

    def report():
        cn, dist, a60, a90 = ag_order(atoms)
        print(f"{dyn.get_time() / (1000 * fs):5.2f}  {cn:5.2f}  {dist:5.3f}  {a60:5.2f}  {a90:5.2f}"
              f"  {atoms.cell.cellpar()[:3].mean() / REPEAT:5.3f}  {atoms.get_temperature():4.0f}", flush=True)

    print("t(ps)  Ag CN  d(A)   f60   f90    a(A)   T(K)")
    dyn.attach(report, interval=REPORT)
    dyn.run(steps)


if __name__ == "__main__":
    main()
