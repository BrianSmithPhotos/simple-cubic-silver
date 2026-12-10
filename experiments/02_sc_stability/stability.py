"""Is simple-cubic silver a local energy minimum, or does it collapse?

Take a 4x4x4 sc supercell (64 atoms), nudge every atom a tiny random amount,
then relax atoms and cell. A stable structure springs back to 6 neighbours;
an unstable one slides downhill toward close packing (12 neighbours).
The result is written to results/02_sc_stability/sc_relaxed.traj for viewing with visualize.py.
"""

import warnings

import numpy as np
from ase.build import bulk
from ase.filters import FrechetCellFilter
from ase.io import write
from ase.neighborlist import neighbor_list
from ase.optimize import FIRE

from silver.calculators import make_calc
from silver.paths import results_dir

# The cell filter takes a matrix log each step; scipy flags ~1e-12 errors. Harmless.
warnings.filterwarnings("ignore", message="logm result may be inaccurate")

CUTOFF = 3.3  # A; between first (~2.8) and second (~3.9) neighbour shells


def mean_coordination(atoms) -> float:
    i, _ = neighbor_list("ij", atoms, CUTOFF)
    return np.bincount(i, minlength=len(atoms)).mean()


def main():
    atoms = bulk("Ag", "sc", a=2.751) * (4, 4, 4)
    atoms.rattle(stdev=0.05, seed=1)  # breaks symmetry so instabilities can grow
    atoms.calc = make_calc()
    e0 = atoms.get_potential_energy() / len(atoms)
    print(f"start: CN = {mean_coordination(atoms):.2f}, E = {e0:.3f} eV/atom")

    # FIRE copes better than BFGS with large rearrangements.
    out = results_dir(__file__)
    traj = out / "sc_relaxed.traj"
    FIRE(FrechetCellFilter(atoms), logfile=None, trajectory=traj).run(fmax=0.01, steps=3000)

    e1 = atoms.get_potential_energy() / len(atoms)
    print(f"end:   CN = {mean_coordination(atoms):.2f}, E = {e1:.3f} eV/atom")
    print(f"energy released: {e0 - e1:.3f} eV/atom")
    write(out / "sc_final.xyz", atoms)


if __name__ == "__main__":
    main()
