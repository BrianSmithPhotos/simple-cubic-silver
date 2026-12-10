"""Can atoms left in sc-Ag hold it together at room temperature?

Usage: CALC=mace uv run experiments/11_iodine/interstitial.py FRACTION [ELEMENT] [SITE]

4 x 4 x 4 sc Ag (64 atoms) with ELEMENT (default I) on FRACTION of the SITEs, at
random. SITE centre (default): the 64 cube centres, 2.40 A from 8 Ag; iodine at
FRACTION 1 is CsCl-type AgI. SITE face: the 192 face centres, 1.96 A from 4 Ag,
about an Ag-O bond length. First the best uniform
lattice constant with atoms on ideal sites (compare with the video's 0.276-0.279 nm),
then 5 ps of 300 K MD with a free cell, as in experiment 08. Ag-Ag coordination
stays 6 if sc survives.
MACE only: EMT knows no iodine, oxygen or carbon.
"""

import sys

import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.md.nose_hoover_chain import MTKNPT
from ase.md.velocitydistribution import Stationary, thermalize_momenta
from ase.neighborlist import neighbor_list
from ase.units import fs
from scipy.optimize import minimize_scalar

from silver.calculators import make_calc
from silver.paths import results_dir

A_SC = 2.766  # A, MACE-relaxed sc Ag (experiment 01)
REPEAT = 4
TEMPERATURE = 300.0
STEPS = 2500  # 2 fs each: 5 ps
REPORT = 250
# Ag-Ag neighbour cutoff, in units of the starting lattice constant: midway
# between the first (1) and second (sqrt 2) sc shells, so it scales with any expansion.
CUTOFF = (1 + 2**0.5) / 2


SITE_OFFSETS = {  # per Ag corner, in units of the lattice constant
    "centre": [(0.5, 0.5, 0.5)],
    "face": [(0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)],
}


def build(fraction: float, element: str = "I", site: str = "centre", seed: int = 1) -> Atoms:
    """sc Ag block with element on a random fraction of the given sites."""
    ag = bulk("Ag", "sc", a=A_SC) * ((REPEAT,) * 3)
    sites = np.concatenate([ag.positions + np.array(o) * A_SC for o in SITE_OFFSETS[site]])
    n = round(fraction * len(sites))
    pick = np.random.default_rng(seed).choice(len(sites), n, replace=False)
    return ag + Atoms(f"{element}{n}", positions=sites[pick])


def best_scale(atoms: Atoms) -> float:
    """Uniform scale that minimises the energy with atoms on ideal sites."""
    ref = atoms.cell.copy()

    def energy(s):
        atoms.set_cell(ref * s, scale_atoms=True)
        return atoms.get_potential_energy()

    s = minimize_scalar(energy, bounds=(0.9, 1.3), method="bounded").x
    atoms.set_cell(ref * s, scale_atoms=True)
    return s


def ag_coordination(atoms: Atoms, cutoff: float) -> float:
    is_ag = atoms.numbers == 47
    i, j = neighbor_list("ij", atoms, cutoff)
    keep = is_ag[i] & is_ag[j]
    return np.bincount(i[keep], minlength=len(atoms))[is_ag].mean()


def main():
    fraction = float(sys.argv[1])
    element = sys.argv[2] if len(sys.argv) > 2 else "I"
    site = sys.argv[3] if len(sys.argv) > 3 else "centre"
    atoms = build(fraction, element, site)
    atoms.calc = make_calc()
    a0 = A_SC * best_scale(atoms)
    cutoff = CUTOFF * a0
    print(f"{element} {site} fraction {fraction}: {atoms.get_chemical_formula()}, "
          f"best a = {a0:.3f} A (video 2.76-2.79), Ag CN {ag_coordination(atoms, cutoff):.2f}")

    thermalize_momenta(atoms, temperature_K=TEMPERATURE, rng=np.random.default_rng(1))
    Stationary(atoms)
    dyn = MTKNPT(atoms, timestep=2 * fs, temperature_K=TEMPERATURE, pressure_au=0.0,
                 tdamp=100 * fs, pdamp=1000 * fs, loginterval=10,
                 trajectory=str(results_dir(__file__) / f"{element}_{site}_{fraction:.3f}.traj"))

    def report():
        par = atoms.cell.cellpar()
        angles = " ".join(f"{v:6.2f}" for v in par[3:])
        print(f"{dyn.get_time() / (1000 * fs):5.2f}  {par[:3].mean() / REPEAT:5.3f}  {angles}  "
              f"{ag_coordination(atoms, cutoff):5.2f}  {atoms.get_temperature():4.0f}", flush=True)

    print("t(ps)  a(A)   alpha  beta   gamma    Ag CN  T(K)")
    dyn.attach(report, interval=REPORT)
    dyn.run(STEPS)


if __name__ == "__main__":
    main()
