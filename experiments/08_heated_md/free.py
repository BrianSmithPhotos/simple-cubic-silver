"""How does free sc-Ag collapse when heated? Shear (trigonal path) or local shuffle?

Usage: [CALC=mace] uv run experiments/08_heated_md/free.py [temperature_K]

64-atom sc block, room temperature, zero pressure. MTKNPT lets every cell edge
and angle fluctuate, so a uniform shear is free to happen. Prints cell angles
(a trigonal shear moves all three off 90 together) and coordination
(6 for sc, 12 for close packing) as the run goes.
"""

import sys

import numpy as np
from ase.build import bulk
from ase.md.nose_hoover_chain import MTKNPT
from ase.md.velocitydistribution import Stationary, thermalize_momenta
from ase.neighborlist import neighbor_list
from ase.units import fs

from silver.calculators import make_calc
from silver.paths import results_dir

CUTOFF = 3.3  # A; between first (~2.8) and second (~3.9) neighbour shells
REPEAT = 4
STEPS = 2500  # 2 fs each: 5 ps
REPORT = 100


def mean_coordination(atoms) -> float:
    i, _ = neighbor_list("ij", atoms, CUTOFF)
    return np.bincount(i, minlength=len(atoms)).mean()


def report(dyn, atoms):
    par = atoms.cell.cellpar()
    edges = " ".join(f"{v:5.2f}" for v in par[:3] / REPEAT)
    angles = " ".join(f"{v:6.2f}" for v in par[3:])
    e = atoms.get_potential_energy() / len(atoms)
    t = dyn.get_time() / (1000 * fs)
    print(f"{t:5.2f}  {edges}   {angles}   {mean_coordination(atoms):5.2f}  "
          f"{e:8.4f}  {atoms.get_temperature():5.0f}", flush=True)


def main():
    temperature = float(sys.argv[1]) if len(sys.argv) > 1 else 300.0
    atoms = bulk("Ag", "sc", a=2.751) * ((REPEAT,) * 3)
    atoms.calc = make_calc()
    thermalize_momenta(atoms, temperature_K=temperature, rng=np.random.default_rng(1))
    Stationary(atoms)  # no drift of the whole block

    out = results_dir(__file__)
    dyn = MTKNPT(atoms, timestep=2 * fs, temperature_K=temperature, pressure_au=0.0,
                 tdamp=100 * fs, pdamp=1000 * fs,
                 trajectory=str(out / f"free_{temperature:.0f}K.traj"), loginterval=10)
    print("t(ps)  a     b     c (A/sc cell)  alpha  beta   gamma     CN   E(eV/at)  T(K)")
    dyn.attach(report, interval=REPORT, dyn=dyn, atoms=atoms)
    dyn.run(STEPS)


if __name__ == "__main__":
    main()
