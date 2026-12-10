"""Does contact with gamma-AgI slow the collapse of sc-Ag at room temperature?

Usage: CALC=mace uv run experiments/08_heated_md/on_agi.py sandwich|control [temperature_K]

Reuses experiment 03's systems: a 4-layer sc Ag film between I-terminated
gamma-AgI (001) faces (sandwich), and the same film in vacuum (control).
Fixed cell (NVT), as in 03: the in-plane size is pinned to AgI.
Prints film Ag-Ag coordination over time (6 inside an sc film, ~5.5 mean
with its two faces; close packing pushes it toward 12, ~10 for a thin film).
MACE only: EMT knows no iodine.
"""

import sys
from pathlib import Path

import numpy as np
from ase.md.nose_hoover_chain import NoseHooverChainNVT
from ase.md.velocitydistribution import Stationary, thermalize_momenta
from ase.units import fs

from silver.calculators import make_calc
from silver.paths import REPO, results_dir

# Experiment folders are not packages; put 03 on the path to reuse its builders.
sys.path.insert(0, str(REPO / "experiments/03_agi_interface"))
from interface import build_control, build_sandwich, film_cn  # noqa: E402

STEPS = 2500  # 2 fs each: 5 ps
REPORT = 100


def build(name: str):
    """Atoms and a mask of the film atoms."""
    if name == "sandwich":
        return build_sandwich()
    atoms = build_control()
    return atoms, np.ones(len(atoms), bool)


def main():
    name = sys.argv[1]
    temperature = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0
    atoms, is_film = build(name)
    atoms.calc = make_calc()
    thermalize_momenta(atoms, temperature_K=temperature, rng=np.random.default_rng(1))
    Stationary(atoms)

    traj = results_dir(__file__) / f"{name}_{temperature:.0f}K.traj"
    dyn = NoseHooverChainNVT(atoms, timestep=2 * fs, temperature_K=temperature,
                             tdamp=100 * fs, trajectory=str(traj), loginterval=10)

    def report():
        t = dyn.get_time() / (1000 * fs)
        e = atoms.get_potential_energy() / len(atoms)
        print(f"{t:5.2f}  {film_cn(atoms, is_film):5.2f}  {e:8.4f}  {atoms.get_temperature():5.0f}",
              flush=True)

    print(f"{name}: {is_film.sum()} film Ag, {len(atoms)} atoms")
    print("t(ps)  CN     E(eV/at)  T(K)")
    dyn.attach(report, interval=REPORT)
    dyn.run(STEPS)


if __name__ == "__main__":
    main()
