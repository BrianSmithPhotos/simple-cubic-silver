"""Can iodine on its surfaces hold a thin sc-Ag film together at room temperature?

Usage: CALC=mace uv run experiments/16_surface_iodine/faces.py COVERAGE [LAYERS] [STEPS]

A 4 x 4 sc Ag film, LAYERS thick (default 4), in vacuum, with iodine in the
four-fold hollows of both faces: where the next Ag layer's cube centres would be.
COVERAGE: none, p2x2 (1/4 of hollows, I-I 5.53 A) or c2x2 (1/2, I-I 3.91 A; the
known iodine adlayer on Ag(100)). The SI shows iodine leaving the particles slowly
and returning at 110 K, so the sc regions likely have iodine on their surfaces.
Fixed cell (NVT): in-plane size pinned at sc, as in experiment 08's films, which
favours sc. Prints Ag-Ag coordination: 5.5 for a 4-layer sc film (6 inside, 5 at
faces), rising toward ~9-10 if it close-packs. MACE only: EMT knows no iodine.
"""

import sys

import numpy as np
from ase import Atoms
from ase.md.nose_hoover_chain import NoseHooverChainNVT
from ase.md.velocitydistribution import Stationary, thermalize_momenta
from ase.neighborlist import neighbor_list
from ase.units import fs

from silver.calculators import make_calc
from silver.paths import results_dir

A_SC = 2.766  # A, MACE-relaxed sc Ag (experiment 01)
SIDE = 4  # film is SIDE x SIDE cells in-plane
HEIGHT = 2.0  # A, I above the hollow: Ag-I = sqrt(a^2/2 + h^2) = 2.83 A, a usual Ag-I bond
VACUUM = 12.0  # A, on each side
CUTOFF = 3.3  # A, Ag-Ag first-neighbour shell (as in 03 and 08)
REPORT = 100  # steps


def keeps(coverage: str, i: int, j: int) -> bool:
    """Whether hollow (i, j) is filled at this coverage."""
    return {"none": False, "p2x2": i % 2 == 0 and j % 2 == 0, "c2x2": (i + j) % 2 == 0}[coverage]


def build(coverage: str, layers: int) -> Atoms:
    """sc film with iodine in the chosen hollows, above the top and below the bottom layer."""
    ag = [(i * A_SC, j * A_SC, k * A_SC) for i in range(SIDE) for j in range(SIDE) for k in range(layers)]
    top = (layers - 1) * A_SC + HEIGHT
    iodine = [((i + 0.5) * A_SC, (j + 0.5) * A_SC, z)
              for i in range(SIDE) for j in range(SIDE) if keeps(coverage, i, j)
              for z in (-HEIGHT, top)]
    atoms = Atoms(f"Ag{len(ag)}I{len(iodine)}", positions=ag + iodine,
                  cell=[SIDE * A_SC, SIDE * A_SC, 1], pbc=[True, True, False])
    atoms.center(vacuum=VACUUM, axis=2)
    return atoms


def ag_cn(atoms: Atoms) -> float:
    """Mean number of Ag neighbours per Ag atom."""
    is_ag = atoms.numbers == 47
    i, j = neighbor_list("ij", atoms, CUTOFF)
    keep = is_ag[i] & is_ag[j]
    return np.bincount(i[keep], minlength=len(atoms))[is_ag].mean()


def main():
    coverage = sys.argv[1]
    layers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    steps = int(sys.argv[3]) if len(sys.argv) > 3 else 2500  # 2 fs each: 5 ps
    atoms = build(coverage, layers)
    atoms.calc = make_calc()
    thermalize_momenta(atoms, temperature_K=300, rng=np.random.default_rng(1))
    Stationary(atoms)
    traj = results_dir(__file__) / f"{coverage}_{layers}L.traj"
    dyn = NoseHooverChainNVT(atoms, timestep=2 * fs, temperature_K=300,
                             tdamp=100 * fs, trajectory=str(traj), loginterval=10)

    def report():
        t = dyn.get_time() / (1000 * fs)
        print(f"{t:5.2f}  {ag_cn(atoms):5.2f}  {atoms.get_temperature():5.0f}", flush=True)

    print(f"{coverage}, {layers} layers: {atoms.get_chemical_formula()}")
    print("t(ps)  Ag CN  T(K)")
    dyn.attach(report, interval=REPORT)
    dyn.run(steps)


if __name__ == "__main__":
    main()
