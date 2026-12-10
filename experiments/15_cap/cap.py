"""Does an fcc particle hold an sc-Ag cap on its surface, as in Video S1?

Usage: CALC=mace uv run experiments/15_cap/cap.py coherent|own|free [STEPS]

A 6 x 6 x 3 sc Ag island (108 atoms, ~1.7 nm) on an fcc Ag (001) slab, then 300 K MD
with a fixed cell. Variants:
  coherent  island atoms stacked straight on top of the surface atoms, so its
            in-plane spacing is the fcc surface net's (a_fcc / sqrt 2 = 2.943 A, +6%)
  own       island at sc-Ag's own spacing (2.766 A), resting on the surface: the
            video's cap measures 0.270-0.276 nm, so this is the case it supports
  free      the same island alone in vacuum (control)
Prints the island's mean Ag coordination (neighbours within 3.3 A, substrate included).
It starts at ~5 and rises toward 9-12 as the island collapses into close packing.
"""

import sys

import numpy as np
from ase import Atoms
from ase.build import fcc100
from ase.constraints import FixAtoms
from ase.md.nose_hoover_chain import NoseHooverChainNVT
from ase.md.velocitydistribution import Stationary, thermalize_momenta
from ase.neighborlist import neighbor_list
from ase.units import fs

from silver.calculators import make_calc
from silver.paths import results_dir

A_FCC = 4.162  # A, MACE-relaxed fcc Ag (experiment 01)
A_SC = 2.766  # A, MACE-relaxed sc Ag
SLAB = (10, 10, 4)  # surface cells x, y; layers
ISLAND = (6, 6, 3)  # atoms x, y; layers
HEIGHT = 2.6  # A, first island layer above the surface; MD settles it
CUTOFF = 3.3  # A, between the sc first (2.77) and second (3.91) shells
TEMPERATURE = 300.0
REPORT = 50  # steps: 0.1 ps


def island(spacing: float, origin: np.ndarray) -> Atoms:
    """sc block: in-plane spacing as given, layers A_SC apart."""
    nx, ny, nz = ISLAND
    grid = np.mgrid[:nx, :ny, :nz].reshape(3, -1).T
    return Atoms(f"Ag{len(grid)}", positions=origin + grid * [spacing, spacing, A_SC])


def build(variant: str) -> tuple[Atoms, np.ndarray]:
    """Atoms and a mask of the island atoms."""
    slab = fcc100("Ag", size=SLAB, a=A_FCC, vacuum=12.0, periodic=True)
    slab.info.clear()  # fcc100's adsorbate_info holds arrays, which MACE cannot compare
    top = slab.positions[:, 2].max()
    surface = slab.positions[np.isclose(slab.positions[:, 2], top)]
    centre = surface.mean(axis=0)
    if variant == "coherent":
        spacing = A_FCC / np.sqrt(2)
        # Start on a surface atom so every island column sits on one: atop, sc stacking.
        start = surface[np.argmin(np.linalg.norm(surface - centre + spacing * 2.5 * np.array([1, 1, 0]), axis=1))]
        origin = start + [0, 0, A_SC]
    else:
        spacing = A_SC
        origin = centre - spacing * 2.5 * np.array([1, 1, 0]) + [0, 0, HEIGHT]
    cap = island(spacing, origin)
    if variant == "free":
        cap.cell = slab.cell
        cap.pbc = True
        return cap, np.ones(len(cap), bool)
    atoms = slab + cap
    # Fix the bottom two layers: they stand in for the rest of the particle.
    z = slab.positions[:, 2]
    atoms.set_constraint(FixAtoms(indices=np.flatnonzero(z < np.sort(np.unique(z.round(3)))[2] - 0.1)))
    return atoms, np.r_[np.zeros(len(slab), bool), np.ones(len(cap), bool)]


def island_cn(atoms: Atoms, is_island: np.ndarray) -> float:
    """Mean number of Ag neighbours of island atoms, substrate included."""
    i = neighbor_list("i", atoms, CUTOFF)
    return np.bincount(i, minlength=len(atoms))[is_island].mean()


def main():
    variant = sys.argv[1]
    steps = int(sys.argv[2]) if len(sys.argv) > 2 else 1000  # 2 fs each: 2 ps
    atoms, is_island = build(variant)
    atoms.calc = make_calc()
    thermalize_momenta(atoms, temperature_K=TEMPERATURE, rng=np.random.default_rng(1))
    Stationary(atoms)
    traj = results_dir(__file__) / f"{variant}.traj"
    dyn = NoseHooverChainNVT(atoms, timestep=2 * fs, temperature_K=TEMPERATURE,
                             tdamp=100 * fs, trajectory=str(traj), loginterval=10)

    def report():
        t = dyn.get_time() / (1000 * fs)
        print(f"{t:5.2f}  {island_cn(atoms, is_island):5.2f}  {atoms.get_temperature():5.0f}", flush=True)

    print(f"{variant}: {is_island.sum()} island atoms, {len(atoms)} atoms")
    print("t(ps)  island CN  T(K)")
    dyn.attach(report, interval=REPORT)
    dyn.run(steps)


if __name__ == "__main__":
    main()
