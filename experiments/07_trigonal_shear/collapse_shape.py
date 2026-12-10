"""Does the experiment 02 collapse follow the trigonal path? Track its cell shape.

Usage: uv run experiments/07_trigonal_shear/collapse_shape.py   (run experiment 02 first)

A uniform trigonal shear keeps three equal edges and three equal angles that
move away from 90 deg together. Energy falling while the angles stay at 90
means the atoms rearrange inside the cell instead.
"""

from ase.io import read

from silver.paths import REPO

TRAJ = REPO / "results/02_sc_stability/sc_relaxed.traj"
REPEAT = 4  # experiment 02 uses a 4 x 4 x 4 sc supercell


def main():
    traj = read(TRAJ, ":")
    print("step   a      b      c (A, per sc cell)   alpha  beta   gamma   E (eV/atom)")
    for i in list(range(0, len(traj), len(traj) // 15)) + [len(traj) - 1]:
        atoms = traj[i]
        par = atoms.cell.cellpar()
        edges = "  ".join(f"{v:5.2f}" for v in par[:3] / REPEAT)
        angles = "  ".join(f"{v:6.2f}" for v in par[3:])
        print(f"{i:4}  {edges}                {angles}  {atoms.get_potential_energy() / len(atoms):.4f}")


if __name__ == "__main__":
    main()
