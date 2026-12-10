"""Which atomic motions make sc-Ag unstable, and how strongly?

Usage: CALC=mace uv run experiments/09_phonons/phonons.py

Phonons are the crystal's vibration patterns. An imaginary frequency (printed
negative here, as ASE does) is a motion that lowers the energy instead of
springing back: an instability. Where it sits tells us its shape:
  near Gamma -> long wavelength, the whole lattice deforms uniformly (a shear)
  at X, M, R -> neighbouring atoms move against each other (a local shuffle)
"""

import numpy as np
from ase.build import bulk
from ase.phonons import Phonons

from silver.calculators import make_calc
from silver.paths import results_dir

A_SC = 2.766  # A, MACE-relaxed sc Ag (experiment 01)
SUPERCELL = 6  # 16.6 A: wider than MACE's 6 A cutoff on both sides
MEV = 1000  # eV -> meV

# Fractional reciprocal coordinates in the sc Brillouin zone.
POINTS = {
    "G->X 10%": (0.05, 0, 0),
    "G->M 10%": (0.05, 0.05, 0),
    "G->R 10%": (0.05, 0.05, 0.05),
    "X": (0.5, 0, 0),
    "M": (0.5, 0.5, 0),
    "R": (0.5, 0.5, 0.5),
}


def compute() -> Phonons:
    atoms = bulk("Ag", "sc", a=A_SC)
    ph = Phonons(atoms, make_calc(), supercell=(SUPERCELL,) * 3, delta=0.01,
                 name=str(results_dir(__file__) / "cache"))
    ph.run()  # one force calculation per displacement; cached, so reruns are instant
    ph.read(acoustic=True)  # enforce zero frequency for a rigid translation
    return ph


def main():
    ph = compute()
    print("point        three branch energies (meV, negative = unstable)")
    for label, q in POINTS.items():
        e = ph.band_structure(np.array([q]), verbose=False)[0] * MEV
        print(f"{label:10}  " + "  ".join(f"{v:7.2f}" for v in np.sort(e)))

    path = ph.atoms.cell.bandpath("GXMGRX,MR", npoints=200)
    bs = ph.get_band_structure(path)
    out = results_dir(__file__) / "sc_phonons.png"
    bs.plot(emin=-0.03, emax=0.03, filename=str(out))
    print(f"plot: {out}")


if __name__ == "__main__":
    main()
