"""Phonons by finite displacements, and the softest mode anywhere in the zone."""

from pathlib import Path

import numpy as np
from ase import Atoms
from ase.phonons import Phonons

from silver.calculators import make_calc

# Fractional q along each axis, 0 to the zone edge. 0.05 catches long-wave
# (elastic) instabilities; 0.5 catches the zone-edge X, M, R shuffles.
Q_STEPS = (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)


def phonons(atoms: Atoms, cache: Path, supercell: int = 6) -> Phonons:
    """Force constants for atoms (cached in cache/, so reruns are instant)."""
    ph = Phonons(atoms, make_calc(), supercell=(supercell,) * 3, delta=0.01, name=str(cache))
    ph.run()
    ph.read(acoustic=True)  # enforce zero frequency for a rigid translation
    return ph


def softest_mode(ph: Phonons) -> tuple[float, tuple]:
    """Lowest branch energy (eV, negative = unstable) on a q grid, and its q.
    The grid covers one octant; for these near-cubic cells that suffices,
    since the other octants are mirror images."""
    qs = np.array([(a, b, c) for a in Q_STEPS for b in Q_STEPS for c in Q_STEPS][1:])
    e = ph.band_structure(qs, verbose=False).min(axis=1)
    i = e.argmin()
    return e[i], tuple(qs[i])
