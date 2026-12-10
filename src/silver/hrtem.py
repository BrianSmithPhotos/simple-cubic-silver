"""HRTEM image simulation (abTEM multislice) and FFT spacing measurement.

Pipeline: structure -> projected potential in thin slices -> plane wave
propagated slice by slice -> exit wave -> objective-lens CTF -> image.
"""

import abtem
import numpy as np
from ase import Atoms

ENERGY = 200e3  # eV, as in the paper
CS = 1e7  # A (1 mm): typical uncorrected 200 kV objective lens; not given in the SI
FOCAL_SPREAD = 30  # A, partial temporal coherence; softens high frequencies

abtem.config.set({"device": "cpu", "precision": "float32"})


def simulate(atoms: Atoms, defocus: float | None = None) -> tuple[np.ndarray, float]:
    """Return (image, pixel size in A). Beam travels along z.
    Default defocus is Scherzer: the focus where the CTF has its widest
    passband of one sign, so atom columns image with consistent contrast."""
    if defocus is None:
        defocus = abtem.transfer.scherzer_defocus(CS, ENERGY)
    potential = abtem.Potential(atoms, sampling=0.05, slice_thickness=1.0, projection="infinite")
    exit_wave = abtem.PlaneWave(energy=ENERGY).multislice(potential)
    image = exit_wave.apply_ctf(Cs=CS, defocus=defocus, focal_spread=FOCAL_SPREAD).intensity().compute()
    return image.array, image.sampling[0]


def fft_spacings(image: np.ndarray, pixel: float, threshold: float = 1e-2) -> dict[float, float]:
    """FFT spots at least `threshold` x the strongest -> {d (A): relative power},
    strongest first. The cell is periodic, so spots fall exactly on FFT grid
    points; the threshold drops the numerical noise floor (~1e-3 and below)."""
    power = np.abs(np.fft.fft2(image - image.mean())) ** 2
    ny, nx = image.shape
    k = np.hypot(np.fft.fftfreq(nx, d=pixel)[None, :], np.fft.fftfreq(ny, d=pixel)[:, None])
    power[k == 0] = 0
    power /= power.max()
    spots: dict[float, float] = {}
    for i in np.flatnonzero(power >= threshold):
        d = round(1 / k.flat[i], 2)  # symmetry-equivalent spots share a d; keep the strongest
        spots[d] = max(spots.get(d, 0), power.flat[i])
    return dict(sorted(spots.items(), key=lambda kv: -kv[1]))
