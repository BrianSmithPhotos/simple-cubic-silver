"""Simulate HRTEM images with abTEM and measure the lattice spacings in their FFTs.

An HRTEM image is an interference pattern, not a picture of atoms, so the
paper's question "which structure gives 0.28 / 0.20 / 0.17 nm fringes?" is best
answered by simulating candidates and measuring them exactly as the authors did:
2-D FFT of the image, then d = 1/|k| for each bright spot.

Pipeline (multislice): structure -> projected potential in thin slices ->
plane wave propagated slice by slice -> exit wave -> objective-lens CTF -> image.
"""

import numpy as np
import abtem
from ase import Atoms
from ase.build import bulk

from silver.paths import results_dir

ENERGY = 200e3  # eV, as in the paper
CS = 1e7  # A (1 mm): typical uncorrected 200 kV objective lens; not given in the SI
FOCAL_SPREAD = 30  # A, partial temporal coherence; softens high frequencies
THICKNESS = 50  # A, a ~5 nm nanocrystal
SIDE = 30  # A, lateral size of the periodic simulation cell

abtem.config.set({"device": "cpu", "precision": "float32"})


def slab(structure: str, a: float) -> Atoms:
    """Cubic cell of Ag repeated to ~SIDE x SIDE x THICKNESS, viewed down [001]."""
    cell = bulk("Ag", structure, a=a, cubic=True)
    nxy, nz = round(SIDE / a), round(THICKNESS / a)
    return cell * (nxy, nxy, nz)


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


def save_figure(results: dict[str, tuple[np.ndarray, float]], path=None):
    """One row per structure: simulated image | log FFT power, both annotated."""
    import matplotlib.pyplot as plt

    path = path or results_dir(__file__) / "hrtem_sim.png"

    fig, axes = plt.subplots(len(results), 2, figsize=(8, 4 * len(results)), squeeze=False)
    for row, (name, (image, pixel)) in zip(axes, results.items()):
        extent_nm = image.shape[0] * pixel / 10
        row[0].imshow(image.T, cmap="gray", origin="lower", extent=[0, extent_nm, 0, extent_nm])
        row[0].set(title=f"{name}: simulated HRTEM", xlabel="nm")
        # Log power shows weak spots too, the way TEM software displays FFTs.
        power = np.fft.fftshift(np.abs(np.fft.fft2(image - image.mean())) ** 2)
        kmax = 1 / (2 * pixel) * 10  # Nyquist, 1/nm
        row[1].imshow(np.log10(power.T + 1e-6 * power.max()), cmap="gray", origin="lower",
                      extent=[-kmax, kmax, -kmax, kmax])
        row[1].set(title="FFT (log power)", xlabel="1/nm", xlim=(-8, 8), ylim=(-8, 8))
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    print(f"wrote {path}")


def main():
    print(f"Scherzer defocus = {abtem.transfer.scherzer_defocus(CS, ENERGY):.0f} A at Cs = 1 mm")
    results = {}
    for name, structure, a in [("sc-Ag", "sc", 2.75), ("fcc-Ag", "fcc", 4.086)]:
        image, pixel = simulate(slab(structure, a))
        results[name] = (image, pixel)
        spots = fft_spacings(image, pixel)
        print(f"{name:7} [001]: " + ", ".join(f"{d / 10:.3f} nm ({p:.2f})" for d, p in spots.items()))
    save_figure(results)


if __name__ == "__main__":
    main()
