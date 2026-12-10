"""Simulate HRTEM images with abTEM and measure the lattice spacings in their FFTs.

An HRTEM image is an interference pattern, not a picture of atoms, so the
paper's question "which structure gives 0.28 / 0.20 / 0.17 nm fringes?" is best
answered by simulating candidates and measuring them exactly as the authors did:
2-D FFT of the image, then d = 1/|k| for each bright spot.
"""

import abtem
import numpy as np
from ase import Atoms
from ase.build import bulk

from silver.hrtem import CS, ENERGY, fft_spacings, simulate
from silver.paths import results_dir

THICKNESS = 50  # A, a ~5 nm nanocrystal
SIDE = 30  # A, lateral size of the periodic simulation cell


def slab(structure: str, a: float) -> Atoms:
    """Cubic cell of Ag repeated to ~SIDE x SIDE x THICKNESS, viewed down [001]."""
    cell = bulk("Ag", structure, a=a, cubic=True)
    nxy, nz = round(SIDE / a), round(THICKNESS / a)
    return cell * (nxy, nxy, nz)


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
