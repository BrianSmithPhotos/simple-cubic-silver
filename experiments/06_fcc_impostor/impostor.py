"""Can fcc Ag fake the sc-Ag (100) spot? Measure the forbidden 0.289 nm spot.

Viewed down [001], fcc is a stack of alternating layers A, B. Each layer alone
diffracts into (110), d = a/sqrt2 = 0.289 nm, but with opposite sign, so equal
numbers of A and B cancel it. An odd layer count, or a surface step, leaves one
layer uncancelled over part of the image.
"""

import numpy as np
from ase import Atoms
from ase.build import bulk

from silver.hrtem import simulate

A = 4.086  # A, experimental fcc Ag
NXY = 7  # cubic cells across, ~2.9 nm
D110, D200 = A / np.sqrt(2), A / 2  # forbidden and allowed spacings, A


def fcc_layers(n: int) -> Atoms:
    """n (002) layers of fcc Ag, each a/2 thick, stacked along the beam (z)."""
    atoms = bulk("Ag", "fcc", a=A, cubic=True) * (NXY, NXY, (n + 1) // 2)
    del atoms[atoms.positions[:, 2] > (n - 0.5) * A / 2]  # trim to exactly n layers
    atoms.cell[2, 2] = n * A / 2
    return atoms



def stepped(n: int) -> Atoms:
    """n layers plus one extra layer over half the area: a surface step.
    The cell is periodic, so there are two step edges, at x = 0 and x = L/2."""
    atoms = fcc_layers(n + 1)
    top = atoms.positions[:, 2] > (n - 0.5) * A / 2
    del atoms[top & (atoms.positions[:, 0] >= atoms.cell[0, 0] / 2)]
    return atoms


def spot_power(image: np.ndarray, pixel: float, d: float) -> float:
    """Strongest FFT power among pixels at spacing d (cell is periodic, so spots are sharp)."""
    power = np.abs(np.fft.fft2(image - image.mean())) ** 2
    ny, nx = image.shape
    k = np.hypot(np.fft.fftfreq(nx, d=pixel)[None, :], np.fft.fftfreq(ny, d=pixel)[:, None])
    near = np.abs(k - 1 / d) < 0.01  # 1/A; FFT grid step here is ~0.035
    return power[near].max()


def ratio(atoms: Atoms, defocus: float | None = None) -> float:
    """Power of the forbidden 0.289 nm spot relative to the allowed 0.204 nm spot."""
    image, pixel = simulate(atoms, defocus)
    return spot_power(image, pixel, D110) / spot_power(image, pixel, D200)


def main():
    print("1. Layer parity at Scherzer focus: P(0.289)/P(0.204)")
    for n in (4, 5, 8, 9, 12, 13, 24, 25):
        print(f"   {n:2} layers ({n * A / 20:4.2f} nm)  {ratio(fcc_layers(n)):8.4f}", flush=True)

    # The lens transfers a beam according to its phase, which rotates with
    # thickness, so off-Scherzer focus reveals spots that Scherzer hides.
    defoci = (-300, 0, 200, 400, 613, 800, 1000)
    print("\n2. Versus defocus (A): " + "".join(f"{d:>8}" for d in defoci))
    slabs = {"5 layers": fcc_layers(5), "24 layers": fcc_layers(24),
             "24 + step": stepped(24), "25 layers": fcc_layers(25)}
    for name, atoms in slabs.items():
        print(f"   {name:19}" + "".join(f"{ratio(atoms, d):8.3f}" for d in defoci), flush=True)


if __name__ == "__main__":
    main()
