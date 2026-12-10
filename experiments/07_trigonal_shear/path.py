"""Energy of silver along the trigonal (rhombohedral) path: fcc -> sc -> bcc.

A one-atom cell with three equal edges a and three equal angles alpha is fcc at
alpha = 60 deg, sc at 90 deg and bcc at 109.47 deg. Shearing a cube along its
body diagonal moves it along this path, which is the shear the 88 deg pair in
Video S2 (experiment 05) might be showing. At each alpha the volume is relaxed.
"""

import numpy as np
from ase import Atoms
from ase.geometry import cellpar_to_cell
from scipy.optimize import minimize_scalar

from silver.calculators import make_calc

ALPHAS = [60, 65, 70, 75, 80, 84, 86, 88, 90, 92, 94, 96, 100, 105, 109.47]
CALC = make_calc()


def energy(alpha: float, a: float) -> float:
    """eV per atom of the one-atom rhombohedral cell."""
    atoms = Atoms("Ag", cell=[a, a, a, alpha, alpha, alpha], pbc=True)
    atoms.calc = CALC
    return atoms.get_potential_energy()


def relaxed(alpha: float) -> tuple[float, float]:
    """(a, E) at the volume that minimises E for this alpha."""
    r = minimize_scalar(lambda a: energy(alpha, a), bounds=(2.4, 3.4), method="bounded",
                        options={"xatol": 1e-4})
    return r.x, r.fun


def seen_angle(alpha: float) -> float:
    """Angle between the (100) and (010) spots looking down the c edge, folded
    to <= 90 deg as an FFT shows it. Pure geometry: angle between a* and b*."""
    rec = np.linalg.inv(cellpar_to_cell([1, 1, 1, alpha, alpha, alpha])).T  # rows: a*, b*, c*
    cos = rec[0] @ rec[1] / np.linalg.norm(rec[0]) / np.linalg.norm(rec[1])
    angle = np.degrees(np.arccos(cos))
    return min(angle, 180 - angle)


def main():
    results = {alpha: relaxed(alpha) for alpha in ALPHAS}
    e_fcc, e_sc = results[60][1], results[90][1]
    print("alpha deg   a (A)   E - E_fcc   E - E_sc (eV/atom)   pair seen at (deg)")
    for alpha, (a, e) in results.items():
        print(f"{alpha:9.2f}  {a:6.3f}  {e - e_fcc:9.4f}  {e - e_sc:9.4f}  {seen_angle(alpha):19.2f}")


if __name__ == "__main__":
    main()
