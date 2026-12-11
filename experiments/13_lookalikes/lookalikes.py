"""Could a known phase, not sc-Ag, make the video's square pattern?

Usage: uv run experiments/13_lookalikes/lookalikes.py

For each candidate crystal, list every pair of allowed reflections with spacings
near the video pair (0.2760 and 0.2787 nm, 88.2 deg apart). Two reciprocal vectors
fix a zone axis, so for each match we also list the other strong spots in that zone
and compare them with the video's unexplained spots.
Structure factors use the atomic number as the scattering weight: crude, but enough
to tell allowed from forbidden reflections.
"""

import itertools

import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.spacegroup import crystal

PAIR = (0.2760, 0.2787)  # nm, the video pair
PAIR_ANGLE = 88.2  # deg
D_TOL = 0.015  # 1.5% on spacing
ANGLE_TOL = 2.5  # deg
# Other video spots as (d nm, angle in deg from the 0.2787 spot, mod 180).
OTHER_SPOTS = {"0.3388": (0.3388, 102.6), "0.3852": (0.3852, 123.7)}
HKL_MAX = 6
WEAK = 1e-3  # |F|^2 relative to F(000)^2, all atoms in phase


def phases() -> dict[str, Atoms]:
    """Candidates, with standard room-temperature lattice constants (Angstrom)."""
    return {
        "sc-Ag (reference)": bulk("Ag", "sc", a=2.766),
        "fcc Ag": bulk("Ag", "fcc", a=4.086, cubic=True),
        "hcp Ag (2H)": bulk("Ag", "hcp", a=2.889, c=4.718),
        "Ag2O (Cu2O type)": crystal(["O", "Ag"], [(0, 0, 0), (0.25, 0.25, 0.25)],
                                    spacegroup=224, setting=1, cellpar=[4.736] * 3 + [90] * 3),
        # AgO: Ag(I) 2a, Ag(III) 2d, cell from McMillan; O fitted with MACE in this cell
        # (Ag-O 2.14 and 2.07/2.09 A vs measured 2.16-2.18 and 2.02-2.03).
        "AgO (P2_1/c)": crystal(["Ag", "Ag", "O"], [(0, 0, 0), (0.5, 0, 0.5), (0.282, 0.357, 0.225)],
                                spacegroup=14, cellpar=[5.85, 3.48, 5.50, 90, 107.5, 90]),
        "alpha-AgI (I bcc)": bulk("I", "bcc", a=5.07, cubic=True),
        "beta-AgI (wurtzite)": crystal(["Ag", "I"], [(1/3, 2/3, 0), (1/3, 2/3, 0.375)],
                                       spacegroup=186, cellpar=[4.592, 4.592, 7.510, 90, 90, 120]),
        "gamma-AgI (zincblende)": crystal(["I", "Ag"], [(0, 0, 0), (0.25, 0.25, 0.25)],
                                          spacegroup=216, cellpar=[6.499] * 3 + [90] * 3),
    }


def reflections(atoms: Atoms) -> list[tuple]:
    """Allowed (hkl, g vector in 1/nm, d in nm) with d in the video's range."""
    recip = atoms.cell.reciprocal() * 10  # rows are b_i / (2 pi), in 1/nm
    frac, z = atoms.get_scaled_positions(), atoms.numbers
    rng = range(-HKL_MAX, HKL_MAX + 1)
    out = []
    for hkl in itertools.product(rng, rng, rng):
        if hkl == (0, 0, 0):
            continue
        g = np.array(hkl) @ recip
        d = 1 / np.linalg.norm(g)
        if not 0.25 < d < 0.42:
            continue
        f2 = abs(np.sum(z * np.exp(2j * np.pi * frac @ hkl))) ** 2
        out.append((hkl, g, d, f2))
    top = z.sum() ** 2  # F(000)^2, not the strongest in range: that may be forbidden
    return [r[:3] for r in out if r[3] > WEAK * top]


def angle(g1, g2) -> float:
    """Angle between two spots, mod 180 (a spot and its Friedel mate are one line)."""
    c = np.dot(g1, g2) / np.linalg.norm(g1) / np.linalg.norm(g2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) % 180


def near(d, target) -> bool:
    return abs(d / target - 1) < D_TOL


def matches(refl):
    """Pairs like the video pair; g1 plays the 0.2787 spot, g2 the 0.2760 one."""
    for (h1, g1, d1), (h2, g2, d2) in itertools.permutations(refl, 2):
        if near(d1, PAIR[1]) and near(d2, PAIR[0]) and abs(angle(g1, g2) - PAIR_ANGLE) < ANGLE_TOL:
            yield (h1, g1, d1), (h2, g2, d2)


def zone_extras(refl, g1, g2) -> list[str]:
    """Which other video spots a reflection in the same zone accounts for."""
    axis = np.cross(g1, g2)
    found = []
    for name, (d0, a0) in OTHER_SPOTS.items():
        for hkl, g, d in refl:
            # In the zone, and on either side of g1 (sign of the angle is a choice).
            if abs(np.dot(g, axis)) < 1e-6 * np.linalg.norm(axis) * np.linalg.norm(g) and near(d, d0):
                a = angle(g1, g)
                if min(abs(a - a0), abs(180 - a - a0)) < 4:
                    found.append(f"{name} as {hkl} ({d:.4f} nm)")
                    break
    return found


def main():
    for name, atoms in phases().items():
        refl = reflections(atoms)
        hits = {}
        for (h1, g1, d1), (h2, g2, d2) in matches(refl):
            key = tuple(sorted(np.abs(np.cross(h1, h2))))  # one line per zone family
            hits.setdefault(key, (h1, d1, h2, d2, angle(g1, g2), zone_extras(refl, g1, g2)))
        print(f"\n{name}: {len(hits)} zone famil{'y' if len(hits) == 1 else 'ies'} with a matching pair")
        for h1, d1, h2, d2, a, extras in hits.values():
            print(f"  {h1} {d1:.4f} + {h2} {d2:.4f} nm at {a:.1f} deg;"
                  f" other spots explained: {', '.join(extras) or 'none'}")


if __name__ == "__main__":
    main()
