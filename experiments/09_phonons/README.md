# 09 Phonons

**Question:** which atomic motions make sc-Ag unstable, and how strongly? Is the uniform
long-wavelength shear (what Video S2 shows) the main instability, or short-wavelength shuffles?

    CALC=mace uv run experiments/09_phonons/phonons.py     # ~20 s; plot in results/09_phonons/

Finite displacements in a 6 x 6 x 6 supercell (an 8 x 8 x 8 check agrees to 0.03 meV).
Negative energies are imaginary frequencies: motions that lower the energy.

| point | meaning | branch energies (meV) |
|---|---|---|
| 10% from Gamma toward X | long-wave, along a cube edge | -0.84, -0.84, 3.23 |
| 10% toward M | long-wave, along a face diagonal | -1.19, 3.09, 3.15 |
| 10% toward R | long-wave, along a body diagonal | 2.93, 3.05, 3.05 |
| X | neighbouring planes move oppositely | -5.57, -5.57, 19.52 |
| M | short-wave shuffle | **-8.07**, 18.96, 18.96 |
| R | every neighbour opposite | 19.03 (x3) |

**Findings (MACE):**

- The long-wave pattern says the shear stiffness C44 is negative, while the tetragonal
  stiffness (C11 - C12)/2 is positive. That is the trigonal-shear instability of experiment 07.
- The short-wave modes are far more unstable: M is 7-10x the 10% long-wave values in
  frequency, 45-90x in energy curvature. An unstable mode grows with time constant
  hbar/|E|: 0.08 ps at M. That matches the picosecond collapse by shuffles in experiment 08.
- Even the slowest unstable motion, a shear spanning the whole 14 nm patch, grows in ~2 ps.
  Nothing in sc-Ag is unstable slowly enough to give the video's seconds-long drift.
- So the video's shear cannot be an instability of sc-Ag growing. More likely, something
  makes every mode stable (lifting M by more than 8 meV, a large change), and a slowly
  changing load such as a strain gradient then bends the stable lattice: angle = stress / stiffness.
  That is a hypothesis.
