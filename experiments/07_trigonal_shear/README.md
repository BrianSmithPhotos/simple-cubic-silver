# 07 Trigonal shear

**Question:** the 0.28 nm lattice in Video S2 is ~2 deg off square (experiment 05). Is that
sc-Ag sheared along the trigonal path, the body-diagonal shear linking fcc, sc and bcc?

    CALC=mace uv run experiments/07_trigonal_shear/path.py      # energy and pair angle vs shear
    uv run experiments/07_trigonal_shear/collapse_shape.py      # cell shape during the 02 collapse

A one-atom cell with equal edges and equal angles alpha is fcc at 60 deg, sc at 90 and
bcc at 109.47. Volume is relaxed at each alpha.

**Findings:**

- sc is an energy *maximum* on this path (EMT and MACE agree): it is unstable to shear
  both ways. A 2 deg shear lowers the energy by 2.6 meV/atom (MACE), about 0.1 kT at room
  temperature, so nothing in bulk sc-Ag holds it square. The path ends match experiment 01.
- Geometry: looking down a cube edge, alpha = 88.05 or 91.95 deg puts the pair at the
  measured 88.13 deg. The image cannot tell the two apart. The video's slow 88.6 -> 87.4 deg
  change is alpha moving by ~1.2 deg.
- A pure trigonal shear keeps the two spacings exactly equal. The video pair differs by
  ~0.5-1% (method precision 0.3%), so the shear explains the angle but not all of the distortion.
- The experiment 02 collapse does not take this route. Two-thirds of its energy is released
  while the cell angles stay within 0.2 deg of 90: atoms shuffle locally inside a cubic cell.
  (One EMT energy minimisation, not a heated run.)
- So the video's uniform, slowly growing shear over ~14 nm is not how free sc-Ag collapsed
  here. Something, perhaps contact with AgI, may hold the lattice together as it deforms.
  That is a hypothesis.
