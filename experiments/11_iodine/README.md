# 11 Interstitial atoms (I, O, C)

**Question:** AgI breaks down by losing iodine. Could iodine left at the centres of the
sc cubes (the large empty hole in sc) prop the silver apart and stop the collapse?

    CALC=mace uv run experiments/11_iodine/interstitial.py FRACTION [ELEMENT] [SITE]   # default I centre

4 x 4 x 4 sc Ag (64 atoms), iodine on a random FRACTION of the 64 cube centres
(1 = CsCl-type AgI). Best uniform lattice constant on ideal sites, then 5 ps at 300 K
with a free cell, as in experiment 08. Ag-Ag cutoff scales with the lattice (1.21 a).
~15 min per run on CPU; the five run in parallel.

| iodine fraction | 0 | 1/8 | 1/4 | 1/2 | 1 |
|---|---|---|---|---|---|
| start a (A) | 2.766 | 3.130 | 3.314 | 3.540 | 3.596 |
| a after 5 ps (A) | 2.65 | 2.99 | 3.21 | 3.62 | 4.64 |
| Ag CN after 5 ps (sc = 6) | 11.9 | 10.3 | 8.9 | 7.3 | 3.1 |

**Findings (MACE, one random placement each):**

- Up to 1/4 iodine, the silver still collapses within ~1 ps (CN 9-10, angles 70-85 deg).
- At 1/2 the collapse slows to a creep (CN 6 -> 7.3 over 5 ps), but the lattice is 3.6 A.
- Filled (CsCl-type AgI) is not stable at zero pressure either: the cell swells ~30%,
  heading for the open four-coordinated AgI structures. Real AgI is not CsCl-type at ambient.
- The spacing rules it out regardless. Iodine in cube centres is far too big: even 1/8
  expands the lattice 8-13%, while the video spacing (2.76-2.79 A) allows ~1%. Only a trace
  would fit, and a trace does nothing.

## Oxygen and carbon

Iodine is too big. Oxygen and carbon (TEM contamination is mostly carbon) are small
enough to fit: the question is then only whether they stop the collapse. Same runs,
8 in parallel with `OMP_NUM_THREADS=2` each.

| fraction | 1/16 | 1/8 | 1/4 | 1/2 |
|---|---|---|---|---|
| C: start a (A) | 2.775 | 2.780 | 2.793 | 2.823 |
| C: a / Ag CN after 5 ps | 2.72 / 11.4 | 2.73 / 10.6 | 2.81 / 9.2 | 3.01 / 7.1 |
| O: start a (A) | 2.787 | 2.803 | 2.828 | 2.864 |
| O: a / Ag CN after 5 ps | 2.72 / 11.4 | 2.77 / 10.8 | 2.80 / 9.2 | 3.01 / 7.0 |

**Findings (MACE, one random placement each):**

- Spacing is no longer the problem: carbon up to 1/4 and oxygen at 1/16 start inside or
  at the edge of the video's 2.76-2.79 A.
- But up to 1/4 the silver still collapses within ~1 ps (CN 8-9 by 0.5 ps), as with iodine.
- At 1/2, CN holds near 7 for all three elements, but the cell swells (to 3.0 A for O and C)
  and the angles move 5-12 deg off 90. That is a different, distorted compound, not
  sc-Ag with a 2 deg shear.
- So no cube-centre filler, of any size, keeps sc-Ag sc at a spacing the video allows.

## Face centres

`interstitial.py FRACTION ELEMENT face` puts the atoms on the 192 face centres instead,
1.96 A from 4 Ag: about an Ag-O bond, so the natural site for oxygen.

| faces filled | 1/64 | 1/32 | 1/16 | 1/4 |
|---|---|---|---|---|
| O: start a (A) | 2.820 | 2.864 | 2.946 | 3.174 |
| O: a / Ag CN after 5 ps | 2.70 / 11.6 | 2.79 / 11.5 | 2.85 / 10.8 | 3.13 / 8.7 |
| C: start a (A) | - | 2.840 | 2.903 | 3.069 |
| C: a / Ag CN after 5 ps | - | 2.71 / 11.9 | 2.79 / 10.3 | 3.22 / 7.7 |

- Face sites swell the lattice far more than cube centres: even 3 O in 64 Ag is 1% past
  the video's 2.79 A.
- Up to 1/16 the silver collapses within 0.5 ps (CN ~9), like every other case.
- At 1/4, CN stays 7.5-8.7 but the cell is 3.1-3.2 A and 10-20 deg off square: a distorted
  compound again, not sc-Ag.
- So no filler on cube centres or faces keeps sc-Ag sc at the video's spacing.
