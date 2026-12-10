# 11 Interstitial iodine

**Question:** AgI breaks down by losing iodine. Could iodine left at the centres of the
sc cubes (the large empty hole in sc) prop the silver apart and stop the collapse?

    CALC=mace uv run experiments/11_iodine/interstitial.py FRACTION    # 0, 0.125, 0.25, 0.5, 1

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
