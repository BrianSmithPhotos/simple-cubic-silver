# 17 Iodine-depleted gamma-AgI

**Question:** in video S2 sc-Ag appears as the beam strips iodine from gamma-AgI. Does
the silver of gamma-AgI that has lost iodine pass through an sc arrangement?

    CALC=mace uv run experiments/17_depleted_agi/deplete.py FRACTION [STEPS]

A 3 x 3 x 3 block of gamma-AgI (108 Ag, 108 I) loses FRACTION of its iodine at random.
It is relaxed at 0 K with the cell free (removing iodine at once would heat it to
~1600 K), then run 5 ps at 300 K and zero pressure. One seed each, ~1 h at 3 threads.
Order of the silver: Ag-Ag coordination within 3.3 A and the fractions of Ag-Ag-Ag
angles near 60 and 90 deg (sc: 0 and 0.80; fcc: 0.36 and 0.18).

**Findings (MACE, at 5 ps; the 0 K values are within ~0.5 CN of these):**

| iodine removed | Ag CN | Ag-Ag (A) | f60 | f90 | cell / 3 (A) |
|---|---|---|---|---|---|
| 25% | 2.85 | 2.955 | 0.51 | 0.07 | 6.67 |
| 50% | 5.43 | 2.948 | 0.44 | 0.07 | 6.14 |
| 75% | 7.96 | 2.957 | 0.39 | 0.09 | 5.10 |
| 90% | 9.06 | 2.950 | 0.36 | 0.11 | 4.60 |
| 100% | 11.89 | 2.966 | 0.36 | 0.18 | 4.19 |

- No stage is sc-like: f90 never exceeds 0.18 and f60 is always >= 0.36. The silver
  clusters into close-packed patches from the start, at 2.95 A, not sc's 2.77 A.
- The Ag of gamma-AgI already sits on an fcc lattice (a = 6.50 A). With all the iodine
  gone it simply shrinks to fcc Ag (4.19 A, CN 12) with no sc on the way.
- So iodine loss alone, at this rate, does not make sc. The video's slow stripping
  (seconds) and the beam are not modelled.
