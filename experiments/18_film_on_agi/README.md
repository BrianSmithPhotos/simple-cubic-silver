# 18 An sc film on gamma-AgI

**Question:** the S2 sc domain also shows a weak 0.330 nm spot, near gamma-AgI (200), so
some AgI may lie under the sc (14). Does a gamma-AgI(100) substrate, whole or with half its
iodine gone, hold a thin sc-Ag film?

    CALC=mace uv run experiments/18_film_on_agi/film.py FRACTION|free [LAYERS] [STEPS]

sc film, 2-4 layers of 7 x 7 atoms, cube-on-cube on an iodine-terminated gamma-AgI(100)
slab (7 atomic layers, bottom two fixed). 3 AgI cells match 7 sc cells to 0.7%. FRACTION
of the slab's free iodine is removed at random. Control `free`: the same film in vacuum,
nudged by 0.02 A. Fixed cell. Relaxed at 0 K (FIRE, 0.01 eV/A); STEPS 0 skips the 300 K
MD, which was not needed. ~5 min each.

**Findings (MACE, film Ag only, after 0 K relaxation; sc start: f60 0, f90 0.80):**

| film | substrate | Ag CN | f60 | f90 |
|---|---|---|---|---|
| 2 layers | none | 8.31 | 0.42 | 0.14 |
| 2 layers | gamma-AgI | 7.98 | 0.41 | 0.10 |
| 2 layers | gamma-AgI, half its iodine gone | 7.98 | 0.41 | 0.13 |
| 3 layers | none | 9.41 | 0.38 | 0.15 |
| 3 layers | gamma-AgI | 8.86 | 0.38 | 0.13 |
| 3 layers | gamma-AgI, half its iodine gone | 9.41 | 0.39 | 0.16 |
| 4 layers | none | 10.12 | 0.38 | 0.17 |
| 4 layers | gamma-AgI | 9.19 | 0.37 | 0.15 |
| 4 layers | gamma-AgI, half its iodine gone | 9.96 | 0.38 | 0.16 |

- Every film leaves sc and close-packs even at 0 K: sc is not a local minimum on AgI.
- The substrate changes the outcome only as much as it bonds to the film's bottom layer
  (CN ~0.5 lower); it does not hold any sc order.
- With a 0.05 eV/A tolerance a nudged free film stopped in sc after 14 steps; at 0.01 it
  collapses. The slope out of sc is that shallow, so loose relaxations can hide it.
