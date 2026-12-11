# 16 Iodine on the surfaces

**Question:** the SI shows iodine leaving the particles slowly and coming back at 110 K,
so the sc regions (3-8 nm) probably carry iodine on their surfaces. Does an iodine
adlayer hold a thin sc-Ag film together?

    CALC=mace uv run experiments/16_surface_iodine/faces.py none|p2x2|c2x2 [LAYERS] [STEPS]

A 4 x 4 sc Ag film in vacuum, iodine in the four-fold hollows of both faces (Ag-I 2.80 A).
c2x2 fills half the hollows (I-I 3.91 A, the known iodine layer on Ag(100)); p2x2 a quarter.
300 K, fixed cell with the in-plane size pinned at sc, which favours sc. 5 ps, ~25 min each
at 4 threads. One seed each.

**Findings (MACE, Ag-Ag coordination):**

| film | 0 | 0.2 ps | 0.4 ps | 0.8 ps | 5 ps |
|---|---|---|---|---|---|
| 4 layers, bare | 5.50 | 5.69 | 7.78 | 8.47 | 9.16 |
| 4 layers, p2x2 iodine | 5.50 | 5.56 | 7.72 | 8.34 | 9.03 |
| 4 layers, c2x2 iodine | 5.50 | 5.53 | 7.34 | 8.28 | 8.78 |
| 2 layers, c2x2 iodine | 5.00 | 5.19 | 6.25 | 6.81 | 6.62 |

- Every film leaves sc between 0.2 and 0.4 ps, iodine or not. A full c2x2 layer slows it
  by a fraction of a picosecond and lowers the end coordination by ~0.4.
- The 2-layer film does not stay a film: its Ag spreads 8.7 A deep and mixes with the
  iodine. Its mean Ag-Ag distance ends at 2.96 A, close-packed, not sc's 2.77 A.
- So an iodine surface layer, even with the in-plane cell pinned at sc, does not hold sc-Ag.
