# 08 Heated MD

**Question:** at room temperature, how does sc-Ag collapse? Along the trigonal shear
(experiment 07), or by local shuffles as in the 0 K relaxation (experiment 02)?

    [CALC=mace] uv run experiments/08_heated_md/free.py [temperature_K]   # default 300 K

64-atom sc block, zero pressure, 2 fs steps for 5 ps. `MTKNPT` (ASE) lets every cell
edge and angle fluctuate, so a uniform shear is free to happen.

**Findings (free sc-Ag, 300 K, one seed):**

- EMT and MACE agree. Coordination leaves 6 within 0.2 ps and reaches ~12 (close packing)
  by ~2 ps, releasing ~0.3 eV/atom. MACE: 8 min on CPU; EMT: 17 s.
- The three cell angles do not move together, so this is not the trigonal shear. The cell
  ends with one angle near 93 deg and unequal edges: a close-packed block in an sc-shaped box.
- When the angles first reach ~2 deg off square (0.4 ps), coordination is already ~9:
  the lattice is no longer sc. Heated free sc-Ag never shows a sheared sc lattice that lasts,
  let alone the seconds-long one in Video S2.

    CALC=mace uv run experiments/08_heated_md/on_agi.py sandwich   # film between AgI faces
    CALC=mace uv run experiments/08_heated_md/on_agi.py control    # same film in vacuum

Experiment 03's systems (4-layer sc film, 100 Ag), 300 K, fixed cell (NVT), 5 ps.
Each takes ~25 min on CPU.

**Findings (film on gamma-AgI, 300 K, one seed):**

| t (ps) | 0 | 0.2 | 0.4 | 0.6 | 1.0 | 5.0 |
|---|---|---|---|---|---|---|
| film CN, sandwich | 5.50 | 5.76 | 6.86 | 7.58 | 8.38 | 8.78 |
| film CN, vacuum   | 5.50 | 5.72 | 7.32 | 8.14 | 8.72 | 9.54 |

- AgI contact does not hold the film as sc. Both collapse within ~0.5 ps; AgI slows it by
  well under a picosecond and leaves it slightly less close-packed, likely because the face
  atoms bond to iodine instead of to silver.
- So, in this geometry, AgI cannot hold the lattice together long enough for a slow shear.
  A free-cell (shear) run on AgI would only show a collapsed film.
