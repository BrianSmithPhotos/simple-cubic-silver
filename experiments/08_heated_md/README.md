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
- Next: the same run with sc-Ag on gamma-AgI.
