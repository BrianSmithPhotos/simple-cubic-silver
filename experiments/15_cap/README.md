# 15 An sc cap on an fcc particle

Does an fcc Ag particle hold an sc-Ag cap on its surface, as Video S1 shows (14)?

    CALC=mace uv run experiments/15_cap/cap.py coherent|own|free [STEPS]   # ~10 min each, 6 threads

A 6 x 6 x 3 sc island (108 atoms, ~1.7 nm) on a 10 x 10 x 4 fcc Ag (001) slab, bottom
two layers fixed, 300 K, 2 ps, fixed cell. `coherent`: columns stacked on surface atoms,
at the surface net's 2.943 A (+6%). `own`: sc-Ag's own 2.766 A, resting on the surface,
the case the video's 0.270-0.276 nm supports. `free`: the island alone (control).

Island mean coordination (Ag neighbours within 3.3 A, substrate included):

| t (ps) | 0 | 0.2 | 0.4 | 1.0 | 2.0 |
|---|---|---|---|---|---|
| coherent | 5.00 | 5.09 | 7.17 | 7.61 | 8.07 |
| own | 5.00 | 5.29 | 7.05 | 7.77 | 8.17 |
| free | 4.67 | 5.09 | 6.33 | 7.46 | 7.57 |

**Findings (MACE, one seed each):**

- All three collapse between 0.2 and 0.4 ps. The fcc substrate does not slow it at all,
  coherent or not; its higher final CN only counts the substrate neighbours it gains.
- The temperature jumps to 400-500 K at the collapse, from the 0.33 eV/atom released,
  before the thermostat pulls it back.
- So fcc contact, like AgI contact (03, 08), does not explain the cap in Video S1,
  which lasts ~70 s. The video's cap is also not coherent with an fcc (001) face: that
  would stretch it to 0.294 nm, not the 0.270-0.276 nm measured.
