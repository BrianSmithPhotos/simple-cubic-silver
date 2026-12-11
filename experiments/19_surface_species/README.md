# 19 Water, hydroxide and carbon at the surface

**Question:** the SI attributes the oxygen it sees to H<sub>2</sub>O/O<sub>2</sub> on the carbon
support film. Does OH, water or a carbon sheet make a thin sc-Ag film a local minimum?

    CALC=mace uv run experiments/19_surface_species/screen.py none|oh|h2o|graphene [LAYERS]

An 8 x 8 sc film, 3 layers, in vacuum. `oh`: OH in half the hollows (c2x2) of both faces.
`h2o`: water on top of half the surface Ag of both faces. `graphene`: a sheet 3.2 A below,
standing in for the carbon film (stretched 3.9% along one axis to fit). Each is nudged by
0.02 A and relaxed at 0 K (FIRE, 0.01 eV/A), the screen from 18. ~10-30 min each.

**Findings (MACE, film Ag only; sc start: CN 5.33, f60 0, f90 0.80):**

| surface | Ag CN | f60 | f90 |
|---|---|---|---|
| bare (control) | 9.21 | 0.38 | 0.12 |
| OH, c2x2 both faces | 8.43 | 0.39 | 0.10 |
| H<sub>2</sub>O, c2x2 both faces | 9.31 | 0.38 | 0.13 |
| graphene below | 9.26 | 0.38 | 0.14 |

- None keeps sc even at 0 K: every film close-packs, as the bare one does.
- The water run stopped at its 3000-step limit, already close-packed.
- Amorphous carbon and a fully covered surface are not tested; graphene stands in for both.
