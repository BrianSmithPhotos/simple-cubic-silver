# 04 HRTEM simulation

**Question:** what spacings would sc-Ag and fcc-Ag show in a 200 kV HRTEM image and its FFT?

    uv run experiments/04_hrtem_simulation/hrtem.py    # writes results/04_hrtem_simulation/hrtem_sim.png

abTEM multislice through a 5 nm slab, viewed down [001], at Scherzer defocus (613 A) and
an assumed Cs = 1 mm (the paper does not give it).

**Findings** (spacing, relative FFT power):

- sc-Ag: 0.275 nm (1.00), 0.194 (0.14), 0.138 (0.01)
- fcc-Ag: 0.204 nm (1.00), 0.144 (0.19), 0.102 (0.06), 0.091 (0.03)
- Perfect fcc also shows a "forbidden" 0.289 nm spot at 0.15%. Defects could strengthen it,
  which makes it a possible impostor for sc-Ag: see experiment 06.

The simulation and FFT code live in `src/silver/hrtem.py`, shared with experiment 06.
