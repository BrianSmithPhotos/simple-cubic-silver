# 06 fcc impostor

**Question:** can ordinary fcc Ag fake the sc-Ag (100) spot through its "forbidden"
(110) spot at a/sqrt2 = 0.289 nm, for example at a surface step?

    uv run experiments/06_fcc_impostor/impostor.py    # ~75 s

Down [001], fcc is a stack of alternating layers A and B. Each diffracts into (110) with
opposite sign, so equal numbers cancel. An odd count, or a step, leaves one layer uncancelled.

**Findings** (power of the 0.289 nm spot relative to the 0.204 nm spot, abTEM, 200 kV, Cs 1 mm):

- Even layer counts: at most 0.15% at any focus. The cancellation holds.
- Odd layer counts: the exit wave always carries the 0.289 nm beam at ~2.5% of the
  main beam's amplitude. Its phase rotates with thickness, so whether the image shows it
  depends on focus. At Scherzer it ranges from 0.01% (5, 25 layers) to 3% (13 layers).
  Off Scherzer it reaches 4-9%, and at 400 A defocus a 5-layer crystal shows almost
  only the 0.289 nm spot (the lens blocks 0.204 nm there).
- A one-layer step over half of a 24-layer crystal: up to ~1.4%.

So fcc Ag can show a square lattice that looks like sc-Ag. The sc-Ag pattern (0.275 nm
spots, with weaker 0.194 nm spots at 45 degrees) and the impostor's (0.289 nm, with
0.204 nm at 45 degrees) have the same geometry. They differ only in scale, by 5%.

Experiment 05 measures the video spot against gamma-AgI in the same frame: 0.849 vs
0.845 (sc) and 0.889 (this impostor), which rules the impostor out.
