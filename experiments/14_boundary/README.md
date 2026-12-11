# 14 Phase boundaries in the videos

Where is the sc lattice in each video, and how do its boundaries move?

    uv run experiments/14_boundary/phase_map.py S1|S2|S3 [BLOCK_S]   # ~1-2 min each

A ~5 nm window slides over the frame; its power spectrum is averaged over 5 s of video
(50 frames) so that only persistent lattices remain. Each window is called:

- **sc** (red): two spots at 0.265-0.290 nm, 80-90 deg apart. Ag<sub>2</sub>O (111) is in the same
  band, but its pairs sit near 70 deg (green).
- **0.236 band** (blue): fcc Ag (111), but also Ag<sub>2</sub>O (200) and gamma-AgI (220), so not
  assigned to one phase.

Threshold: score 20 x the ring median; clean vacuum stays below 7. Windows touching
the burned-in timestamp or scale bar are dropped (their edges score like a lattice).
Maps go to `results/14_boundary/`. Video times below are video seconds; real time is 2x.

**Findings:**

- **S1 (fcc particle with an sc cluster).** The sc lattice is a 3-5 nm cap on the
  particle's surface. Its pair is 0.270-0.276 nm at 87.5-87.7 deg: the same ~2 deg
  off-square as S2 (88.2), in a separate particle. The cap shrinks as the fcc region
  grows into it from inside the particle, and is gone by ~35 s (70 s real).
- **S2 (AgI -> sc-Ag -> Ag<sub>2</sub>O).** A small sc domain at 20-95 s; then two sc seeds grow
  and merge into one ~8 nm domain (115-135 s). It is then replaced by a 0.236 nm phase:
  the upper half within one 5 s block, then a fairly straight boundary moving slowly.
- The product phase also carries the 0.337 and 0.381 nm spots that 05 could not
  explain (at the same angles, 128.8 and 151.7 deg). So they belong to the product,
  not to the sc lattice. 0.337 nm is Ag<sub>2</sub>O (110) (0.3349) within 1%, matching the
  paper's oxidation; the spot angles suggest several Ag<sub>2</sub>O grains, not one.
- **The boundaries move at ~0.1 nm/s** (nm per 10 s of real time). A mechanical
  instability would sweep at about the speed of sound, ~3 km/s: some 10^13 times
  faster. So the sc lattice is not being undone by its own instability. Its loss is
  rate-limited by something slow (oxidation, atom supply, beam dose), and while it
  lasts it behaves as locally stable, unlike sc-Ag in every model so far (02-12).
- **S3 shows no lattice at all** at this resolution (only noise near 0.6 nm), so it
  cannot be analysed from the published file.

Limits: maps are only as sharp as the window (~5 nm) and the 5 s block; drift within
a block blurs them; the 0.236 band cannot tell fcc Ag from Ag<sub>2</sub>O by spacing alone.

**Not a moire** (`spectrum.py S2 130 140 96`): the averaged spectrum of the S2 sc domain
(8.6 nm crop) has the 0.274/0.278 nm pair at 88 deg with strengths 1915 and 448 (times the
median); the next spot, 0.330 nm (near gamma-AgI (200), 0.325), is 75. A moire is weaker
than its parent lattices, and a square 0.275 nm moire of Ag on AgI needs fourth-order spots
(0.10, 0.16 nm) the camera cannot resolve. So the sc pattern is a real lattice image.
