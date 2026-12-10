# 05 Video analysis

**Question:** do the paper's own videos show the sc-Ag spacings?

    uv run experiments/05_video_analysis/frames.py [video_seconds ...]   # default 0 40
    uv run experiments/05_video_analysis/average.py [start end]          # default 20 60
    uv run experiments/05_video_analysis/drift.py [start end]            # default 20 80

Needs Video S2 (`references/nl6c03635_si_003.mp4`) and `ffmpeg`. The video plays at 2x,
so video 40 s is real 80 s (Figure S8). Pixel size, 0.089 nm/px, comes from the 5 nm
scale bar and is checked against gamma-AgI (200) at 0.325 nm.

**Findings:**

- A 0.28 nm spot with a near-perpendicular partner grows during the run.
- Same-frame ratio d(0.28 spot) / d(gamma-AgI 200), which cancels the scale calibration.
  Spot centres come from an 8x zero-padded FFT, validated on noisy synthetic fringes
  to 0.3% in d and 0.25% in ratio. From real 20 s to 160 s: 0.843-0.853.
  sc-Ag predicts 0.845; the fcc (110) impostor of experiment 06 predicts 0.889, so it is ruled out.
- The AgI spot measures 0.3247-0.3261 nm, so the scale bar is good to 0.3%.
- `average.py` averages 41 frames (video 20-60 s) so that only persistent spots remain
  (noise peaks ~8x). Above that: gamma-AgI (200) 0.3256 nm; the pair 0.2760 + 0.2787 nm,
  88.2 deg apart; a separate 0.2669 nm spot 2 deg from the partner, which single frames
  confused with it; and unexplained spots at 0.3388 and 0.3852 nm.
- beta-AgI is not supported. If the pair were its (102)/(10-2), its usually stronger
  (002), (100) and (101) spots would appear at 70, 160 and 8/132 deg. None do.
- Drift is ruled out (`drift.py`). The pair angle is 88.13 +/- 0.34 deg across 30 two-second
  windows and does not follow drift speed (correlation +0.04, drift 0-0.87 px/frame).
  Drift is also ~40x too small: at most ~0.04 deg of rolling-shutter shear.
- Non-square video pixels do not explain it cleanly. A 4% vertical correction squares the
  pair but makes its two spacings more unequal (1.7% instead of 1.0%).
- Open: the lattice itself is ~2 deg off square, slowly going from ~88.6 to ~87.4 deg.
  One untested hypothesis: a rhombohedral shear (alpha = 88 or 92 deg), the start of the
  sc -> fcc (or sc -> bcc) trigonal path, puts the pair at 88.1 deg.
- The videos are too downsampled (Nyquist 0.18 nm) to confirm the 0.20 nm (110) spot.
