# 05 Video analysis

**Question:** do the paper's own videos show the sc-Ag spacings?

    uv run experiments/05_video_analysis/frames.py [video_seconds ...]   # default 0 40
    uv run experiments/05_video_analysis/average.py [start end]          # default 20 60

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
- Open: the pair is 88.2 deg, not 90. Candidates: sc-Ag sheared at the interface, or
  drift shear during the frame.
- The videos are too downsampled (Nyquist 0.18 nm) to confirm the 0.20 nm (110) spot.
