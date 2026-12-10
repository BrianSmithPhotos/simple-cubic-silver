# 05 Video analysis

**Question:** do the paper's own videos show the sc-Ag spacings?

    uv run experiments/05_video_analysis/frames.py [video_seconds ...]   # default 0 40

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
- Open: the two 0.28 nm spots are 86-88 deg apart, not 90 (validated precision 0.1 deg).
  beta-AgI (102)/(10-2) gives 0.273 nm at 86.7 deg. Sheared sc-Ag or drift shear
  during the frame are the other candidates.
- The videos are too downsampled (Nyquist 0.18 nm) to confirm the 0.20 nm (110) spot.
