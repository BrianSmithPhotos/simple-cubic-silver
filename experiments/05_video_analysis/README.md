# 05 Video analysis

**Question:** do the paper's own videos show the sc-Ag spacings?

    uv run experiments/05_video_analysis/frames.py [video_seconds ...]   # default 0 40

Needs Video S2 (`references/nl6c03635_si_003.mp4`) and `ffmpeg`. The video plays at 2x,
so video 40 s is real 80 s (Figure S8). Pixel size, 0.089 nm/px, comes from the 5 nm
scale bar and is checked against gamma-AgI (200) at 0.325 nm.

**Findings:** a 0.278 nm spot with a near-perpendicular partner, about 4x stronger
at real 80 s than at 0 s, so a square 0.28 nm lattice is growing. The videos are too
downsampled (Nyquist 0.18 nm) to confirm the 0.20 nm (110) spot.
