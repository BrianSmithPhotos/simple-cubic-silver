"""Average the power spectra of many Video S2 frames, then list the spots.

Usage: uv run experiments/05_video_analysis/average.py [start end]   (video s, default 20 60)

Lattice spots stay in place from frame to frame and add up; speckle from noise
and amorphous material does not, so averaging separates weak real spots from noise.
The 0.28 nm pair holds its angle to within 1 degree from video 20 s to 60 s.
"""

import sys

import numpy as np

from frames import extract, peaks, scale_bar_nm_per_px, spectrum

# beta-AgI (wurtzite, a = 4.592, c = 7.510 A) seen down [010]: if the 0.28 nm pair
# were its (102)/(10-2) spots, these would sit at the given angle from the
# bisector of the pair's acute angle.
BETA_CHECKS = {"(002) 0.3755": 0.0, "(100) 0.3977": 90.0, "(101) 0.3514": 117.9, "(10-1) 0.3514": 62.1}


def main(start: int, end: int):
    frames = [extract(t) for t in range(start, end + 1)]
    px = scale_bar_nm_per_px(frames[0])
    specs = [spectrum(f, px) for f in frames]
    _, k, angle = specs[0]
    found = peaks(np.mean([s[0] for s in specs], axis=0), k, angle, n=40)
    floor = np.median([s for _, _, s in found[20:]])  # typical noise peak
    print(f"video {start}-{end} s, {len(frames)} frames averaged; noise peaks ~{floor:.0f}x")
    for d, a, s in found:
        if s > 2 * floor:
            print(f"   d = {d:.4f} nm @ {a:5.1f} deg  {s:7.1f}x")
    a1, a2 = sorted([a for d, a, _ in found if 0.27 < d < 0.285][:2])  # the two strongest: the sc-like pair
    bisector = (a1 + a2) / 2 if a2 - a1 < 90 else (a1 + a2) / 2 + 90
    print(f"pair angle {min(a2 - a1, 180 - a2 + a1):.1f} deg; beta-AgI would also put:")
    for name, offset in BETA_CHECKS.items():
        print(f"   {name} nm @ {(bisector + offset) % 180:5.1f} deg")


if __name__ == "__main__":
    main(*(map(int, sys.argv[1:3]) if len(sys.argv) > 2 else (20, 60)))
