"""Strongest spots in the averaged power spectrum of one phase's region of a video.

Usage: uv run experiments/14_boundary/spectrum.py S1|S2 T0 T1 CROP_PX [sc|pair70|band236]

Finds the windows phase_map.py classes as the chosen phase over T0-T1 s, crops CROP_PX
around their centre and lists the 18 strongest peaks between 0.19 and 0.8 nm. A moire
would show its two parent lattices' spots too, as strong as or stronger than its own.
"""

import sys

import numpy as np
from scipy.ndimage import maximum_filter

from phase_map import FPS, STEP, VIDEOS, WINDOW, classify, read_video, score_maps


def main():
    name, t0, t1, size = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    kind = sys.argv[5] if len(sys.argv) > 5 else "sc"
    px = VIDEOS[name][1]
    frames = read_video(name)[int(t0 * FPS):int(t1 * FPS)].astype(float)
    found = classify(score_maps(frames, px))[kind]
    r, c = np.argwhere(found).mean(axis=0) * STEP + WINDOW / 2
    r0, c0 = int(r - size / 2), int(c - size / 2)
    print(f"{name} {t0}-{t1} s: {found.sum()} {kind} windows, centre row {r:.0f} col {c:.0f}, "
          f"crop {size} px = {size * px:.1f} nm")
    taper = np.outer(np.hanning(size), np.hanning(size))  # stops edge leakage
    crops = frames[:, r0:r0 + size, c0:c0 + size]
    crops = (crops - crops.mean(axis=(1, 2), keepdims=True)) * taper
    p = np.fft.fftshift((np.abs(np.fft.fft2(crops)) ** 2).sum(axis=0))
    f = np.fft.fftshift(np.fft.fftfreq(size, px))
    fy, fx = np.meshgrid(f, f, indexing="ij")
    k = np.hypot(fx, fy)
    d = np.divide(1, k, out=np.full_like(k, np.inf), where=k > 0)
    angle = np.degrees(np.arctan2(-fy, fx)) % 180
    band = (d > 0.19) & (d < 0.8)
    background = np.median(p[band])
    peaks = (p == maximum_filter(p, size=5)) & band & (fy >= 0)  # one of each +-g pair
    rows = sorted(((p[i, j] / background, d[i, j], angle[i, j]) for i, j in np.argwhere(peaks)),
                  reverse=True)[:18]
    for strength, dd, a in rows:
        print(f"  d {dd:.4f} nm  angle {a:6.1f}  strength {strength:7.1f}")


if __name__ == "__main__":
    main()
