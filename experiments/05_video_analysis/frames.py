"""Measure lattice spacings in frames of the paper's TEM videos.

Usage: uv run experiments/05_video_analysis/frames.py [video_seconds ...]     (default: 0 40)

Video S2 (references/nl6c03635_si_003.mp4) plays at 2x, so video 40 s is the
80 s frame of Figure S8. Pixel size comes from the 5 nm scale bar. The videos
are downsampled to ~0.09 nm/px, so spacings below ~0.18 nm (Nyquist) are
invisible here; the authors measured from full-resolution originals.
"""

import subprocess
import sys

import numpy as np
from PIL import Image

from silver.paths import REFERENCES, results_dir

VIDEO = REFERENCES / "nl6c03635_si_003.mp4"
CROP = (slice(120, 280), slice(90, 250))  # crystal interior: clear of edge, text, scale bar
D_RANGE = (0.19, 0.5)  # nm; search ring between Nyquist and background


def extract(seconds: float) -> np.ndarray:
    """Grab one frame with ffmpeg; return it as a float greyscale array."""
    path = results_dir(__file__) / f"S2_video{seconds:g}s.png"
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-ss", str(seconds), "-i", str(VIDEO),
                    "-frames:v", "1", str(path)], check=True)
    return np.asarray(Image.open(path).convert("L")).astype(float)


def scale_bar_nm_per_px(frame: np.ndarray, bar_nm: float = 5.0) -> float:
    """Longest run of near-white pixels in the bottom-right corner is the bar."""
    longest = 0
    for row in frame[330:, 200:] > 240:
        edges = np.flatnonzero(np.diff(np.r_[0, row.astype(int), 0]))
        if len(edges):
            longest = max(longest, (edges[1::2] - edges[::2]).max())
    return bar_nm / longest


def spots(frame: np.ndarray, px: float, n: int = 6) -> list[tuple[float, float, float]]:
    """Strongest FFT spots in the d ring: (d nm, angle deg, power / median background)."""
    crop = frame[CROP]
    size = crop.shape[0]
    crop = (crop - crop.mean()) * np.outer(np.hanning(size), np.hanning(size))  # stops edge leakage
    power = np.abs(np.fft.fftshift(np.fft.fft2(crop))) ** 2
    f = np.fft.fftshift(np.fft.fftfreq(size, px))
    ky, kx = np.meshgrid(f, f, indexing="ij")
    k = np.hypot(kx, ky)
    ring = (k > 1 / D_RANGE[1]) & (k < 1 / D_RANGE[0])
    background = np.median(power[ring])
    power[~ring] = 0
    found: list[tuple[float, float, float]] = []
    for i in np.argsort(power, axis=None)[::-1][:400]:
        ki, ang = k.flat[i], np.degrees(np.arctan2(ky.flat[i], kx.flat[i])) % 180
        # skip neighbouring pixels of a spot already found (a window spreads each spot)
        if any(abs(1 / ki - d) < 0.02 and abs(ang - a) < 8 for d, a, _ in found):
            continue
        found.append((1 / ki, ang, power.flat[i] / background))
    return found[:n]


def main(times: list[float]):
    for t in times:
        frame = extract(t)
        px = scale_bar_nm_per_px(frame)
        print(f"video {t:g} s (real {2 * t:g} s), {px:.4f} nm/px:")
        for d, ang, snr in spots(frame, px):
            print(f"   d = {d:.3f} nm  angle {ang:5.1f} deg  {snr:7.1f}x background")


if __name__ == "__main__":
    main([float(a) for a in sys.argv[1:]] or [0, 40])
