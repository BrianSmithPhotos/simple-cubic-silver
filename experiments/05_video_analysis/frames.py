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
from scipy.ndimage import maximum_filter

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


def spectrum(frame: np.ndarray, px: float, pad: int = 8):
    """Windowed, zero-padded power spectrum of the crop -> (power, k, angle deg).

    Padding adds no information, but it samples the spectrum more finely, so a
    spot's peak can be located to a fraction of one native FFT pixel (~2% in d
    at 0.28 nm)."""
    crop = frame[CROP]
    size = crop.shape[0]
    crop = (crop - crop.mean()) * np.outer(np.hanning(size), np.hanning(size))  # stops edge leakage
    nfft = size * pad
    power = np.abs(np.fft.fftshift(np.fft.fft2(crop, s=(nfft, nfft)))) ** 2
    f = np.fft.fftshift(np.fft.fftfreq(nfft, px))
    ky, kx = np.meshgrid(f, f, indexing="ij")
    return power, np.hypot(kx, ky), np.degrees(np.arctan2(ky, kx)) % 180


def peaks(power: np.ndarray, k: np.ndarray, angle: np.ndarray, n: int = 6, pad: int = 8):
    """Strongest spots in the d ring: [(d nm, angle deg, power / median background)]."""
    ring = (k > 1 / D_RANGE[1]) & (k < 1 / D_RANGE[0])
    background = np.median(power[ring])
    power = np.where(ring, power, 0)
    # A spot is a local maximum over about one native FFT pixel in every direction.
    is_peak = (power == maximum_filter(power, size=2 * pad + 1)) & (power > 0)
    found: list[tuple[float, float, float]] = []
    for i in sorted(np.flatnonzero(is_peak), key=lambda i: -power.flat[i]):
        d, ang = 1 / k.flat[i], angle.flat[i]
        if any(abs(ang - a) < 1 and abs(d - d2) < 0.005 for d2, a, _ in found):
            continue  # the Friedel mate (-k) of a spot already found
        found.append((d, ang, power.flat[i] / background))
        if len(found) == n:
            break
    return found


def spots(frame: np.ndarray, px: float, n: int = 6):
    """Strongest spots of one frame."""
    return peaks(*spectrum(frame, px), n=n)


# Predicted ratios d(0.28 nm spot) / d(gamma-AgI 200). Both spots are in the same
# frame, so the scale-bar calibration cancels.
AGI_200 = 0.32498  # nm, a = 6.4995 A
PREDICTED = {"sc-Ag (100), a=2.745": 0.2745 / AGI_200, "fcc-Ag (110) impostor": 0.28892 / AGI_200}


def strongest(found, lo: float, hi: float):
    """Strongest spot with lo < d < hi, or None."""
    return next((s for s in found if lo < s[0] < hi), None)


def main(times: list[float]):
    print("predicted ratio: " + ", ".join(f"{k} {v:.3f}" for k, v in PREDICTED.items()))
    for t in times:
        frame = extract(t)
        px = scale_bar_nm_per_px(frame)
        found = spots(frame, px, n=12)
        ref, sq = strongest(found, 0.31, 0.34), strongest(found, 0.265, 0.30)
        print(f"video {t:g} s (real {2 * t:g} s), {px:.4f} nm/px:")
        for d, ang, snr in found[:6]:
            print(f"   d = {d:.4f} nm  angle {ang:5.1f} deg  {snr:7.1f}x background")
        if ref and sq:
            print(f"   ratio {sq[0]:.4f} / {ref[0]:.4f} = {sq[0] / ref[0]:.3f}")


if __name__ == "__main__":
    main([float(a) for a in sys.argv[1:]] or [0, 40])
