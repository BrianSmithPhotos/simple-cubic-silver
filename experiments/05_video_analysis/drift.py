"""Is the 88 deg pair angle a drift artifact? Track it against drift speed.

Usage: uv run experiments/05_video_analysis/drift.py [start end]   (video s, default 20 80)

A rolling-shutter camera reads rows one after another, so a drifting sample is
recorded sheared in proportion to drift speed. A drift artifact would therefore
make the angle follow the drift; a real distortion of the lattice would not.
"""

import subprocess
import sys

import numpy as np

from frames import VIDEO, peaks, spectrum

PX = 5 / 56  # nm/px, from the scale bar (frames.scale_bar_nm_per_px)
W, H = 328, 402
WINDOW = 20  # frames per window: 2 s of video
DRIFT_CROP = (slice(60, 330), slice(40, 300))  # whole particle, clear of text and scale bar


def read_frames(start: float, duration: float) -> np.ndarray:
    """All frames in the range, decoded by one ffmpeg call straight into memory."""
    raw = subprocess.run(["ffmpeg", "-v", "error", "-ss", str(start), "-t", str(duration), "-i", str(VIDEO),
                          "-f", "rawvideo", "-pix_fmt", "gray", "-"], capture_output=True, check=True).stdout
    return np.frombuffer(raw, np.uint8).reshape(-1, H, W).astype(float)


def shift_px(a: np.ndarray, b: np.ndarray) -> float:
    """Distance b moved relative to a (whole pixels), by phase correlation."""
    A, B = np.fft.fft2(a - a.mean()), np.fft.fft2(b - b.mean())
    r = np.fft.ifft2(A.conj() * B / (np.abs(A * B) + 1e-9)).real
    iy, ix = np.unravel_index(np.argmax(r), r.shape)
    ny, nx = r.shape
    return np.hypot((iy + ny / 2) % ny - ny / 2, (ix + nx / 2) % nx - nx / 2)


def pair_angle(window: np.ndarray) -> float | None:
    """Angle between the two 0.28 nm spots in the window's averaged spectrum.
    The d range excludes the separate 0.267 nm spot that sits 2 deg away."""
    specs = [spectrum(f, PX) for f in window]
    _, k, angle = specs[0]
    found = peaks(np.mean([s[0] for s in specs], axis=0), k, angle, n=30)
    a = next((s for s in found if 0.272 < s[0] < 0.29 and 100 < s[1] < 128), None)
    b = next((s for s in found if 0.272 < s[0] < 0.29 and 15 < s[1] < 40), None)
    return a[1] - b[1] if a and b else None


def main(start: float, end: float):
    frames = read_frames(start, end - start)
    rows = []
    print("video s  drift px/frame  pair angle deg")
    for w0 in range(0, len(frames) - WINDOW + 1, WINDOW):
        win = frames[w0:w0 + WINDOW]
        # shift over 5 frames, so whole-pixel resolution is 0.2 px/frame
        drift = np.mean([shift_px(win[i][DRIFT_CROP], win[i + 5][DRIFT_CROP]) / 5 for i in range(0, WINDOW - 5, 5)])
        angle = pair_angle(win)
        if angle is not None:
            rows.append((drift, angle))
            print(f"{start + w0 / 10:6.0f}  {drift:13.2f}  {angle:14.2f}")
    drift, angle = np.array(rows).T
    print(f"angle {angle.mean():.2f} +/- {angle.std():.2f} deg over {len(rows)} windows; "
          f"drift {drift.min():.2f}-{drift.max():.2f} px/frame; correlation {np.corrcoef(drift, angle)[0, 1]:+.2f}")


if __name__ == "__main__":
    main(*(map(float, sys.argv[1:3]) if len(sys.argv) > 2 else (20, 80)))
