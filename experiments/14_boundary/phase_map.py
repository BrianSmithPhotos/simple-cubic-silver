"""Map where the sc-Ag and fcc-Ag lattices are, frame block by frame block.

Usage: uv run experiments/14_boundary/phase_map.py VIDEO [BLOCK_S]   # VIDEO: S1, S2 or S3

A window slides over the frame. In each window the power spectrum is averaged over
BLOCK_S seconds of video (default 5): a lattice that persists adds up, while
single-frame noise (peaks up to ~100x background in a small window) averages away.
Score = strongest pixel in a spacing band / median of the whole ring of spacings.
Clean vacuum scores below 7, so THRESHOLD 20 is well clear of noise.

The 0.265-0.290 nm band holds sc-Ag (100) but also Ag2O (111), 0.273 nm, so a window
is called sc only if it has two spots in the band 80-100 deg apart; Ag2O (111) pairs
sit near 70 deg. The 0.228-0.245 nm band (fcc Ag (111), the only fcc spot above the
~0.22 nm Nyquist limit) also holds Ag2O (200) and gamma-AgI (220): it is reported,
but not assigned to any one phase.
"""

import subprocess
import sys

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from PIL import Image

from silver.paths import REFERENCES, results_dir

# file, nm per pixel from the scale bar (bar nm / bar px), frames per video second
VIDEOS = {
    "S1": ("nl6c03635_si_002.mp4", 10 / 88),
    "S2": ("nl6c03635_si_003.mp4", 5 / 56),
    "S3": ("nl6c03635_si_004.mp4", 5 / 45),
}
FPS = 10
WINDOW = 48  # px, ~5 nm: a few dozen 0.28 nm fringes, small enough to see a boundary
STEP = 8  # px between window centres
BANDS = {"sc": (0.265, 0.290), "fcc": (0.228, 0.245)}  # nm
RING = (0.22, 0.50)  # nm, background reference
THRESHOLD = 20.0
# Burned-in text, as (top, bottom, left, right) fractions of the frame: windows that
# touch it are dropped, since its sharp edges score like a lattice.
TEXT_BOXES = ((0.0, 0.12, 0.0, 0.5), (0.85, 1.0, 0.6, 1.0))


def read_video(name: str) -> np.ndarray:
    """All frames as uint8 greyscale, shape (n, h, w)."""
    path = REFERENCES / VIDEOS[name][0]
    probe = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries",
                            "stream=width,height", "-of", "csv=p=0", str(path)],
                           capture_output=True, text=True, check=True)
    w, h = map(int, probe.stdout.strip().split(","))
    raw = subprocess.run(["ffmpeg", "-v", "error", "-i", str(path), "-f", "rawvideo",
                          "-pix_fmt", "gray", "-"], capture_output=True, check=True).stdout
    return np.frombuffer(raw, np.uint8).reshape(-1, h, w)


def band_masks(px: float):
    """Boolean masks over the (unshifted) FFT grid for each band and the ring."""
    f = np.fft.fftfreq(WINDOW, px)
    k = np.hypot(*np.meshgrid(f, f, indexing="ij"))
    d = np.divide(1, k, out=np.full_like(k, np.inf), where=k > 0)
    masks = {b: (d > lo) & (d < hi) for b, (lo, hi) in BANDS.items()}
    fy, fx = np.meshgrid(f, f, indexing="ij")
    return masks, (d > RING[0]) & (d < RING[1]), np.degrees(np.arctan2(fy, fx)) % 180


def clear_of_text(shape: tuple[int, int]) -> np.ndarray:
    """Per-window mask, False where a window overlaps burned-in text."""
    h, w = shape
    rows = np.arange(0, h - WINDOW + 1, STEP)
    cols = np.arange(0, w - WINDOW + 1, STEP)
    ok = np.ones((len(rows), len(cols)), bool)
    for top, bottom, left, right in TEXT_BOXES:
        hit_r = (rows + WINDOW > top * h) & (rows < bottom * h)
        hit_c = (cols + WINDOW > left * w) & (cols < right * w)
        ok &= ~np.outer(hit_r, hit_c)
    return ok


def pair_angle(power: np.ndarray, mask: np.ndarray, angle: np.ndarray, background) -> np.ndarray:
    """Angle (deg, 0-90) between the two strongest spots in a band, per window; NaN if
    the second spot is below THRESHOLD. Spots closer than 15 deg count as one."""
    band = np.where(mask, power, 0)
    first = band.reshape(*band.shape[:2], -1).argmax(axis=-1)
    a1 = angle.ravel()[first]
    sep = np.abs(angle[None, None] - a1[..., None, None])
    sep = np.minimum(sep, 180 - sep)
    second = np.where(sep > 15, band, 0).reshape(*band.shape[:2], -1)
    a2 = angle.ravel()[second.argmax(axis=-1)]
    between = np.abs(a1 - a2)
    between = np.minimum(between, 180 - between)
    return np.where(second.max(axis=-1) / background > THRESHOLD, between, np.nan)


def score_maps(block: np.ndarray, px: float) -> dict[str, np.ndarray]:
    """Per-window maps for one block of frames, each (rows, cols): band scores and
    the angle between the two strongest spots of the sc band."""
    taper = np.outer(np.hanning(WINDOW), np.hanning(WINDOW))  # stops edge leakage
    power = 0
    for frame in block.astype(float):
        win = sliding_window_view(frame, (WINDOW, WINDOW))[::STEP, ::STEP]
        win = (win - win.mean(axis=(-1, -2), keepdims=True)) * taper
        power = power + np.abs(np.fft.fft2(win)) ** 2
    masks, ring, angle = band_masks(px)
    background = np.median(power[..., ring], axis=-1)
    maps = {b: power[..., m].max(axis=-1) / background for b, m in masks.items()}
    maps["sc_angle"] = pair_angle(power, masks["sc"], angle, background)
    ok = clear_of_text(block.shape[1:])
    return {k: np.where(ok, v, np.nan) for k, v in maps.items()}


def classify(maps: dict) -> dict[str, np.ndarray]:
    """Boolean window maps: sc pair (~90 deg), 70-deg pair (Ag2O-like), 0.236 band."""
    a = maps["sc_angle"]
    return {"sc": (a > 80) & (a <= 90), "pair70": (a > 60) & (a <= 80),
            "band236": maps["fcc"] > THRESHOLD}


def overlay(frame: np.ndarray, classes: dict) -> Image.Image:
    """Frame in grey; sc windows red, 70-deg pairs green, 0.236 nm band blue."""
    rgb = np.repeat(frame[..., None], 3, axis=-1).astype(float)
    for name, channel in (("sc", 0), ("pair70", 1), ("band236", 2)):
        for r, c in zip(*np.nonzero(classes[name])):
            y, x = r * STEP + WINDOW // 2, c * STEP + WINDOW // 2
            rgb[y - STEP // 2:y + STEP // 2, x - STEP // 2:x + STEP // 2, channel] = 255
    return Image.fromarray(rgb.clip(0, 255).astype(np.uint8))


def main(name: str, block_s: float = 5.0):
    frames = read_video(name)
    px = VIDEOS[name][1]
    n = int(block_s * FPS)
    out = results_dir(__file__)
    print(f"{name}: {len(frames)} frames, {px:.4f} nm/px, blocks of {n} frames,"
          f" windows {WINDOW} px ({WINDOW * px:.1f} nm), threshold {THRESHOLD:g}")
    print("windows per block: sc = 0.276 nm pair at 80-90 deg; 70deg = same band, 60-80 deg;"
          " 0.236 = fcc (111) band (or Ag2O, AgI)")
    print("video t(s)    sc  70deg  0.236")
    for start in range(0, len(frames) - n + 1, n):
        block = frames[start:start + n]
        classes = classify(score_maps(block, px))
        t = start / FPS
        print(f"{t:9.0f}  {classes['sc'].sum():4d}  {classes['pair70'].sum():5d}"
              f"  {classes['band236'].sum():5d}", flush=True)
        overlay(block.mean(axis=0), classes).save(out / f"{name}_{t:04.0f}s.png")


if __name__ == "__main__":
    main(sys.argv[1], *(float(a) for a in sys.argv[2:]))
