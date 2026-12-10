"""Figures for the write-up, from the experiments' logs and README tables.

Usage: uv run writeup/figures.py

Reads logs in results/ (gitignored: rerun the experiments to recreate them) and writes
PNGs to writeup/figures/, which are committed. No video frames are drawn: the videos
are the paper's copyrighted SI, so only numbers measured from them are plotted.
"""

import re
import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = Path(__file__).parent / "figures"

# Reference categorical palette (dataviz skill), fixed order; text inks.
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
VIDEO_A = (2.76, 2.79)  # A, sc spacing measured in Video S1/S2 (experiment 05)

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "lines.linewidth": 2, "legend.frameon": False, "figure.dpi": 200,
})


def table(log: Path, columns: int) -> np.ndarray:
    """Numeric rows of a run log: lines that start with a time and have enough columns."""
    rows = [line.split() for line in log.read_text().splitlines()]
    return np.array([[float(x) for x in r[:columns]] for r in rows
                     if len(r) >= columns and re.fullmatch(r"\d+\.\d\d", r[0])])


def save(fig, name: str):
    fig.savefig(OUT / name, bbox_inches="tight")
    plt.close(fig)
    print("wrote", OUT / name)


def collapse():
    """Coordination against time: every sc start goes from 6 toward 12 in picoseconds."""
    runs = [  # label, log, number of columns, CN column, colour
        ("free sc-Ag (08/11)", RESULTS / "11_iodine/run_0.log", 7, 5, BLUE),
        ("sc-Ag film, no AgI (08)", RESULTS / "08_heated_md/control.log", 4, 1, ORANGE),
        ("sc-Ag film on gamma-AgI (08)", RESULTS / "08_heated_md/sandwich.log", 4, 1, AQUA),
        ("+ O on 1/32 of faces (11)", RESULTS / "11_iodine/face_O_0.03125.log", 7, 5, MAGENTA),
    ]
    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    for label, log, ncol, col, colour in runs:
        d = table(log, ncol)
        ax.plot(d[:, 0], d[:, col], color=colour, label=label)
    for y, text in ((6, "sc (6)"), (12, "close-packed (12)")):
        ax.axhline(y, color=INK2, lw=1, ls="--")
        ax.text(5, y + 0.15, text, color=INK2, ha="right", va="bottom", fontsize=8)
    ax.set(xlabel="time at 300 K (ps)", ylabel="mean Ag coordination", xlim=(0, 5), ylim=(5, 12.8),
           title="Ag coordination during 300 K MD (MACE)")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 0.15), fontsize=8)
    save(fig, "collapse.png")


def fillers():
    """Best uniform lattice constant against filler atoms per Ag, from the run logs."""
    pattern = re.compile(r"^(\w+) (?:(face) )?fraction [\d.]+: (\S+), best a = ([\d.]+)")
    points = {}
    for log in sorted((RESULTS / "11_iodine").glob("*.log")):
        for line in log.read_text().splitlines():
            m = pattern.match(line)
            if m:
                element, face, formula, a = m.groups()
                element = {"iodine": "I"}.get(element, element)
                n = re.search(element + r"(\d+)", formula.replace("Ag64", ""))
                per_ag = int(n.group(1)) / 64 if n else 0.0
                points.setdefault((element, "face" if face else "centre"), []).append((per_ag, float(a)))
    style = {"I": BLUE, "O": ORANGE, "C": AQUA}
    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    ax.axhspan(*VIDEO_A, color=YELLOW, alpha=0.35, lw=0)
    ax.text(1.04, VIDEO_A[1] + 0.01, "video spacing", color=INK2, ha="right", va="bottom", fontsize=8)
    for (element, site), pts in sorted(points.items()):
        pts = sorted(set(pts) | {(0.0, 2.766)})
        x, y = np.array(pts).T
        ax.plot(x, y, color=style[element], ls="-" if site == "centre" else ":",
                marker="o" if site == "centre" else "s", ms=5, label=f"{element}, cube {site}s")
    ax.set(xlabel="filler atoms per Ag", ylabel="best lattice constant (A)", xlim=(-0.02, 1.05),
           title="sc lattice constant with fillers on ideal sites (MACE)")
    ax.legend(loc="upper left", fontsize=8)
    save(fig, "fillers.png")
    return points


def timescales():
    """How long sc lasts: picoseconds in every model, minutes in the videos (log scale).

    Ranges are the findings of the experiments' READMEs; video times are real time
    (video time x 2).
    """
    rows = [  # label, low (s), high (s), colour
        ("M-point shuffle grows, 1/e (09)", 0.08e-12, 0.08e-12, BLUE),
        ("sc cap on fcc particle (15)", 0.2e-12, 0.4e-12, BLUE),
        ("sc with I, O or C fillers (11)", 0.2e-12, 0.5e-12, BLUE),
        ("free sc-Ag; sc film on gamma-AgI (08)", 1e-12, 2e-12, BLUE),
        ("sc cap in Video S1 (14)", 10, 70, ORANGE),
        ("sc domains in Video S2 (14)", 40, 190, ORANGE),
    ]
    fig, ax = plt.subplots(figsize=(5.5, 2.6))
    for i, (label, lo, hi, colour) in enumerate(rows[::-1]):
        ax.plot([lo, hi], [i, i], color=colour, lw=6, solid_capstyle="round", marker="o", ms=6)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
    ax.set_xscale("log")
    ax.set_xlim(1e-14, 1e4)
    ax.set_xticks([1e-12, 1e-9, 1e-6, 1e-3, 1, 1e3], ["1 ps", "1 ns", "1 us", "1 ms", "1 s", "1000 s"])
    ax.grid(axis="y", visible=False)
    ax.annotate("", xy=(30, 2.5), xytext=(3e-12, 2.5), arrowprops={"arrowstyle": "<->", "color": INK2})
    ax.text(1e-5, 2.7, r"about $10^{14}$ times longer", color=INK2, ha="center", fontsize=8)
    ax.set(title="How long sc silver lasts: simulations against the videos")
    save(fig, "timescales.png")


def sites():
    """One sc cell with the two filler sites tried in experiment 11."""
    fig = plt.figure(figsize=(3.6, 3.2))
    ax = fig.add_subplot(projection="3d")
    corners = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)])
    for a in corners:
        for b in corners:
            if np.isclose(np.abs(a - b).sum(), 1) and tuple(a) < tuple(b):
                ax.plot(*zip(a, b), color=INK2, lw=1)
    faces = np.array([[0.5, 0.5, 0], [0.5, 0.5, 1], [0.5, 0, 0.5], [0.5, 1, 0.5], [0, 0.5, 0.5], [1, 0.5, 0.5]])
    ax.scatter(*corners.T, s=260, color="#9ea7b3", edgecolor=INK2, depthshade=False, label="Ag")
    ax.scatter(0.5, 0.5, 0.5, s=120, color=BLUE, depthshade=False, label="cube centre: 8 Ag at 2.40 A")
    ax.scatter(*faces.T, s=60, color=ORANGE, marker="s", depthshade=False, label="face centre: 4 Ag at 1.96 A")
    ax.set_axis_off()
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=18, azim=-60)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.12), fontsize=8)
    ax.set_title("sc Ag cell, a = 2.77 A, and filler sites")
    save(fig, "sites.png")


def video_s2():
    """Window counts per 5 s block of Video S2 (experiment 14), against real time."""
    d = table_video(RESULTS / "14_boundary/S2.log")
    t = 2 * (d[:, 0] + 2.5)  # block centre, real seconds
    fig, ax = plt.subplots(figsize=(5.5, 3.0))
    for col, label, colour in ((1, "square 0.276 nm pair (sc)", BLUE),
                               (2, "0.27 nm pair at 70 deg (Ag$_2$O-like)", AQUA),
                               (3, "0.236 nm band (product)", ORANGE)):
        ax.plot(t, d[:, col], color=colour, label=label)
    ax.set(xlabel="real time (s)", ylabel="windows of each kind",
           title="Lattices seen in Video S2, per 10 s (experiment 14)")
    ax.legend(loc="upper left", fontsize=8)
    save(fig, "video_s2.png")


def table_video(log: Path) -> np.ndarray:
    """Rows of phase_map output: block start (video s) and three window counts."""
    rows = [line.split() for line in log.read_text().splitlines()]
    return np.array([[float(x) for x in r] for r in rows if len(r) == 4 and r[0].isdigit()])


def phonons():
    """Experiment 09's dispersion plot, copied as is."""
    shutil.copy(RESULTS / "09_phonons/sc_phonons.png", OUT / "phonons.png")
    print("copied", OUT / "phonons.png")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    collapse()
    fillers()
    timescales()
    sites()
    phonons()
    if (RESULTS / "14_boundary/S2.log").exists():
        video_s2()
