# Simple-cubic silver: what the simulations and the videos say

A summary of experiments 01-19 in this repo, which test the report of simple-cubic (sc)
silver by Sakakibara et al. (Nano Lett. 2026, doi 10.1021/acs.nanolett.6c03635).
Numbers in brackets are experiment folders. Figures are made by
`uv run writeup/figures.py` from the experiments' logs.

## In one paragraph

The videos do show a square lattice with the sc-Ag spacing (0.276-0.279 nm), and no
known Ag, Ag<sub>2</sub>O, AgO or AgI phase makes that pattern. But sc silver, on its own or
with every helper we tried, falls apart in about a picosecond at room temperature, and
as a thin film even at 0 K. In the videos the same lattice lasts a minute or more and its
boundaries creep at ~0.1 nm/s. Those two facts differ by about 10<sup>14</sup> in time.
Something we have not modelled is holding the lattice up.

![Lifetimes, simulation against video](figures/timescales.png)

## 1. The pattern is real and fits sc-Ag

- In Videos S1 and S2 the lattice gives two spots at 0.276 and 0.279 nm, about 88 deg
  apart: sc-Ag (a = 0.277 nm) seen down a cube axis, sheared ~2 deg (05, 07).
- fcc Ag has no reflection in this range. Faulted or stepped fcc can fake a square
  pattern, but 5% too large (0.289 nm) (06).
- A search of Ag (fcc, hcp), Ag<sub>2</sub>O, AgO and the alpha, beta and gamma forms of AgI finds
  no other pair at that spacing and angle. The closest, beta-AgI, is 0.273 nm at 86.7 deg;
  AgO has the spacings but no pair nearer square than 80 deg (13).
- It is not a moire of Ag on AgI. A square 0.275 nm moire needs fourth-order spots finer
  than the camera resolves, and in the S2 sc domain the pair is 25 times stronger than any
  other spot (14).

## 2. sc silver is unstable, fast

- sc-Ag sits 0.33 eV/atom above fcc, in MACE, in DFT and in the paper (01).
- Its phonons are unstable. The worst is a short-wave shuffle at the M point, -8.07 meV
  (DFT -8.09), which grows by a factor e every 0.08 ps (09, 12). Even the slowest
  unstable shear grows in ~2 ps.

![sc-Ag phonon dispersion](figures/phonons.png)

*Phonon energies of sc-Ag (MACE, 09). Below zero is unstable. The dip at M is the shuffle.*

- At 300 K every sc start turns into close packing within 1-2 ps: free, as a film, and on
  gamma-AgI (08).

![Coordination during MD](figures/collapse.png)

*Mean Ag coordination: 6 in sc, 12 in close packing. Films stop near 9 because their
surface atoms have fewer neighbours. AgI contact barely changes the curve.*

## 3. Nothing tried holds it

| Attempt | Result |
|---|---|
| gamma-AgI substrate (03, 08) | collapses as fast as without |
| Strain, -8% to +5% (10) | compression makes it worse; +15% tension would be needed |
| I, O or C at cube centres (11) | low filling collapses; high filling holds only as a swollen, skewed compound |
| O or C on cube faces (11) | same; and even 3 O in 64 Ag is past the video spacing |
| Iodine layer on both faces of a thin sc film (16) | collapses in 0.2-0.4 ps, as without it |
| gamma-AgI with 25-100% of its iodine removed (17) | silver close-packs at every stage, ends fcc |
| sc film on gamma-AgI(100), whole or half its iodine gone (18) | close-packs even at 0 K, as in vacuum |
| OH, water or graphene on a thin sc film (19) | close-packs even at 0 K |
| Beam charging, hot electrons, DFT (12) | the M shuffle stays unstable |
| An fcc particle under an sc cap, as in S1 (15) | cap collapses in 0.2-0.4 ps, no slower than a free island |

![Filler sites](figures/sites.png)

![Lattice constant with fillers](figures/fillers.png)

*Fillers on ideal sites push the lattice up. Only small amounts at cube centres stay in
the video's band (yellow), and those collapse in MD.*

## 4. What the videos show over time

Window-by-window Fourier analysis of the videos sorts each 5 nm patch as sc, as an
Ag<sub>2</sub>O-like lattice, or as the later product (14). No frames are reproduced here.

![Video S2 over time](figures/video_s2.png)

- In S2, sc appears as small patches, then grows from two seeds into one domain
  (~230-290 s real time), then gives way to the product with 0.236, 0.337 and 0.381 nm
  spots; 0.337 nm is Ag<sub>2</sub>O (110) within 1%. Half the domain converts within one 10 s
  block, then a fairly straight boundary moves on slowly.
- In S1 a 3-5 nm sc cap sits on an fcc particle, ~2 deg off square as in S2. The fcc
  grows into it from inside the particle, and it is gone by ~70 s.
- Boundaries move at ~0.1 nm/s, one atomic row every few seconds. That is the pace of
  slow chemistry, such as oxidation or iodine loss, not of a mechanical instability,
  which would sweep through at sound speed.
- Video S3 shows no resolvable lattice.

## What this suggests

The lattice in the videos is locally stable, and is lost to slow chemistry at its edges.
Pure sc silver cannot do that, so the lattice is probably not pure silver, or is held by
something these models leave out. Untested ideas:

- A rarer oxide: Ag<sub>3</sub>O<sub>4</sub> or Ag<sub>2</sub>O<sub>3</sub>.
- Amorphous carbon contamination (19 tried only graphene).
- A beam-driven steady state that rebuilds the lattice faster than it collapses.
- The paper's methods (not yet read) may say what else is on the grid.

## Limits

- Most work uses MACE-MPA-0, a machine-learned potential. DFT (DFTK) checked the key
  number, the M instability, and agreed to 0.02 meV (12).
- Cells are small (64 to ~510 atoms) and runs are short (picoseconds). Fillers were placed
  at random, one arrangement each. Later screens (18, 19) relax at 0 K only: a looser
  force tolerance than 0.01 eV/A can leave sc looking stable.
- Video analysis uses the compressed SI videos. Spacings are good to about 1%.
