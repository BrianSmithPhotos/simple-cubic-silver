# 13 Look-alike phases

Could a known phase, not sc-Ag, make the video's square pair (0.2760 + 0.2787 nm,
88.2 deg; experiment 05)?

    uv run experiments/13_lookalikes/lookalikes.py

Builds each candidate, lists its allowed reflections between 0.25 and 0.42 nm, and
looks for a pair within 1.5% of the video spacings and 2.5 deg of the angle. Structure
factors weight each atom by its atomic number: enough to tell allowed from forbidden.
Checks: fcc Ag (111) 0.236 nm, gamma-AgI (200) 0.3249 (video 0.3256), beta-AgI (002)
0.3755, Ag<sub>2</sub>O (111) 0.2734 all come out right, and sc-Ag finds its own (100)/(010).

| phase | allowed spots 0.25-0.42 nm | closest pair to the video's |
|---|---|---|
| sc-Ag (reference) | 0.2766 | (100)/(010) 0.2766 at 90.0 deg: match |
| fcc Ag | none | - |
| hcp Ag (2H) | 0.2502 | 0.2502 at 60 deg |
| Ag<sub>2</sub>O | 0.3349, 0.2734 | (111)/(11-1) 0.2734 at 70.5 deg |
| AgO (P2<sub>1</sub>/c) | 0.2953, 0.2790, 0.2768, 0.2708, 0.2623 | (200)/(-102) 0.2790/0.2708 at 79.9 deg, 8 deg off |
| alpha-AgI (I bcc) | 0.3585, 0.2535 | (200)/(020) 0.2535 at 90 deg, 9% small |
| beta-AgI | 0.3977, 0.3755, 0.3514, 0.2730 | (102)/(10-2) 0.2730 at 86.7 deg, 1-2% small |
| gamma-AgI | 0.3752, 0.3249 | (200)/(020) 0.3249 at 90 deg, 17% big |

**Findings:**

- No known Ag, Ag<sub>2</sub>O, AgO or AgI phase gives the pair. The nearest is beta-AgI (102)/(10-2),
  already ruled out in 05: it is 1-2% small, and its stronger spots are missing.
- So the square lattice the video shows is sc-Ag spacing, or something not on this list.
- The unexplained spots fit nothing well: 0.3388 nm is 1.2% from Ag<sub>2</sub>O (110), a weak,
  oxygen-only reflection; 0.3852 nm is 2.6% from the 0.3755 AgI spots.
- AgO (added later; cell a 5.85, b 3.48, c 5.50 A, beta 107.5; O placed by MACE, Ag-O within
  0.06 A of measured) has spots at the right spacings, but no pair nearer square than 80 deg.
  Its (200)/(-1-11) pair, 0.2790/0.2768 nm at 70.3 deg, fits the 70-deg product of 14 as
  well as Ag<sub>2</sub>O does; neither explains the 0.337/0.381 nm spots.
- Not covered: Ag<sub>3</sub>O<sub>4</sub>, Ag<sub>2</sub>O<sub>3</sub>, and double diffraction. A moire is ruled out in 14.
