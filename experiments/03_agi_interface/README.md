# 03 AgI interface

**Question:** can epitaxial contact with gamma-AgI (zincblende) hold an sc-Ag film in place?

    CALC=mace uv run experiments/03_agi_interface/agi.py         # gamma-AgI lattice constant
    CALC=mace uv run experiments/03_agi_interface/interface.py   # sandwich vs vacuum control

Matching: 3 x (a_AgI / sqrt 2) = 14.08 A against 5 x 2.766 = 13.83 A (1.8% strain).

**Findings:** MACE gives a = 6.637 A (experiment 6.4995). The sc film collapses both
in the AgI(001) sandwich and in vacuum. The paper's own MD agrees, so "stabilised by
contact" is not confirmed by this simple geometry.
