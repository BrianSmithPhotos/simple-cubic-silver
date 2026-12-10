# 01 Bulk phases

**Question:** how far above fcc does sc-Ag sit in energy?

    uv run experiments/01_bulk_phases/phases.py               # EMT, seconds
    CALC=mace uv run experiments/01_bulk_phases/phases.py     # MACE-MPA-0
    julia --project=julia -t auto experiments/01_bulk_phases/phases.jl   # DFT (PBE), DFTK.jl

The first Julia run precompiles DFTK (~6 min). `QUICK=1` runs one cheap calculation.

**Findings** (sc relative to fcc):

| Method | sc a (A) | dE (eV/atom) |
|---|---|---|
| EMT | 2.751 | +0.358 |
| MACE-MPA-0 | 2.766 | +0.329 |
| DFTK, PBE | 2.756 | +0.331 |
| Paper, VASP | 2.745 | +0.330 |
