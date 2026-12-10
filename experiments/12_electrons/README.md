# 12 Electrons

**Question:** could the electron beam change how silver's electrons bond, enough to make
sc-Ag a local minimum? Two routes: extra or missing electrons (charging), and hot
electrons (beam-excited, lattice still cold). Needs DFT: MACE has no electrons.

    CALC=mace uv run experiments/12_electrons/frozen_mace.py                         # reference
    julia --project=julia -t auto experiments/12_electrons/frozen.jl baseline|charge|hot

The softest phonon (experiment 09, M point) moves columns of atoms along z in a
checkerboard. A 2-atom cell holds it exactly; its energy curvature gives the phonon.
DFT: PBE, PseudoDojo, Ecut 41 Ha, k 9 x 9 x 13. Charged cells sit in a uniform
neutralising background; hot electrons use Fermi-Dirac occupations and the free energy.

| condition | M phonon (meV, negative = unstable) |
|---|---|
| MACE / experiment 09 | -8.07 / -8.07 |
| DFT baseline | -8.09 |
| electrons at 1000 / 3000 / 6000 / 10000 K | -8.09 / -8.18 / -8.25 / -8.41 |
| -1.0 / -0.5 electrons per atom | -7.85 / -9.98 |
| +0.5 / +1.0 electrons per atom | -7.43 / -11.17 |

**Findings:**

- DFT and MACE agree on the instability to 0.02 meV, so the MACE results in 08-11 stand.
- Hot electrons make sc-Ag slightly *less* stable, not more.
- Charge does not stabilise it even at +-1 electron per atom, about 1000x more than beam
  charging could add. (The 0.5 e/atom steps are coarse; the uneven trend is not explored.)
- So neither beam route makes plain silver sc. If sc-Ag is real, something other than
  silver itself, or a non-equilibrium effect beyond these models, must hold it.
