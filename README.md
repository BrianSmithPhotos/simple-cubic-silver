# simple-cubic-silver

Playground for asking why silver prefers fcc, and whether simple-cubic Ag can survive.

    uv run phases.py                    # relaxed fcc / bcc / sc Ag energies
    uv run stability.py                 # shake sc Ag, watch it collapse
    CALC=mace uv run agi.py             # gamma-AgI lattice constant
    CALC=mace uv run interface.py       # sc Ag film: AgI sandwich vs vacuum control
    uv run visualize.py X.traj X.html   # animate any run in a browser

`CALC=emt` (default) is fast and rough and knows only metals. `CALC=mace` uses
the MACE-MPA-0 machine-learned potential (downloads ~ once, cached in ~/.cache/mace).

## Julia (DFT from first principles)

    cd julia && julia --project=. -t auto phases.jl   # fcc vs sc Ag with DFTK.jl (PBE)

First run precompiles DFTK (~6 min) and downloads PseudoDojo pseudopotentials.
`QUICK=1` runs one cheap calculation as a smoke test.

## References

`references/` (gitignored, download it yourself) holds the Supporting Information of Sakakibara et al., Nano Lett. 2026,
doi 10.1021/acs.nanolett.6c03635.
