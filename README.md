# simple-cubic-silver

Can simple-cubic (sc) silver exist, even briefly? Sakakibara et al. (Nano Lett. 2026,
doi 10.1021/acs.nanolett.6c03635) report sc-Ag forming in a TEM as the electron beam
breaks down gamma-AgI. This repo tests that claim with cheap simulations.

## Layout

    experiments/NN_name/   one question each: scripts + README (question, how to run, findings)
    src/silver/            shared code: calculator choice, paths, 3D viewer
    julia/                 Julia environment for the DFT runs (DFTK.jl)
    results/               generated output, gitignored, one folder per experiment
    references/            paper's Supporting Information, gitignored, download it yourself

Run everything from the repo root with `uv run experiments/...`.

## Experiments

| # | Question | Finding |
|---|---|---|
| [01](experiments/01_bulk_phases) | How much less stable is sc-Ag than fcc? | +0.33 eV/atom (MACE, DFT and the paper agree) |
| [02](experiments/02_sc_stability) | Does sc-Ag survive a small shake? | No, it collapses towards close packing |
| [03](experiments/03_agi_interface) | Does contact with gamma-AgI hold sc-Ag in place? | Not in a simple (001) sandwich |
| [04](experiments/04_hrtem_simulation) | What would sc-Ag and fcc-Ag look like in HRTEM? | sc: 0.275 nm square; fcc [001]: 0.204 nm |
| [05](experiments/05_video_analysis) | Do the paper's videos show the sc spacings? | Spacing matches sc, not fcc or beta-AgI; lattice ~2 deg off square, not drift |
| [06](experiments/06_fcc_impostor) | Can fcc Ag fake the sc pattern? | Yes, via odd layers or steps, but 5% larger (0.289 nm) |

`CALC=emt` (default) is fast and crude and knows only metals. `CALC=mace` uses the
MACE-MPA-0 machine-learned potential (downloads once, cached in ~/.cache/mace).
