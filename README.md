# simple-cubic-silver

Can simple-cubic (sc) silver exist, even briefly? Sakakibara et al. (Nano Lett. 2026,
doi 10.1021/acs.nanolett.6c03635) report sc-Ag forming in a TEM as the electron beam
breaks down gamma-AgI. This repo tests that claim with cheap simulations.

## Layout

    experiments/NN_name/   one question each: scripts + README (question, how to run, findings)
    src/silver/            shared code: calculator choice, paths, HRTEM simulation, 3D viewer
    julia/                 Julia environment for the DFT runs (DFTK.jl)
    writeup/               summary of all experiments, with figures (writeup/figures.py)
    results/               generated output, gitignored, one folder per experiment
    references/            paper's Supporting Information, gitignored, download it yourself

Run everything from the repo root with `uv run experiments/...`.

A plain-language summary with figures is in [writeup/](writeup).

## Experiments

| # | Question | Finding |
|---|---|---|
| [01](experiments/01_bulk_phases) | How much less stable is sc-Ag than fcc? | +0.33 eV/atom (MACE, DFT and the paper agree) |
| [02](experiments/02_sc_stability) | Does sc-Ag survive a small shake? | No, it collapses to close packing (coordination 6 -> 12) |
| [03](experiments/03_agi_interface) | Does contact with gamma-AgI hold sc-Ag in place? | Not in a simple (001) sandwich |
| [04](experiments/04_hrtem_simulation) | What would sc-Ag and fcc-Ag look like in HRTEM? | sc: 0.275 nm square; fcc [001]: 0.204 nm |
| [05](experiments/05_video_analysis) | Do the paper's videos show the sc spacings? | Spacing matches sc, not fcc or beta-AgI; lattice ~2 deg off square, not drift |
| [06](experiments/06_fcc_impostor) | Can fcc Ag fake the sc pattern? | Yes, via odd layers or steps, but 5% larger (0.289 nm) |
| [07](experiments/07_trigonal_shear) | Is the 2 deg distortion a shear of sc-Ag? | The angle fits; sc is unstable to it; free sc collapses another way |
| [08](experiments/08_heated_md) | How does sc-Ag collapse at 300 K, free or on AgI? | In ~1-2 ps, by shuffles; AgI contact barely slows it |
| [09](experiments/09_phonons) | Which motions make sc-Ag unstable? | Short-wave shuffles (0.08 ps), far stronger than the long-wave shear |
| [10](experiments/10_strain) | Can strain stabilise sc-Ag? | No: compression worsens it; +15% tension would be needed |
| [11](experiments/11_iodine) | Can I, O or C in the cube centres or faces hold it? | Only at high filling, which swells and distorts the lattice |
| [12](experiments/12_electrons) | Can beam charging or hot electrons hold it? (DFT) | No; DFT matches MACE's instability to 0.02 meV |
| [13](experiments/13_lookalikes) | Could another known phase make the square pattern? | No: none of Ag, Ag<sub>2</sub>O or AgI gives the 0.276-0.279 nm pair |
| [14](experiments/14_boundary) | How do sc regions grow and vanish in the videos? | Boundaries crawl at ~0.1 nm/s: it is locally stable, lost to slow chemistry |
| [15](experiments/15_cap) | Does an fcc particle hold an sc cap, as in Video S1? | No: the cap collapses in 0.2-0.4 ps, same as a free island |
| [16](experiments/16_surface_iodine) | Does an iodine layer on its faces hold a thin sc film? | No: films collapse in 0.2-0.4 ps with or without it |
| [17](experiments/17_depleted_agi) | Does gamma-AgI losing iodine pass through sc silver? | No: the silver close-packs at every stage, then shrinks to fcc |
| [18](experiments/18_film_on_agi) | Does gamma-AgI underneath hold a thin sc film? | No: films close-pack even at 0 K, as in vacuum |
| [19](experiments/19_surface_species) | Does OH, water or a carbon sheet hold a thin sc film? | No: every film close-packs even at 0 K |

`CALC=emt` (default) is fast and crude and knows only metals. `CALC=mace` uses the
MACE-MPA-0 machine-learned potential (downloads once, cached in ~/.cache/mace).

## Where it stands

Bulk sc-Ag is unstable (01, 02, 07), and simple AgI contact did not stabilise it (03).
But the paper's own video shows a lattice whose spacing matches sc-Ag and rules out the
fcc and beta-AgI look-alikes (05, 06). It is ~2 deg off square: a uniform, slowly growing
shear that sc-Ag in our model does not show: at 300 K it collapses within picoseconds,
free or on gamma-AgI (07, 08). Every unstable motion grows in picoseconds (09), so the
video's slow drift looks like a stabilised lattice being bent by a slowly changing load,
not an instability. What stabilises it is the open question: not strain (10), not I, O or C
in the cube centres or faces (11), not iodine on its surfaces (16), not iodine loss from gamma-AgI (17), not a gamma-AgI substrate (18), not OH, water or carbon (19), not beam charging or hot electrons (12, DFT), and no known
Ag, Ag<sub>2</sub>O, AgO or AgI phase fakes the pattern (13), and an fcc substrate does not hold an sc cap (15). In the videos its boundaries crawl at
~0.1 nm/s (14): it is locally stable and lost to slow chemistry, not to an instability.

## Next steps

1. What could lift the M-point shuffle by >8 meV? Ruled out: strain (10), I, O or C at
   cube centres or faces (11), iodine surface layers (16), iodine loss (17), an AgI substrate (18), OH, water and graphene (19), charging and hot electrons (12). Known Ag, Ag<sub>2</sub>O, AgO and AgI
   phases cannot fake the pattern (13). Not a moire: the video sc spots are 25x stronger than any other. Open: other oxides (Ag<sub>3</sub>O<sub>4</sub>, Ag<sub>2</sub>O<sub>3</sub>), amorphous carbon, or a beam-driven steady state.
2. DFT (Julia, DFTK) of the trigonal path near 90 deg, to check MACE's curvature
   (12 already shows DFT and MACE agree on the M shuffle).
3. Explain the 0.5-1% inequality of the video pair: interface strain on top of the shear?
4. The 0.3388 and 0.3852 nm spots belong to the Ag<sub>2</sub>O-like product (14); pin down its
   grains; the separate 0.2669 nm spot is still unexplained. Video S3 has no
   resolvable lattice (14).
