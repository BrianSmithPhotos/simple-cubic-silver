# 10 Strain

**Question:** can strain stabilise sc-Ag, either squeezing it from all sides (hydrostatic)
or holding it in-plane like a substrate (biaxial)?

    CALC=mace uv run experiments/10_strain/strain.py     # ~1 min

For each strain, the softest phonon on a q grid over the whole zone (`silver.phonons`).
Biaxial: two edges set, the third relaxed to zero stress. P is mean stress, + = compressive.

| strain | -8% | -5% | -3% | -1% | 0 | +1% | +3% | +5% |
|---|---|---|---|---|---|---|---|---|
| hydrostatic P (GPa) | 32.0 | 15.2 | 7.4 | 2.0 | 0 | -1.6 | -4.0 | -5.6 |
| hydrostatic softest (meV) | -14.3 | -11.3 | -10.1 | -8.7 | -8.1 | -7.5 | -6.3 | -5.3 |
| biaxial softest (meV) | -14.4 | -11.7 | -10.1 | -8.7 | -8.1 | -7.8 | -7.3 | -6.9 |

**Findings (MACE):**

- No strain stabilises sc-Ag. Compression makes it worse. Tension helps a little, but even
  +5% (5.6 GPa of tension) leaves -5.3 meV. A straight-line extrapolation reaches zero near +15%.
- The softest mode stays at a zone-edge M point (a short-wave shuffle) throughout.
- The video spacing (0.276-0.279 nm vs 0.2766 relaxed) allows at most ~1% strain.
  Strain alone is ruled out.
