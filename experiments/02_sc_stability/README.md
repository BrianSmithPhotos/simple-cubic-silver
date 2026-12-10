# 02 sc stability

**Question:** is bulk sc-Ag even a local minimum, or does it fall apart when shaken?

    uv run experiments/02_sc_stability/stability.py
    uv run python -m silver.visualize results/02_sc_stability/sc_relaxed.traj results/02_sc_stability/collapse.html

**Findings (EMT):** a 64-atom sc block rattled by 0.05 A collapses all the way to close
packing: coordination 6 -> 12, releasing 0.370 eV/atom. Bulk sc-Ag is mechanically
unstable, so something else must hold it.
