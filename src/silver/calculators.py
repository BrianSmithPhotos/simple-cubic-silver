"""Pick the interatomic model once, so every experiment uses the same one."""

import os

from ase.calculators.emt import EMT


def make_calc():
    """CALC=emt (default) or CALC=mace. EMT is fast and crude and knows only
    metals. MACE-MPA-0 is a machine-learned potential fitted to ~12M DFT (PBE)
    calculations across the periodic table, so it also knows iodine.
    float64 keeps relaxations smooth."""
    if os.environ.get("CALC", "emt") == "mace":
        from mace.calculators import mace_mp  # slow import; only when needed

        return mace_mp(model="medium-mpa-0", device="cpu", default_dtype="float64")
    return EMT()
