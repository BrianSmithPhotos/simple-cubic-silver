"""Fixed locations, so scripts behave the same whatever folder they run from."""

from pathlib import Path

REPO = Path(__file__).resolve().parents[2]  # src/silver/paths.py -> repo root
REFERENCES = REPO / "references"


def results_dir(experiment_file: str) -> Path:
    """results/<experiment folder>/ for the calling script; pass __file__."""
    path = REPO / "results" / Path(experiment_file).resolve().parent.name
    path.mkdir(parents=True, exist_ok=True)
    return path
