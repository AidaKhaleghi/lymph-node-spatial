from pathlib import Path

import yaml

# Repo root: src/spatialproj/io.py -> parents[2] is the project folder
PROJECT_ROOT = Path(__file__).resolve().parents[2]


def load_config(path: str | Path | None = None) -> dict:
    """Load config.yaml and convert every entry in `paths` to an absolute Path.

    Parameters
    ----------
    path
        Path to the config file. Defaults to config.yaml in the repo root.
    """
    path = Path(path) if path is not None else PROJECT_ROOT / "config.yaml"
    with open(path, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    cfg["paths"] = {key: PROJECT_ROOT / value for key, value in cfg["paths"].items()}
    return cfg
