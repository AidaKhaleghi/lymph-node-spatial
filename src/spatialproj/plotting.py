"""Shared plotting helpers."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.figure import Figure

from spatialproj.io import load_config


def save_figure(name: str, fig: Figure | None = None, dpi: int = 150) -> Path:
    """Save a figure as figures/<name>.png with consistent settings.

    Parameters
    ----------
    name
        File name without extension, e.g. "03_clusters_on_tissue".
    fig
        Figure to save. Defaults to the current figure.
    """
    fig = fig if fig is not None else plt.gcf()
    path = load_config()["paths"]["figures_dir"] / f"{name}.png"
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    return path
