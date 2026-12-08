"""Quality control helpers."""

from anndata import AnnData
import scanpy as sc
import pandas as pd


def add_qc_metrics(adata: AnnData) -> None:
    """Flag mitochondrial and ribosomal genes and compute per-spot QC metrics in place.

    Adds to adata.obs: total_counts, n_genes_by_counts, pct_counts_mt, pct_counts_ribo.
    Adds to adata.var: mt, ribo, n_cells_by_counts, total_counts.
    """
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt", "ribo"], percent_top=None, log1p=False, inplace=True
    )


def qc_pass_mask(adata: AnnData, min_counts: int, max_pct_mt: float) -> pd.Series:
    """Return a boolean Series: True for spots that pass the QC thresholds."""
    return (adata.obs["total_counts"] >= min_counts) & (
        adata.obs["pct_counts_mt"] <= max_pct_mt
    )
