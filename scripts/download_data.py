import squidpy as sq

from spatialproj.io import load_config


def main() -> None:
    cfg = load_config()
    sample_id = cfg["project"]["sample_id"]
    raw_dir = cfg["paths"]["raw_dir"]
    processed_dir = cfg["paths"]["processed_dir"]

    raw_dir.mkdir(parents=True, exist_ok=True)
    processed_dir.mkdir(parents=True, exist_ok=True)

    print(f"Downloading {sample_id} to {raw_dir} ...")
    adata = sq.datasets.visium(sample_id, base_dir=raw_dir)

    # Some gene symbols appear twice in 10x data; make them unique before saving
    adata.var_names_make_unique()

    out_path = processed_dir / "00_raw.h5ad"
    adata.write_h5ad(out_path)

    print(adata)
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()
