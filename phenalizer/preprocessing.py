"""Helper functions that used to be defined inside 03.1_preprocessing.ipynb."""
import math

import numpy as np
import pandas as pd


def read_metadata_csv_auto(path):
    def _clean(df):
        df.columns = (
            pd.Index(df.columns)
            .astype(str)
            .str.replace("\ufeff", "", regex=False)
            .str.strip()
        )
        df = df.loc[:, ~df.columns.str.match(r"^Unnamed:\s*\d+$", na=False)]
        df = df.dropna(axis=1, how="all")
        return df

    meta_comma = _clean(pd.read_csv(path))
    meta_semicolon = _clean(pd.read_csv(path, sep=";"))

    required = {"qptiff_file", "region"}

    if required.issubset(set(meta_comma.columns)):
        print("Loaded metadata as comma-separated CSV.")
        return meta_comma

    if required.issubset(set(meta_semicolon.columns)):
        print("Loaded metadata as semicolon-separated CSV.")
        return meta_semicolon

    print("Could not find required columns after trying ',' and ';'.")
    print("Columns with comma parsing:", list(meta_comma.columns))
    print("Columns with semicolon parsing:", list(meta_semicolon.columns))
    raise KeyError("Required columns 'qptiff_file' and/or 'region' not found in metadata.csv.")


def prepare_overlay_for_spacec(overlay_data):
    overlay_plot = np.squeeze(overlay_data)

    # SPACEc coordinates_on_image expects:
    # - 2D grayscale: (H, W)
    # - RGB/RGBA: (H, W, 3) or (H, W, 4)
    if overlay_plot.ndim == 2:
        return overlay_plot, False

    if overlay_plot.ndim == 3 and overlay_plot.shape[-1] in (3, 4):
        return overlay_plot, True

    raise ValueError(f"Unsupported overlay shape: {overlay_plot.shape}")


def calculate_grid_layout(n_plots):
    """Calculate nrows, ncols for ~2:3 aspect ratio"""
    # Try different numbers of rows
    best_layout = None
    best_ratio_diff = float('inf')
    target_ratio = 2/3  # height/width
    
    for nrows in range(1, n_plots + 1):
        ncols = math.ceil(n_plots / nrows)
        actual_ratio = nrows / ncols
        ratio_diff = abs(actual_ratio - target_ratio)
        
        if ratio_diff < best_ratio_diff:
            best_ratio_diff = ratio_diff
            best_layout = (nrows, ncols)
    
    return best_layout


def _feature_column(var_name, columns):
    """Feature-table column for an AnnData marker name (AnnData uses dots where the CSV has spaces)."""
    if var_name in columns:
        return var_name
    hits = [c for c in columns if c.replace(" ", ".") == var_name]
    if len(hits) != 1:
        raise KeyError(f"marker {var_name!r} not found (or not unique) in the feature table columns.")
    return hits[0]


def asinh_layer_from_features(adata, segmentation_dir, cf, layer="asinh", region_col="unique_region",
                              x_col="x", y_col="y", decimals=3):
    """Add ``adata.layers[layer]`` = arcsinh(raw / cf) from ``<segmentation_dir>/<region>_features.csv``.

    For anything that needs intensity levels (organoid table, boxplots): ``adata.X`` may be
    z-scored per region. ``cf`` is the cofactor, ``settings["asinh"]["cf"]``.

    Cells are matched by region and position (x, y rounded to ``decimals``), not by name: cell
    names repeat across regions. Every cell must match exactly one row of its region's feature
    table, otherwise a ValueError says which region failed. Changes ``adata`` in place.

    Returns a DataFrame with one row per region: n_cells, n_matched.
    """
    from pathlib import Path

    seg = Path(segmentation_dir)
    regions = adata.obs[region_col].astype(str).to_numpy()
    out = np.full(adata.shape, np.nan, dtype=float)
    rows = []

    def _key(x, y):
        x = np.round(pd.to_numeric(x, errors="coerce").to_numpy(dtype=float), decimals)
        y = np.round(pd.to_numeric(y, errors="coerce").to_numpy(dtype=float), decimals)
        return pd.Index(list(zip(x, y)))

    for region in pd.unique(regions):
        path = seg / f"{region}_features.csv"
        if not path.exists():
            raise FileNotFoundError(f"no feature table for region {region!r}: {path}")
        feat = pd.read_csv(path)
        cols = [_feature_column(v, feat.columns) for v in adata.var_names]
        fkey = _key(feat[x_col], feat[y_col])
        if fkey.has_duplicates:
            raise ValueError(f"{path.name}: {int(fkey.duplicated().sum())} cells share a position; cannot match.")
        idx = np.flatnonzero(regions == region)
        obs = adata.obs.iloc[idx]
        pos = fkey.get_indexer(_key(obs[x_col], obs[y_col]))
        n_matched = int((pos >= 0).sum())
        if n_matched < len(idx):
            raise ValueError(f"{region}: only {n_matched} of {len(idx)} cells found in {path.name} by position.")
        out[idx] = np.arcsinh(feat[cols].to_numpy(dtype=float)[pos] / float(cf))
        rows.append({"region": region, "n_cells": len(idx), "n_matched": n_matched})

    adata.layers[layer] = out
    adata.uns[f"{layer}_params"] = {"cf": float(cf), "source": "02_segmentation/<region>_features.csv"}
    return pd.DataFrame(rows)
