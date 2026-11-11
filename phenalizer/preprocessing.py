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
