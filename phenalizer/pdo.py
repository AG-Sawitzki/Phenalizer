"""Organoid (PDO) finding on cell coordinates. Used for Pim's TopGut secondment project."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from skimage.filters import gaussian
from skimage.exposure import rescale_intensity

import spacec as sp


def PDO_finding_from_adata(
    adata,
    marker_list,
    lower_cutoff_percentile,
    upper_cutoff_percentile,
    downscale_factor=64,
    sigma=5,
    x_col="x",
    y_col="y",
    pdo_col="PDO_id",
    plot_title="PDO watershed labels",
    copy=True,
):
    """
    Find PDO-like objects from cell positions and marker signal, and give every cell a PDO number.

    A smoothed signal image is built from the cells (per-cell signal = highest value across
    ``marker_list``), the SPACEc watershed (``sp.tl.label_tissue``) is run on it, and the
    resulting objects are numbered top to bottom, left to right.

    Parameters
    ----------
    adata : AnnData
        Needs cell coordinates in ``adata.obs[x_col]`` and ``adata.obs[y_col]``.
    marker_list : list[str]
        Markers used for the per-cell signal. Must be in ``adata.var_names``.
    lower_cutoff_percentile, upper_cutoff_percentile : float
        Percentiles (0-100) that set the lower and upper watershed cut-offs.
    downscale_factor : int
        Coordinates are divided by this before the watershed.
    sigma : float
        Gaussian smoothing of the signal image.
    x_col, y_col : str
        Coordinate columns in ``adata.obs``.
    pdo_col : str
        Name of the new column in ``adata.obs`` (0 = cell lies in no PDO).
    plot_title : str
        Title of the overview plot.
    copy : bool
        True returns a copy of ``adata``; False changes it in place.

    Returns
    -------
    adata_out : AnnData
        With ``adata_out.obs[pdo_col]`` added.
    tissueframe_sorted : pandas.DataFrame
        Pixel-level watershed table; the PDO number is in column ``region_id``.
    summary : dict
        Cut-offs used, number of PDOs, number of cells assigned, settings.

    Origin: notebook version from local ``TopGut_Pim/04_clustering.ipynb`` (2 Nov 2026).
    """
    if copy:
        adata_out = adata.copy()
    else:
        adata_out = adata

    required_obs = [x_col, y_col]
    missing_obs = [c for c in required_obs if c not in adata_out.obs.columns]
    if missing_obs:
        raise ValueError(f"adata.obs is missing required columns: {missing_obs}")

    if marker_list is None or len(marker_list) == 0:
        raise ValueError("marker_list is empty.")

    marker_list = [str(m) for m in marker_list]
    missing_markers = [m for m in marker_list if m not in adata_out.var_names]
    if missing_markers:
        raise ValueError(f"Markers not found in adata.var_names: {missing_markers}")

    if not (0 <= lower_cutoff_percentile <= 100 and 0 <= upper_cutoff_percentile <= 100):
        raise ValueError("Cutoff percentiles must be between 0 and 100.")

    if lower_cutoff_percentile >= upper_cutoff_percentile:
        raise ValueError("lower_cutoff_percentile must be < upper_cutoff_percentile.")

    X = adata_out[:, marker_list].X
    if hasattr(X, "toarray"):
        X = X.toarray()
    X = np.asarray(X)
    if X.ndim == 1:
        X = X.reshape(-1, 1)

    cell_signal = np.nanmax(X, axis=1)
    if np.isnan(cell_signal).all():
        raise ValueError("All computed cell signals are NaN.")
    cell_signal = np.nan_to_num(cell_signal, nan=0.0)

    df = adata_out.obs[[x_col, y_col]].copy()
    df[x_col] = pd.to_numeric(df[x_col], errors="coerce")
    df[y_col] = pd.to_numeric(df[y_col], errors="coerce")
    df["_signal"] = cell_signal
    df = df.dropna(subset=[x_col, y_col])

    if df.empty:
        raise ValueError("No valid coordinates after dropping missing x/y.")

    x_raw = df[x_col].to_numpy(dtype=float) / downscale_factor
    y_raw = df[y_col].to_numpy(dtype=float) / downscale_factor
    signal_vals = df["_signal"].to_numpy(dtype=float)

    valid = (
        np.isfinite(x_raw)
        & np.isfinite(y_raw)
        & np.isfinite(signal_vals)
        & (x_raw >= 0)
        & (y_raw >= 0)
    )
    x_vals = np.floor(x_raw[valid]).astype(int)
    y_vals = np.floor(y_raw[valid]).astype(int)
    signal_vals = signal_vals[valid]

    if len(x_vals) == 0:
        raise ValueError("No valid coordinates remain after filtering/downscaling.")

    x_max = int(x_vals.max()) + 1
    y_max = int(y_vals.max()) + 1
    image = np.zeros((y_max, x_max), dtype=float)

    flat_idx = y_vals * x_max + x_vals
    np.maximum.at(image.ravel(), flat_idx, signal_vals)

    dna_filtered = gaussian(image, sigma=sigma)
    resized_im = rescale_intensity(dna_filtered, out_range=(0, 1))

    nonzero_vals = resized_im[resized_im > 0]
    if len(nonzero_vals) == 0:
        raise ValueError("Resized image has no nonzero pixels; cannot compute cutoffs.")

    lower_cutoff = float(np.percentile(nonzero_vals, lower_cutoff_percentile))
    upper_cutoff = float(np.percentile(nonzero_vals, upper_cutoff_percentile))
    if lower_cutoff >= upper_cutoff:
        raise ValueError(
            f"Computed cutoffs invalid: lower_cutoff={lower_cutoff:.6f} >= upper_cutoff={upper_cutoff:.6f}."
        )

    plt.ioff()
    tissueframe = sp.tl.label_tissue(
        resized_im,
        lower_cutoff=lower_cutoff,
        upper_cutoff=upper_cutoff,
        savefig=False,
        showfig=False,
        output_dir=".",
        output_fname="tmp",
    )
    plt.close("all")

    if tissueframe is None or tissueframe.empty:
        raise ValueError("Watershed returned an empty tissueframe.")

    # rename watershed output to a clearer internal variable
    tissueframe_sorted = tissueframe.copy()
    if "region1" in tissueframe_sorted.columns:
        tissueframe_sorted = tissueframe_sorted.rename(columns={"region1": "region_id"})

    centroids = tissueframe_sorted.groupby("region_id")[["x", "y"]].mean().reset_index()
    centroids_sorted = centroids.sort_values(["y", "x"], ascending=[True, True]).reset_index(drop=True)
    centroids_sorted["region_id_new"] = np.arange(1, len(centroids_sorted) + 1)

    region_map = dict(zip(centroids_sorted["region_id"], centroids_sorted["region_id_new"]))
    tissueframe_sorted["region_id"] = tissueframe_sorted["region_id"].map(region_map).astype(int)

    # plot with randomized color assignment; no labels shown
    n_regions = int(tissueframe_sorted["region_id"].nunique())
    rng = np.random.default_rng(42)
    region_ids = tissueframe_sorted["region_id"].drop_duplicates().to_numpy()
    random_order = region_ids.copy()
    rng.shuffle(random_order)

    region_to_color_idx = {region: idx for idx, region in enumerate(random_order)}
    plot_values = tissueframe_sorted["region_id"].map(region_to_color_idx).to_numpy()

    lx_max = int(tissueframe_sorted["x"].max()) + 1
    ly_max = int(tissueframe_sorted["y"].max()) + 1
    label_image = np.full((ly_max, lx_max), np.nan, dtype=float)
    label_image[
        tissueframe_sorted["y"].astype(int),
        tissueframe_sorted["x"].astype(int),
    ] = plot_values

    cmap = plt.get_cmap("gist_ncar", n_regions)
    cmap = cmap.copy()
    cmap.set_bad(color="white")

    fig, ax = plt.subplots(1, 1, figsize=(6, 6), dpi=130, constrained_layout=True)
    ax.imshow(label_image, cmap=cmap, interpolation="nearest", vmin=0, vmax=n_regions - 1)
    ax.set_title(plot_title, fontsize=10)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    plt.show()

    lookup = np.full((ly_max, lx_max), 0, dtype=int)
    lookup[
        tissueframe_sorted["y"].astype(int),
        tissueframe_sorted["x"].astype(int),
    ] = tissueframe_sorted["region_id"].astype(int)

    obs_x = pd.to_numeric(adata_out.obs[x_col], errors="coerce").to_numpy(dtype=float)
    obs_y = pd.to_numeric(adata_out.obs[y_col], errors="coerce").to_numpy(dtype=float)
    obs_x_ds = np.floor(obs_x / downscale_factor).astype(float)
    obs_y_ds = np.floor(obs_y / downscale_factor).astype(float)

    pdo_ids = np.zeros(adata_out.n_obs, dtype=int)
    valid_cells = (
        np.isfinite(obs_x_ds)
        & np.isfinite(obs_y_ds)
        & (obs_x_ds >= 0)
        & (obs_y_ds >= 0)
        & (obs_x_ds < lx_max)
        & (obs_y_ds < ly_max)
    )

    xi = obs_x_ds[valid_cells].astype(int)
    yi = obs_y_ds[valid_cells].astype(int)
    pdo_ids[valid_cells] = lookup[yi, xi]

    adata_out.obs[pdo_col] = pd.Series(pdo_ids, index=adata_out.obs_names, dtype="Int64")

    summary = {
        "lower_cutoff_percentile": float(lower_cutoff_percentile),
        "upper_cutoff_percentile": float(upper_cutoff_percentile),
        "lower_cutoff_value": lower_cutoff,
        "upper_cutoff_value": upper_cutoff,
        "n_PDOs": int(n_regions),
        "n_cells_total": int(adata_out.n_obs),
        "n_cells_assigned_to_PDO": int((pdo_ids > 0).sum()),
        "downscale_factor": int(downscale_factor),
        "sigma": float(sigma),
        "pdo_col": pdo_col,
    }

    return adata_out, tissueframe_sorted, summary
