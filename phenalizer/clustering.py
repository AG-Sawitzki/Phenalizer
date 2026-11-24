"""Helper functions that used to be defined inside 04_clustering.ipynb."""
import numpy as np


def _get_marker_values(adata, primary, fallbacks=()):
    candidates = (primary, *fallbacks)
    for m in candidates:
        if m in adata.var_names:
            vals = adata[:, m].X
            vals = vals.A1 if hasattr(vals, "A1") else np.asarray(vals).ravel()
            return m, vals
    raise KeyError(f"None of these markers found in adata.var_names: {candidates}")


def _zscore_by(values, groups):
    """Per-marker z-score within each group (SD with ddof=0; SD 0 gives 0)."""
    out = np.zeros_like(values)
    for g in np.unique(groups):
        rows = groups == g
        block = values[rows]
        sd = block.std(axis=0)
        out[rows] = np.divide(block - block.mean(axis=0), sd, out=np.zeros_like(block), where=sd > 0)
    return out


def normalise(adata, method, scope="all", layer="asinh", exclude=None):
    """Make adata.X for clustering from layers[layer] of the cells in adata (settings clustering.normalisation).

    Call it after clustering.subset and clustering.exclude, so the statistics come from the
    cells that are clustered.

    method
        ``legacy``  adata.X is left as it is (the per-region z-score from 03.1).
        ``zscore``  per marker (x - mean) / SD of layers[layer], over ``scope``. SD with ddof=0,
                    as SPACEc's z-score; a marker with SD 0 in a group becomes 0.
        ``none``    adata.X = layers[layer] as it is.
    scope
        zscore only: ``all`` (all cells together), ``unique_region`` or any other obs column
        (per value of that column).

    With zscore and none, layers["zscored_regions"] is made again: per-region z-score of
    layers[layer] over the cells in adata (with legacy it stays as 03.1 wrote it, ≈ X).
    Records method, scope, layer, the number of cells and ``exclude`` in adata.uns["normalisation"].
    Changes adata in place and returns it.
    """
    if method not in ("legacy", "zscore", "none"):
        raise ValueError(f"normalisation method must be legacy, zscore or none, not {method!r}")
    if method != "legacy":
        if layer not in adata.layers:
            raise KeyError(
                f"adata has no layer '{layer}' (layers: {list(adata.layers)}). It is written by 03.1; "
                "re-run 03.1 with the current notebook, or use normalisation method legacy."
            )
        values = np.asarray(adata.layers[layer], dtype=np.float64)
        if method == "zscore":
            if scope == "all":
                groups = np.zeros(adata.n_obs, dtype=int)
            elif scope in adata.obs.columns:
                groups = adata.obs[scope].astype(str).to_numpy()
            else:
                raise KeyError(
                    f"normalisation scope '{scope}' is not 'all' and not an obs column. "
                    f"Columns: {list(adata.obs.columns)}"
                )
            values = _zscore_by(values, groups)
        adata.X = values   # float64, as X from 03.1 (pyFlowSOM needs float64)
        # per-region view of the same cells (replaces the 03.1 layer, which was taken from the 03.1 X)
        adata.layers["zscored_regions"] = _zscore_by(
            np.asarray(adata.layers[layer], dtype=np.float64), adata.obs["unique_region"].astype(str).to_numpy()
        )
    adata.uns["normalisation"] = {
        "method": method,
        "scope": scope if method == "zscore" else "",
        "layer": layer if method != "legacy" else "",
        "n_cells": int(adata.n_obs),
        "exclude": {str(c): [str(v) for v in vals] for c, vals in (exclude or {}).items()},
    }
    return adata
