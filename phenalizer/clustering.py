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
