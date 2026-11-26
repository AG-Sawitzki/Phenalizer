#!/usr/bin/env python3
"""Put new or corrected metadata into an existing AnnData, without running 03.1 again.

Without --apply only the differences are printed (nothing is written). With --apply the
re-mapped AnnData keeps its file name (so the next notebook reads it unchanged); the old
file is renamed to <name>.before_remap_<YYYYMMDD-HHMM>.h5ad first, and the metadata file
used is copied next to it. Every re-mapping is logged in uns["metadata_remap"].

Usage (spacec environment)
-----
    python tools/remap_metadata.py --h5ad <file.h5ad> --metadata <metadata.csv>            # diff only
    python tools/remap_metadata.py --h5ad <file.h5ad> --metadata <metadata.csv> --apply
        --settings <settings.yaml>   checks clustering.subset/exclude/normalisation.scope
                                     (default: $PHENALIZER_SETTINGS, if set)

On a 03.1 output, a change in a column used by the clustering gives a warning: rerun 04.
On a clustered or PDO AnnData only label changes are allowed; if a changed column is used
by clustering.subset, .exclude or .normalisation.scope, it refuses: rerun 04 from the
re-mapped 03.1 output. A clustering.subset column that would be empty also stops it.

Exit code: 0 = done / nothing to do, 1 = differences found (diff only), 2 = refused.
"""
import argparse
import os
import sys
from pathlib import Path

# the package of this repository, not another installed copy
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--settings", default=os.environ.get("PHENALIZER_SETTINGS"))
    a = ap.parse_args()

    import anndata
    from phenalizer.metadata import MetadataError, preview_remap, remap_metadata, write_remapped

    settings = None
    if a.settings:
        os.environ["PHENALIZER_SETTINGS"] = a.settings     # phenalizer.settings reads it on import
        from phenalizer.settings import Settings
        settings = Settings(a.settings)
        print(f"settings: {settings.path}")
    import phenalizer
    print(f"phenalizer: {phenalizer.__file__}\nAnnData:  {a.h5ad}\nmetadata: {a.metadata}\n")

    adata = anndata.read_h5ad(a.h5ad, backed=None if a.apply else "r")
    diff, stop = preview_remap(adata, a.metadata, settings)
    if stop:
        print("\nREFUSED: nothing written.")
        return 2
    if not a.apply:
        print("\nDiff only (use --apply to write)." if diff.has_changes else "")
        return 1 if diff.has_changes else 0
    if not diff.has_changes:
        print("\nNothing to apply: the file is left as it is.")
        return 0
    print("\n=== applying ===")
    try:
        remap_metadata(adata, a.metadata, settings)
    except MetadataError as err:
        print(f"\nREFUSED: {err}")
        return 2
    write_remapped(adata, a.h5ad, a.metadata)
    return 0


if __name__ == "__main__":
    sys.exit(main())
