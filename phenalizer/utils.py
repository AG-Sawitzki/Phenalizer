#######################
# Shared pipeline functions (single source for all projects).
# After editing this file you can reload it without restarting the kernel:
#   import importlib
#   from phenalizer import utils
#   importlib.reload(utils)
#######################
 
 
 
# Configure TensorFlow device visibility before importing SPACEc.
SEGMENTATION_USE_GPU = False

# import standard packages
import os
import re
import warnings
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

if not SEGMENTATION_USE_GPU:
    os.environ['CUDA_VISIBLE_DEVICES'] = '-1'

# import spacec after environment configuration
import spacec as sp

import numpy as np
import scanpy as sc
import matplotlib
from matplotlib import rcParams
from matplotlib.colors import BoundaryNorm
import pickle # needed in segmentation step
import pandas as pd # needed for data normalization step
warnings.filterwarnings('ignore')

# tissue extractor specific packages:
# list qptiff files:
import glob
# downscale CODEX images:
import tifffile
from tifffile import TiffFile
import numpy as np
from skimage.transform import downscale_local_mean
from skimage.filters import gaussian
from skimage.exposure import rescale_intensity
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects






from pathlib import Path
import yaml

# Paths come from the config file of the project folder you run from
# (see phenalizer/directories.py for how the file is chosen).
from .directories import CONFIG_PATH, conf, root_path, data_path

# where you want to store the outputs
output_dir = os.path.join(root_path, 'output')
os.makedirs(output_dir, exist_ok=True)

tissue_extract_dir_01 = os.path.join(root_path, "01_tissue_extract")
os.makedirs(tissue_extract_dir_01, exist_ok=True)




#--------------------------------------------------------------------
## Functions for 00_setup_channelnames.ipynb to extract channel names
#--------------------------------------------------------------------

# only thing you need to supply in that cell is the qptiff file you want to extract the channel names

# Channel-name extraction helpers for QPTIFF metadata.
def dedupe_normalized(names):
    """Deduplicate while preserving order, using a whitespace-insensitive key."""
    seen = set()
    out = []
    for n in names:
        n = n.strip()
        if not n:
            continue
        key = re.sub(r"\s+", "", n).lower()
        if key not in seen:
            seen.add(key)
            out.append(n)
    return out


def extract_channel_names_from_qptiff(path: Path):
    """Extract marker channel names from per-page QPTIFF XML metadata."""
    biomarkers = []
    fallback_names = []

    with TiffFile(path) as tif:
        for page in tif.pages:
            tag = page.tags.get("ImageDescription")
            if tag is None:
                continue

            desc = str(tag.value)
            try:
                root = ET.fromstring(desc)
            except Exception:
                # Skip non-XML descriptions
                continue

            # Primary source: <Biomarker> entries (this is the true antibody list).
            for el in root.iter("Biomarker"):
                txt = (el.text or "").strip()
                if txt:
                    biomarkers.append(txt)

            # Fallback source: simple <Name> entries (often optical channel names).
            for el in root.iter("Name"):
                txt = (el.text or "").strip()
                if txt and "/" not in txt:
                    fallback_names.append(txt)

    biomarkers = dedupe_normalized(biomarkers)
    fallback_names = dedupe_normalized(fallback_names)

    if biomarkers:
        return biomarkers
    if fallback_names:
        return fallback_names

    raise ValueError("Could not find channel names in QPTIFF page metadata.")

# export the channelnames.txt file to the qptiff data folder (its called data_path in the notebook)
def write_channelnames_txt(channel_names, output_dir):
    """Write channelnames.txt into output_dir and return output path."""
    formatted = "\n".join(channel_names)
    output_path = Path(output_dir) / "channelnames.txt"
    output_path.write_text(formatted + "\n", encoding="utf-8")
    return output_path



#------------------------------------------------------------------------
## Functions for 01_tissue_extractor.ipynb to cut the qptiff into regions
#------------------------------------------------------------------------

# watershed that dissects the qptiff into separate regions is done on a reduced-size image using this factor.
# Region positions are then upscaled by the same factor when cropping the qptiff into separate regions:
# Both factors used must match in order to crop the punches correctly
downscale_factor = 64


# Tissue-finding helper for multi-file overview and downstream resized image cache.
def tissue_finding_overview_all_files(
    file_path,
    data_path,
    tissue_extract_dir_01,
    channels_to_use,
    downscale_factor=64,
    sigma=5,
    histogram_bins=100,
    histogram_clip_percentile=60,
    row_width_in=12,
    row_height_in=3.8,
    output_filename="TMA_tissue_find_all_files.png",
):
    """Build tissue-finding overview plots for all qptiff files and return processed images.

    The pages of ``channels_to_use`` are looked up by name per slide, in that slide's
    ``<slide>_channelnames.txt`` (phenalizer.channels; the page order differs between slides).
    """
    from . import channels as chn

    # names per slide; the same marker set on every slide (order may differ)
    names_by_slide = {chn.slide_stem(f): chn.slide_channels(data_path, chn.slide_stem(f)) for f in file_path}
    if names_by_slide:
        chn.check_marker_sets(names_by_slide)
    any_names = next(iter(names_by_slide.values()), [])
    valid_channels = [name for name in channels_to_use if name in any_names]
    missing_channels = [name for name in channels_to_use if name not in any_names]

    if missing_channels:
        print(f"Skipping channels not found in the slides' channel files: {missing_channels}")

    if not valid_channels:
        raise ValueError(
            "None of the requested channels were found in the slides' channel files. "
            f"Requested: {channels_to_use}. Available: {any_names}"
        )

    slice_indices_by_file = {}
    for f in file_path:
        idx = chn.pages_of(names_by_slide[chn.slide_stem(f)], valid_channels, where=f"{os.path.basename(f)}: ")
        slice_indices_by_file[f] = idx
        print(f"{os.path.basename(f)}: " + ", ".join(f"{n} -> page {i}" for n, i in zip(valid_channels, idx)))

    n_files = len(file_path)
    if n_files == 0:
        raise FileNotFoundError(f"No .qptiff files found in {data_path}")

    fig, axes = plt.subplots(
        nrows=n_files,
        ncols=2,
        figsize=(row_width_in, row_height_in * n_files),
        dpi=120,
        constrained_layout=True,
    )

    if n_files == 1:
        axes = np.array([axes])

    resized_im_by_file = {}

    for active_file_idx in range(n_files):
        active_file_path = file_path[active_file_idx]
        active_file = os.path.basename(active_file_path)

        print(f"Processing: {os.path.basename(active_file_path)}")

        # running maximum: the same image as np.max(np.stack(pages)), with one page in memory instead of all
        combined = None
        with tifffile.TiffFile(active_file_path) as tif:
            for i in slice_indices_by_file[active_file_path]:
                page = tif.pages[i].asarray()
                combined = page if combined is None else np.maximum(combined, page, out=combined)
                del page

        dna_small = downscale_local_mean(combined, (downscale_factor, downscale_factor))
        dna_filtered = gaussian(dna_small, sigma=sigma)
        resized_im = rescale_intensity(dna_filtered, out_range=(0, 1))
        resized_im_by_file[active_file] = resized_im

        image_ax = axes[active_file_idx, 0]
        hist_ax = axes[active_file_idx, 1]

        image_plot = image_ax.imshow(resized_im, cmap="viridis")
        image_ax.set_title(f"Tissue find | [{active_file_idx}] {active_file}", fontsize=10)
        image_ax.set_axis_off()
        fig.colorbar(image_plot, ax=image_ax, fraction=0.046, pad=0.04)

        histogram_values = resized_im[resized_im > 0].ravel()
        clip_threshold = np.percentile(histogram_values, histogram_clip_percentile)
        histogram_values_clipped = histogram_values[histogram_values <= clip_threshold]

        hist_ax.hist(histogram_values_clipped, bins=histogram_bins, color="gray", edgecolor="black")
        hist_ax.set_title(f"Histogram | [{active_file_idx}] {active_file}", fontsize=10)
        hist_ax.set_xlabel(f"Intensity (<= {histogram_clip_percentile}th pct)")
        hist_ax.set_ylabel("Pixel count")

    fig.savefig(os.path.join(tissue_extract_dir_01, output_filename), dpi=300, bbox_inches="tight")
    plt.show()

    return resized_im_by_file


#helper function to parse region selection spec strings
# this function does not much, just interpret the region_spec_table
# and which regions to include exclude in each TMA:
def parse_region_spec(spec, available_ids=None):
    """
    Parse region selection spec strings, e.g.:
      "1-12,!9"            -> 1..12 excluding 9
      "7,8,10,11"          -> explicit list
      "1-5,10-12,!3,!11"   -> mixed include/exclude

    Rules:
    - tokens separated by commas
    - range: A-B
    - exclude: !X or !A-B
    """
    if not spec or not spec.strip():
        raise ValueError("Region spec is empty.")

    include = set()
    exclude = set()

    def expand_token(token):
        token = token.strip()
        if "-" in token:
            parts = token.split("-", 1)
            if len(parts) != 2:
                raise ValueError(f"Invalid range token: {token}")
            a, b = int(parts[0]), int(parts[1])
            if a > b:
                a, b = b, a
            return set(range(a, b + 1))
        return {int(token)}

    for raw in spec.split(","):
        token = raw.strip()
        if not token:
            continue
        if token.startswith("!"):
            vals = expand_token(token[1:].strip())
            exclude.update(vals)
        else:
            vals = expand_token(token)
            include.update(vals)

    selected = include - exclude

    if available_ids is not None:
        available_ids = set(int(x) for x in available_ids)
        selected = selected & available_ids

    return sorted(selected)


def detect_tissue_ROIs(
    file_path,
    resized_im_by_file,
    tissue_extract_dir_01,
    cutoff_table,
    default_cutoffs=None,
    output_filename="TMA_layout_all_qptiff_side_by_side_v2.png",
    numbering="y_then_x",
    row_gap=0.5,
):
    """
    Run tissue detection on one or more qptiff files, sort ROI labels, and save a
    side-by-side summary plot.

    Parameters
    ----------
    file_path : list[str]
        Full paths to qptiff files.
    resized_im_by_file : dict[str, np.ndarray]
        Mapping of filename -> downscaled image used for tissue detection.
    tissue_extract_dir_01 : str
        Output directory for saved tissue annotations and plot.
    cutoff_table : pd.DataFrame
        DataFrame with columns ['idx', 'lower_cutoff', 'upper_cutoff'].
    default_cutoffs : tuple[float, float] | None
        Fallback cutoffs for indices not explicitly listed in cutoff_table.
    output_filename : str
        Name of the combined ROIs layout image saved in tissue_extract_dir_01.
    numbering : str
        "y_then_x" (default): regions sorted by centroid y, then x (the old order, rows can mix).
        "rows": left to right within rows, rows top to bottom (phenalizer.extract.number_by_rows).
    row_gap : float
        "rows" only: a new row starts where the centroid y jumps by more than row_gap x the median
        region height.

    Returns
    -------
    tissueframes_sorted_by_idx : dict[int, pd.DataFrame]
        Per-file tissueframe with region labels ordered top-to-bottom / left-to-right.
    summary_df : pd.DataFrame
        One row per processed file index with cutoff and pixel counts.
    """
    if cutoff_table is None or cutoff_table.empty:
        raise ValueError("cutoff_table must contain at least one row.")

    cutoff_table = cutoff_table.copy()
    required_cols = {"idx", "lower_cutoff", "upper_cutoff"}
    missing = sorted(required_cols.difference(set(cutoff_table.columns)))
    if missing:
        raise ValueError(f"cutoff_table is missing required columns: {missing}")

    n_files = len(file_path)
    bad_idx = cutoff_table.loc[
        ~cutoff_table["idx"].between(0, n_files - 1),
        "idx",
    ].tolist()
    if bad_idx:
        raise ValueError(
            f"Invalid idx in cutoff_table: {bad_idx}. Valid range is 0..{n_files-1}"
        )

    cutoff_lookup = {
        int(r.idx): (float(r.lower_cutoff), float(r.upper_cutoff))
        for r in cutoff_table.itertuples(index=False)
    }

    tissueframes_by_idx = {}
    summary_rows = []

    for active_file_idx in range(n_files):
        active_file_path = file_path[active_file_idx]
        active_file = os.path.basename(str(active_file_path))

        if active_file_idx in cutoff_lookup:
            lower_cutoff, upper_cutoff = cutoff_lookup[active_file_idx]
        elif default_cutoffs is not None:
            lower_cutoff, upper_cutoff = default_cutoffs
        else:
            print(f"Skipping idx={active_file_idx} ({active_file}): no cutoffs provided")
            continue

        if active_file not in resized_im_by_file:
            print(f"Skipping idx={active_file_idx} ({active_file}): resized_im not found")
            continue

        resized_im = resized_im_by_file[active_file]
        out_tag = os.path.splitext(active_file)[0]
        output_fname = f"TMA_idx{active_file_idx:03d}_{out_tag}"

        plt.ioff()
        tissueframe = sp.tl.label_tissue(
            resized_im,
            lower_cutoff=lower_cutoff,
            upper_cutoff=upper_cutoff,
            savefig=False,
            showfig=False,
            output_dir=tissue_extract_dir_01,
            output_fname=output_fname,
        )
        plt.close("all")

        tissueframes_by_idx[active_file_idx] = tissueframe
        summary_rows.append(
            {
                "idx": active_file_idx,
                "file": active_file,
                "lower_cutoff": lower_cutoff,
                "upper_cutoff": upper_cutoff,
                "n_pixels": len(tissueframe),
            }
        )

    summary_df = pd.DataFrame(summary_rows).sort_values("idx")

    if len(tissueframes_by_idx) == 0:
        raise ValueError(
            "No tissueframes generated. Check cutoff_table/default_cutoffs and resized_im_by_file."
        )

    max_regions = max(
        tf["region1"].nunique()
        for tf in tissueframes_by_idx.values()
    )

    cmap = plt.get_cmap("gist_ncar", max_regions)
    norm = BoundaryNorm(
        np.arange(0.5, max_regions + 1.5),
        cmap.N,
        clip=True,
    )

    tissueframes_sorted_by_idx = {}
    idx_list = sorted(tissueframes_by_idx.keys())
    n_panels = len(idx_list)

    fig, axes = plt.subplots(
        nrows=1,
        ncols=n_panels,
        figsize=(5.0 * n_panels, 5.0),
        dpi=130,
        constrained_layout=True,
    )

    if n_panels == 1:
        axes = [axes]

    for ax, idx in zip(axes, idx_list):
        tissueframe = tissueframes_by_idx[idx].copy()

        if numbering == "rows":
            from .extract import number_by_rows
            region_map, rows_df = number_by_rows(tissueframe, "region1", row_gap)
            print(f"[{idx}] numbering by rows: {rows_df['row'].nunique()} rows, "
                  f"cores per row {rows_df.groupby('row').size().tolist()}")
        elif numbering == "y_then_x":
            centroids = (
                tissueframe.groupby("region1")[["x", "y"]].mean().reset_index()
            )
            centroids_sorted = (
                centroids.sort_values(["y", "x"], ascending=[True, True]).reset_index(drop=True)
            )
            centroids_sorted["region1_new"] = np.arange(1, len(centroids_sorted) + 1)

            region_map = dict(
                zip(centroids_sorted["region1"], centroids_sorted["region1_new"])
            )
        else:
            raise ValueError(f"numbering must be 'y_then_x' or 'rows', not {numbering!r}")
        tissueframe["region1"] = tissueframe["region1"].map(region_map).astype(int)
        tissueframes_sorted_by_idx[idx] = tissueframe

        x_max = int(tissueframe["x"].max()) + 1
        y_max = int(tissueframe["y"].max()) + 1

        label_image_sorted = np.full((y_max, x_max), np.nan, dtype=float)
        label_image_sorted[
            tissueframe["y"].astype(int),
            tissueframe["x"].astype(int),
        ] = tissueframe["region1"].astype(float)

        im = ax.imshow(
            label_image_sorted,
            cmap=cmap,
            norm=norm,
            interpolation="nearest",
        )

        centers_sorted = (
            tissueframe.groupby("region1")[["x", "y"]].mean().reset_index()
        )

        for _, row in centers_sorted.iterrows():
            txt = ax.text(
                row["x"],
                row["y"],
                str(int(row["region1"])),
                ha="center",
                va="center",
                fontsize=8,
                color="white",
                fontweight="bold",
            )
            txt.set_path_effects([
                path_effects.Stroke(linewidth=2.0, foreground="black"),
                path_effects.Normal(),
            ])

        active_file = (
            os.path.basename(str(file_path[idx]))
            if idx < len(file_path)
            else f"idx_{idx}"
        )
        ax.set_title(f"[{idx}] {active_file}", fontsize=9)
        ax.set_xlabel("x")
        ax.set_ylabel("y")

    fig.savefig(
        os.path.join(tissue_extract_dir_01, output_filename),
        dpi=200,
        bbox_inches="tight",
    )
    plt.show()

    return tissueframes_sorted_by_idx, summary_df


# try a modified function to export tif files that QuPath can read
#helper function to parse region selection spec strings
# this function does not much, just interpret the region_spec_table
# and which regions to include exclude in each TMA:
def _read_tiff_page_safe(tif, page_idx):
    """Read a TIFF page with a threaded-decode fallback for LZW pages.

    Some QPTIFF files trigger an imagecodecs LZW error only when TIFF pages are
    decoded in worker threads; retrying the same page with maxworkers=1 avoids
    the cluster-specific decoder bug while preserving the normal path.
    """
    last_exc = None
    for maxworkers in (None, 1):
        try:
            return tif.pages[page_idx].asarray(maxworkers=maxworkers)
        except Exception as exc:  # pragma: no cover - fallback path is runtime-specific
            last_exc = exc
            if maxworkers == 1:
                raise
    raise last_exc

    

# try a modified function to export tif files that QuPath can read
def extract_regions_from_spec_table(
    file_path,
    tissueframes_sorted_by_idx,
    tissue_extract_dir_01,
    region_spec_table,
    region_col="region1",
    padding=50,
    downscale_factor=64,
    default_region_spec=None,
    reader="page",
    region_map=False,
):
    """
    Extract selected region crops from one or more qptiff files.

    Parameters
    ----------
    file_path : list[str]
        Full paths to qptiff files.
    tissueframes_sorted_by_idx : dict[int, pd.DataFrame]
        Per-file tissueframe with x/y pixel assignments and region labels.
    tissue_extract_dir_01 : str
        Output directory for extracted region tiffs.
    region_spec_table : pd.DataFrame
        Table with columns ['idx', 'region_spec'] describing selected regions per file index.
    region_col : str
        Column name in tissueframe containing region labels.
    padding : int
        Padding in full-resolution pixels around each bounding box.
    downscale_factor : int
        Downscale factor used to create tissueframe coordinates.
    default_region_spec : str | None
        Optional fallback spec for indices missing from region_spec_table.
    reader : str
        "page" (default): decode each full page; a page that fails is written as zeros.
        "tiles": decode only the tiles inside the region box; a tile that fails is written as zeros
        and logged in <slide>_corrupt_tiles.csv (phenalizer.extract.TileReader). Same pixels otherwise.
    region_map : bool
        Also write <slide>_region_offsets.csv and <slide>_region_map.png (positions on the slide, flags).

    Returns
    -------
    pd.DataFrame
        Extraction summary with one row per processed file index.
    """
    from tqdm.notebook import tqdm
    from . import extract as ex

    if reader not in ex.READERS:
        raise ValueError(f"reader must be one of {ex.READERS}, not {reader!r}")
    n_files = len(file_path)
    bad_idx = region_spec_table.loc[
        ~region_spec_table["idx"].between(0, n_files - 1), "idx"
    ].tolist()
    if bad_idx:
        raise ValueError(f"Invalid idx in region_spec_table: {bad_idx}. Valid range is 0..{n_files-1}")

    if region_spec_table["idx"].duplicated().any():
        dup = sorted(
            region_spec_table.loc[region_spec_table["idx"].duplicated(), "idx"].unique().tolist()
        )
        raise ValueError(f"Duplicate idx in region_spec_table: {dup}")

    region_spec_lookup = {
        int(r.idx): str(r.region_spec)
        for r in region_spec_table.itertuples(index=False)
    }

    extraction_summary = []

    idx_list = sorted(tissueframes_sorted_by_idx.keys())
    if len(idx_list) == 0:
        raise ValueError("tissueframes_sorted_by_idx is empty. Run watershed/sorting cell first.")

    for idx in idx_list:
        active_file_path = file_path[idx]
        active_file = os.path.basename(active_file_path)
        file_tag = os.path.splitext(active_file)[0]

        if idx in region_spec_lookup:
            region_spec = region_spec_lookup[idx]
        elif default_region_spec is not None:
            region_spec = default_region_spec
        else:
            print(f"Skipping idx={idx} ({active_file}): no region_spec provided")
            continue

        tissueframe = tissueframes_sorted_by_idx[idx].copy()

        available_region_ids = sorted(tissueframe[region_col].astype(int).unique().tolist())
        selected_region_ids = parse_region_spec(region_spec, available_ids=available_region_ids)

        if not selected_region_ids:
            print(f"Skipping idx={idx} ({active_file}): region_spec '{region_spec}' selected no regions")
            continue

        tissueframe2 = tissueframe.groupby(region_col).agg(["min", "max"])
        tissueframe2_sel = tissueframe2.loc[tissueframe2.index.isin(set(selected_region_ids))].copy()
        n_regions = len(tissueframe2_sel)

        with tifffile.TiffFile(active_file_path) as tif:
            # QPTIFF pages include full-res planes plus pyramid/aux pages.
            # Keep only full-resolution 2D pages.
            pages_2d = [(i, p) for i, p in enumerate(tif.pages) if len(p.shape) == 2]
            if not pages_2d:
                raise ValueError(f"No 2D pages found in {active_file}")

            full_res_shape = max((p.shape for _, p in pages_2d), key=lambda s: s[0] * s[1])
            full_res_page_indices = [i for i, p in pages_2d if p.shape == full_res_shape]
            if not full_res_page_indices:
                raise ValueError(f"No full-resolution pages found in {active_file}")

            n_pages_fullres = len(full_res_page_indices)
            full_h, full_w = full_res_shape
            sample_dtype = tif.pages[full_res_page_indices[0]].dtype

        print(
            f"idx={idx} | file={active_file} | region_spec='{region_spec}' | "
            f"selected={selected_region_ids} | full-res pages={n_pages_fullres}"
        )

        all_corrupted_pages = set()  # Track all corrupted pages for this file
        failed_regions = []
        bad_tiles = []               # reader="tiles": one row per tile that could not be decoded

        if region_map:
            boxes = ex.flag_boxes(ex.region_boxes(tissueframe, selected_region_ids, region_col,
                                                  downscale_factor, padding, full_h, full_w))
            with tifffile.TiffFile(active_file_path) as tif:
                csv_path, png_path = ex.write_region_map(tif, boxes, file_tag, tissue_extract_dir_01,
                                                         title=active_file)
            print(f"  region map: {png_path}")
            flagged = boxes[boxes["flags"] != ""]
            if len(flagged):
                print("  flagged regions:\n" + flagged[["region_id", "w", "h", "n_parts", "flags"]].to_string(index=False))

        for region_num, (region_id, row) in enumerate(tissueframe2_sel.iterrows(), start=1):
            ymin = int(max(0, int(row["y"]["min"]) * downscale_factor - padding))
            ymax = int(min(full_h, int(row["y"]["max"]) * downscale_factor + padding))
            xmin = int(max(0, int(row["x"]["min"]) * downscale_factor - padding))
            xmax = int(min(full_w, int(row["x"]["max"]) * downscale_factor + padding))

            # estimate whether this crop really needs BigTIFF
            crop_h = ymax - ymin
            crop_w = xmax - xmin
            bytes_total = n_pages_fullres * crop_h * crop_w * np.dtype(sample_dtype).itemsize
            needs_bigtiff = bytes_total >= (2**32 - 2**25)  # safety margin below 4 GiB

            out_path = os.path.join(
                tissue_extract_dir_01,
                f"{file_tag}_reg{int(region_id):03d}.tif",
            )

            corrupted_pages = []
            region_failed = False
            region_fail_reason = ""

            try:
                with tifffile.TiffFile(active_file_path) as tif:
                    tile_reader = ex.TileReader(tif) if reader == "tiles" else None
                    with tifffile.TiffWriter(out_path, bigtiff=needs_bigtiff) as writer:
                        for page_idx in tqdm(
                            full_res_page_indices,
                            desc=f"idx={idx} region {region_num}/{n_regions} (id={region_id})",
                            unit="ch",
                            leave=False,
                        ):
                            if tile_reader is not None:
                                crop, failed = tile_reader.crop(page_idx, ymin, ymax, xmin, xmax)
                                for f in failed:
                                    f.update(region_id=int(region_id), region_y0=f["slide_y0"] - ymin,
                                             region_x0=f["slide_x0"] - xmin)
                                    print(f"  WARNING: page {page_idx}, tile {f['tile']} unreadable "
                                          f"(filled with zeros): {f['error'][:100]}")
                                bad_tiles += failed
                            else:
                                try:
                                    page = _read_tiff_page_safe(tif, page_idx)
                                    crop = page[ymin:ymax, xmin:xmax]
                                except Exception as e:
                                    # Handle corrupted/wrongly compressed pages by filling with zeros
                                    # Keep the page in output to maintain consistent page count
                                    crop_h_local = ymax - ymin
                                    crop_w_local = xmax - xmin
                                    crop = np.zeros((crop_h_local, crop_w_local), dtype=sample_dtype)
                                    corrupted_pages.append(page_idx)
                                    all_corrupted_pages.add(page_idx)
                                    print(f"  WARNING: Page {page_idx} corrupted (filled with zeros): {type(e).__name__}: {str(e)[:100]}")

                            try:
                                writer.write(
                                    crop,
                                    photometric="minisblack",
                                    compression=None,
                                    contiguous=False,
                                    metadata=None,
                                )
                            except Exception as e:
                                region_failed = True
                                region_fail_reason = (
                                    f"write failed at page {page_idx}: "
                                    f"{type(e).__name__}: {str(e)[:160]}"
                                )
                                print(
                                    f"  ERROR: Failed writing idx={idx}, region_id={int(region_id)} "
                                    f"at page {page_idx}. Region will be skipped."
                                )
                                break

                            del crop
                            if "page" in locals():
                                del page
            except Exception as e:
                region_failed = True
                region_fail_reason = f"writer setup/read failed: {type(e).__name__}: {str(e)[:160]}"

            if region_failed:
                failed_regions.append(
                    {
                        "region_id": int(region_id),
                        "reason": region_fail_reason,
                    }
                )
                if os.path.exists(out_path):
                    try:
                        os.remove(out_path)
                    except Exception:
                        pass
                continue

            if corrupted_pages:
                print(
                    f"idx={idx} saved region {region_num}/{n_regions} "
                    f"id={region_id} [{ymin}:{ymax}, {xmin}:{xmax}] "
                    f"(pages with decompression errors filled with zeros: {corrupted_pages})"
                )
            else:
                print(
                    f"idx={idx} saved region {region_num}/{n_regions} "
                    f"id={region_id} [{ymin}:{ymax}, {xmin}:{xmax}]"
                )

        tiles_note = {}
        if reader == "tiles":
            log_path = os.path.join(tissue_extract_dir_01, f"{file_tag}_corrupt_tiles.csv")
            if bad_tiles:
                pd.DataFrame(bad_tiles).to_csv(log_path, index=False)
                print(f"  {len(bad_tiles)} unreadable tile(s) filled with zeros, listed in {log_path}")
            elif os.path.exists(log_path):
                os.remove(log_path)   # from an earlier run
            tiles_note = {"corrupt_tiles": len(bad_tiles)}

        extraction_summary.append(
            {
                **tiles_note,
                "idx": idx,
                "file": active_file,
                "region_spec": region_spec,
                "selected_region_ids": ",".join(map(str, selected_region_ids)),
                "n_regions": n_regions,
                "corrupted_pages": ",".join(map(str, sorted(all_corrupted_pages))) if all_corrupted_pages else "none",
                "failed_regions": "; ".join(
                    f"{x['region_id']} ({x['reason']})" for x in failed_regions
                ) if failed_regions else "none",
            }
        )

    summary = pd.DataFrame(extraction_summary)
    return summary.sort_values("idx") if len(summary) else summary   # empty: no slide had regions



def save_labelled_tissue_v2(
    file_path,
    tissueframes_sorted_by_idx,
    tissue_extract_dir_01,
    region_spec_table,
    region_col="region1",
    padding=50,
    downscale_factor=64,
    default_region_spec=None,
    show_plots=False,
):
    """
    Extract and save selected region crops from one or more qptiff files.
    
    This function loads the ENTIRE qptiff file into RAM (unlike extract_regions_from_spec_table
    which streams pages), making it faster for smaller files but more memory-intensive.

    Parameters
    ----------
    file_path : list[str]
        Full paths to qptiff files.
    tissueframes_sorted_by_idx : dict[int, pd.DataFrame]
        Per-file tissueframe with x/y pixel assignments and region labels.
    tissue_extract_dir_01 : str
        Output directory for extracted region tiffs.
    region_spec_table : pd.DataFrame
        Table with columns ['idx', 'region_spec'] describing selected regions per file index.
    region_col : str
        Column name in tissueframe containing region labels.
    padding : int
        Padding in full-resolution pixels around each bounding box.
    downscale_factor : int
        Downscale factor used to create tissueframe coordinates.
    default_region_spec : str | None
        Optional fallback spec for indices missing from region_spec_table.
    show_plots : bool
        Whether to display plt.imshow() for each extracted region (default False).

    Returns
    -------
    pd.DataFrame
        Extraction summary with one row per processed file index.
    """
    from tqdm.notebook import tqdm

    n_files = len(file_path)
    bad_idx = region_spec_table.loc[
        ~region_spec_table["idx"].between(0, n_files - 1), "idx"
    ].tolist()
    if bad_idx:
        raise ValueError(f"Invalid idx in region_spec_table: {bad_idx}. Valid range is 0..{n_files-1}")

    if region_spec_table["idx"].duplicated().any():
        dup = sorted(
            region_spec_table.loc[region_spec_table["idx"].duplicated(), "idx"].unique().tolist()
        )
        raise ValueError(f"Duplicate idx in region_spec_table: {dup}")

    region_spec_lookup = {
        int(r.idx): str(r.region_spec)
        for r in region_spec_table.itertuples(index=False)
    }

    extraction_summary = []

    idx_list = sorted(tissueframes_sorted_by_idx.keys())
    if len(idx_list) == 0:
        raise ValueError("tissueframes_sorted_by_idx is empty. Run watershed/sorting cell first.")

    for idx in idx_list:
        active_file_path = file_path[idx]
        active_file = os.path.basename(active_file_path)
        file_tag = os.path.splitext(active_file)[0]

        if idx in region_spec_lookup:
            region_spec = region_spec_lookup[idx]
        elif default_region_spec is not None:
            region_spec = default_region_spec
        else:
            print(f"Skipping idx={idx} ({active_file}): no region_spec provided")
            continue

        tissueframe = tissueframes_sorted_by_idx[idx].copy()

        available_region_ids = sorted(tissueframe[region_col].astype(int).unique().tolist())
        selected_region_ids = parse_region_spec(region_spec, available_ids=available_region_ids)

        if not selected_region_ids:
            print(f"Skipping idx={idx} ({active_file}): region_spec '{region_spec}' selected no regions")
            continue

        tissueframe2 = tissueframe.groupby(region_col).agg(["min", "max"])
        tissueframe2_sel = tissueframe2.loc[tissueframe2.index.isin(set(selected_region_ids))].copy()
        n_regions = len(tissueframe2_sel)

        # Load entire qptiff into RAM
        print(f"idx={idx} | file={active_file} | region_spec='{region_spec}' | selected={selected_region_ids}")
        print(f"  Reading entire qptiff into RAM (this may use significant memory)...")
        
        try:
            currim = tifffile.imread(active_file_path)
        except Exception as e:
            print(f"ERROR loading qptiff file {active_file}: {e}")
            continue

        # Ensure 3D shape (pages, height, width)
        if len(currim.shape) != 3:
            print(f"WARNING: Image shape {currim.shape} is not 3D. Attempting to reshape...")
            if len(currim.shape) == 2:
                currim = currim[np.newaxis, :, :]  # Add page dimension
            else:
                print(f"ERROR: Cannot handle {len(currim.shape)}D images")
                continue

        for region_num, (region_id, row) in enumerate(tissueframe2_sel.iterrows(), start=1):
            ymin = max(0, int(row["y"]["min"]) * downscale_factor - padding)
            ymax = min(currim.shape[1], int(row["y"]["max"]) * downscale_factor + padding)
            xmin = max(0, int(row["x"]["min"]) * downscale_factor - padding)
            xmax = min(currim.shape[2], int(row["x"]["max"]) * downscale_factor + padding)

            out_path = os.path.join(
                tissue_extract_dir_01,
                f"{file_tag}_reg{int(region_id):03d}.tif",
            )

            try:
                # Extract crop from the in-RAM image (all pages at once)
                subim = currim[:, ymin:ymax, xmin:xmax]

                # Show plot if requested
                if show_plots:
                    plt.imshow(subim[0])
                    plt.title(f"idx={idx} Extracting region {region_id}")
                    plt.show()

                # Write to file
                tifffile.imwrite(out_path, subim, compression=None)

                print(
                    f"idx={idx} saved region {region_num}/{n_regions} "
                    f"id={region_id} [{ymin}:{ymax}, {xmin}:{xmax}]"
                )
            except Exception as e:
                print(f"ERROR saving region {region_id}: {e}")
                continue

        # Delete the large array from RAM once done with this file
        del currim

        extraction_summary.append(
            {
                "idx": idx,
                "file": active_file,
                "region_spec": region_spec,
                "selected_region_ids": ",".join(map(str, selected_region_ids)),
                "n_regions": n_regions,
            }
        )

    summary = pd.DataFrame(extraction_summary)
    return summary.sort_values("idx") if len(summary) else summary   # empty: no slide had regions



def _normalize_threshold_percentile_bounds(thresholds):
    """Return (low, high) as normalized 0..1 floats.

    Accepts either a 2-item list/tuple of percentile bounds in 0..1 format,
    a scalar upper percentile in 0..1 or 0..100 format.
    """
    if thresholds is None:
        thresholds = (0.0, 0.995)

    if np.isscalar(thresholds):
        thresholds = (0.0, float(thresholds))

    bounds = np.asarray(thresholds, dtype=float).ravel()
    if bounds.size != 2:
        raise ValueError(
            "threshold_combined_membrane_precentile must be a 2-item sequence "
            "(lower, upper) in normalized 0..1 format."
        )

    low, high = map(float, bounds)

    if low > high:
        low, high = high, low

    if any(val > 1.0 for val in (low, high)):
        low /= 100.0
        high /= 100.0

    if not (0.0 <= low <= 1.0 and 0.0 <= high <= 1.0):
        raise ValueError(
            "threshold bounds must be in the normalized range 0..1; "
            f"got {(low, high)}."
        )

    return low, high


def membrane_channel_setup(
    tif,
    membrane_config,
    tissue_extract_dir_01,
    data_path,
    segmentation_dir_02,
    colormap="magma",
    plot_subdir="01_segmentation_channels_setup",
    input_format="Multichannel",
    eps=1e-6,
    threshold_combined_membrane_precentile=(0.0, 0.995),
    use_combined_membrane_threshold=True,
):
    """
    Build and visualize a weighted membrane-combination channel for one tif file.

    Parameters
    ----------
    tif : str
        TIFF filename located in tissue_extract_dir_01.
    membrane_config : dict[str, tuple[float, float, float]]
        Mapping channel -> (clip_percentile_low, clip_percentile_high, weight).
    tissue_extract_dir_01 : str
        Directory containing tif ROIs.
    data_path : str
        Directory containing the per-slide channel files <slide>_channelnames.txt.
    segmentation_dir_02 : str
        Segmentation output root used for preview plot folder.
    colormap : str
        Colormap used for visualization.
    plot_subdir : str
        Subfolder inside segmentation_dir_02 where the preview PNG is stored.
    input_format : str
        Forwarded to SPACEc format_CODEX helper.
    eps : float
        Small denominator stabilizer for normalization.
    threshold_combined_membrane_precentile : tuple[float, float] | list[float] | float
        Lower and upper percentile bounds for the combined membrane signal, in
        normalized 0..1 format (for example, (0.0, 0.995)). Single-value inputs
        are treated as legacy upper-percentile values and converted to 0..1.
    use_combined_membrane_threshold : bool
        If True, clip the combined signal to the selected percentile bounds and
        normalize within that range. If False, fall back to max-based
        normalization.

    Returns
    -------
    tuple[list[str], np.ndarray, str]
        membrane_channel_list, segmentation_data, saved_figure_path
    """
    import skimage.io

    membrane_channel_list = list(membrane_config.keys())
    print(f"Membrane channels to be used: {membrane_channel_list}")

    plot_dir = os.path.join(segmentation_dir_02, plot_subdir)
    os.makedirs(plot_dir, exist_ok=True)

    stem = os.path.splitext(tif)[0]

    img = skimage.io.imread(os.path.join(tissue_extract_dir_01, tif))
    from . import channels as chn
    channel_names = chn.region_channels(data_path, tif)   # this region's slide (page order differs between slides)

    image_dict, _ = sp._shared.segmentation.format_CODEX(
        image=img,
        channel_names=channel_names,
        input_format=input_format,
    )

    combined_data = np.zeros(image_dict[membrane_channel_list[0]].shape, dtype=np.float32)

    for ch in membrane_channel_list:
        if ch not in image_dict:
            continue

        x = image_dict[ch].astype(np.float32)
        p_low, p_high, weight = membrane_config[ch]

        lo, hi = np.percentile(x, [p_low, p_high])
        x_clipped = np.clip(x, lo, hi)
        x_normalized = (x_clipped - lo) / (hi - lo + eps)
        combined_data += weight * x_normalized

    if use_combined_membrane_threshold:
        lower_percentile, upper_percentile = _normalize_threshold_percentile_bounds(
            threshold_combined_membrane_precentile
        )
        lower_clip, upper_clip = np.percentile(
            combined_data,
            [lower_percentile * 100.0, upper_percentile * 100.0],
        )
        combined_data = np.clip(combined_data, lower_clip, upper_clip)
        if upper_clip > lower_clip:
            combined_data = (combined_data - lower_clip) / (upper_clip - lower_clip + eps)
        combined_threshold = upper_clip
    else:
        combined_threshold = combined_data.max()
        if combined_threshold > 0:
            combined_data = combined_data / combined_threshold

    combined_data = np.clip(combined_data, 0, 1)

    segmentation_data = combined_data
    print(
        "Combined membrane normalization bounds:",
        (lower_percentile, upper_percentile),
        "| clip range:",
        (lower_clip, upper_clip),
    )

    fig = plt.figure(figsize=(14, 10))
    gs = fig.add_gridspec(1, 2, width_ratios=[3, 1], wspace=0.3)

    ax_img = fig.add_subplot(gs[0])
    im = ax_img.imshow(segmentation_data, cmap=colormap, vmin=0, vmax=1)
    ax_img.set_title("Membrane Segmentation Channels (with MEMBRANE_CONFIG)")
    ax_img.axis("off")
    cbar = plt.colorbar(im, ax=ax_img, fraction=0.046, pad=0.04)
    cbar.set_label("Norm. membrane")

    ax_legend = fig.add_subplot(gs[1])
    ax_legend.axis("off")

    config_text = "MEMBRANE_CONFIG\n" + "=" * 35 + "\n\n"
    for ch, (p_low, p_high, weight) in membrane_config.items():
        config_text += f"{ch}:\n"
        config_text += f"  Clip: [{p_low}, {p_high}]%\n"
        config_text += f"  Weight: {weight:.1f}\n\n"

    lower_percentile, upper_percentile = _normalize_threshold_percentile_bounds(
        threshold_combined_membrane_precentile
    )
    config_text += "Global threshold:\n"
    config_text += (
        f"  Upper and lower percentiles: [{lower_percentile:.3f}, {upper_percentile:.3f}]\n"
    )
    config_text += "  Mode: clip + normalize\n\n"

    ax_legend.text(
        0.05,
        0.95,
        config_text,
        transform=ax_legend.transAxes,
        fontfamily="monospace",
        fontsize=10,
        verticalalignment="top",
        bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.5),
    )

    plt.tight_layout()

    file_name = os.path.join(plot_dir, stem + "_segmentation_channels.png")
    plt.savefig(file_name, format="png", dpi=300, bbox_inches="tight")
    print(f"Saved: {file_name}")
    plt.show()

    vmin = segmentation_data.min()
    vmax = segmentation_data.max()
    print("Min value:", vmin)
    print("Max value:", vmax)

    return membrane_channel_list, segmentation_data, file_name

# this function is a wrapper around SPACEc segmentation that will batch-segment tif ROIs and 
# makes sure that the seg ouput pickle is stored immediately rather then being added into the 
# seg_outputs dictionary first. This is a safety measure to avoid losing seg outputs if the notebook crashes during segmentation of a large batch of ROIs.:
def batch_segment_pickle_plot_then_store(
    tif_files,
    tissue_extract_dir_01,
    data_path,
    segmentation_dir_02,
    pickle_dir,
    membrane_channel_list,
    membrane_config=None,
    n_subsamples=9,
    n_panel_columns=3,
    tile_size=200,
    random_seed=1,
    seg_method="mesmer",
    nuclei_channel="DAPI",
    diameter=None,
    use_gpu=False,
    input_format="Multichannel",
    resize_factor=1,
    size_cutoff=0,
    show_subsample=False,
    plot_subdir="03_Mesmer_segmentation_masks",
    overlay_dpi=600,
    subsamples_dpi=300,
    threshold_combined_membrane_precentile=99.0,
    use_combined_membrane_threshold=True,
    patch_before_first=False,
):
    """
    Batch-segment tif ROIs and process each ROI in this strict order:
    1) run segmentation, 2) save pickle immediately, 3) plot masks, 4) store in seg_outputs.

    Parameters
    ----------
    tif_files : list[str]
        ROI tif filenames (relative to tissue_extract_dir_01).
    tissue_extract_dir_01 : str
        Directory containing tif ROIs.
    data_path : str
        Directory containing the per-slide channel files <slide>_channelnames.txt.
    segmentation_dir_02 : str
        Output directory for segmentation artifacts from SPACEc.
    pickle_dir : str
        Directory where per-ROI seg_output pickles are written.
    membrane_channel_list : list[str]
        Channels passed to SPACEc membrane_channel_list.
    membrane_config : dict[str, tuple[float, float, float]] | None
        Mapping of membrane channel names to (low percentile, high percentile, weight).
    n_subsamples, n_panel_columns, tile_size, random_seed : int
        Parameters forwarded to sp.pl.show_masks.
    seg_method, nuclei_channel, diameter, use_gpu, input_format, resize_factor, size_cutoff
        Parameters forwarded to sp.tl.cell_segmentation.
    show_subsample : bool
        Whether show_masks should display random subsamples.
    plot_subdir : str
        Folder inside segmentation_dir_02 where exported mask images are saved.
    overlay_dpi : int
        DPI used for full overlay figure export.
    subsamples_dpi : int
        DPI used for random tile subsample export.
    threshold_combined_membrane_precentile : tuple[float, float] | list[float] | float
        Lower and upper percentile bounds for the combined membrane signal in
        normalized 0..1 units (for example, (0.0, 0.995)). Legacy single-value
        inputs are accepted as an upper percentile and converted automatically.
    use_combined_membrane_threshold : bool
        If True, clip the combined membrane signal to the chosen percentile range
        and normalize within it. If False, fall back to max-based normalization.
    patch_before_first : bool
        False (default, the notebook so far): this function installs its membrane combination only after the
        first region is segmented, so the first region is segmented with whatever ``combine_channels`` SPACEc has
        at that moment (in notebook 02.1: the patch cell's version, without the global threshold). True: install
        it before the first region, so every region is segmented with the same combination (tools/segment_regions.py).

    Returns
    -------
    dict[str, object]
        seg_outputs keyed by ROI tag (e.g. reg001).
    """
    import math
    import random
    from tqdm.auto import tqdm

    os.makedirs(pickle_dir, exist_ok=True)
    plot_dir = os.path.join(segmentation_dir_02, plot_subdir)
    os.makedirs(plot_dir, exist_ok=True)

    if membrane_config is None:
        membrane_config = {}

    def combine_channels_with_clipping(image_dict, channel_list, new_channel_name, eps=1e-6):
        """Combine channels using the same clipped-and-thresholded membrane logic."""
        if not channel_list:
            print("Warning: No channels provided to combine.")
            return image_dict

        valid_channels = [ch for ch in channel_list if ch in image_dict]
        if not valid_channels:
            print(f"Warning: None of specified channels {channel_list} found in image_dict.")
            return image_dict

        print(
            f"Combining channels {valid_channels} into '{new_channel_name}' "
            "with per-channel clipping/normalization."
        )

        ref_image = image_dict[valid_channels[0]]
        out = np.zeros(ref_image.shape, dtype=np.float32)

        for ch in valid_channels:
            x = image_dict[ch].astype(np.float32)

            if ch in membrane_config:
                p_low, p_high, weight = membrane_config[ch]
            else:
                p_low, p_high, weight = 50, 99.95, 1.0

            lo, hi = np.percentile(x, [p_low, p_high])
            x_clipped = np.clip(x, lo, hi)
            x_normalized = (x_clipped - lo) / (hi - lo + eps)
            out += weight * x_normalized
            print(f"  '{ch}': clipped [{lo:.1f}, {hi:.1f}], weight={weight:.2f}")

        if use_combined_membrane_threshold:
            lower_percentile, upper_percentile = _normalize_threshold_percentile_bounds(
                threshold_combined_membrane_precentile
            )
            lower_clip, upper_clip = np.percentile(
                out,
                [lower_percentile * 100.0, upper_percentile * 100.0],
            )
            out = np.clip(out, lower_clip, upper_clip)
            if upper_clip > lower_clip:
                out = (out - lower_clip) / (upper_clip - lower_clip + eps)
            threshold_value = upper_clip
            threshold_mode = (
                f"percentile_range=({lower_percentile:.4f}, {upper_percentile:.4f})"
            )
        else:
            threshold_value = out.max()
            threshold_mode = "max"

        if threshold_value > 0 and not use_combined_membrane_threshold:
            out = out / threshold_value
        out = np.clip(out, 0, 1)

        image_dict[new_channel_name] = out
        print(
            f"  combined threshold mode: {threshold_mode} | threshold value={threshold_value:.4f}"
        )
        return image_dict

    import spacec.plotting._segmentation as plot_seg_module
    import spacec.tools._segmentation as tools_seg_module

    def install_combine():
        sp._shared.segmentation.combine_channels = combine_channels_with_clipping
        tools_seg_module.combine_channels = combine_channels_with_clipping
        plot_seg_module.combine_channels = combine_channels_with_clipping

    if patch_before_first:
        install_combine()

    #seg_outputs = {}
    total_rois = len(tif_files)
    progress_bar = tqdm(total=total_rois, unit="ROI")
    progress_bar.set_description(f"Segmenting 0 of {total_rois} ROIs")

    for index, tif in enumerate(tif_files, start=1):
        progress_bar.set_description(f"Segmenting {index} of {total_rois} ROIs")

        stem = os.path.splitext(tif)[0]
        output_key = stem.split("_X")[0]
        from . import channels as chn
        region_channel_file = chn.region_channels_file(data_path, tif)

        # 1) Segment current ROI.
        seg_output = sp.tl.cell_segmentation(
            file_name=os.path.join(tissue_extract_dir_01, tif),
            channel_file=region_channel_file,   # this region's slide: <slide>_channelnames.txt
            output_dir=segmentation_dir_02,
            seg_method=seg_method,
            nuclei_channel=nuclei_channel,
            diameter=diameter,
            use_gpu=use_gpu,
            output_fname=output_key,
            membrane_channel_list=membrane_channel_list,
            input_format=input_format,
            resize_factor=resize_factor,
            size_cutoff=size_cutoff,
        )

        # 2) Persist current ROI result immediately as a safety checkpoint.
        out_path = os.path.join(pickle_dir, f"seg_output_{output_key}.pickle")
        with open(out_path, "wb") as f:
            pickle.dump(seg_output, f)

        # 3) Plot/export masks for the current ROI.
        # Keep plotting aligned with whichever combine_channels implementation is active.
        install_combine()

        overlay_data, rgb_images = sp.pl.show_masks(
            seg_output=seg_output,
            nucleus_channel=nuclei_channel,
            additional_channels=membrane_channel_list,
            show_subsample=show_subsample,
            n=n_subsamples,
            tilesize=tile_size,
            rand_seed=random_seed,
        )

        # Persist the overlay for the QC section of 03.1 (read there as overlay_<region>.pickle).
        overlay_path = os.path.join(pickle_dir, f"overlay_{output_key}.pickle")
        with open(overlay_path, "wb") as f:
            pickle.dump(overlay_data, f)

        # Save full overlay figure.
        rgb_view = rgb_images[0, ...] if getattr(rgb_images, "ndim", 0) == 4 else rgb_images
        overlay_view = overlay_data[0, ...] if getattr(overlay_data, "ndim", 0) == 4 else overlay_data

        fig, ax = plt.subplots(1, 2, figsize=(12, 6))
        ax[0].imshow(rgb_view)
        ax[0].set_title("Raw data")
        ax[0].axis("off")

        ax[1].imshow(overlay_view)
        ax[1].set_title("Predictions")
        ax[1].axis("off")

        plt.tight_layout()
        plt.savefig(
            os.path.join(plot_dir, f"{output_key}_mask_overview.png"),
            format="png",
            dpi=overlay_dpi,
            bbox_inches="tight",
        )
        plt.close(fig)

        # Save random tile subsamples.
        overlay_for_tiles = (
            np.squeeze(overlay_data, axis=0)
            if getattr(overlay_data, "ndim", 0) == 4
            else overlay_data
        )
        rgb_for_tiles = (
            np.squeeze(rgb_images, axis=0)
            if getattr(rgb_images, "ndim", 0) == 4
            else rgb_images
        )

        if (
            overlay_for_tiles.shape[0] >= tile_size
            and overlay_for_tiles.shape[1] >= tile_size
        ):
            y_tiles = overlay_for_tiles.shape[0] // tile_size
            x_tiles = overlay_for_tiles.shape[1] // tile_size

            if x_tiles > 0 and y_tiles > 0:
                overlay_tiles = []
                rgb_tiles = []

                for j in range(y_tiles):
                    for i in range(x_tiles):
                        x_start = i * tile_size
                        y_start = j * tile_size

                        overlay_tiles.append(
                            overlay_for_tiles[
                                y_start:y_start + tile_size,
                                x_start:x_start + tile_size,
                            ]
                        )
                        rgb_tiles.append(
                            rgb_for_tiles[
                                y_start:y_start + tile_size,
                                x_start:x_start + tile_size,
                            ]
                        )

                n_tiles_to_show = min(n_subsamples, len(overlay_tiles))
                random.seed(random_seed)
                random_indices = random.sample(range(len(overlay_tiles)), n_tiles_to_show)

                n_cols = min(n_panel_columns, n_tiles_to_show)
                n_rows = math.ceil(n_tiles_to_show / n_cols)

                fig, axs = plt.subplots(
                    n_rows,
                    2 * n_cols,
                    figsize=(5 * 2 * n_cols, 5 * n_rows),
                )

                axs = np.asarray(axs)
                if axs.ndim == 1:
                    axs = axs.reshape(1, -1)

                for panel_ax in axs.flat:
                    panel_ax.axis("off")

                for idx, tile_idx in enumerate(random_indices):
                    row = idx // n_cols
                    col = idx % n_cols

                    raw_ax = axs[row, 2 * col]
                    pred_ax = axs[row, 2 * col + 1]

                    raw_ax.imshow(rgb_tiles[tile_idx])
                    raw_ax.set_title("Raw data")
                    raw_ax.axis("off")

                    pred_ax.imshow(overlay_tiles[tile_idx])
                    pred_ax.set_title("Predictions")
                    pred_ax.axis("off")

                plt.tight_layout()
                plt.savefig(
                    os.path.join(plot_dir, f"{output_key}_mask_detail.png"),
                    format="png",
                    dpi=subsamples_dpi,
                    bbox_inches="tight",
                )
                plt.close(fig)

        # 4) Only now add result to the batch dictionary.
        #seg_outputs[output_key] = seg_output
        progress_bar.update(1)

    progress_bar.close()
    #return seg_outputs


















# Set plotting style
# Type 2/TrueType fonts
sc.settings.set_figure_params(dpi=80, facecolor='white') 
# set the default color map to viridis, the below paramters can be chanaged
matplotlib.rcParams["image.cmap"] = 'viridis'

# scRNAseq settings from Stefan Peidlis script:
rcParams['pdf.fonttype'] = 42
rcParams['ps.fonttype'] = 42
# Arial font
rcParams['font.sans-serif'] = "Arial"
rcParams['font.family'] = "sans-serif"


tumor_type_palette = {
    'normal': 'tab:blue',
    'tumor': 'tab:orange'
}

tumor_type_palette_bright = {
    'normal': 'tab:cornflowerblue',
    'tumor': 'tab:salmon'
}
