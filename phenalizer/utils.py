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
from phenalizer import membrane

import numpy as np
import scanpy as sc
import matplotlib
from matplotlib import rcParams
from matplotlib.colors import BoundaryNorm, ListedColormap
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

def write_channelnames_txt(channel_names, output_dir):
    """Write the single channelnames.txt into output_dir and return its path.

    Only for the old notebooks of projects/KFO_project7 (not converted; its notebook 00 imports this). The
    pipeline does not use it: every slide has its own <slide>_channelnames.txt (phenalizer.channels).
    Remove it when KFO_project7 runs the master notebooks.
    """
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
    normalise="minmax",
    cutoff_table=None,
):
    """Build tissue-finding overview plots for all qptiff files and return processed images.

    The pages of ``channels_to_use`` are looked up by name per slide, in that slide's
    ``<slide>_channelnames.txt`` (phenalizer.channels; the page order differs between slides).

    ``normalise`` (settings: tissue_extraction.normalise), see phenalizer.extract.tissue_find_image:
    ``minmax`` (default, the old image): scaled from the slide's min to its max. ``glass``: pixels that are
    exactly 0 (tiles the scanner skipped) are ignored, the image is scaled from the glass level (0) to the
    median of the tissue (1), so the cut-offs mean the same on every slide. The plot then shows the image with
    gamma 0.5 on the same 0..1 colour range for every slide, and a histogram of the recorded pixels above the
    glass (no histogram_clip_percentile cut, log y-axis) with the slide's cut-offs as vertical lines.

    ``cutoff_table`` (optional, glass mode): DataFrame idx, lower_cutoff, upper_cutoff (settings.slide_tables),
    idx = position in ``file_path``; drawn into the histogram.

    Returns an extract.TissueImages dict {file name: image}, with ``.recorded`` (bool mask per slide) and
    ``.scaling`` (glass level etc. per slide).
    """
    from . import channels as chn
    from . import extract as ex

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

    resized_im_by_file = ex.TissueImages()
    cutoff_lookup = {}
    if cutoff_table is not None:
        cutoff_lookup = {int(r.idx): (float(r.lower_cutoff), float(r.upper_cutoff))
                         for r in cutoff_table.itertuples(index=False)}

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

        resized_im, recorded, info = ex.tissue_find_image(combined, downscale_factor, sigma, normalise)
        del combined
        resized_im_by_file[active_file] = resized_im
        resized_im_by_file.recorded[active_file] = recorded
        resized_im_by_file.scaling[active_file] = info
        if normalise == "glass":
            print(f"  glass level {info['glass']:.1f}, anchor (tissue median) {info['anchor']:.1f}, "
                  f"tissue pixels at 1: {100 * info['tissue_at_1']:.0f}%, "
                  f"recorded {100 * info['recorded_share']:.0f}% of the slide")

        image_ax = axes[active_file_idx, 0]
        hist_ax = axes[active_file_idx, 1]

        if normalise == "glass":   # gamma 0.5 as in the box map, the same colour range on every slide
            from matplotlib.colors import PowerNorm
            image_plot = image_ax.imshow(resized_im, cmap="viridis", norm=PowerNorm(gamma=0.5, vmin=0, vmax=1))
        else:
            image_plot = image_ax.imshow(resized_im, cmap="viridis")
        image_ax.set_title(f"Tissue find | [{active_file_idx}] {active_file}", fontsize=10)
        image_ax.set_axis_off()
        fig.colorbar(image_plot, ax=image_ax, fraction=0.046, pad=0.04)

        if normalise == "glass":
            # recorded pixels above the glass, all of them (no percentile cut), log counts, cut-offs drawn
            histogram_values = resized_im[recorded & (resized_im > 0)].ravel()
            hist_ax.hist(histogram_values, bins=histogram_bins, range=(0, 1), color="gray", edgecolor="black",
                         log=True)
            hist_ax.set_xlim(0, 1 + 3.0 / histogram_bins)   # the last bar (pixels clipped to 1) clear of the axis
            hist_ax.annotate(f"{100 * info['tissue_at_1']:.0f}% of the tissue at 1", xy=(1, 1),
                             xycoords=("data", "axes fraction"), xytext=(-4, -4), textcoords="offset points",
                             ha="right", va="top", fontsize=8)
            cuts = cutoff_lookup.get(active_file_idx)
            if cuts is not None:
                for value, name, colour in zip(cuts, ("lower_cutoff", "upper_cutoff"), ("tab:blue", "tab:red")):
                    hist_ax.axvline(value, color=colour, linewidth=1.2, label=f"{name} {value:g}")
                hist_ax.legend(fontsize=8, loc="upper center")
            hist_ax.set_title(f"Histogram | [{active_file_idx}] {active_file}", fontsize=10)
            hist_ax.set_xlabel("Intensity above glass (0 = glass, 1 = tissue median), recorded pixels")
            hist_ax.set_ylabel("Pixel count (log)")
        else:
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


# region selection spec strings ("1-12,!9"): phenalizer.extract.parse_region_spec
from .extract import parse_region_spec  # noqa: E402,F401


EXCLUDED_GREY = "#9a9a9a"   # regions outside the slide's regions spec (region-number map)


def detect_tissue_ROIs(
    file_path,
    resized_im_by_file,
    tissue_extract_dir_01,
    cutoff_table,
    default_cutoffs=None,
    output_filename="TMA_layout_all_qptiff_side_by_side_v2.png",
    numbering="y_then_x",
    row_gap=0.5,
    box_map=True,
    box_map_filename="region_maps_all_TMA.png",
    map_slides=None,
    region_spec_table=None,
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
    box_map : bool
        Also write the box map (phenalizer.extract.plot_region_box_map): the brightened slide image with
        one cyan box per region, labelled with the region (= crop) number, title with the cut-offs.
        False skips it (tests, batch jobs). The coloured map above is written either way.
    box_map_filename : str
        Name of the box map in tissue_extract_dir_01 (all slides side by side).
    map_slides : list[str] | None
        None: box map of every slide. ["TMA6"]: only these slides, large, in region_maps_TMA6.png
        ("all_TMA" in box_map_filename replaced by the names).
    region_spec_table : pd.DataFrame | dict | None
        The slides' ``regions`` specs (settings.slide_tables: columns idx, region_spec). Regions outside a
        slide's spec are grey in both maps; None or a slide without spec: all regions in colour.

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

    from .extract import selected_ids
    grey = ListedColormap([EXCLUDED_GREY])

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

        sel = selected_ids(region_spec_table, idx, tissueframe["region1"].unique())
        label_image_sorted = np.full((y_max, x_max), np.nan, dtype=float)
        label_image_sorted[
            tissueframe["y"].astype(int),
            tissueframe["x"].astype(int),
        ] = tissueframe["region1"].astype(float)
        excluded_px = ~np.isnan(label_image_sorted) & ~np.isin(label_image_sorted, list(sel))

        im = ax.imshow(
            np.where(excluded_px, np.nan, label_image_sorted),
            cmap=cmap,
            norm=norm,
            interpolation="nearest",
        )
        if excluded_px.any():   # regions outside the slide's regions spec
            ax.imshow(np.where(excluded_px, 1.0, np.nan), cmap=grey, vmin=0, vmax=1, interpolation="nearest")

        centers_sorted = (
            tissueframe.groupby("region1")[["x", "y"]].mean().reset_index()
        )

        for _, row in centers_sorted.iterrows():
            on = int(row["region1"]) in sel
            txt = ax.text(
                row["x"],
                row["y"],
                str(int(row["region1"])),
                ha="center",
                va="center",
                fontsize=8,
                color="white" if on else "#d0d0d0",
                fontweight="bold" if on else "normal",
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

    if box_map:
        from .extract import plot_region_box_map
        plot_region_box_map(file_path, resized_im_by_file, tissueframes_sorted_by_idx, summary_df,
                            tissue_extract_dir_01, box_map_filename, map_slides=map_slides,
                            region_specs=region_spec_table)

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
    record=None,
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

    record : dict | None
        {qptiff file name: {column: value}}: the settings values of the crop record (phenalizer.extract.crop_record:
        normalise, cut-offs, sigma, channels, regions spec, glass level/anchor, settings file sha256). None: these
        columns stay empty.

    Every region TIFF written is listed in <slide>_handover.csv in the same folder (phenalizer.extract.write_manifest;
    the format of tools/handover_crops.py): file, bytes, sha256 (whole file), then the record of how it was made
    (extract.RECORD_COLUMNS: region_id, box on the slide y0/x0/h/w, and per slide the settings values, padding,
    downscale_factor, qptiff, code_commit, written_at). Region TIFFs of a slide that are already there are
    overwritten, with one note per slide. After the slide's manifest is written, every file of that slide's regions
    that is not in it (region TIFF and its per-region files) is renamed in place to <name>.stale (an older .stale of
    the same name is replaced), with one note per slide; a region written again removes its own .stale files.
    Nothing is moved or deleted otherwise, and other slides are never touched.

    Returns
    -------
    pd.DataFrame
        Extraction summary with one row per processed file index.
    """
    from tqdm.notebook import tqdm
    from . import extract as ex

    commit = ex.code_commit()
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
        manifest_rows = []           # <slide>_handover.csv: file, bytes, sha256 + record of every region TIFF written
        slide_record = {k: "" for k in ex.RECORD_COLUMNS[5:]}
        slide_record.update((record or {}).get(active_file) or {})
        slide_record.update(downscale_factor=downscale_factor, padding=padding, qptiff=active_file,
                            code_commit=commit)

        # crops of this slide from an earlier run: a note, then they are overwritten (never a stop)
        earlier = glob.glob(os.path.join(glob.escape(str(tissue_extract_dir_01)), glob.escape(file_tag) + "_reg*.tif"))
        if earlier:
            print(f"{file_tag}: {len(earlier)} files already there, overwriting")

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

            manifest_rows.append({**ex.manifest_row(tissue_extract_dir_01, os.path.basename(out_path)),
                                  "region_id": int(region_id), "y0": ymin, "x0": xmin,
                                  "h": ymax - ymin, "w": xmax - xmin})
            ex.remove_own_stale(tissue_extract_dir_01, os.path.basename(out_path))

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

        # manifest of exactly the region TIFFs written now (rows of files not written this time are dropped)
        old_manifest = ex.read_manifest(tissue_extract_dir_01, file_tag) or {}
        dropped = sorted(set(old_manifest) - {r["file"] for r in manifest_rows})
        if dropped:
            print(f"  manifest: {len(dropped)} row(s) of an earlier run removed (not written now), e.g. {dropped[:3]}")
        written_at = datetime.now().isoformat(timespec="seconds")
        manifest = ex.write_manifest(tissue_extract_dir_01, file_tag,
                                     [{**r, **slide_record, "written_at": written_at} for r in manifest_rows])
        print(f"  manifest: {manifest} ({len(manifest_rows)} region TIFFs)")
        stale = ex.mark_stale(tissue_extract_dir_01, file_tag, [r["file"] for r in manifest_rows])
        if stale:
            print(f"  {file_tag}: {len(stale)} file(s) of regions not in the new manifest renamed to .stale: "
                  + ", ".join(stale))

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



def _refuse_legacy(func, legacy):
    if legacy:
        raise TypeError(
            f"{func}: {sorted(legacy)} no longer exist (2026-12-02). Pass recipe=settings.membrane_recipe() "
            "(or phenalizer.membrane.make_recipe(membrane_config, global_threshold)): one recipe for the preview, "
            "the test segmentation and the batch run.")


# What install_membrane_recipe put into SPACEc, and the membrane image SPACEc built last.
_INSTALLED = {"recipe": None, "last": None}


def install_membrane_recipe(recipe, verbose=True):
    """Make SPACEc build the membrane image with ``membrane.combine_membrane(recipe)`` (instead of its max projection).

    SPACEc calls combine_channels in three places (segmentation input, both mask plots); all three are replaced.
    Called by the test segmentation cell and by batch_segment_pickle_plot_then_store before every region, so
    Mesmer and the mask plots always get the recipe's image. SPACEc must ask for exactly the recipe's channels
    (membrane_channel_list = list(recipe["membrane"])), otherwise it stops. installed_membrane_image() tells
    what was handed over last (md5 of the image, recipe fingerprint).
    """
    import spacec.plotting._segmentation as plot_seg_module
    import spacec.tools._segmentation as tools_seg_module

    channels = list(recipe["membrane"])

    def combine_channels(image_dict, channel_list, new_channel_name):
        if list(channel_list) != channels:
            raise membrane.MembraneRecipeError(
                f"SPACEc asked for membrane channels {list(channel_list)}, recipe {recipe['fingerprint']} has "
                f"{channels}: pass membrane_channel_list=list(recipe['membrane']).")
        image = membrane.combine_membrane(image_dict, recipe)
        image_dict[new_channel_name] = image
        _INSTALLED["last"] = {"fingerprint": recipe["fingerprint"], "md5": membrane.image_md5(image),
                              "shape": image.shape}
        return image_dict

    combine_channels.recipe = recipe
    sp._shared.segmentation.combine_channels = combine_channels
    tools_seg_module.combine_channels = combine_channels
    plot_seg_module.combine_channels = combine_channels
    _INSTALLED["recipe"] = recipe
    if verbose:
        print(f"SPACEc membrane image: recipe {recipe['fingerprint']} installed (version {recipe.get('version')})")
    return combine_channels


def check_segmentation_output(seg_output, tif):
    """Stop when SPACEc's cell_segmentation failed: it prints the error and returns None instead of raising."""
    if seg_output is None:
        raise RuntimeError(
            f"SPACEc segmentation of {tif} failed (its message is printed above). Common cause: the Mesmer weights "
            f"are looked up in mesmer_model_dir of the config file, else in models/Mesmer_model/ relative to the "
            f"working directory ({os.getcwd()}): set mesmer_model_dir, or start from the project folder that holds "
            "models/Mesmer_model.")
    return seg_output


def installed_membrane_image():
    """{fingerprint, md5, shape} of the membrane image SPACEc built last (None before the first one)."""
    return _INSTALLED["last"]


def membrane_channel_setup(
    tif,
    recipe,
    tissue_extract_dir_01,
    data_path,
    segmentation_dir_02,
    colormap="magma",
    plot_subdir="01_segmentation_channels_setup",
    input_format="Multichannel",
    show=True,
    **legacy,
):
    """
    Build and plot the membrane image of one tif with the recipe (``membrane.combine_membrane``), the same image
    Mesmer gets in the test segmentation and the batch run.

    Parameters
    ----------
    tif : str
        TIFF filename located in tissue_extract_dir_01.
    recipe : dict
        settings.membrane_recipe(): membrane {channel: (low, high, weight)}, global_threshold, fingerprint.
    tissue_extract_dir_01, data_path, segmentation_dir_02 : str
        Crops, the per-slide channel files <slide>_channelnames.txt, segmentation output root.
    colormap, plot_subdir : str
        Colormap; subfolder of segmentation_dir_02 for the PNG.
    input_format : str
        Forwarded to SPACEc format_CODEX.
    show : bool
        plt.show() the figure (False: only save it).

    Returns
    -------
    tuple[list[str], np.ndarray, str]
        membrane_channel_list, segmentation_data (the membrane image), saved_figure_path.
        The image's md5 is printed (compare: installed_membrane_image() after the test segmentation).
    """
    _refuse_legacy("membrane_channel_setup", legacy)
    import skimage.io

    membrane_channel_list = list(recipe["membrane"])
    print("\n".join(membrane.recipe_lines(recipe)))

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
    segmentation_data = membrane.combine_membrane(image_dict, recipe)

    fig = plt.figure(figsize=(14, 10))
    gs = fig.add_gridspec(1, 2, width_ratios=[3, 1], wspace=0.3)

    ax_img = fig.add_subplot(gs[0])
    im = ax_img.imshow(segmentation_data, cmap=colormap, vmin=0, vmax=1)
    ax_img.set_title(f"Membrane image for Mesmer (recipe {recipe['fingerprint']})")
    ax_img.axis("off")
    cbar = plt.colorbar(im, ax=ax_img, fraction=0.046, pad=0.04)
    cbar.set_label("Norm. membrane")

    ax_legend = fig.add_subplot(gs[1])
    ax_legend.axis("off")

    config_text = "MEMBRANE RECIPE " + recipe["fingerprint"] + "\n"
    if recipe.get("version"):
        config_text += f"version {recipe['version']}\n"
    config_text += "=" * 35 + "\n\n"
    for ch, (p_low, p_high, weight) in recipe["membrane"].items():
        config_text += f"{ch}:\n"
        config_text += f"  Clip: [{p_low}, {p_high}]%\n"
        config_text += f"  Weight: {weight}\n\n"
    g_low, g_high = recipe["global_threshold"]
    config_text += "Global threshold:\n"
    config_text += f"  Lower and upper percentiles: [{g_low}, {g_high}]\n"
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
    if show:
        plt.show()
    else:
        plt.close(fig)

    print(f"Min/Max: {segmentation_data.min():.4f} / {segmentation_data.max():.4f} | "
          f"membrane image md5 {membrane.image_md5(segmentation_data)}")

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
    recipe,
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
    name_suffix="",
    slim=False,
    model_path="./models",
    **legacy,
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
    recipe : dict
        settings.membrane_recipe(): the membrane image of every region is built with it
        (``membrane.combine_membrane``, installed into SPACEc before each region, the first one included).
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
    name_suffix : str
        Added to every output name after the region (features, pickles, mask PNGs): "__<seg_model>" from
        phenalizer.segmentation (file names with the seg_model ID, phenalizer/segstate.py). "" = the old names.
    slim : bool
        True (phenalizer.segmentation): masks_<key>.npz (label image only) and overlay_<key>.npz (uint8, half size)
        instead of seg_output_<key>.pickle (crop twice + masks) and overlay_<key>.pickle (float32): see
        segstate.save_masks / save_overlay. False = the old pickles (old callers).
    model_path : str
        Folder that holds Mesmer_model/MultiplexSegmentation, given to sp.tl.cell_segmentation
        (phenalizer.segmentation.check_mesmer_model: config mesmer_model_dir). Default "./models", SPACEc's own.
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

    _refuse_legacy("batch_segment_pickle_plot_then_store", legacy)
    membrane_channel_list = list(recipe["membrane"])
    print("\n".join(membrane.recipe_lines(recipe)))

    #seg_outputs = {}
    total_rois = len(tif_files)
    progress_bar = tqdm(total=total_rois, unit="ROI")
    progress_bar.set_description(f"Segmenting 0 of {total_rois} ROIs")

    for index, tif in enumerate(tif_files, start=1):
        progress_bar.set_description(f"Segmenting {index} of {total_rois} ROIs")

        stem = os.path.splitext(tif)[0]
        output_key = stem.split("_X")[0] + name_suffix
        from . import channels as chn
        region_channel_file = chn.region_channels_file(data_path, tif)

        # 1) Segment current ROI, with the recipe's membrane image (installed before every region, the first too).
        install_membrane_recipe(recipe, verbose=(index == 1))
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
            model_path=model_path,   # folder with Mesmer_model/ (segmentation.check_mesmer_model); SPACEc's default
        )

        check_segmentation_output(seg_output, tif)

        # 2) Persist current ROI result immediately as a safety checkpoint (slim: the masks only).
        from . import segstate
        if slim:
            segstate.save_masks(os.path.join(pickle_dir, f"masks_{output_key}.npz"), seg_output)
        else:
            with open(os.path.join(pickle_dir, f"seg_output_{output_key}.pickle"), "wb") as f:
                pickle.dump(seg_output, f)

        # 3) Plot/export masks for the current ROI (show_masks builds the membrane image with the same recipe).
        overlay_data, rgb_images = sp.pl.show_masks(
            seg_output=seg_output,
            nucleus_channel=nuclei_channel,
            additional_channels=membrane_channel_list,
            show_subsample=show_subsample,
            n=n_subsamples,
            tilesize=tile_size,
            rand_seed=random_seed,
        )

        # Persist the overlay for the QC section of 03.1 (read there with segstate.load_overlay).
        if slim:
            segstate.save_overlay(os.path.join(pickle_dir, f"overlay_{output_key}.npz"), overlay_data)
        else:
            with open(os.path.join(pickle_dir, f"overlay_{output_key}.pickle"), "wb") as f:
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
