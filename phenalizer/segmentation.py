"""Segment regions: the one function behind notebook 02.1's batch cell, notebook 02.2 and tools/segment_regions.py.

Per region (``segment_regions``): the region's seg_model (metadata.csv, else segmentation.active; see
phenalizer/segstate.py) -> its segmentation version -> that version's membrane recipe; the region is segmented only
if it is missing or out of date, into a staging folder, then renamed into place (segstate.run_region). Previews
(01_segmentation_channels_setup for the preview region, 02_segmentation_channels_preview) are drawn with the same
recipe. The batch function gets the same arguments everywhere (``BATCH_ARGS``), so notebook and runner agree.
"""
import os

from phenalizer import segstate

# The arguments of utils.batch_segment_pickle_plot_then_store besides folders, recipe and channels (= 02.1's cell).
BATCH_ARGS = dict(
    n_subsamples=9,
    n_panel_columns=3,
    tile_size=200,
    random_seed=1,
    seg_method="mesmer",
    use_gpu=False,
    input_format="Multichannel",
    resize_factor=1,
    size_cutoff=0,
    show_subsample=False,
    plot_subdir=segstate.MASK_SUBDIR,
    overlay_dpi=600,
    subsamples_dpi=300,
    slim=True,               # masks_/overlay_<...>.npz, not the pickles (segstate.save_masks / save_overlay)
)


class SegmentationError(RuntimeError):
    pass


def preview_region(settings, crop_dir):
    """segmentation.preview_region, else the first region TIFF (as in the membrane setup cell)."""
    return settings["segmentation"]["preview_region"] or sorted(
        f for f in os.listdir(str(crop_dir)) if f.lower().endswith(".tif"))[0]


def check_channels(ctx, tif, recipe):
    """Nuclei and membrane channels must be on this region's slide (else the batch would fail late)."""
    from phenalizer import channels
    names = channels.region_channels(ctx.data_path, tif)
    missing = [c for c in [ctx.settings["segmentation"]["nuclei_channel"], *recipe["membrane"]] if c not in names]
    if missing:
        raise SegmentationError(f"{tif}: channel(s) {missing} not in "
                                f"{channels.region_channels_file(ctx.data_path, tif)}")


def check_mesmer_model(model_dir=None):
    """The folder to give SPACEc as ``model_path``; stops unless it holds Mesmer_model/MultiplexSegmentation.

    ``model_dir``: the config's ``mesmer_model_dir`` (directories.mesmer_model_dir, one folder per machine); None =
    ``./models``, i.e. models/ in the working directory (the project folder), SPACEc's own default, as before.
    Checked before any region is segmented, instead of SPACEc's download attempt (fails on the HPC compute nodes)."""
    path = "./models" if model_dir is None else str(model_dir)
    full = os.path.join(os.path.expanduser(path), "Mesmer_model", "MultiplexSegmentation")
    if not os.path.isdir(full):
        where = ("mesmer_model_dir of the config file" if model_dir is not None
                 else f"models/ in the working directory {os.getcwd()} (no mesmer_model_dir in the config file)")
        raise SegmentationError(
            f"Mesmer model not found: {os.path.abspath(full)} ({where}). SPACEc would try to download it, which fails "
            "on the HPC compute nodes. Copy Mesmer_model/ (not in git) from projects/test_run/models/ there, or set "
            "mesmer_model_dir in the config file to a folder that holds Mesmer_model/MultiplexSegmentation.")
    return path


def apply_thread_env():
    """TF_NUM_INTRAOP_THREADS / TF_NUM_INTEROP_THREADS (set by tools/hpc/segment.sbatch) given to TensorFlow
    explicitly, before Mesmer runs. Nothing set = TensorFlow's default (all CPUs), as before."""
    intra, inter = os.environ.get("TF_NUM_INTRAOP_THREADS"), os.environ.get("TF_NUM_INTEROP_THREADS")
    if not intra and not inter:
        return None
    import tensorflow as tf
    try:
        if intra:
            tf.config.threading.set_intra_op_parallelism_threads(int(intra))
        if inter:
            tf.config.threading.set_inter_op_parallelism_threads(int(inter))
    except RuntimeError as e:                # TensorFlow already initialised in this process (a notebook)
        print(f"TensorFlow threads not changed ({e}); recorded as they are")
    return (tf.config.threading.get_intra_op_parallelism_threads(),
            tf.config.threading.get_inter_op_parallelism_threads())


def _segment_fn(ctx, previews, model_path="./models"):
    """segment_fn for segstate.run_region: previews into the real folder, the set into the staging folders."""
    def run(tif, sdir, pdir, suffix, recipe):
        import matplotlib.pyplot as plt
        from phenalizer import utils
        common = dict(recipe=recipe, tissue_extract_dir_01=ctx.crop_dir, data_path=ctx.data_path,
                      segmentation_dir_02=ctx.seg_dir, input_format="Multichannel", show=False)
        if previews:
            if tif == preview_region(ctx.settings, ctx.crop_dir):
                utils.membrane_channel_setup(tif=tif, colormap="magma", plot_subdir="01_segmentation_channels_setup",
                                             **common)
                plt.close("all")
            utils.membrane_channel_setup(tif=tif, colormap="inferno", plot_subdir="02_segmentation_channels_preview",
                                         **common)
            plt.close("all")
        seg = ctx.settings["segmentation"]
        utils.batch_segment_pickle_plot_then_store(
            tif_files=[tif], tissue_extract_dir_01=ctx.crop_dir, data_path=ctx.data_path,
            segmentation_dir_02=sdir, pickle_dir=pdir, recipe=recipe,
            nuclei_channel=seg["nuclei_channel"], diameter=seg["diameter"], name_suffix=suffix,
            model_path=model_path, **BATCH_ARGS)
        plt.close("all")
    return run


def plan(ctx, tifs):
    """(seg_models {unique_region: seg_model}, recipes {seg_model: recipe}): checked before anything runs
    (metadata validated, '__' refused, trained models stop, channels present on every slide)."""
    by = segstate.seg_models_for(ctx, [segstate.region_key(t) for t in tifs])
    recipes = {m: ctx.recipe_for(m) for m in sorted(set(by.values()))}
    for t in tifs:
        check_channels(ctx, t, recipes[by[segstate.region_key(t)]])
    return by, recipes


def segment_regions(ctx, tifs, runner, previews=True, force=False, verbose=True, write_records=True):
    """Segment the regions that are missing or out of date (all of ``tifs`` with ``force``), one after the other
    in this process. Writes segmentation_<version>.yaml + settings copy for every version used (not with
    ``write_records=False``: a SLURM task, where ``list`` wrote them once, not every task at once). Stops at the first
    failure (that region gets <unique_region>.failed.json; its old set, if any, is kept but not up to date).
    Stale crops (a .tif not in its slide's manifest, segstate.split_stale) are listed and never segmented.
    Returns {unique_region: "done" | "skipped" | "stale"}."""
    tifs, stale = segstate.split_stale(ctx.crops, tifs)
    if stale and verbose:
        print(f"{len(stale)} stale crop(s), not segmented:")
        for s in stale:
            print("  " + s.line())
    by, recipes = plan(ctx, tifs)
    model_path = check_mesmer_model(ctx.mesmer_model_dir) if tifs else "./models"   # before any region
    apply_thread_env()
    for p in (segstate.write_version_records(ctx, [r["version"] for r in recipes.values()]) if write_records else []):
        if verbose:
            print("record:", p)
    fn = _segment_fn(ctx, previews, model_path)
    out = {s.key: "stale" for s in stale}
    for i, tif in enumerate(tifs, 1):
        key = segstate.region_key(tif)
        result, before = segstate.run_region(ctx, tif, by[key], fn, runner=runner, force=force)
        out[key] = result
        if verbose:
            why = f" ({'; '.join(before.reasons)})" if before.reasons and result == "done" else ""
            print(f"[{i}/{len(tifs)}] {key}: {result} with {by[key]} (was {before.state}{why})")
    return out
