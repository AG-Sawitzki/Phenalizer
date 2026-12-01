#!/usr/bin/env python3
"""Notebook 02.1 (Mesmer) for one region at a time, for SLURM arrays (tools/hpc/segment.sbatch).

Run from the project folder (config + settings.yaml there, or PHENALIZER_CONFIG / PHENALIZER_SETTINGS), like the
notebook. Per region it writes exactly what the batch cell of 02.1 writes, with the same function and the same
arguments (``utils.batch_segment_pickle_plot_then_store``):

    segmentation_dir_02/<region>_features.csv                         (SPACEc)
    pickle_dir/seg_output_<region>.pickle, overlay_<region>.pickle
    segmentation_dir_02/03_Mesmer_segmentation_masks/<region>_mask_overview.png, _mask_detail.png
    segmentation_dir_02/02_segmentation_channels_preview/<region>_segmentation_channels.png   (cell "preview all")
and, for segmentation.preview_region only, 01_segmentation_channels_setup/<region>_segmentation_channels.png.
``list`` also writes segmentation_<version>.yaml and settings_used_02_segmentation_<version>.yaml, as the notebook
does after the batch.

One difference from the notebook, on purpose: in the notebook the FIRST region of the batch is segmented with the
membrane combination of the patch cell (no global_threshold clipping), all later ones with the batch function's own
(with global_threshold), because the batch function swaps its version in only after the first region. Here every
region gets the batch function's version (= what every preview shows). See docs/updates/2026-12-01_parallel_segmentation.md.

The runner adds one file per region, segmentation_dir_02/_runner/<region>.done.json (version, settings md5,
seconds, peak memory), written last: a region counts as done only with it, its features.csv and both pickles.

    python tools/segment_regions.py list --out L [--slides TMA2 TMA5] [--regions <unique_region> ...] [--todo]
    python tools/segment_regions.py run --region-list L --task-id N        (or --region <unique_region>)
    python tools/segment_regions.py status --region-list L [--logs DIR]
"""
import argparse
import glob
import hashlib
import json
import os
import re
import resource
import socket
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
RUNNER_DIR = "_runner"


class RunnerError(RuntimeError):
    pass


def _load():
    """Paths and settings exactly as the notebook gets them (import side effects included)."""
    from phenalizer import directories as d
    from phenalizer.settings import settings
    return d, settings


def _md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def _key(tif):
    return os.path.splitext(tif)[0].split("_X")[0]          # = output_key in the batch function


def _done_path(d, key):
    return os.path.join(str(d.segmentation_dir_02), RUNNER_DIR, f"{key}.done.json")


def region_state(d, version, key):
    """done | partial | todo; stops if the region was done with another segmentation version."""
    marker = _done_path(d, key)
    files = [os.path.join(str(d.segmentation_dir_02), f"{key}_features.csv"),
             os.path.join(str(d.pickle_dir), f"seg_output_{key}.pickle"),
             os.path.join(str(d.pickle_dir), f"overlay_{key}.pickle")]
    if os.path.exists(marker):
        rec = json.load(open(marker))
        if rec.get("segmentation_version") != version:
            raise RunnerError(f"{key} was segmented with version {rec.get('segmentation_version')!r} in "
                              f"{d.segmentation_dir_02}, settings now say {version!r}. Use another output folder "
                              "(scratch_path) for a new version; results of two versions are never mixed.")
        if all(os.path.exists(f) for f in files):
            return "done"
    return "partial" if any(os.path.exists(f) for f in files) else "todo"


def check_channels(d, seg, membrane, tif):
    """Nuclei and membrane channels must be on this region's slide (the notebook would skip a missing one silently)."""
    from phenalizer import channels
    names = channels.region_channels(str(d.data_path), tif)
    missing = [c for c in [seg["nuclei_channel"], *membrane] if c not in names]
    if missing:
        raise RunnerError(f"{tif}: channel(s) {missing} not in {channels.region_channels_file(str(d.data_path), tif)}")


def cmd_list(args):
    d, settings = _load()
    from phenalizer import channels
    version = settings.segmentation_version()
    seg = settings["segmentation"]
    membrane = settings.membrane_config()
    slides = {channels.slide_stem(s) for s in settings["tissue_extraction"]["slides"]}
    crops = sorted(f for f in os.listdir(str(d.tissue_extract_dir_01)) if f.lower().endswith(".tif"))
    rx = re.compile(r"^(?P<slide>.+?)_reg\d+\.tif$")
    picked, ignored = [], []
    for f in crops:
        m = rx.match(f)
        slide = m.group("slide") if m else None
        if not m or (slides and slide not in slides):
            ignored.append(f)
            continue
        if args.slides and not any(re.search(rf"(^|_){re.escape(t)}(_|$)", slide) for t in args.slides):
            continue
        if args.regions and _key(f) not in args.regions:
            continue
        picked.append(f)
    if args.regions:
        lost = sorted(set(args.regions) - {_key(f) for f in picked})
        if lost:
            raise RunnerError(f"no crop for {lost} in {d.tissue_extract_dir_01}")
    # crops vs the extractor's offsets table (v2): every listed region needs its row, and the other way round
    for slide in sorted({rx.match(f).group("slide") for f in picked}):
        off = os.path.join(str(d.tissue_extract_dir_01), slide + "_region_offsets.csv")
        if os.path.exists(off):
            import pandas as pd
            want = set(pd.read_csv(off)["unique_region"].astype(str)) if "unique_region" in pd.read_csv(off, nrows=0).columns else None
            have = {_key(f) for f in crops if f.startswith(slide + "_reg")}
            if want is not None and want != have:
                print(f"WARNING {slide}: crops and {os.path.basename(off)} differ: no crop {sorted(want - have)}, "
                      f"no offsets row {sorted(have - want)}")
    for f in picked:
        check_channels(d, seg, membrane, f)
    states = {f: region_state(d, version, _key(f)) for f in picked}
    if args.todo:
        picked = [f for f in picked if states[f] != "done"]
    with open(args.out, "w") as fh:
        fh.write("".join(f + "\n" for f in picked))
    n = {s: sum(v == s for v in states.values()) for s in ("done", "partial", "todo")}
    print(f"{len(picked)} regions -> {args.out}  (segmentation version {version}; already done {n['done']}, "
          f"partial {n['partial']}, not started {n['todo']}){' [--todo: done ones left out]' if args.todo else ''}")
    per = {}
    for f in picked:
        s = rx.match(f).group("slide")
        per[s] = per.get(s, 0) + 1
    for s, k in sorted(per.items()):
        print(f"  {k:4d}  {s}")
    if ignored:
        print(f"ignored {len(ignored)} .tif not of a slide in settings.yaml: {ignored[:6]}{' ...' if len(ignored) > 6 else ''}")
    print("record:", settings.save_segmentation_record(d.segmentation_dir_02, version))
    print("settings copy:", settings.save_copy(d.segmentation_dir_02, f"settings_used_02_segmentation_{version}.yaml"))


def segment_one(tif):
    """The notebook's cells 4, 11 (preview_region only), 15 and 21 for one region."""
    os.environ["CUDA_VISIBLE_DEVICES"] = "-1"                      # cell 4
    import matplotlib
    matplotlib.use("Agg")
    import warnings
    d, settings = _load()
    from phenalizer import utils
    import scanpy as sc
    warnings.filterwarnings("ignore")
    sc.settings.set_figure_params(dpi=80, facecolor="white")
    matplotlib.rcParams["image.cmap"] = "viridis"
    import matplotlib.pyplot as plt

    seg = settings["segmentation"]                                  # cell 11
    version = settings.segmentation_version()
    membrane = settings.membrane_config()
    global_threshold = settings.global_threshold()
    check_channels(d, seg, membrane, tif)
    if not os.path.exists(os.path.join(str(d.tissue_extract_dir_01), tif)):
        raise RunnerError(f"no crop {tif} in {d.tissue_extract_dir_01}")
    key = _key(tif)
    if region_state(d, version, key) == "done":
        print(f"SKIP {key}: done with version {version}")
        return "skipped"
    t0 = time.time()
    common = dict(membrane_config=membrane, tissue_extract_dir_01=d.tissue_extract_dir_01, data_path=d.data_path,
                  segmentation_dir_02=d.segmentation_dir_02, input_format="Multichannel", eps=1e-6,
                  threshold_combined_membrane_precentile=global_threshold, use_combined_membrane_threshold=True)
    preview = seg["preview_region"] or sorted(f for f in os.listdir(str(d.tissue_extract_dir_01))
                                              if f.lower().endswith(".tif"))[0]
    if tif == preview:
        utils.membrane_channel_setup(tif=tif, colormap="magma", plot_subdir="01_segmentation_channels_setup", **common)
        plt.close("all")
    membrane_channel_list, _, _ = utils.membrane_channel_setup(   # cell 15
        tif=tif, colormap="inferno", plot_subdir="02_segmentation_channels_preview", **common)
    plt.close("all")
    utils.batch_segment_pickle_plot_then_store(                     # cell 21, same arguments (+ patch_before_first)
        tif_files=[tif],
        tissue_extract_dir_01=d.tissue_extract_dir_01,
        data_path=d.data_path,
        segmentation_dir_02=d.segmentation_dir_02,
        pickle_dir=d.pickle_dir,
        membrane_channel_list=membrane_channel_list,
        membrane_config=membrane,
        n_subsamples=9,
        n_panel_columns=3,
        tile_size=200,
        random_seed=1,
        seg_method="mesmer",
        nuclei_channel=seg["nuclei_channel"],
        diameter=seg["diameter"],
        use_gpu=False,
        input_format="Multichannel",
        resize_factor=1,
        size_cutoff=0,
        show_subsample=False,
        plot_subdir="03_Mesmer_segmentation_masks",
        overlay_dpi=600,
        subsamples_dpi=300,
        threshold_combined_membrane_precentile=global_threshold,
        use_combined_membrane_threshold=True,
        patch_before_first=True,      # this region gets the batch function's combination, like regions 2..N
    )
    plt.close("all")
    feats = os.path.join(str(d.segmentation_dir_02), f"{key}_features.csv")
    if not os.path.exists(feats) or os.path.getsize(feats) < 10:   # SPACEc only prints a feature-extraction error
        raise RunnerError(f"{key}: no feature table written ({feats}); see the SPACEc messages above")
    import pandas as pd
    n_cells = len(pd.read_csv(feats, usecols=[0]))
    rec = dict(region=key, tif=tif, segmentation_version=version, settings=str(settings.path),
               settings_md5=_md5(settings.path), cells=n_cells, seconds=round(time.time() - t0, 1),
               peak_rss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2),
               host=socket.gethostname(), slurm_job=os.environ.get("SLURM_JOB_ID"),
               finished=time.strftime("%Y-%m-%d %H:%M:%S"))
    os.makedirs(os.path.dirname(_done_path(d, key)), exist_ok=True)
    with open(_done_path(d, key) + ".part", "w") as fh:
        json.dump(rec, fh, indent=1)
    os.replace(_done_path(d, key) + ".part", _done_path(d, key))
    print("REGION_DONE " + json.dumps(rec))
    return "done"


def _read_list(path):
    with open(path) as fh:
        return [l.strip() for l in fh if l.strip()]


def cmd_run(args):
    if args.region:
        tif = args.region if args.region.endswith(".tif") else args.region + ".tif"
    else:
        tifs = _read_list(args.region_list)
        if not 1 <= args.task_id <= len(tifs):
            raise RunnerError(f"task {args.task_id}: the list has {len(tifs)} regions")
        tif = tifs[args.task_id - 1]
    print(f"task {args.task_id}: {tif}")
    segment_one(tif)


def cmd_status(args):
    d, settings = _load()
    version = settings.segmentation_version()
    tifs = _read_list(args.region_list)
    results = {}
    if args.logs:
        for log in sorted(glob.glob(os.path.join(args.logs, "*.log")), key=os.path.getmtime):
            text = open(log, errors="replace").read()
            m = re.search(r"^task (\d+): (\S+)", text, re.M)
            r = re.search(r"^TASK_RESULT \S+ (\S+) (\d+)", text, re.M)
            if m:
                err = [l for l in text.splitlines() if re.match(r"^\w*(Error|Exception|Killed|CANCELLED|oom)", l)]
                results[m.group(2)] = (r.group(1) if r else "no TASK_RESULT (killed? time/memory limit)", log,
                                       err[-1] if err else "")
    rows, n = [], {}
    for i, tif in enumerate(tifs, 1):
        key = _key(tif)
        state = region_state(d, version, key)
        res, log, err = results.get(tif, ("no log", "", ""))
        rec = json.load(open(_done_path(d, key))) if state == "done" else {}
        rows.append((i, key, state, rec.get("cells", ""), rec.get("seconds", ""), rec.get("peak_rss_gb", ""), res, log, err))
        n[state] = n.get(state, 0) + 1
    import pandas as pd
    df = pd.DataFrame(rows, columns=["task", "region", "state", "cells", "seconds", "peak_rss_gb", "log_result", "log", "last_error"])
    bad = df[df.state != "done"]
    print(f"== {len(df)} regions, version {version}: " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
    done = df[df.state == "done"]
    if len(done):
        print(f"done: {done.cells.sum()} cells; per region {done.seconds.astype(float).median() / 60:.1f} min median, "
              f"{done.seconds.astype(float).max() / 60:.1f} max; peak memory {done.peak_rss_gb.astype(float).median():.1f} GB "
              f"median, {done.peak_rss_gb.astype(float).max():.1f} max")
    if len(bad):
        print("not done (resubmit only these: list --todo):")
        print(bad[["task", "region", "state", "log_result", "last_error", "log"]].to_string(index=False))
    if args.csv:
        df.to_csv(args.csv, index=False)
        print("table:", args.csv)
    sys.exit(1 if len(bad) else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("list", help="write the region list (crops of the slides in settings.yaml)")
    a.add_argument("--out", required=True)
    a.add_argument("--slides", nargs="+", help="slide tags, e.g. TMA2 TMA5 (default: all slides in settings.yaml)")
    a.add_argument("--regions", nargs="+", help="unique_region names (default: all crops of the slides)")
    a.add_argument("--todo", action="store_true", help="leave out regions already done")
    b = sub.add_parser("run", help="segment one region")
    b.add_argument("--region-list")
    b.add_argument("--task-id", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)))
    b.add_argument("--region", help="unique_region or crop file name, instead of --region-list")
    c = sub.add_parser("status", help="done / partial / failed per region, from the outputs and the task logs")
    c.add_argument("--region-list", required=True)
    c.add_argument("--logs", help="folder with the task logs")
    c.add_argument("--csv", help="also write the table here")
    args = ap.parse_args()
    try:
        {"list": cmd_list, "run": cmd_run, "status": cmd_status}[args.cmd](args)
    except RunnerError as e:
        sys.exit(f"ERROR: {e}")


if __name__ == "__main__":
    main()
