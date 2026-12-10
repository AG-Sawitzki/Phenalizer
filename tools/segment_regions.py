#!/usr/bin/env python3
"""Segmentation one region at a time: SLURM arrays (tools/hpc/segment.sbatch), and notebook 02.2's back end.

Run from the project folder (config + settings.yaml there, or PHENALIZER_CONFIG / PHENALIZER_SETTINGS), like the
notebooks, so that the Mesmer model is found: mesmer_model_dir of the config, else models/Mesmer_model there (checked
before any region is segmented, phenalizer.segmentation.check_mesmer_model). Every region is segmented by phenalizer.segmentation, the function
behind notebook 02.1's batch cell: its seg_model (metadata.csv when settings.yaml has a metadata section, else
segmentation.active) -> that segmentation version's membrane recipe; only regions that are missing or out of date
(phenalizer/segstate.py: seg_model, crop identity, recipe fingerprint, channel file, nuclei channel/diameter).
Files carry the seg_model ID (<unique_region>__<seg_model>_features.csv, seg_output_/overlay_<...>.pickle, mask
PNGs) plus the record segmentation_dir_02/_runner/<unique_region>.done.json (also host, CPU, threads, packages).

    python tools/segment_regions.py list --out L [--slides TMA2 TMA5] [--regions <unique_region> ...] [--todo]
    python tools/segment_regions.py run --region-list L --task-id N        (or --region <unique_region>)
    python tools/segment_regions.py run-local --region-list L --logs DIR   (each region in its own process, in turn)
    python tools/segment_regions.py submit --region-list L --logs DIR [--project P] [--submit]   (sbatch command)
    python tools/segment_regions.py status --region-list L [--logs DIR] [--csv C]

Notebook 02.2 calls the same functions (it loads this file).
"""
import argparse
import glob
import os
import re
import shlex
import subprocess
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO not in sys.path:
    sys.path.insert(0, REPO)
SBATCH = os.path.join(REPO, "tools", "hpc", "segment.sbatch")


class RunnerError(RuntimeError):
    pass


def context():
    """segstate.Context of the project in the working directory (paths and settings as the notebook gets them)."""
    from phenalizer import directories as d
    from phenalizer import segstate
    from phenalizer.settings import settings
    return segstate.Context.from_directories(d, settings)


def _read_list(path):
    with open(path) as fh:
        return [line.strip() for line in fh if line.strip()]


def _check_offsets(ctx, picked):
    """Crops vs the extractor's <slide>_region_offsets.csv (v2): every crop needs its row, and the other way round."""
    from phenalizer import segstate
    crops = segstate.split_stale(ctx.crops, [f for f in os.listdir(ctx.crop_dir) if f.lower().endswith(".tif")])[0]
    for slide in sorted({segstate.region_key(f).rsplit("_reg", 1)[0] for f in picked}):
        path, rows = ctx.crops.offsets(slide)
        if rows is None:
            continue
        have = {segstate.region_key(f) for f in crops if f.startswith(slide + "_reg")}
        if set(rows) != have:
            print(f"WARNING {slide}: crops and {os.path.basename(path)} differ: no crop {sorted(set(rows) - have)}, "
                  f"no offsets row {sorted(have - set(rows))}")


# --------------------------------------------------------------------------------------------- list
def list_regions(ctx, out=None, slides=None, regions=None, todo=False, rehash=True, verbose=True, out_all=None):
    """The regions to segment with their seg_model and state; writes the region list ``out`` (crop file names;
    with ``todo`` only those not up to date) and ``out_all`` (every selected region, for status).
    Also writes segmentation_<version>.yaml + settings copy for every version used. Returns a DataFrame."""
    import pandas as pd
    from phenalizer import segmentation, segstate
    picked, ignored = segstate.select_crops(ctx.crop_dir, ctx.settings, slides, regions)
    picked, stale = segstate.split_stale(ctx.crops, picked)      # not in the slide's manifest: never segmented
    if not picked and not stale:
        raise RunnerError(f"no crops selected in {ctx.crop_dir}")
    _check_offsets(ctx, picked)
    by, recipes = segmentation.plan(ctx, picked)                 # stops: metadata, '__', trained model, channels
    sts = segstate.statuses(ctx, picked, by, rehash=rehash, progress=100 if verbose and len(picked) > 100 else None)
    sts_all = sts + stale
    stop = [s for s in sts if s.state in segstate.STOP_STATES]
    df = pd.DataFrame([dict(tif=t, region=s.key, seg_model=s.seg_model, used=s.used, state=s.state,
                            todo=s.state != segstate.UP_TO_DATE, reasons="; ".join(s.reasons))
                       for t, s in zip(picked, sts)]
                      + [dict(tif=s.key + ".tif", region=s.key, seg_model="", used="", state=s.state, todo=False,
                              reasons="; ".join(s.reasons)) for s in stale],
                      columns=["tif", "region", "seg_model", "used", "state", "todo", "reasons"])
    live = df[df.state != segstate.STALE]
    chosen = live[live.todo] if todo else live
    for path, table in ((out, chosen), (out_all, df)):         # out_all keeps the stale ones: status lists them
        if path:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
            with open(path, "w") as fh:
                fh.write("".join(t + "\n" for t in table.tif))
    if verbose:
        print(f"{len(chosen)} regions{' -> ' + str(out) if out else ''} ({segstate.summary(sts_all)})"
              f"{' [--todo: up-to-date ones left out]' if todo else ''}")
        print("seg_model per region: " + ", ".join(f"{m} {int((live.seg_model == m).sum())} "
                                                   f"(recipe {recipes[m]['fingerprint']})" for m in sorted(recipes)))
        for slide, k in sorted(chosen.region.str.rsplit("_reg", n=1).str[0].value_counts().items()):
            print(f"  {k:4d}  {slide}")
        not_ok = df[df.todo]
        if len(not_ok):
            print("to segment:")
            print(not_ok[["region", "seg_model", "used", "state", "reasons"]].to_string(index=False))
        if stale:
            print(f"stale, never segmented ({len(stale)}): " + "; ".join(s.line() for s in stale))
        if ignored:
            print(f"ignored {len(ignored)} .tif not of a slide in settings.yaml: {ignored[:6]}"
                  f"{' ...' if len(ignored) > 6 else ''}")
    for p in segstate.write_version_records(ctx, [r["version"] for r in recipes.values()]):
        if verbose:
            print("record:", p)
    if stop:
        raise RunnerError("two sets for one region (decide which to keep, delete the other by hand):\n  "
                          + "\n  ".join(s.line() for s in stop))
    return df


# --------------------------------------------------------------------------------------------- run
def run_one(tif, runner="segment_regions"):
    """Segment one region in this process (if it is not up to date). The SLURM task and run-local call this."""
    os.environ["CUDA_VISIBLE_DEVICES"] = "-1"
    import matplotlib
    matplotlib.use("Agg")
    import warnings
    warnings.filterwarnings("ignore")
    ctx = context()
    import scanpy as sc
    sc.settings.set_figure_params(dpi=80, facecolor="white")
    matplotlib.rcParams["image.cmap"] = "viridis"
    import json
    from phenalizer import segmentation, segstate
    if not os.path.exists(os.path.join(ctx.crop_dir, tif)):
        raise RunnerError(f"no crop {tif} in {ctx.crop_dir}")
    res = segmentation.segment_regions(ctx, [tif], runner=runner, verbose=False, write_records=False)  # list wrote them
    key = segstate.region_key(tif)
    rec = segstate.read_record(ctx.seg_dir, key)
    if res[key] == "stale":
        print(f"STALE {key}: {segstate.stale_reason(ctx.crops, tif)}; not segmented")
    elif res[key] == "skipped":
        print(f"SKIP {key}: up to date with {rec.get('seg_model')}")
    else:
        info = {k: rec.get(k) for k in ("unique_region", "seg_model", "membrane_recipe", "cells", "seconds",
                                        "peak_rss_gb", "host", "cpu_model")}
        info["threads"] = segstate.thread_count(rec)
        print("REGION_DONE " + json.dumps(info))
    return res[key]


def _tif_arg(region):
    return region if region.endswith(".tif") else region + ".tif"


def run_local(list_path, logs, project_dir=None, python=None, stop_on_error=False):
    """Every region of the list in its own process, one after the other (WSL: what a SLURM array does in parallel).
    Log per region: <logs>/seg_<n>.log, ending with TASK_RESULT like a SLURM task. Returns {tif: exit code}."""
    tifs = _read_list(list_path)
    os.makedirs(logs, exist_ok=True)
    project_dir = os.path.abspath(project_dir or os.getcwd())
    env = dict(os.environ)
    env["PYTHONPATH"] = REPO + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    out = {}
    for i, tif in enumerate(tifs, 1):
        log = os.path.join(logs, f"seg_{i}.log")
        t0 = time.time()
        with open(log, "w") as fh:
            fh.write(f"task {i}: {tif}\n")
            fh.flush()
            rc = subprocess.call([python or sys.executable, os.path.abspath(__file__), "run", "--region", tif],
                                 cwd=project_dir, env=env, stdout=fh, stderr=subprocess.STDOUT)
            fh.write(f"TASK_RESULT {i} {'ok' if rc == 0 else 'FAILED'} {rc}\n")
        out[tif] = rc
        print(f"[{i}/{len(tifs)}] {tif}: {'ok' if rc == 0 else 'FAILED (exit ' + str(rc) + ')'} "
              f"{(time.time() - t0) / 60:.1f} min  log {log}", flush=True)
        if rc and stop_on_error:
            break
    return out


# --------------------------------------------------------------------------------------------- submit
def sbatch_command(ctx, list_path, logs, project_dir, worktree=REPO, max_parallel=20):
    """The sbatch command for tools/hpc/segment.sbatch: resources from settings.yaml segmentation.slurm
    (partition, constraint, threads, mem, time; absent = the sbatch file's own values)."""
    n = len(_read_list(list_path))
    if not n:
        raise RunnerError(f"{list_path} is empty")
    slurm = ctx.settings["segmentation"]["slurm"] or {}
    opts = [f"--array=1-{n}%{max_parallel}", f"--output={logs}/seg_%A_%a.log"]
    export = f"ALL,PROJECT={project_dir}"
    if slurm.get("partition"):
        opts.append(f"--partition={slurm['partition']}")
    if slurm.get("constraint"):
        opts.append(f"--constraint={slurm['constraint']}")
    if slurm.get("threads"):
        opts.append(f"--cpus-per-task={slurm['threads']}")
        export += f",THREADS={slurm['threads']}"
    if slurm.get("mem"):
        opts.append(f"--mem={slurm['mem']}")
    if slurm.get("time"):
        opts.append(f"--time={slurm['time']}")
    opts.append(f"--export={export}")
    return (f"cd {shlex.quote(worktree)} && mkdir -p {shlex.quote(logs)} && sbatch "
            + " ".join(shlex.quote(o) for o in opts) + f" tools/hpc/segment.sbatch {shlex.quote(list_path)}")


# --------------------------------------------------------------------------------------------- status
def _log_results(logs):
    results = {}
    if not logs:
        return results
    for log in sorted(glob.glob(os.path.join(logs, "*.log")), key=os.path.getmtime):
        text = open(log, errors="replace").read()
        m = re.search(r"^task (\d+): (\S+)", text, re.M)
        r = re.search(r"^TASK_RESULT \S+ (\S+) (\d+)", text, re.M)
        if m:
            err = [line for line in text.splitlines()
                   if re.match(r"^\w*(Error|Exception|Killed|CANCELLED|oom)|^ERROR", line)]
            results[m.group(2)] = (r.group(1) if r else "no TASK_RESULT (killed? time/memory limit)", log,
                                   err[-1] if err else "")
    return results


def machine_check(records):
    """One CPU model and one thread count for all done regions? Returns (ok, lines)."""
    from phenalizer import segstate
    rows = [(k, r.get("cpu_model") or "?", segstate.thread_count(r)) for k, r in records.items()]
    if not rows:
        return True, []
    lines, ok = [], True
    for what, i in (("CPU model", 1), ("thread count", 2)):
        vals = {}
        for row in rows:
            vals.setdefault(row[i], []).append(row[0])
        main = max(vals, key=lambda v: len(vals[v]))
        lines.append(f"{what}: {main} ({len(vals[main])} of {len(rows)} regions)")
        for v, ks in sorted(vals.items()):
            if v != main:
                ok = False
                lines.append(f"  OUTLIER {what} {v}: {len(ks)} region(s): {ks[:10]}{' ...' if len(ks) > 10 else ''}")
    return ok, lines


def status(ctx, list_path, logs=None, csv=None, rehash=True, verbose=True):
    """State per region of the list (its seg_model, what made its files, why not up to date), the task logs, and
    the CPU/thread check over the up-to-date regions. Returns (DataFrame, all up to date and one machine type)."""
    import pandas as pd
    from phenalizer import segstate
    tifs = _read_list(list_path)
    live, stale = segstate.split_stale(ctx.crops, tifs)         # not in the slide's manifest: state "stale"
    by = segstate.seg_models_for(ctx, [segstate.region_key(t) for t in live])
    found = iter(segstate.statuses(ctx, live, by, rehash=rehash, progress=100 if verbose and len(live) > 100 else None))
    stale_by = {s.key: s for s in stale}
    sts = [stale_by.get(segstate.region_key(t)) or next(found) for t in tifs]
    results = _log_results(logs)
    rows = []
    for i, (tif, s) in enumerate(zip(tifs, sts), 1):
        rec = s.record if segstate.is_v2(s.record) else {}
        res, log, err = results.get(tif, ("no log", "", ""))
        rows.append(dict(task=i, region=s.key, seg_model=s.seg_model, used=s.used, state=s.state,
                         reasons="; ".join(s.reasons), cells=rec.get("cells", ""), seconds=rec.get("seconds", ""),
                         peak_rss_gb=rec.get("peak_rss_gb", ""), host=rec.get("host", ""),
                         cpu_model=rec.get("cpu_model", ""), threads=segstate.thread_count(rec) if rec else "",
                         log_result=res, log=log, last_error=err))
    df = pd.DataFrame(rows)
    good = df[df.state == segstate.UP_TO_DATE]
    bad = df[~df.state.isin([segstate.UP_TO_DATE, segstate.STALE])]
    stale_df = df[df.state == segstate.STALE]
    ok_machine, mlines = machine_check({s.key: s.record for s in sts if s.state == segstate.UP_TO_DATE})
    if verbose:
        print(f"== {len(df)} regions: {segstate.summary(sts)}")
        print("seg_model: " + ", ".join(f"{m} {k}" for m, k in sorted(df.seg_model.value_counts().items())))
        if len(good):
            sec, mem = good.seconds.astype(float), good.peak_rss_gb.astype(float)
            print(f"up to date: {int(good.cells.astype(int).sum())} cells; per region {sec.median() / 60:.1f} min median, "
                  f"{sec.max() / 60:.1f} max; peak memory {mem.median():.1f} GB median, {mem.max():.1f} max")
        for line in mlines:
            print(line)
        empty = [s.key for s in sts if s.state == segstate.UP_TO_DATE and segstate.zero_cell(s.record)]
        if empty:
            print(f"0 cells (Mesmer found none; 03.1 leaves them out with a warning): {empty}")
        if len(stale_df):
            print(f"stale, never segmented ({len(stale_df)}):")
            print(stale_df[["task", "region", "state", "reasons"]].to_string(index=False))
        if len(bad):
            print("not up to date (segment only these: list --todo):")
            print(bad[["task", "region", "seg_model", "used", "state", "reasons", "log_result", "last_error"]]
                  .to_string(index=False))
    if csv:
        df.to_csv(csv, index=False)
        if verbose:
            print("table:", csv)
    return df, (len(bad) == 0 and ok_machine)


# --------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("list", help="write the region list (crops of the slides in settings.yaml)")
    a.add_argument("--out", required=True)
    a.add_argument("--slides", nargs="+", help="slide tags, e.g. TMA2 TMA5 (default: all slides in settings.yaml)")
    a.add_argument("--regions", nargs="+", help="unique_region names (default: all crops of the slides)")
    a.add_argument("--todo", action="store_true", help="leave out regions that are up to date")
    a.add_argument("--out-all", help="also write every selected region here (for status)")
    b = sub.add_parser("run", help="segment one region (if not up to date)")
    b.add_argument("--region-list")
    b.add_argument("--task-id", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)))
    b.add_argument("--region", help="unique_region or crop file name, instead of --region-list")
    e = sub.add_parser("run-local", help="every region of the list in its own process, one after the other")
    e.add_argument("--region-list", required=True)
    e.add_argument("--logs", required=True)
    e.add_argument("--stop-on-error", action="store_true")
    s = sub.add_parser("submit", help="print the sbatch command (resources from settings.yaml segmentation.slurm)")
    s.add_argument("--region-list", required=True)
    s.add_argument("--logs", required=True, help="log folder (absolute)")
    s.add_argument("--project", help="project folder as sbatch's PROJECT (default: the working directory)")
    s.add_argument("--max-parallel", type=int, default=20)
    s.add_argument("--submit", action="store_true", help="also run it")
    c = sub.add_parser("status", help="state per region, task logs, CPU/thread check")
    c.add_argument("--region-list", required=True)
    c.add_argument("--logs", help="folder with the task logs")
    c.add_argument("--csv", help="also write the table here")
    args = ap.parse_args()
    from phenalizer.segstate import SegStateError
    try:
        if args.cmd == "list":
            list_regions(context(), args.out, args.slides, args.regions, args.todo, out_all=args.out_all)
        elif args.cmd == "run":
            if args.region:
                tif = _tif_arg(args.region)
            else:
                tifs = _read_list(args.region_list)
                if not 1 <= args.task_id <= len(tifs):
                    raise RunnerError(f"task {args.task_id}: the list has {len(tifs)} regions")
                tif = tifs[args.task_id - 1]
            print(f"task {args.task_id}: {tif}", flush=True)
            run_one(tif)
        elif args.cmd == "run-local":
            res = run_local(os.path.abspath(args.region_list), os.path.abspath(args.logs),
                            stop_on_error=args.stop_on_error)
            sys.exit(1 if any(res.values()) else 0)
        elif args.cmd == "submit":
            cmd = sbatch_command(context(), os.path.abspath(args.region_list), os.path.abspath(args.logs),
                                 os.path.abspath(args.project or os.getcwd()), max_parallel=args.max_parallel)
            print(cmd)
            if args.submit:
                sys.exit(subprocess.call(cmd, shell=True))
        elif args.cmd == "status":
            _, ok = status(context(), args.region_list, args.logs, args.csv)
            sys.exit(0 if ok else 1)
    except (RunnerError, SegStateError) as e:
        sys.exit(f"ERROR: {e}")
    except Exception as e:                      # settings / metadata / recipe / channel problems: the message only
        if type(e).__name__ in ("SettingsError", "MetadataError", "MembraneRecipeError", "SegmentationError",
                                "ChannelNameError"):
            sys.exit(f"ERROR: {type(e).__name__}: {e}")
        raise


if __name__ == "__main__":
    main()
