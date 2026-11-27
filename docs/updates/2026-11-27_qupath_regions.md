# Update 2026-11-27: QuPath region images (branch feature/qupath-regions)

For: the master planning session, and the next code session that works on the annotations (home WSL).
Worktree `~/GitHub/Phenalizer_qupath`, branch `feature/qupath-regions` (from `feature/extractor-v2`),
7 commits, **not pushed**. Push with `git push -u origin feature/qupath-regions`: the branch still tracks
`origin/feature/extractor-v2`, so a plain `git push` goes there.

## 1. Status

| Step | State | Where |
|---|---|---|
| 1 Converter region TIFF -> OME-TIFF | done, tested on WSL (32-plex test TMA + 2 TopGut TMA2 regions) | `phenalizer/ome.py`, `tools/region_to_ome.py` |
| 1b Channel colours (lineage scheme, DAPI always blue) | done, checked by the user in QuPath; colours carry over to ImageJ | `projects/TopGut_PCF_analysis/channel_colors.csv` |
| 2 Test in QuPath 0.7.0 / Fiji | done: CYX with names, 0.5044 µm, pyramid 1/2/4/8/16, fast | `D:\PCF\Processing\Phenalizer\qupath_test\` |
| 3 SLURM array (one task per region, skips done) | written, **never run on the HPC** | `tools/hpc/ome_convert.sbatch` |
| 4 QuPath scripts (project per TMA, GeoJSON export) | done, tested headless with QuPath 0.7.0 | `tools/qupath/*.groovy` |
| 5 How-to for Adrian | done; upload folder **not confirmed** | `docs/qupath_annotation_howto.md` |
| 6 External tools / versions | done; Fiji version not recorded | `docs/EXTERNAL_TOOLS.md` |

Measured numbers: OME-TIFF = 0.65-0.71 x the plain crop, pyramid included (deflate). About 3 min and 1 GB RAM
per 5 GB TopGut region on WSL. Pixels are checked identical to the crop on every conversion. Crops are only
read (sha256 unchanged).

### Decisions the planner needs to make

1. **Storage.** The full batch would be about 0.7 x the crops (more than 1.1 TB for the 1.6 TB of v2 crops), but
   cephfs-2 is full (14.8/15 TB, docs/TODO.md). `01_tissue_extract_ome/` next to the crops does not fit
   at present. Options: convert only the regions that will be annotated (the tool takes region lists);
   put the output on work or scratch; or delete the old crops first. Run `--estimate` before any batch.
2. **Upload folder** for Adrian: proposed `/data/cephfs-1/work/projects/sawitzki-topgut-pcf/annotations/qupath_v1/<slide>/`.
3. **Which regions to convert first.** The user and Adrian pick; the default is one per main tissue type.
4. **The weekend annotations sit on OLD crops.** The two test regions (TMA2 reg014, reg021) are September
   crops (old numbering, old padding 1; offsets from `eosinophil_test/region_map_TMA2/region_offsets.csv`,
   checked against the qptiff). TMA2 is not re-extracted with v2 yet, so its new number and crop box may
   differ. The annotations are not lost: both files carry the slide offset, so they can be moved onto the
   new crop (see 3.4).

## 2. What else can be outsourced as easily

What made this part easy to hand out:
- new files only; no change to pipeline outputs, so no test_run re-verification;
- a fixed input/output contract;
- test data on WSL;
- results checkable without the HPC.

Candidates from docs/TODO.md and this work, best fit first:

| Candidate | Why it fits | Input -> output | Local test data |
|---|---|---|---|
| **A. GeoJSON annotations -> AnnData** (per-cell columns + masks) | new module, contract below (section 3) | `<unique_region>.geojson` + h5ad (obs x, y, unique_region) -> obs columns, label masks | synthetic GeoJSON + any 03.1/04 h5ad on D: |
| **B. Old -> new region remap of annotations** | small, pure geometry | GeoJSON on an old crop + old/new offsets -> GeoJSON on the v2 crop | the two weekend regions once TMA2 v2 exists |
| C. InstanSeg / ground-truth export (later) | same OME-TIFFs; cell outlines drawn in QuPath with an extra class layer (`cell: ...`) | annotations -> label masks + image tiles in the InstanSeg layout | after the first cell annotations |
| D. PDO watershed, membrane-style signal (TODO) | inside `pdo.py`; Pim project only; compare on 4 named regions | settings `membrane:` -> PDO outlines | Pim_mainrun on D: |
| E. Lumen from mask holes (TODO) | same, independent of PDO assignment | Mesmer masks -> lumen objects per organoid | Pim_mainrun |
| F. Detection memory (float64 copy of the slide, 64 GB peak) | local change in extract.py, same output checkable byte for byte | slide -> same tissueframe, less RAM | test_run qptiff |

Not suitable for a side session: the duplicate cells in overlapping crops (02/03, changes cell tables,
needs the full test_run verification), and everything on the TopGut re-extraction or handover (HPC state,
user decisions on deletion).

## 3. Contract for the annotation session (candidate A, and what Adrian delivers)

### 3.1 What the annotator draws
- On the region OME-TIFF (`<unique_region>.ome.tif`), never on the qptiff. One QuPath project per TMA,
  image name = `unique_region`.
- Annotation objects only (no detections or cells, no measurements). Areas: polygons from the brush, wand
  or polygon tool. Lines and points are not part of the scheme.
- Classes `<layer>: <label>` (set by `create_projects.groovy`):
  - `integrity: piece_01` ... `piece_12`: intact tissue pieces, numbered per region (layer 0);
  - `integrity: break`: tear, fold, missing tissue;
  - `architecture: lumen` (wand), `architecture: mucosa`, `architecture: submucosa` (layer 1);
  - `exclude: artifact`: debris, aggregates, out of focus.
  New classes are possible in the same form and should be reported.
- Layers are independent and may overlap (mucosa lies inside a piece). Within a layer, overlap is not
  intended. **Proposed** rule for the importer (not yet agreed with the user): if layer-1 areas overlap,
  lumen > mucosa > submucosa.

### 3.2 Exported file (`export_annotations.groovy`), one per region
`<project>/annotations_geojson/<unique_region>.geojson`, a GeoJSON FeatureCollection with extra top-level members:

```json
{
  "type": "FeatureCollection",
  "unique_region": "<slide>_regNNN",
  "slide": "<slide stem = qptiff name without .qptiff>",
  "offset_px": {"x": 10559, "y": 20735},
  "coordinates": "full-resolution pixels of the region image; slide = region + offset_px",
  "qupath_version": "0.7.0",
  "exported": "2026-11-27T13:43:09",
  "source": "saved image data | open image (current annotations)",
  "features": [
    {"type": "Feature", "id": "<uuid>",
     "geometry": {"type": "Polygon | MultiPolygon", "coordinates": [[[x, y], ...]]},
     "properties": {"objectType": "annotation",
                    "classification": {"names": ["integrity", "piece_01"], "color": [230, 25, 75]},
                    "class": "integrity:piece_01", "layer": "integrity", "label": "piece_01",
                    "unique_region": "<slide>_regNNN", "name": "<optional QuPath name>"}}
  ]
}
```

- Coordinates: x right, y down, origin at the top-left of the region image, full resolution, in pixels
  (not µm). This is the same frame as `obs["x"]`, `obs["y"]` (TIFF pixel coordinates) of that region.
- Unclassified annotations have no `class` key and are listed in `export_summary.csv`
  (`unique_region,n_annotations,n_unclassified,classes,warnings,file`). The importer should report
  them, not guess.
- Polygons may have holes (wand/brush), and one annotation may be a MultiPolygon. Read with shapely
  (`shapely.geometry.shape`).
- A region with no annotations still gets a file with `features: []`. This means "looked at, nothing
  drawn" only if the summary says so; otherwise treat it as not annotated.

### 3.3 Proposed import result (to agree with the user before coding)
- obs columns per layer:
  - `ann_integrity_piece` (piece_01... / NA), `ann_integrity_break` (bool);
  - `ann_architecture` (lumen / mucosa / submucosa / NA), `ann_exclude` (bool);
  - an "annotated" flag per region, so NA means "outside" only in annotated regions.
- Cells are assigned by centroid (`obs x, y`) in polygon. The option of mask overlap is for later.
- Label masks per region and layer (uint8/uint16 TIFF, region size), for figures and InstanSeg.
- New options off by default; no change to existing outputs (CLAUDE.md settings rules).
- Not in scope: statistics on annotations (R side), editing annotations from Python.

### 3.4 Moving annotations to another crop of the same slide
Every GeoJSON has `offset_px` and every OME-TIFF sidecar `.json` has `offset_px` (x, y, w, h). An annotation
moves from crop A to crop B by `x_B = x_A + offset_A.x - offset_B.x` (same for y). Then rename
`unique_region` with the old -> new table (`compare_old_new.csv` from `x2_compare`, on scratch:
copy it before the purge).

## 4. Setting up the session at home (WSL)
1. Clone or pull the repo, `git worktree add` a new branch from `feature/qupath-regions` (not main; see
   CLAUDE.md git rules). Read CLAUDE.md first.
2. env `spacec` (exports in `envs/`; do not install or upgrade without asking). Run with
   `PYTHONPATH=<worktree>` and check `phenalizer.__file__` once.
3. Data: the two `.ome.tif` + `.json` from `qupath_test`, plus the GeoJSON exports once annotated. For an
   AnnData test, an h5ad that contains TMA2 reg014/reg021 from the old run is needed (old numbering = the
   same names as the test crops); if none is at home, build synthetic cells.
4. QuPath on the home workstation: run `create_projects.groovy` there (projects store absolute paths).
   Headless runs from WSL: `"/mnt/c/Users/<user>/AppData/Local/QuPath-0.7.0/QuPath-0.7.0 (console).exe" script <file> -a <arg>`
   with Windows paths. QuPath's Groovy has no `groovy.json`; use Gson.
