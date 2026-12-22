# Annotating TopGut regions in QuPath: how-to

For annotating tissue architecture on the TopGut region images, on your own Windows workstation.
You need QuPath 0.7.0, WinSCP with access to the HPC, and about 3–4 GB of disk per region.

> **Trial (TMA5, December 2026).** Everything for the trial is in one folder on the HPC:
>
>     /data/cephfs-1/scratch/projects/sawitzki-topgut-pcf/annotation_trial/TMA5/
>         download/   images and everything else you need (read README.txt there first)
>         upload/     where your results go
>
> This folder is on **scratch: files there are deleted automatically after 13 days.** Download soon,
> and tell us when you have uploaded: we copy your uploads to permanent storage right away.

## 1. Download

In WinSCP, open `annotation_trial/TMA5/download/` and download the whole folder, e.g. to `D:\topgut\TMA5\`.
It holds:

* `<slide>/`: one image per region, `<unique_region>.ome.tif` (102 channels, named and coloured, DAPI blue),
  each with `<unique_region>.json` (where the region sits on the slide) and `<unique_region>.display.json`
  (display ranges). Keep the three files of a region together and leave the names as they are: the name
  (`<slide>_regNNN`) is how the annotations are matched to the cells later.
* `TMA5_region_map.png`: the slide with the region numbers. The number on the map is the `NNN` in the
  image name (region 16 = `..._reg016`).
* `TMA5_metadata.csv`: one row per region of TMA5, to fill in (step 4). Values someone entered before are
  already in it.
* `qupath_classes.csv`, `create_projects.groovy`, `export_annotations.groovy`, `apply_display_ranges.groovy`,
  this how-to, and `README.txt` (what is where, size, known image faults).

**Known fault:** in one region one small square of one channel could not be read from the scan and is
black (0) there; README.txt says which region, channel and pixels. The other channels are fine at that
spot. Don't read the black square as "no signal".

You can also download only some regions: take the three files of each region you want, plus the files
next to `<slide>/`.

## 2. Create the QuPath project (once, and again after downloading more regions)

1. Open QuPath, then **Automate > Script editor**, then **File > Open** and choose `create_projects.groovy`
   from your download folder.
2. At the top, set the folders and the class file, with forward slashes:

       String IMAGES_DIR = 'D:/topgut/TMA5'
       String PROJECTS_DIR = 'D:/topgut/qupath'
       String CLASSES_FILE = 'D:/topgut/TMA5/qupath_classes.csv'

3. Click **Run**. You get one project with all TMA5 regions: `D:\topgut\qupath\<slide>\project.qpproj`.
4. **File > Open project** and choose that `project.qpproj`.

Run the script again after downloading more regions: it adds only the new images and keeps everything
already in the project. Build the project on the computer where you annotate. A project stores where its
images are, so a project made on another computer does not find them.

## 3. Annotate

The classes are already in the project (**Annotations** tab, class list). Every annotation needs a class.
The class list comes from the project's `projects/<name>/qupath_classes.csv` (the table below is TopGut's;
ITCAIM, mouse lung, has airway, vessel, bronchus, alveolar, BALT, lymphoid). `create_projects.groovy` takes
the file as `CLASSES_FILE` (or a third `-a` argument); left empty, it takes the `qupath_classes.csv` in or below `IMAGES_DIR` (the closest one),
and without any class file it stops (there is no built-in list). The script output names the file it used
(`9 classes from ...`). The importer and the hop tool take the same file as `--classes`.

| Layer | Class | Draw as | What |
|---|---|---|---|
| integrity | `integrity: tear` | **line** | a tear through the tissue (see below) |
| architecture | `architecture: lumen` | area | lumen (wand tool) |
| architecture | `architecture: mucosa` | area | mucosa |
| architecture | `architecture: submucosa` | area | submucosa |
| architecture | `architecture: lymphoid` | area | lymphoid follicles / aggregates |
| architecture | `architecture: muscularis` | area | muscularis (mucosae or propria) |
| pathology | `pathology: adjacent_healthy` | area | adjacent healthy tissue |
| pathology | `pathology: intestinal_metaplasia` | area | intestinal metaplasia |
| pathology | `pathology: dysplasia` | area | dysplasia |
| pathology | `pathology: carcinoma` | area | carcinoma |
| niche | `niche: perivascular` | area | perivascular niche (around vessels) |
| exclude | `exclude: artifact` | area | debris, antibody aggregates, out of focus: dropped from the analysis |

* **Tears:** draw a line along the tear with the **polyline tool**, and let it start and end **outside the
  tissue**, beyond its edge. The cells are split along the tear lines, and the pieces are numbered
  automatically; you do not draw the pieces. Without a tear line the whole region is one piece, however
  sparse the cells are. Each line end is continued straight until the image edge or another tear line,
  so a line that stops just past the tissue edge still cuts; if that continuation runs through cells,
  it is reported (the line probably ends too early). Folds or missing tissue: mark the area as
  `exclude: artifact`.
* The layers are drawn independently and may overlap: a lymphoid follicle lies inside mucosa, a
  dysplasia area spans mucosa and submucosa, a perivascular niche lies in submucosa. That is expected. Within one layer, areas should not
  overlap; where they do, the cell gets the label that ranks first
  (architecture: lumen > lymphoid > mucosa > submucosa > muscularis; pathology: carcinoma > dysplasia >
  intestinal metaplasia > adjacent healthy).
* `background: auto` (if present) is computed, not drawn: glass and air with no signal in any channel. Correct it
  where it is wrong (brush with Alt removes, brush adds), but don't redraw it; lumens with blood or mucus are
  not in it and still need `architecture` areas.
* Draw only what you are sure of. Cells outside every area of a layer get no label for that layer.
* Lumen with the **wand tool**: pick a channel combination where the
  lumen stands out (e.g. DAPI + Pan-Cytokeratin + E-cadherin).
* To set a class, select the annotation, choose the class in the list, then **Set class**. Or set the
  class first and then draw.
* If you need a class that is missing, add it in the same form, `<layer>: <label>` (with the colon).
  Tell whoever sent you this guide, so it gets added to the script for everyone.
* Save often (**Ctrl+S**).
* Channels: **View > Brightness/Contrast** (Shift+C) to show or hide channels and set their display
  range. This only changes the display, never the data. The projects come with a range per channel
  already set (10th to 99.95th percentile of that region's pixels); change it freely.

## 4. Fill in the metadata

Open `TMA5_metadata.csv` (Excel is fine) and fill in the empty columns for the regions you have
open in QuPath. The image name in QuPath is the `unique_region` column; `region` is the number on the
region map.

The columns and their allowed values are listed in `README.txt` (section METADATA COLUMNS, from the project's
settings). Write a value exactly as listed there: case and spaces count (`Duodenum` or `duodenum ` is refused,
with the nearest allowed value named). For TopGut:

| Column | What |
|---|---|
| `tissue_type` | the tissue of the punch: `duodenum`, `tonsil` or `stomach` |
| `seg_model` | the segmentation model of the region (e.g. `mesmer_v1`). Filled in already: change it only when we ask you to |
| `region_type` | `data` (a punch for the analysis), `control` (a control punch) or `excluded` (left out: damaged, fragment, no tissue) |

* Don't change `qptiff_file`, `region` or `unique_region`, and don't rename or delete these columns. Leave a
  cell empty if you don't know the value. You may add your own columns (e.g. biological ones) after them.
* This file is a copy of the TMA's rows of the project's metadata file (`metadata.csv` in the project folder
  on the HPC), to view and fill in. Values that are already filled in come from there. Your upload never
  overwrites them: if you think one is wrong, tell us (a different value shows up for us as a conflict).
* Don't edit `metadata.csv` on the HPC itself while we merge an upload (or while notebook 01 runs): the merge
  refuses when the file changes meanwhile, and you would have to do it again.
* Save as CSV (comma or semicolon separated, both work), keeping the name `TMA5_metadata.csv`.
* After your upload we check the file (values outside the allowed lists, changed region names) and add your
  entries to the project's `metadata.csv`: empty cells are filled, your new columns are added. A file with a
  value that is not allowed is not merged at all: we tell you the region, the column and the value.
* An older worksheet may still have a column `seg_category`: leave it empty (it is ignored) or delete it.

## 5. Export the annotations

1. With the project open, go to **Automate > Script editor**, open `export_annotations.groovy`, then **Run**.
   Use Run, not "Run for project".
2. It writes `<project folder>\annotations_geojson\`:
   * `<unique_region>.geojson`: one file per region, with all its annotations;
   * `export_summary.csv`: annotations per region and class, plus warnings.
3. Check the warnings in the script output or in `export_summary.csv`. "unclassified annotation"
   means an annotation has no class: give it one, save, export again.

## 6. Upload

With WinSCP, upload into `annotation_trial/TMA5/upload/`:

1. the GeoJSON files and `export_summary.csv` from `annotations_geojson\`;
2. `TMA5_metadata.csv`;
3. the project as a zip: right-click the project folder `D:\topgut\qupath\<slide>`, then
   **Send to > Compressed (zipped) folder**, and upload `<slide>.zip`. The images are not in the project
   folder, so the zip stays small. Don't put the `.ome.tif` files into the zip; they are on the HPC already.

**Then tell us**: we copy the upload folder to permanent storage
(`/data/cephfs-1/work/projects/sawitzki-topgut-pcf/annotations/qupath_v1/TMA5/`) right away, because
scratch is cleared after 13 days. Upload again after more work: the new files replace the old ones (same
names); the copy on permanent storage keeps the earlier versions.

## Questions / problems

* *The image does not open / "cannot find image":* the images were moved after the project was made.
  QuPath offers to locate them (choose the folder), or run `create_projects.groovy` again with a new
  `PROJECTS_DIR`.
* *Slow:* zoom out to see the whole region, and show only the channels you need.
