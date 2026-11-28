# Annotating TopGut regions in QuPath: how-to

For annotating tissue architecture on the TopGut region images, on your own Windows workstation.
You need QuPath 0.7.0, WinSCP with access to the HPC, and about 3–4 GB of disk per region.

## 1. Download the images

In WinSCP, go to

    /data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff/01_tissue_extract_ome/<slide>/

and download the regions you want: for each region, both files:

* `<unique_region>.ome.tif`: the image (102 channels, named and coloured, DAPI blue);
* `<unique_region>.json`: where the region sits on the slide. Keep it next to the image.

Put them in one local folder, e.g. `D:\topgut\ome\<slide>\`. Leave the file names as they are: the name
(`<slide>_regNNN`) is how the annotations are matched to the cells later.

## 2. Create the QuPath projects (once, and again after downloading more regions)

The scripts are in the repository under `tools/qupath/` (ask for them if you don't have the repository).

1. Open QuPath, then **Automate > Script editor**, then **File > Open** and choose `create_projects.groovy`.
2. At the top, set the two folders, with forward slashes:

       String IMAGES_DIR = 'D:/topgut/ome'
       String PROJECTS_DIR = 'D:/topgut/qupath'

3. Click **Run**. You get one project per TMA: `D:\topgut\qupath\<slide>\project.qpproj`.
4. **File > Open project** and choose that `project.qpproj`.

Run the script again after downloading more regions: it adds only the new images and keeps everything
already in the project. Build the project on the computer where you annotate. A project stores where its
images are, so a project made on another computer does not find them.

## 3. Annotate

The classes are already in the project (**Annotations** tab, class list). Every annotation needs a class.
The class list comes from the project's `projects/<name>/qupath_classes.csv` (the table below is TopGut's;
ITCAIM, mouse lung, has airway, vessel, bronchus, alveolar, BALT, lymphoid). `create_projects.groovy` takes
the file as `CLASSES_FILE` (or a third `-a` argument); the importer and the hop tool take it as `--classes`.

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

## 4. Export the annotations

1. With the project open, go to **Automate > Script editor**, open `export_annotations.groovy`, then **Run**.
   Use Run, not "Run for project".
2. It writes `<project folder>\annotations_geojson\`:
   * `<unique_region>.geojson`: one file per region, with all its annotations;
   * `export_summary.csv`: annotations per region and class, plus warnings.
3. Check the warnings in the script output or in `export_summary.csv`. "unclassified annotation"
   means an annotation has no class: give it one, save, export again.

## 5. Upload

Proposed location (not confirmed yet):

    /data/cephfs-1/work/projects/sawitzki-topgut-pcf/annotations/qupath_v1/<slide>/

Upload into it with WinSCP:

1. the GeoJSON files and `export_summary.csv` from `annotations_geojson\`;
2. the project as a zip: right-click the project folder `D:\topgut\qupath\<slide>`, then
   **Send to > Compressed (zipped) folder**, and upload `<slide>.zip`. The images are not in the project
   folder, so the zip stays small. Don't put the `.ome.tif` files into the zip; they are on the HPC already.

Upload again after more work: the new files replace the old ones (same names).

## Questions / problems

* *The image does not open / "cannot find image":* the images were moved after the project was made.
  QuPath offers to locate them (choose the folder), or run `create_projects.groovy` again with a new
  `PROJECTS_DIR`.
* *Slow:* zoom out to see the whole region, and show only the channels you need.
