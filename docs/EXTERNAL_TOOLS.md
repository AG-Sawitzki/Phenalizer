# External tools

Programs outside the spacec environment that the pipeline's files are made for, with the versions they
were tested with.

## QuPath (annotation of region images)

| | |
|---|---|
| Version | **0.7.0** (Windows; build 2026-02-25, commit 04ccfa4), bundled Java 25.0.2 |
| Image reader | Bio-Formats 8.4.0 (built in, `qupath-extension-bioformats-0.7.0`) |
| Extensions | none beyond the ones shipped with QuPath |
| Scripts | `tools/qupath/create_projects.groovy`, `tools/qupath/export_annotations.groovy`, `apply_display_ranges.groovy`, `import_objects.groovy` |
| How-to | [qupath_annotation_howto.md](qupath_annotation_howto.md) |

* Input: region OME-TIFFs from `tools/region_to_ome.py` (deflate-compressed tiles, pyramid as SubIFDs,
  CYX, channel names and colours in OME-XML, pixel size from the qptiff). QuPath reads them with Bio-Formats
  as one fluorescence image (102 channels, downsamples 1/2/4/8/16).
* QuPath 0.5.1 did not open the plain region TIFFs from notebook 01 (no metadata); 0.7.0 with the OME-TIFFs
  works (checked 2026-11-27: channels named and coloured, pixel size 0.5044 µm, fast pan/zoom).
* Class names `<layer>: <label>`: QuPath treats `:` as the separator of a derived class (parent
  `<layer>`, child `<label>`). The export writes them as `class: "<layer>:<label>"`.
* Projects store absolute image paths: build them with `create_projects.groovy` on the machine where
  the images are annotated.
* Display ranges: QuPath keeps the min/max per channel in the project (image property
  `qupath.lib.display.ImageDisplay`), not in the OME-TIFF. `tools/region_to_ome.py` writes
  `<unique_region>.display.json` next to the OME-TIFF with each conversion (10th / 99.95th percentile per
  channel and region, from the crop; regions converted earlier get it on the next run, `--no-display-ranges`: off);
  `tools/display_ranges.py` writes it for existing OME-TIFFs or with other percentiles;
  `create_projects.groovy` sets them for new images, `apply_display_ranges.groovy` for images already in a
  project (close the project in QuPath first). `QPEx.setChannelDisplayRange` needs the GUI and fails headless;
  the scripts set the ranges on an `ImageDisplay` and store its JSON instead (checked 2026-11-28, 0.7.0).
* Computed annotations (background mask): `import_objects.groovy` reads `<unique_region>.<suffix>.geojson`
  (`PathIO.readObjects`) and replaces only annotations of the classes in that file; the export brings them back
  with the hand-drawn ones (checked 2026-11-28 on a project copy: hand annotations byte-identical).
* Images in a project that were not added by `create_projects.groovy` (e.g. a whole qptiff) have no `slide`
  metadata; the export handles that since 2026-11-28 (before, it stopped there).
* Headless runs: `"QuPath-0.7.0 (console).exe" script <file>.groovy -a <arg> ...` (also from WSL with
  Windows paths). Bundled Groovy has no `groovy.json`; the scripts use Gson.

## Fiji / ImageJ

* Opens the OME-TIFFs with the Bio-Formats importer (Plugins > Bio-Formats > Bio-Formats Importer; color
  mode Composite or Colorized for the channel colours). Version tested: not recorded yet.
* Sending a region from QuPath to ImageJ (Extensions > ImageJ > Send region to ImageJ) keeps the
  channel colours (QuPath's bundled ImageJ 1.54p).

## Python libraries used for the files (in the spacec env)

* tifffile 2025.5.10 (OME-TIFF writer), imagecodecs 2025.3.30 (deflate).
