"""QuPath annotations (GeoJSON, one file per region) -> tables of polygons, for mapping onto cells.

Input contract: docs/updates/2026-11-27_qupath_regions.md, section 3 (written by
``tools/qupath/export_annotations.groovy``):

* ``<unique_region>.geojson``: a FeatureCollection with the extra top-level members ``unique_region``,
  ``slide``, ``offset_px`` ({x, y}), ``qupath_version``, ``exported``, ``source``;
* every feature is one QuPath annotation, ``properties.class`` = ``"<layer>:<label>"`` (also ``layer``,
  ``label``), geometry Polygon or MultiPolygon (holes allowed); ``integrity:tear`` is a line
  (LineString / MultiLineString), drawn past the tissue edge on both ends;
* coordinates: full-resolution pixels of the region image (x right, y down), the same frame as
  ``obs["x"]``, ``obs["y"]`` of that region's cells;
* ``export_summary.csv`` next to the files: one row per exported image.

Reading never guesses. Everything that does not fit the contract is kept out of the polygon table or
kept with a note, and listed in an issues table (one row per problem):

========================  =======================================================  ====================
kind                      what                                                     polygon kept?
========================  =======================================================  ====================
unclassified              no class (QuPath "None")                                 no
bad_class                 class is not ``<layer>:<label>``                         no
unknown_layer             layer not in ``KNOWN_CLASSES`` (ignored by assignment)   yes
unknown_label             layer known, label not (kept, ranks lowest)              yes
not_an_area               Point, or a line of a class that is not a line class     no
tear_not_line             ``integrity:tear`` drawn as an area                      no
geometry_collection       GeometryCollection: only its polygon parts are kept      yes (polygon parts)
unreadable_geometry       shapely cannot build the geometry                        no
empty_geometry            empty geometry (also after repair)                       no
repaired                  invalid geometry repaired with ``buffer(0)``             yes (repaired)
region_mismatch           feature/file ``unique_region`` differs from file name    yes
duplicate_id              feature id seen twice in the same file                   yes
not_annotation            ``objectType`` is not ``annotation``                     no
empty_file                file has no features                                     -
summary_*                 file vs ``export_summary.csv`` disagree                  -
========================  =======================================================  ====================

Cell assignment (``assign_cells``, ``annotate_adata``): a cell belongs to an area if its centroid
(``obs x, y``) lies inside the polygon or on its edge. ``obs x, y`` are mask-label centroids in pixel-index
convention (pixel column j has its centre at x = j; checked on test_run reg011), whereas QuPath's pixel j
covers [j, j+1). The centroid is therefore tested at (x + 0.5, y + 0.5) (``pixel_center``).

Columns written to obs (NA / False outside annotated regions; check ``ann_annotated`` first):

========================  ==================================================================
ann_annotated             region was annotated: >= 1 usable annotation, or listed in
                          ``annotated_regions`` (looked at, nothing drawn)
ann_integrity_piece       tissue piece: the cells split along the ``integrity:tear`` lines
                          (extended straight to the frame); no tear -> piece_01 for all cells;
                          piece_01 = most cells (see ``tear_pieces``). Regions with drawn
                          piece_<n> areas (first scheme) use those instead.
ann_integrity_tear        centroid within ``near_tear_px`` of a tear line
ann_tear_distance_px      distance of the centroid to the nearest tear line (NaN: no tears)
ann_integrity_other       other integrity labels (added by annotators); overlap -> alphabetical
ann_architecture          lumen / lymphoid / mucosa / submucosa / muscularis / added labels
ann_pathology             carcinoma / dysplasia / intestinal_metaplasia / adjacent_healthy / added
ann_niche                 perivascular / added (niches around structures, independent of architecture)
ann_exclude               inside any ``exclude:<label>`` area
ann_exclude_reason        that label (several overlapping: joined with ";", sorted)
========================  ==================================================================

Layers are independent: a cell can be excluded and still have an architecture and pathology label;
drop excluded cells downstream (``adata[~adata.obs.ann_exclude]``). Within an area layer, overlap is
resolved by ``DEFAULT_ORDERS`` (a parameter; labels not listed rank after it, alphabetically).

This module needs numpy, pandas and shapely (anndata for ``annotate_adata``); no SPACEc, TensorFlow or DeepCell.
"""
import datetime
import glob
import hashlib
import json
import os
import re

import numpy as np
import pandas as pd
import shapely
from shapely.geometry import LineString, MultiLineString, MultiPolygon, Polygon, shape
from shapely.geometry.base import BaseGeometry

GEOJSON_SUFFIX = ".geojson"
SUMMARY_NAME = "export_summary.csv"

# Classes of the annotation scheme: one file per project, ``projects/<name>/qupath_classes.csv`` (read by
# ``read_class_scheme`` and by tools/qupath/create_projects.groovy), columns
#   layer, label, color_rgb_hex, draw (area | line), cut_graph (yes | no), description
# Row order within a layer = overlap rule (first row wins). ``integrity`` and ``exclude`` have fixed meanings
# (integrity:tear = a line that splits pieces; exclude:<label> = drop); every other layer is an area layer
# with an obs column ``ann_<layer>``. ``cut_graph: yes`` marks classes the hop graph must not cross
# (phenalizer.hops). Without a file the built-in scheme below is used (the TopGut gut scheme, the same as
# projects/TopGut_PCF_analysis/qupath_classes.csv), so results without a file do not change.
# Labels outside the scheme but in a known layer are kept (annotators may add classes) and reported;
# unknown layers are reported and ignored by the cell assignment.
# integrity:piece_<n> areas are the first scheme (2026-11-27 test exports); still read, used instead
# of the tear cut where a region has them.
PIECE_RE = re.compile(r"piece_(\d+)")
FIXED_LAYERS = ("integrity", "exclude")

BUILTIN_CLASS_ROWS = [
    # layer, label, color, draw, cut_graph
    ("integrity", "tear", "FFFFFF", "line", False),
    ("architecture", "lumen", "00C8FF", "area", True),
    ("architecture", "lymphoid", "FFB0AC", "area", False),
    ("architecture", "mucosa", "FF7800", "area", False),
    ("architecture", "submucosa", "A050FF", "area", False),
    ("architecture", "muscularis", "8C564B", "area", False),
    ("pathology", "carcinoma", "AF1821", "area", False),
    ("pathology", "dysplasia", "EA5451", "area", False),
    ("pathology", "intestinal_metaplasia", "9D7220", "area", False),
    ("pathology", "adjacent_healthy", "009AA9", "area", False),
    ("niche", "perivascular", "7876B6", "area", False),
    ("exclude", "artifact", "808080", "area", False),
]


class ClassScheme:
    """The annotation classes of a project: known classes, line classes, overlap orders, colours, cut classes."""

    def __init__(self, rows, source="built-in"):
        self.source = source
        self.rows = [(str(l).strip(), str(b).strip(), str(c).strip().lstrip("#").upper(), str(d).strip().lower(), bool(k))
                     for l, b, c, d, k in rows]
        seen = set()
        for layer, label, color, draw, _ in self.rows:
            if not layer or not label:
                raise ValueError(f"{source}: empty layer or label")
            if (layer, label) in seen:
                raise ValueError(f"{source}: {layer}:{label} listed twice")
            seen.add((layer, label))
            if draw not in ("area", "line"):
                raise ValueError(f"{source}: {layer}:{label}: draw must be area or line, not {draw!r}")
            if not re.fullmatch(r"[0-9A-F]{6}", color):
                raise ValueError(f"{source}: {layer}:{label}: colour {color!r} is not RRGGBB")
            if draw == "line" and (layer, label) != ("integrity", "tear"):
                raise ValueError(f"{source}: only integrity:tear can be a line (got {layer}:{label})")
        known = {}
        for layer, label, *_ in self.rows:
            known.setdefault(layer, []).append(label)
        known.setdefault("integrity", [])
        known.setdefault("exclude", [])
        self.known = {k: tuple(v) + ((PIECE_RE,) if k == "integrity" else ()) for k, v in known.items()}
        self.line_classes = {(l, b) for l, b, _, d, _ in self.rows if d == "line"} | {("integrity", "tear")}
        self.area_layers = tuple(dict.fromkeys(l for l, *_ in self.rows if l not in FIXED_LAYERS))
        self.orders = {layer: tuple(b for l, b, *_ in self.rows if l == layer) for layer in self.area_layers}
        self.colors = {f"{l}:{b}": tuple(int(c[i:i + 2], 16) for i in (0, 2, 4)) for l, b, c, *_ in self.rows}
        self.colors["integrity:tear"] = (220, 0, 0)          # drawn white in QuPath; red on the grey QC image
        self.cut_classes = [(l, b) for l, b, *_, k in self.rows if k]
        self.obs_columns = (["ann_annotated", "ann_integrity_piece", "ann_integrity_tear", "ann_tear_distance_px",
                             "ann_integrity_other"] + [f"ann_{l}" for l in self.area_layers]
                            + ["ann_exclude", "ann_exclude_reason"])

    def is_known(self, layer, label):
        for a in self.known.get(layer, ()):
            if (a == label) if isinstance(a, str) else bool(a.fullmatch(label)):
                return True
        return False

    def as_dict(self):
        return {"source": self.source, "classes": [f"{l}:{b}" for l, b, *_ in self.rows],
                "area_layers": list(self.area_layers), "orders": {k: list(v) for k, v in self.orders.items()},
                "cut_classes": [f"{l}:{b}" for l, b in self.cut_classes]}


def read_class_scheme(path):
    """``projects/<name>/qupath_classes.csv`` -> ClassScheme (``#`` lines are comments)."""
    df = pd.read_csv(path, comment="#", dtype=str, skipinitialspace=True, keep_default_na=False)
    need = {"layer", "label", "color_rgb_hex"}
    if not need <= set(df.columns):
        raise ValueError(f"{path}: needs columns {sorted(need)} (optional: draw, cut_graph, description)")
    draw = df["draw"] if "draw" in df else ["area"] * len(df)
    cut = df["cut_graph"].str.strip().str.lower().isin(["yes", "true", "1"]) if "cut_graph" in df else [False] * len(df)
    return ClassScheme(list(zip(df["layer"], df["label"], df["color_rgb_hex"], draw, cut)), source=os.path.abspath(path))


DEFAULT_SCHEME = ClassScheme(BUILTIN_CLASS_ROWS)
# module-level names of the built-in scheme (kept for callers of earlier versions)
KNOWN_CLASSES = DEFAULT_SCHEME.known
LINE_CLASSES = DEFAULT_SCHEME.line_classes


def _scheme(scheme):
    if scheme is None:
        return DEFAULT_SCHEME
    if isinstance(scheme, ClassScheme):
        return scheme
    return read_class_scheme(scheme)


POLYGON_COLUMNS = ["unique_region", "feature_id", "name", "layer", "label", "class", "known_class",
                   "geometry", "area_px", "n_polygons", "n_holes", "repaired",
                   "xmin", "ymin", "xmax", "ymax"]
ISSUE_COLUMNS = ["unique_region", "file", "feature_id", "kind", "detail"]
REGION_COLUMNS = ["unique_region", "file", "md5", "slide", "offset_x", "offset_y", "qupath_version",
                  "exported", "source", "n_features", "n_polygons_kept", "n_unclassified", "n_issues"]


class AnnotationError(ValueError):
    """The file cannot be read as an annotation export at all (not JSON, not a FeatureCollection)."""


def is_known_class(layer, label, scheme=None):
    """True if ``layer:label`` is part of the class scheme (default: the built-in one)."""
    return _scheme(scheme).is_known(layer, label)


def file_md5(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def _class_of(props):
    """(layer, label, class string) from a feature's properties; (None, None, raw) if not <layer>:<label>.

    ``properties.class`` (written by export_annotations.groovy) is used first; QuPath's own
    ``classification`` (``names`` or ``name``) only if ``class`` is absent, so files exported
    another way still read. Returns (None, None, None) for an unclassified annotation.
    """
    raw = props.get("class")
    if raw is None:
        c = props.get("classification")
        if isinstance(c, dict):
            names = c.get("names")
            if isinstance(names, list) and names:
                raw = ":".join(str(n) for n in names)
            elif c.get("name") is not None:
                raw = str(c["name"])
        elif isinstance(c, str):
            raw = c
    if raw is None or str(raw).strip() == "":
        return None, None, None
    parts = [p.strip() for p in str(raw).split(":")]
    if len(parts) != 2 or not parts[0] or not parts[1]:
        return None, None, str(raw)
    return parts[0], parts[1], f"{parts[0]}:{parts[1]}"


def _n_holes(geom):
    if not isinstance(geom, (Polygon, MultiPolygon)):
        return 0
    polys = geom.geoms if isinstance(geom, MultiPolygon) else [geom]
    return int(sum(len(p.interiors) for p in polys))


def _n_parts(geom):
    return len(geom.geoms) if hasattr(geom, "geoms") else 1


def _line_part(geom):
    """LineString/MultiLineString made of the line parts of ``geom`` (None if it has none)."""
    if isinstance(geom, (LineString, MultiLineString)):
        return geom
    parts = []
    for g in getattr(geom, "geoms", []):
        p = _line_part(g)
        if p is not None:
            parts.extend(p.geoms if isinstance(p, MultiLineString) else [p])
    if not parts:
        return None
    return parts[0] if len(parts) == 1 else MultiLineString(parts)


def _polygonal_part(geom):
    """Polygon/MultiPolygon made of the polygon parts of ``geom`` (None if it has none)."""
    if isinstance(geom, (Polygon, MultiPolygon)):
        return geom
    parts = []
    for g in getattr(geom, "geoms", []):
        p = _polygonal_part(g)
        if p is None:
            continue
        parts.extend(p.geoms if isinstance(p, MultiPolygon) else [p])
    if not parts:
        return None
    return parts[0] if len(parts) == 1 else MultiPolygon(parts)


def _clean_line(geom):
    """Line geometry -> (LineString/MultiLineString or None, notes)."""
    line = _line_part(geom)
    if line is None:
        if isinstance(geom, (Polygon, MultiPolygon)) or _polygonal_part(geom) is not None:
            return None, [("tear_not_line", f"{geom.geom_type}: draw tears with the polyline tool")]
        return None, [("not_an_area", f"{geom.geom_type} is not a line")]
    notes = []
    if geom.geom_type == "GeometryCollection":
        notes.append(("geometry_collection", "kept line parts only"))
    if line.is_empty or line.length == 0:
        return None, notes + [("empty_geometry", geom.geom_type)]
    return line, notes


def _clean_geometry(gj, line=False):
    """GeoJSON geometry dict -> (Polygon/MultiPolygon or None, list of (kind, detail)).

    With ``line=True`` (classes in ``LINE_CLASSES``) a LineString/MultiLineString is expected instead.
    Invalid geometry (self-intersection, wrong ring order of a bow tie, ...) is repaired with
    ``buffer(0)`` and reported with the area before and after, so a repair that drops a part shows.
    """
    notes = []
    if not isinstance(gj, dict) or "type" not in gj:
        return None, [("unreadable_geometry", "no geometry")]
    try:
        geom = shape(gj)
    except Exception as e:  # shapely raises several types for malformed coordinates
        return None, [("unreadable_geometry", f"{gj.get('type')}: {e}")]
    if line:
        return _clean_line(geom)

    gtype = geom.geom_type
    if gtype == "GeometryCollection":
        poly = _polygonal_part(geom)
        dropped = [g.geom_type for g in geom.geoms if not isinstance(g, (Polygon, MultiPolygon))]
        if poly is None:
            return None, [("not_an_area", f"GeometryCollection without polygons ({', '.join(dropped)})")]
        if dropped:
            notes.append(("geometry_collection", f"kept polygon parts, dropped {', '.join(dropped)}"))
        geom = poly
    elif gtype not in ("Polygon", "MultiPolygon"):
        return None, [("not_an_area", gtype)]

    if geom.is_empty:
        return None, notes + [("empty_geometry", gtype)]

    if not geom.is_valid:
        from shapely.validation import explain_validity
        why = explain_validity(geom)
        before = geom.area
        geom = _polygonal_part(geom.buffer(0))
        if geom is None or geom.is_empty:
            return None, notes + [("empty_geometry", f"empty after buffer(0) repair ({why})")]
        notes.append(("repaired", f"{why}; area {before:.1f} -> {geom.area:.1f} px"))
    return geom, notes


def read_geojson(path, unique_region=None, scheme=None):
    """Read one region's GeoJSON export.

    Parameters
    ----------
    path : str
        ``<unique_region>.geojson``.
    unique_region : str, optional
        Expected region name; default: the file name without ``.geojson``.

    Returns
    -------
    polygons : DataFrame, columns ``POLYGON_COLUMNS``; ``geometry`` holds shapely Polygon/MultiPolygon
        objects in region pixels; ``known_class`` is False for layers/labels outside ``KNOWN_CLASSES``.
    issues : DataFrame, columns ``ISSUE_COLUMNS``.
    region : dict, keys ``REGION_COLUMNS`` (file metadata, md5, counts).

    Raises ``AnnotationError`` only if the file is not a GeoJSON FeatureCollection.
    ``scheme``: ClassScheme or path of a qupath_classes.csv (default: built-in).
    """
    scheme = _scheme(scheme)
    fname = os.path.basename(path)
    if unique_region is None:
        unique_region = fname[:-len(GEOJSON_SUFFIX)] if fname.endswith(GEOJSON_SUFFIX) else fname
    try:
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
    except (OSError, json.JSONDecodeError, UnicodeDecodeError) as e:
        raise AnnotationError(f"{path}: cannot read as JSON ({e})") from e
    if not isinstance(data, dict) or data.get("type") != "FeatureCollection":
        raise AnnotationError(f"{path}: not a GeoJSON FeatureCollection")
    features = data.get("features")
    if features is None:
        features = []
    if not isinstance(features, list):
        raise AnnotationError(f"{path}: 'features' is not a list")

    issues, rows, seen = [], [], set()

    def issue(fid, kind, detail=""):
        issues.append({"unique_region": unique_region, "file": fname, "feature_id": fid,
                       "kind": kind, "detail": detail})

    file_region = data.get("unique_region")
    if file_region is not None and file_region != unique_region:
        issue(None, "region_mismatch", f"file says unique_region={file_region!r}")
    if not features:
        issue(None, "empty_file", "no features (annotated only if confirmed elsewhere)")

    n_unclassified = 0
    for i, feat in enumerate(features):
        if not isinstance(feat, dict):
            issue(f"#{i}", "unreadable_geometry", "feature is not an object")
            continue
        fid = feat.get("id")
        fid = str(fid) if fid is not None else f"#{i}"
        if fid in seen:
            issue(fid, "duplicate_id", f"feature {i}")
        seen.add(fid)
        props = feat.get("properties") or {}

        otype = props.get("objectType", "annotation")
        if otype != "annotation":
            issue(fid, "not_annotation", f"objectType={otype!r}")
            continue
        feat_region = props.get("unique_region")
        if feat_region is not None and feat_region != unique_region:
            issue(fid, "region_mismatch", f"feature says unique_region={feat_region!r}")

        layer, label, cls = _class_of(props)
        if cls is None:
            n_unclassified += 1
            issue(fid, "unclassified", props.get("name") or "")
            continue
        if layer is None:
            issue(fid, "bad_class", f"class {cls!r} is not <layer>:<label>")
            continue
        known = scheme.is_known(layer, label)
        if not known:
            kind = "unknown_label" if layer in scheme.known else "unknown_layer"
            issue(fid, kind, cls)

        geom, notes = _clean_geometry(feat.get("geometry"), line=(layer, label) in scheme.line_classes)
        for kind, detail in notes:
            issue(fid, kind, detail)
        if geom is None:
            continue
        xmin, ymin, xmax, ymax = geom.bounds
        rows.append({"unique_region": unique_region, "feature_id": fid, "name": props.get("name"),
                     "layer": layer, "label": label, "class": cls, "known_class": known,
                     "geometry": geom, "area_px": float(geom.area),
                     "n_polygons": _n_parts(geom),
                     "n_holes": _n_holes(geom), "repaired": any(k == "repaired" for k, _ in notes),
                     "xmin": xmin, "ymin": ymin, "xmax": xmax, "ymax": ymax})

    off = data.get("offset_px") or {}
    region = {"unique_region": unique_region, "file": fname, "md5": file_md5(path),
              "slide": data.get("slide"), "offset_x": off.get("x"), "offset_y": off.get("y"),
              "qupath_version": data.get("qupath_version"), "exported": data.get("exported"),
              "source": data.get("source"), "n_features": len(features), "n_polygons_kept": len(rows),
              "n_unclassified": n_unclassified, "n_issues": len(issues)}
    return (pd.DataFrame(rows, columns=POLYGON_COLUMNS), pd.DataFrame(issues, columns=ISSUE_COLUMNS),
            region)


def read_export_summary(path):
    """``export_summary.csv`` -> DataFrame (one row per exported image)."""
    df = pd.read_csv(path, dtype={"unique_region": str, "classes": str, "warnings": str, "file": str},
                     keep_default_na=False)
    for col in ("n_annotations", "n_unclassified"):
        if col in df:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def _check_summary(summary, regions, summary_file):
    """Issues where the per-file counts and ``export_summary.csv`` disagree."""
    out = []

    def issue(region, file, kind, detail):
        out.append({"unique_region": region, "file": file, "feature_id": None,
                    "kind": kind, "detail": detail})

    by_region = {r["unique_region"]: r for r in regions}
    for _, s in summary.iterrows():
        reg = s.get("unique_region")
        r = by_region.get(reg)
        if r is None:
            issue(reg, summary_file, "summary_no_file", f"listed in {SUMMARY_NAME}, no .geojson read")
            continue
        n = s.get("n_annotations")
        if pd.notna(n) and int(n) != r["n_features"]:
            issue(reg, r["file"], "summary_count",
                  f"{SUMMARY_NAME}: {int(n)} annotations, file: {r['n_features']}")
        nu = s.get("n_unclassified")
        if pd.notna(nu) and int(nu) != r["n_unclassified"]:
            issue(reg, r["file"], "summary_unclassified",
                  f"{SUMMARY_NAME}: {int(nu)} unclassified, file: {r['n_unclassified']}")
        w = str(s.get("warnings") or "").strip()
        if w:
            issue(reg, r["file"], "summary_warning", w)
    listed = set(summary["unique_region"]) if "unique_region" in summary else set()
    for reg, r in by_region.items():
        if reg not in listed:
            issue(reg, r["file"], "summary_missing", f"not listed in {SUMMARY_NAME}")
    return out


def read_annotations(source, scheme=None):
    """Read all region exports of a folder (or a list of ``.geojson`` paths).

    ``export_summary.csv`` in the folder is read if present and compared with the files.

    Returns
    -------
    polygons : DataFrame (``POLYGON_COLUMNS``), all regions.
    issues : DataFrame (``ISSUE_COLUMNS``), all regions, plus summary mismatches.
    regions : DataFrame (``REGION_COLUMNS``), one row per file read.
    summary : DataFrame or None, ``export_summary.csv`` as read.
    """
    summary = None
    if isinstance(source, (str, os.PathLike)) and os.path.isdir(source):
        paths = sorted(glob.glob(os.path.join(os.fspath(source), "*" + GEOJSON_SUFFIX)))
        sp = os.path.join(os.fspath(source), SUMMARY_NAME)
        if os.path.exists(sp):
            summary = read_export_summary(sp)
    elif isinstance(source, (str, os.PathLike)):
        paths = [os.fspath(source)]
    else:
        paths = [os.fspath(p) for p in source]

    polys, issues, regions = [], [], []
    for p in paths:
        pg, iss, reg = read_geojson(p, scheme=scheme)
        polys.append(pg)
        issues.append(iss)
        regions.append(reg)
    regions_df = pd.DataFrame(regions, columns=REGION_COLUMNS)
    dup = regions_df["unique_region"][regions_df["unique_region"].duplicated()].tolist()
    if dup:
        raise AnnotationError(f"several files for the same region: {sorted(set(dup))}")
    if summary is not None:
        issues.append(pd.DataFrame(_check_summary(summary, regions, SUMMARY_NAME), columns=ISSUE_COLUMNS))

    polys = [p for p in polys if len(p)]
    polygons = pd.concat(polys, ignore_index=True) if polys else pd.DataFrame(columns=POLYGON_COLUMNS)
    issues = (pd.concat([i for i in issues if len(i)], ignore_index=True)
              if any(len(i) for i in issues) else pd.DataFrame(columns=ISSUE_COLUMNS))
    return polygons, issues, regions_df, summary


def class_counts(polygons):
    """Number of polygons and total area per region and class."""
    if polygons.empty:
        return pd.DataFrame(columns=["unique_region", "class", "known_class", "n", "area_px"])
    return (polygons.groupby(["unique_region", "class", "known_class"], as_index=False)
            .agg(n=("feature_id", "size"), area_px=("area_px", "sum")))


def overlaps_within_layer(polygons, min_area_px=0.0):
    """Pairs of polygons of the same region and layer that overlap (area > ``min_area_px``).

    Layers are meant to be overlap-free (contract 3.1); this lists where they are not, for the report.
    """
    rows = []
    for (reg, layer), g in polygons.groupby(["unique_region", "layer"]):
        geoms = g["geometry"].tolist()
        ids = g["feature_id"].tolist()
        labels = g["label"].tolist()
        for i in range(len(geoms)):
            for j in range(i + 1, len(geoms)):
                if not geoms[i].intersects(geoms[j]):
                    continue
                a = geoms[i].intersection(geoms[j]).area
                if a > min_area_px:
                    rows.append({"unique_region": reg, "layer": layer, "feature_a": ids[i],
                                 "label_a": labels[i], "feature_b": ids[j], "label_b": labels[j],
                                 "overlap_px": float(a)})
    return pd.DataFrame(rows, columns=["unique_region", "layer", "feature_a", "label_a",
                                       "feature_b", "label_b", "overlap_px"])


# --------------------------------------------------------------------------------------------------
# Cell assignment (centroid in polygon; tissue pieces from tear lines)
# --------------------------------------------------------------------------------------------------

AREA_LAYERS = DEFAULT_SCHEME.area_layers          # built-in scheme; a project file defines its own
DEFAULT_ORDERS = DEFAULT_SCHEME.orders
DEFAULT_ARCHITECTURE_ORDER = DEFAULT_ORDERS["architecture"]
PIXEL_CENTER = 0.5

# Tissue pieces (see ``tear_pieces``)
EXTEND_TEARS = True          # extend each tear line straight from its ends to the frame or another tear
EXTENSION_CELL_PX = 10       # an extension passing a centroid closer than this is reported
NEAR_TEAR_PX = 20            # ann_integrity_tear: centroid within this distance of a tear line

OBS_COLUMNS = DEFAULT_SCHEME.obs_columns             # built-in scheme; see ClassScheme.obs_columns


def _piece_key(label):
    m = PIECE_RE.fullmatch(label)
    return (int(m.group(1)), label) if m else (np.inf, label)


def _ranked(labels, order=()):
    """Labels sorted by ``order`` first, the rest alphabetically after it."""
    order = list(order)
    pos = {lab: i for i, lab in enumerate(order)}
    return sorted(set(labels), key=lambda lab: (pos.get(lab, len(order)), lab))


def _hits(polys, px, py):
    """{label: bool array over cells} for one region and one group of polygons (edge counts as inside)."""
    out = {}
    for label, geom in zip(polys["label"], polys["geometry"]):
        shapely.prepare(geom)
        h = shapely.intersects_xy(geom, px, py)
        out[label] = out[label] | h if label in out else h
    return out


def _pick(hits, ranked, n):
    """First label in ``ranked`` that each cell hits (object array, None if none); and the hit count."""
    chosen = np.full(n, None, dtype=object)
    n_hit = np.zeros(n, dtype=int)
    for label in reversed(ranked):           # reversed: the highest-ranked label is written last
        h = hits.get(label)
        if h is None:
            continue
        chosen[h] = label
        n_hit += h
    return chosen, n_hit


def _combo_counts(hits, ranked, mask):
    """{'a+b': n_cells} for the cells in ``mask`` (those in more than one label)."""
    if not mask.any():
        return {}
    labs = [lab for lab in ranked if lab in hits]
    combos = ["+".join(lab for lab in labs if hits[lab][i]) for i in np.flatnonzero(mask)]
    return {k: int(v) for k, v in pd.Series(combos).value_counts().sort_index().items()}


def _categorical(values, categories):
    return pd.Categorical(values, categories=list(categories))


def _line_parts(geom):
    return list(geom.geoms) if isinstance(geom, MultiLineString) else [geom]


EXTENSION_DIRECTION_PX = 20  # direction of an extension: over the last 20 px of the line (not the last vertex step)
EXTENSION_OVERSHOOT_PX = 0.5  # the cut runs this far past the line it meets (an end computed exactly on the
                              # line may miss it by rounding and leave the tear open); the overshoot cuts nothing
FRAME_SNAP_PX = 2.0          # a line end this close to the frame already reaches it: joined straight to the frame


def _extend_end(part, at_start, obstacles, frame, back=EXTENSION_DIRECTION_PX):
    """Straight extension of a line end, up to the first obstacle (or None).

    The direction is taken from the point ``back`` px before the end (along the line) to the end, so a
    tiny last mouse step does not decide it. An end within ``FRAME_SNAP_PX`` of the frame is joined to the
    nearest frame point instead (it reaches the frame; a ray from there could run along the frame edge).
    """
    L0 = part.length
    if L0 <= 1e-9:
        return None
    if at_start:
        end = np.asarray(part.coords[0], float)
        prev = np.asarray(part.interpolate(min(back, L0)).coords[0], float)
    else:
        end = np.asarray(part.coords[-1], float)
        prev = np.asarray(part.interpolate(max(L0 - back, 0.0)).coords[0], float)
    if np.hypot(*(end - prev)) <= 1e-9:
        return None
    edge = frame.boundary
    pe = shapely.Point(end)
    if edge.distance(pe) <= FRAME_SNAP_PX:
        q = edge.interpolate(edge.project(pe))
        return LineString([end, (q.x, q.y)]) if q.distance(pe) > 1e-9 else None
    d = (end - prev) / np.hypot(*(end - prev))
    L = 2.0 * np.hypot(frame.bounds[2] - frame.bounds[0], frame.bounds[3] - frame.bounds[1]) + 10.0
    ray = LineString([end, end + d * L])
    hit = ray.intersection(obstacles)
    pts = [g for g in getattr(hit, "geoms", [hit]) if not g.is_empty]
    best, best_t = None, np.inf
    for g in pts:
        for q in (np.asarray(g.coords) if g.geom_type in ("Point", "LineString") else []):
            t = float(np.dot(q - end, d))
            if 1e-6 < t < best_t:
                best, best_t = q, t
    if best is None:
        return None
    return LineString([end, best])


def tear_pieces(px, py, tears, extend=EXTEND_TEARS, extension_cell_px=EXTENSION_CELL_PX, frame=None):
    """Split the cells of one region into pieces along tear lines.

    No tear: all cells are ``piece_01`` (the tissue stays as it is; gaps between cells never split it).
    With tears: the frame (bounding box of cells and tears, or ``frame``) is cut along the tear lines;
    each line end is extended straight (along its last segment) until it meets the frame or another
    tear (direction: over the last ``EXTENSION_DIRECTION_PX`` of the line), so a tear drawn just
    past the tissue edge still cuts. The faces that contain cells are the
    pieces, ``piece_01`` = most cells. A centroid exactly on a line goes to the higher-ranked side.

    Parameters
    ----------
    px, py : centroids in QuPath coordinates (obs x, y + pixel_center).
    tears : list of LineString/MultiLineString (QuPath coordinates).

    Returns
    -------
    piece : object array per cell.
    info : dict: numbers, per-tear checks (``separates``: the pieces change without this tear;
        extensions and the cells they pass), ``piece_geoms`` {name: Polygon} and ``extensions``.
    """
    from shapely.ops import polygonize
    n = len(px)
    px, py = np.asarray(px, float), np.asarray(py, float)
    if frame is None:
        xs = [px.min(), px.max()] if n else [0.0, 1.0]
        ys = [py.min(), py.max()] if n else [0.0, 1.0]
        for t in tears:
            b = t.bounds
            xs += [b[0], b[2]]
            ys += [b[1], b[3]]
        frame = shapely.box(min(xs) - 1, min(ys) - 1, max(xs) + 1, max(ys) + 1)

    ext_all, ext_cut, ext_rows = [], [], []
    for i, t in enumerate(tears):
        others = [g for j, g in enumerate(tears) if j != i]
        for k, part in enumerate(_line_parts(t)):
            own_rest = [q for m, q in enumerate(_line_parts(t)) if m != k]
            obstacles = shapely.union_all([frame.boundary] + others + own_rest)
            for at_start in (True, False):
                e = _extend_end(part, at_start, obstacles, frame) if extend else None
                if e is None or e.length < 1e-6:
                    continue
                passed = int((shapely.distance(e, shapely.points(px, py)) < extension_cell_px).sum()) if n else 0
                x0, y0 = e.coords[0]
                (ax, ay), (bx, by) = e.coords[0], e.coords[-1]
                f = (e.length + EXTENSION_OVERSHOOT_PX) / e.length
                ext_cut.append((i, LineString([(ax, ay), (ax + (bx - ax) * f, ay + (by - ay) * f)])))
                ext_all.append((i, e))
                ext_rows.append({"index": i, "end": f"({x0:.0f}, {y0:.0f})", "length_px": float(e.length),
                                 "cells_passed": passed})

    def faces_of(keep):
        lines = [frame.boundary] + [t for j, t in enumerate(tears) if j in keep] \
            + [e for j, e in ext_cut if j in keep]
        faces = [f for f in polygonize(shapely.union_all(lines)) if f.area > 1e-6]
        return faces

    def assign(faces):
        if not faces:
            return np.full(n, -1), []
        hits = np.vstack([shapely.intersects_xy(f, px, py) for f in faces])      # faces x cells
        single = hits.sum(axis=0) == 1
        counts = (hits & single).sum(axis=1)
        order = sorted([k for k in range(len(faces)) if hits[k].any()], key=lambda k: (-counts[k], k))
        face = np.full(n, -1)
        for k in reversed(order):                         # highest-ranked face written last
            face[hits[k]] = k
        return face, order

    all_idx = set(range(len(tears)))
    faces = faces_of(all_idx)
    face, order = assign(faces)
    width = max(2, len(str(len(order))))
    names = {k: f"piece_{j + 1:0{width}d}" for j, k in enumerate(order)}
    piece = np.array([names.get(k) for k in face], dtype=object)
    n_on_line = int((np.vstack([shapely.intersects_xy(f, px, py) for f in faces]).sum(axis=0) > 1).sum()) if faces else 0

    tear_checks = []
    for i in range(len(tears)):
        f_wo = faces_of(all_idx - {i})
        face_wo, order_wo = assign(f_wo)
        # same partition of the cells?
        same = len(order_wo) == len(order) and \
            len(set(zip(face.tolist(), face_wo.tolist()))) == len(order)
        ext = [r for r in ext_rows if r["index"] == i]
        tear_checks.append({"index": i, "separates": not same, "n_pieces_without": len(order_wo),
                            "extensions": ext})
    info = {"n_cells": int(n), "n_pieces": len(order), "n_cells_on_tear": n_on_line, "n_tears": len(tears),
            "tears": tear_checks, "piece_geoms": {names[k]: faces[k] for k in order},
            "extensions": [e for _, e in ext_all], "frame": frame}
    return piece, info


def assign_cells(obs, polygons, regions, annotated_regions=None, orders=None,
                 architecture_order=None, region_col="unique_region", x_col="x", y_col="y",
                 pixel_center=PIXEL_CENTER, extend_tears=EXTEND_TEARS, extension_cell_px=EXTENSION_CELL_PX,
                 near_tear_px=NEAR_TEAR_PX, return_geometry=False, scheme=None):
    """Assign cells to annotated areas and tissue pieces, per region.

    Parameters
    ----------
    obs : DataFrame with ``region_col``, ``x_col``, ``y_col`` (region pixels, pixel-index convention).
    polygons, regions : from ``read_annotations``.
    annotated_regions : list of str, optional
        Regions to count as annotated although nothing was drawn (looked at, nothing drawn).
    orders : dict layer -> sequence of labels, optional
        Overlap rule per area layer (``AREA_LAYERS``), highest first; default ``DEFAULT_ORDERS``.
        Labels not listed rank after the list, alphabetically. ``architecture_order`` is a shortcut.
    pixel_center : float
        Added to x and y before the test (0.5: QuPath pixel j covers [j, j+1)).
    extend_tears, extension_cell_px : see ``tear_pieces``.
    near_tear_px : float
        ``ann_integrity_tear`` is True within this distance (px) of a tear line.
    return_geometry : bool
        Also return the piece polygons and tear extensions per region (report["geometry"]; not in h5ad).
    scheme : ClassScheme or path of a qupath_classes.csv (default: built-in). Defines the area layers
        (obs ``ann_<layer>``) and their default overlap orders.

    Returns
    -------
    columns : DataFrame indexed like ``obs``, columns ``OBS_COLUMNS``.
    report : dict (per-region numbers, counts per value, overlaps, tears, warnings); plain types only.
    """
    for c in (region_col, x_col, y_col):
        if c not in obs:
            raise KeyError(f"obs has no column {c!r}")
    scheme = _scheme(scheme)
    area_layers = scheme.area_layers
    orders = {**scheme.orders, **(orders or {})}
    if architecture_order is not None:
        orders["architecture"] = tuple(architecture_order)
    n = len(obs)
    cell_region = obs[region_col].astype(str).to_numpy()
    px = obs[x_col].to_numpy(dtype=float) + pixel_center
    py = obs[y_col].to_numpy(dtype=float) + pixel_center
    if np.isnan(px).any() or np.isnan(py).any():
        raise ValueError("obs x/y contain NaN")

    warnings = []
    annotated_regions = [str(r) for r in (annotated_regions or [])]
    obs_regions = set(cell_region)
    file_regions = set(regions["unique_region"]) if len(regions) else set()

    usable = polygons[polygons["layer"].isin(list(scheme.known))] if len(polygons) else polygons
    for layer, g in (polygons.groupby("layer") if len(polygons) else []):
        if layer not in scheme.known:
            warnings.append(f"layer {layer!r} ignored (unknown layer): {len(g)} annotation(s) in "
                            f"{g['unique_region'].nunique()} region(s)")
    if len(usable):
        for cls, g in usable[~usable["known_class"]].groupby("class"):
            warnings.append(f"class {cls!r} kept (label not in the scheme): {len(g)} annotation(s)")

    with_polys = set(usable["unique_region"]) if len(usable) else set()
    annotated = with_polys | set(annotated_regions)
    for r in sorted(file_regions - with_polys - set(annotated_regions)):
        warnings.append(f"{r}: file has no usable annotation; counted as not annotated "
                        f"(add to annotated_regions if it was looked at)")
    for r in sorted(set(annotated_regions) - file_regions):
        warnings.append(f"{r}: in annotated_regions but no annotation file")
    for r in sorted(annotated - obs_regions):
        warnings.append(f"{r}: annotated but no cells of this region in obs")

    def labels_of(layer):
        return usable.loc[usable["layer"] == layer, "label"] if len(usable) else []

    area_labels = {layer: _ranked(labels_of(layer), orders.get(layer, ())) for layer in area_layers}
    integ_labels = set(labels_of("integrity"))
    legacy_pieces = sorted({lab for lab in integ_labels if PIECE_RE.fullmatch(lab)}, key=_piece_key)
    other_labels = sorted(lab for lab in integ_labels if lab != "tear" and not PIECE_RE.fullmatch(lab))

    piece = np.full(n, None, dtype=object)
    other = np.full(n, None, dtype=object)
    area = {layer: np.full(n, None, dtype=object) for layer in area_layers}
    reason = np.full(n, None, dtype=object)
    tear_dist = np.full(n, np.nan)
    excl = np.zeros(n, dtype=bool)
    is_annot = np.isin(cell_region, sorted(annotated))

    overlaps = {**{layer: {} for layer in area_layers}, "integrity_piece": {}, "integrity_other": {},
                "exclude": {}}
    per_region, tears_report, geometry = [], [], {}
    for reg in sorted(annotated & obs_regions):
        idx = np.flatnonzero(cell_region == reg)
        rp = usable[usable["unique_region"] == reg] if len(usable) else usable
        x, y = px[idx], py[idx]
        row = {"unique_region": reg, "n_cells": int(len(idx)), "n_annotations": int(len(rp))}

        def layer_rows(layer):
            return rp[rp["layer"] == layer] if len(rp) else rp

        def add_overlaps(name, hits, ranked, n_hit):
            multi = n_hit > 1
            row[f"n_overlap_{name}"] = int(multi.sum())
            for k, v in _combo_counts(hits, ranked, multi).items():
                overlaps[name][k] = overlaps[name].get(k, 0) + v

        for layer in area_layers:
            hits = _hits(layer_rows(layer), x, y)
            chosen, n_hit = _pick(hits, area_labels[layer], len(idx))
            area[layer][idx] = chosen
            add_overlaps(layer, hits, area_labels[layer], n_hit)

        integ = layer_rows("integrity")
        tears = list(integ.loc[integ["label"] == "tear", "geometry"]) if len(integ) else []
        reg_pieces = integ[integ["label"].isin(legacy_pieces)] if len(integ) else integ
        if len(reg_pieces):
            hits = _hits(reg_pieces, x, y)
            ranked = [lab for lab in legacy_pieces if lab in hits]
            chosen, n_hit = _pick(hits, ranked, len(idx))
            piece[idx] = chosen
            add_overlaps("integrity_piece", hits, ranked, n_hit)
            row["piece_source"] = "drawn piece areas"
            warnings.append(f"{reg}: drawn integrity:piece_<n> areas used (first scheme); tear lines ignored for pieces")
            row.update({"n_pieces": len(ranked), "n_cells_on_tear": 0})
        else:
            pc, info = tear_pieces(x, y, tears, extend=extend_tears, extension_cell_px=extension_cell_px)
            piece[idx] = pc
            row["piece_source"] = "tear lines" if tears else "no tears: one piece"
            row["n_overlap_integrity_piece"] = 0
            row["n_pieces"] = info["n_pieces"]
            row["n_cells_on_tear"] = info["n_cells_on_tear"]
            ids = list(integ.loc[integ["label"] == "tear", "feature_id"]) if len(integ) else []
            for t in info["tears"]:
                fid = ids[t["index"]]
                ext = t["extensions"]
                passed = sum(e["cells_passed"] for e in ext)
                tears_report.append({
                    "unique_region": reg, "feature_id": fid, "separates": t["separates"],
                    "n_pieces_without": t["n_pieces_without"],
                    "extensions": "; ".join(f"{e['end']} +{e['length_px']:.0f} px" for e in ext),
                    "extension_cells_passed": passed, "crosses_itself": not tears[t["index"]].is_simple})
                if not tears[t["index"]].is_simple:
                    warnings.append(f"{reg}: tear {fid} crosses itself: the loops become pieces of their own; "
                                    f"draw a tear as one line without loops")
                if not t["separates"]:
                    warnings.append(f"{reg}: tear {fid} does not separate any cells (all cells on one side)")
                for e in ext:
                    if e["cells_passed"]:
                        warnings.append(
                            f"{reg}: tear {fid}: the extension of the end at {e['end']} ({e['length_px']:.0f} px) "
                            f"passes {e['cells_passed']} cell(s) within {extension_cell_px:g} px: "
                            f"does the tear end there? draw the line past the tissue edge")
            for i in range(len(tears)):
                for j in range(i + 1, len(tears)):
                    x_ij = tears[i].intersection(tears[j])
                    pts = [g for g in getattr(x_ij, "geoms", [x_ij]) if g.geom_type == "Point" and not g.is_empty]
                    if len(pts) > 1:
                        where = ", ".join(f"({q.x:.0f}, {q.y:.0f})" for q in pts)
                        warnings.append(f"{reg}: tears {ids[i]} and {ids[j]} cross {len(pts)} times ({where}): "
                                        f"the slivers between them become pieces of their own; let tears meet once")
            if return_geometry:
                geometry[reg] = {k: info[k] for k in ("piece_geoms", "extensions", "frame")}
        row["n_tears"] = len(tears)
        if tears:
            u = shapely.union_all(tears)
            tear_dist[idx] = shapely.distance(u, shapely.points(x, y))

        if other_labels:
            hits = _hits(integ[integ["label"].isin(other_labels)], x, y) if len(integ) else {}
            chosen, n_hit = _pick(hits, other_labels, len(idx))
            other[idx] = chosen
            add_overlaps("integrity_other", hits, other_labels, n_hit)
        else:
            row["n_overlap_integrity_other"] = 0

        h_exc = _hits(layer_rows("exclude"), x, y)
        labs = sorted(h_exc)
        n_hit = np.zeros(len(idx), dtype=int)
        for lab in labs:
            n_hit += h_exc[lab]
        excl[idx] = n_hit > 0
        reason[idx] = [";".join(lab for lab in labs if h_exc[lab][i]) or None for i in range(len(idx))]
        add_overlaps("exclude", h_exc, labs, n_hit)
        per_region.append(row)

    piece_cats = sorted({p for p in piece if p is not None}, key=_piece_key)
    near = np.zeros(n, dtype=bool)
    with np.errstate(invalid="ignore"):
        near[~np.isnan(tear_dist)] = tear_dist[~np.isnan(tear_dist)] <= near_tear_px
    columns = pd.DataFrame({
        "ann_annotated": is_annot,
        "ann_integrity_piece": _categorical(piece, piece_cats),
        "ann_integrity_tear": near,
        "ann_tear_distance_px": tear_dist,
        "ann_integrity_other": _categorical(other, other_labels),
        **{f"ann_{layer}": _categorical(area[layer], area_labels[layer]) for layer in area_layers},
        "ann_exclude": excl,
        "ann_exclude_reason": _categorical(reason, sorted({r for r in reason if r is not None})),
    }, index=obs.index)

    counts = {}
    for c in scheme.obs_columns:
        if c == "ann_tear_distance_px":
            continue
        s = columns.loc[is_annot, c]
        vc = s.astype(object).where(s.notna(), "NA").astype(str).value_counts().sort_index()
        counts[c] = {k: int(v) for k, v in vc.items()}
    keys = []
    for r in per_region:
        keys += [k for k in r if k not in keys]
    per_region = [{k: r.get(k, 0) for k in keys} for r in per_region]
    report = {
        "n_cells": int(n), "n_cells_annotated_regions": int(is_annot.sum()),
        "regions_annotated": sorted(annotated & obs_regions),
        "regions_not_annotated": sorted(obs_regions - annotated),
        "per_region": per_region, "counts": counts, "overlaps": overlaps, "tears": tears_report,
        "rank": {layer: area_labels[layer] for layer in area_layers}, "warnings": warnings,
        "obs_columns": list(scheme.obs_columns), "class_scheme": scheme.as_dict(),
        "parameters": {"orders": {k: list(v) for k, v in orders.items()},
                       "annotated_regions": annotated_regions, "pixel_center": float(pixel_center),
                       "extend_tears": bool(extend_tears), "extension_cell_px": float(extension_cell_px),
                       "near_tear_px": float(near_tear_px),
                       "assignment": "centroid in polygon (edge inside)", "x_col": x_col, "y_col": y_col},
    }
    if return_geometry:
        report["geometry"] = geometry
    return columns, report


def _plain(v):
    """Make a value storable in h5ad ``uns`` (no None, no numpy scalars, dict keys as str)."""
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    if isinstance(v, np.generic):
        return v.item()
    return v


def _records(rows, columns):
    """List of dicts -> dict of columns (lists), which h5ad stores well."""
    return {c: [_plain(r.get(c)) for r in rows] for c in columns}


def issue_strings(issues):
    return [f"{r.unique_region} | {r.feature_id if pd.notna(r.feature_id) else '-'} | {r.kind} | {r.detail}"
            for r in issues.itertuples()]


def annotate_adata(adata, source, annotated_regions=None, orders=None, copy=True, scheme=None, **kwargs):
    """Read the GeoJSON exports in ``source`` and add the ``ann_*`` columns to (a copy of) ``adata``.

    Existing ``ann_*`` columns are replaced. ``uns["annotations"]`` records the files (md5), the
    parameters, annotations per class, cells per value, overlaps, tear checks, warnings and reader issues.
    ``kwargs`` go to ``assign_cells`` (e.g. ``architecture_order``, ``extend_tears``, ``near_tear_px``).

    Returns (adata, report, tables) with tables = {"polygons", "issues", "regions", "summary"}.
    """
    scheme = _scheme(scheme)
    polygons, issues, regions, summary = read_annotations(source, scheme=scheme)
    columns, report = assign_cells(adata.obs, polygons, regions, annotated_regions=annotated_regions,
                                   orders=orders, scheme=scheme, **kwargs)
    if copy:
        adata = adata.copy()
    for c in [c for c in adata.obs if c.startswith("ann_")]:
        del adata.obs[c]
    for c in columns:
        adata.obs[c] = columns[c].values

    cc = class_counts(polygons)
    report["issues"] = issue_strings(issues)
    report["classes"] = {f"{reg} {cls}": int(k) for reg, cls, k in zip(cc["unique_region"], cc["class"], cc["n"])}
    tear_cols = ["unique_region", "feature_id", "separates", "n_pieces_without", "extensions",
                 "extension_cells_passed"]
    adata.uns["annotations"] = _plain({
        "source": os.path.abspath(os.fspath(source)) if isinstance(source, (str, os.PathLike)) else "",
        "imported": datetime.datetime.now().isoformat(timespec="seconds"),
        "files": _records(regions.to_dict("records"), REGION_COLUMNS),
        "parameters": report["parameters"],
        "class_scheme": report["class_scheme"],
        "classes": _records(cc.drop(columns="known_class").to_dict("records"),
                            ["unique_region", "class", "n", "area_px"]) if len(cc) else {},
        "per_region": _records(report["per_region"], list(report["per_region"][0]) if report["per_region"] else []),
        "tears": _records(report["tears"], tear_cols) if report["tears"] else {},
        "counts": report["counts"],
        "overlaps": report["overlaps"],
        "warnings": report["warnings"],
        "issues": report["issues"],
    })
    return adata, report, {"polygons": polygons, "issues": issues, "regions": regions, "summary": summary}


# --------------------------------------------------------------------------------------------------
# QC figure
# --------------------------------------------------------------------------------------------------

# Class colours (RGB 0-255) of the built-in scheme; a project scheme brings its own (ClassScheme.colors).
CLASS_COLORS = DEFAULT_SCHEME.colors
NA_COLOR = (0.85, 0.85, 0.85)


def read_dapi_preview(path, max_side=1600):
    """Channel 0 (DAPI) of a region OME-TIFF at the pyramid level whose longer side is <= ``max_side``.

    Returns (image, scale) with scale = full-resolution px per preview px.
    """
    import tifffile
    with tifffile.TiffFile(path) as tf:
        series = tf.series[0]
        levels = list(getattr(series, "levels", [series]))
        full_w = levels[0].shape[-1]
        lev = next((lv for lv in levels if max(lv.shape[-2:]) <= max_side), levels[-1])
        img = lev.pages[0].asarray() if hasattr(lev, "pages") else lev.asarray()[0]
    img = np.asarray(img, dtype=float)
    return img, full_w / img.shape[-1]


def _rgb(c):
    return tuple(v / 255 for v in c)


def _outline(ax, geom, **kw):
    polys = geom.geoms if isinstance(geom, MultiPolygon) else [geom]
    for p in polys:
        for ring in [p.exterior, *p.interiors]:
            xy = np.asarray(ring.coords)
            ax.plot(xy[:, 0], xy[:, 1], **kw)


def qc_figure(region, obs, columns, polygons, out_path, image_path=None, geometry=None,
              pixel_center=PIXEL_CENTER, title=None, scheme=None):
    """One PNG per region: DAPI + annotations, and the cells coloured by piece and by each area layer.

    Coordinates are region pixels (QuPath frame: pixel j covers [j, j+1)); cells are drawn at
    (x + pixel_center, y + pixel_center), the point the assignment tested. ``geometry`` (from
    ``assign_cells(..., return_geometry=True)["geometry"][region]``) adds the tear extensions (dashed).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    scheme = _scheme(scheme)
    colors = scheme.colors
    layers = [l for l in scheme.area_layers if f"ann_{l}" in columns]
    m = (obs["unique_region"].astype(str) == region).to_numpy()
    x = obs["x"].to_numpy(float)[m] + pixel_center
    y = obs["y"].to_numpy(float)[m] + pixel_center
    col = columns.loc[m]
    rp = polygons[polygons["unique_region"] == region] if len(polygons) else polygons

    img = scale = None
    if image_path and os.path.exists(image_path):
        img, scale = read_dapi_preview(image_path)
    if img is not None:
        H, W = img.shape[0] * scale, img.shape[1] * scale
    else:
        W = max([x.max() if len(x) else 1] + [b for b in (rp["xmax"] if len(rp) else [])]) + 10
        H = max([y.max() if len(y) else 1] + [b for b in (rp["ymax"] if len(rp) else [])]) + 10

    n_panels = 2 + len(layers)
    nrows = (n_panels + 1) // 2
    fig, axes = plt.subplots(nrows, 2, figsize=(16, nrows * 8 * H / W + 1.2), constrained_layout=True)
    axes = axes.ravel()
    for ax in axes[n_panels:]:
        ax.set_visible(False)
    axes = axes[:n_panels]
    for ax in axes:
        if img is not None:
            lo, hi = np.percentile(img, [1, 99.5])
            ax.imshow(np.clip((img - lo) / max(hi - lo, 1e-9), 0, 1), cmap="gray", extent=(0, W, H, 0),
                      alpha=1.0 if ax is axes[0] else 0.35)
        ax.set_xlim(0, W)
        ax.set_ylim(H, 0)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])

    def draw_tears(ax):
        for g in (rp.loc[rp["label"] == "tear", "geometry"] if len(rp) else []):
            for part in _line_parts(g):
                xy = np.asarray(part.coords)
                ax.plot(xy[:, 0], xy[:, 1], color=_rgb(colors["integrity:tear"]), lw=1.6)
        for e in (geometry or {}).get("extensions", []):
            xy = np.asarray(e.coords)
            ax.plot(xy[:, 0], xy[:, 1], color=_rgb(colors["integrity:tear"]), lw=1.2, ls="--")

    # (a) annotations
    ax = axes[0]
    handles = {}
    for _, r in (rp.iterrows() if len(rp) else []):
        if r["label"] == "tear":
            continue
        c = _rgb(colors.get(r["class"], (255, 255, 0)))
        _outline(ax, r["geometry"], color=c, lw=1.0)
        handles[r["class"]] = Line2D([], [], color=c, lw=2, label=r["class"] + ("" if r["known_class"] else " (added)"))
    draw_tears(ax)
    if len(rp) and (rp["label"] == "tear").any():
        handles["tear"] = Line2D([], [], color=_rgb(colors["integrity:tear"]), lw=2, label="integrity:tear (dashed: extension)")
    ax.legend(handles=list(handles.values()), loc="upper left", fontsize=8, framealpha=0.8)
    ax.set_title("annotations" + (" on DAPI" if img is not None else ""))

    def scatter(ax, values, colors, name):
        v = values.astype(object).where(values.notna(), None).to_numpy()
        na = np.array([u is None for u in v])
        ax.scatter(x[na], y[na], s=2, color=NA_COLOR, lw=0)
        hs = [Line2D([], [], marker="o", ls="", color=NA_COLOR, label=f"NA ({na.sum()})")] if na.any() else []
        for lab in values.cat.categories:
            k = v == lab
            if not k.any():
                continue
            ax.scatter(x[k], y[k], s=3, color=colors(lab), lw=0)
            hs.append(Line2D([], [], marker="o", ls="", color=colors(lab), label=f"{lab} ({k.sum()})"))
        draw_tears(ax)
        ax.legend(handles=hs, loc="upper left", fontsize=8, markerscale=1.5, framealpha=0.8)
        ax.set_title(name)

    tab = plt.get_cmap("tab20")
    cats = list(col["ann_integrity_piece"].cat.categories)
    scatter(axes[1], col["ann_integrity_piece"], lambda lab: tab(cats.index(lab) % 20), "ann_integrity_piece")
    for ax, layer in zip(axes[2:], layers):
        scatter(ax, col[f"ann_{layer}"], lambda lab, layer=layer: _rgb(colors.get(f"{layer}:{lab}", (255, 255, 0))),
                f"ann_{layer}")
    ex = col["ann_exclude"].to_numpy()
    for ax in axes[1:]:
        if ex.any():
            ax.scatter(x[ex], y[ex], s=8, marker="x", color="black", lw=0.6)
    if ex.any():
        axes[-1].legend(handles=axes[-1].get_legend().legend_handles +
                       [Line2D([], [], marker="x", ls="", color="black", label=f"excluded ({ex.sum()})")],
                       loc="upper left", fontsize=8, framealpha=0.8)
    fig.suptitle(title or region, fontsize=11)
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    fig.savefig(out_path, dpi=110)
    plt.close(fig)
    return out_path
