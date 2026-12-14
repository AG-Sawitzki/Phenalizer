#!/usr/bin/env python3
"""Copy the master notebooks from notebooks/ into the project folders.

The pipeline notebooks contain no project values; those are in each project's
settings.yaml. A fix is therefore made once, in notebooks/, and copied to the projects
with this tool. Never edit a pipeline notebook inside a project folder.

Usage (from anywhere inside the repository)
-----
    python3 tools/sync_notebooks.py            # copy
    python3 tools/sync_notebooks.py --check    # only report which copies differ

Only notebooks listed in CONVERTED are copied, and only into projects that have a
settings.yaml. Projects without settings.yaml still use their own older notebooks.
A notebook listed in ONLY_FOR goes only into the projects named there (the others keep
their own copy, which syncing would overwrite).
"""
import shutil
import sys
from pathlib import Path

# Master notebooks that already read everything from settings.yaml.
CONVERTED = [
    "00_setup_channelnames.ipynb",
    "01_tissue_extractor.ipynb",
    "02.1_cell_segmentation_Mesmer.ipynb",
    "02.2_cell_segmentation_Mesmer.ipynb",
    "03.1_preprocessing.ipynb",
    "03.2_update_metadata.ipynb",
    "04_clustering.ipynb",
]

# Notebooks copied only into these projects (Matthias, 2026-12-02: 02.2 = the runner's front end, only for the
# converted projects; TopGut_Secondments_Pim, KFO_project7, ITCAIM keep their own 02.2; ITCAIM_mainrun added 2026-12-14).
ONLY_FOR = {
    "02.2_cell_segmentation_Mesmer.ipynb": ("test_run", "TopGut_PCF_analysis", "ITCAIM_mainrun"),
}


def main(argv):
    check_only = "--check" in argv[1:]
    repo = Path(__file__).resolve().parent.parent
    masters = repo / "notebooks"
    projects = sorted(p for p in (repo / "projects").iterdir() if p.is_dir())
    different = 0
    for project in projects:
        if not (project / "settings.yaml").exists():
            print(f"skip   {project.name}: no settings.yaml yet")
            continue
        for name in CONVERTED:
            if name in ONLY_FOR and project.name not in ONLY_FOR[name]:
                continue
            source, target = masters / name, project / name
            same = target.exists() and target.read_bytes() == source.read_bytes()
            if same:
                print(f"ok     {project.name}/{name}")
                continue
            different += 1
            if check_only:
                print(f"DIFFERS {project.name}/{name}")
            else:
                shutil.copyfile(source, target)
                print(f"copied {project.name}/{name}")
    if check_only and different:
        print(f"\n{different} copy/copies differ from the master. Run without --check to update them.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
