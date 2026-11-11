#!/bin/bash
# Run once per clone (WSL and HPC), from the repository root:
#     bash tools/setup_git_filter.sh
# Afterwards git stores notebooks WITHOUT outputs, while the files in your
# folder keep their outputs.
set -e
cd "$(git rev-parse --show-toplevel)"
git config filter.stripnb.clean "python3 tools/strip_outputs.py --stdin"
git config filter.stripnb.smudge cat
git config filter.stripnb.required true
echo "Notebook output filter is active for this clone."
