#!/usr/bin/env bash
# Run the full analysis pipeline in order, from the package root.
set -euo pipefail
cd "$(dirname "$0")"
python 05_code/01_fetch_inputs.py
Rscript 05_code/02_extract_genus.R
for s in 03 04 07 08 09 10; do
  script=$(ls 05_code/${s}_*.py)
  echo ""
  echo "================ ${script}"
  (cd 05_code && python "$(basename "${script}")")
done
