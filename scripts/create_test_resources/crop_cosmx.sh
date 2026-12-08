#!/bin/bash

# Add a CosMx test dataset: a contiguous crop of 1500 cells of the CosMx colorectal cancer data in
# the OpenProblems LaminDB instance, read remotely (only the cropped rows are downloaded).
set -e
cd "$(git rev-parse --show-toplevel)"

out=resources_test/common/cosmx_colorectal_cancer_crop/dataset.h5ad
if [ -f "$out" ]; then
  echo "$out exists"
  exit 0
fi
mkdir -p "$(dirname "$out")"
uv run scripts/create_test_resources/crop_lamin_artifact.py 4KawUGShluIXdEDl0000 "$out" 1500 cosmx_colorectal_cancer_crop
