#!/bin/bash

# Export the full LaminDB datasets of the task and upload them as inputs of resources.sh.
#
# The datasets are those of scripts/create_test_resources/crop_datasets.yaml, the one list of the
# LaminDB datasets of the task (the quick check uses 2,500-cell crops of the same entries). Here,
# every section is kept whole: crop_datasets.py --full writes one `dataset.spatialdata.zarr` (when
# the source has molecule positions, `points/transcripts`, which DenoIST, Proseg and the
# molecule-level spillover use) or `dataset.h5ad` per section, with a `state.yaml`. These are
# uploaded to $FULL_INPUTS; resources.sh then runs process_datasets on them (clean and with 20%
# spillover), which crops sections of more than 30,000 observations to a contiguous patch.
#
# Needs: uv, and the AWS CLI with write access to s3://openproblems-data. LaminDB is read
# anonymously (instance openproblems-bio/openproblems-staging, no `lamin login` needed).
# The LaminDB artifacts total about 35 GB (the largest: the CosMx colorectal store, 11 GB; the
# Stereo-seq mouse embryo, 7 GB; three whole Xenium mouse brain sections with ~60M molecules each,
# 4 GB each). Not yet run for every dataset: expect tens of GB of memory for the Xenium sections
# and give OUT_DIR 100 GB. Datasets that are written already are skipped, so it can be rerun, and
# `<id> ...` limits it to some datasets.
#
#   scripts/create_resources/full_datasets.sh [<id> ...]   # default: every dataset

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

OUT_DIR="${OUT_DIR:-temp/full_datasets}"
FULL_INPUTS="${FULL_INPUTS:-s3://openproblems-data/resources/task_spatial_denoising/full_inputs}"

# a dataset that fails is reported at the end and the others are still written
uv run scripts/create_test_resources/crop_datasets.py --full --out-dir "$OUT_DIR" ${1:+--only "$@"}

aws s3 sync "$OUT_DIR" "$FULL_INPUTS" --no-progress
echo "Uploaded to $FULL_INPUTS; next: scripts/create_resources/resources.sh"
