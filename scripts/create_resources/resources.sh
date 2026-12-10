#!/bin/bash

# Make the full datasets of the task on Seqera Cloud: run process_datasets on every common spatial
# dataset, once as it is and once with 20% simulated spillover in the training counts (dataset id
# `<id>_spillover20`, for the spillover board). Datasets with more than 30,000 observations are
# cropped to a contiguous patch of that size (the default `--n_obs_limit` of process_dataset; set
# `n_obs_limit` in `settings` to change it). The results are what run_full_seqeracloud.sh reads.
#
# INPUT_STATES (default below) is the location of the state files of the common spatial datasets.

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

set -e

INPUT_STATES="${INPUT_STATES:-s3://openproblems-data/resources/datasets/spatial/**/state.yaml}"
REVISION="${REVISION:-build/main}"

for spillover_frac in 0 0.2; do
  cat > /tmp/params.yaml << HERE
input_states: $INPUT_STATES
rename_keys: 'input:output_dataset'
output_state: '\$id/state.yaml'
settings: '{"output_train": "\$id/train.anndata.zarr", "output_solution": "\$id/solution.anndata.zarr", "spillover_frac": $spillover_frac}'
publish_dir: s3://openproblems-data/resources/task_spatial_denoising/datasets/
HERE

  tw launch https://github.com/openproblems-bio/task_spatial_denoising.git \
    --revision "$REVISION" \
    --pull-latest \
    --main-script target/nextflow/workflows/process_datasets/main.nf \
    --workspace 53907369739130 \
    --compute-env 5DwwhQoBi0knMSGcwThnlF \
    --params-file /tmp/params.yaml \
    --entry-name auto \
    --config common/nextflow_helpers/labels_tw.config \
    --labels task_spatial_denoising,process_datasets
done
