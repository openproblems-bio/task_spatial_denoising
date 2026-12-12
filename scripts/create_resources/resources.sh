#!/bin/bash

# Make the full datasets of the task on Seqera Cloud: run process_datasets on every input dataset,
# once as it is and once with 20% simulated spillover in the training counts (dataset id
# `<id>_spillover20`, for the spillover board). Datasets with more than 30,000 observations are
# cropped to a contiguous patch of that size (the default `--n_obs_limit` of process_dataset; set
# `n_obs_limit` in `settings` to change it). The results are what run_full_seqeracloud.sh reads.
#
# The inputs are the LaminDB datasets of scripts/create_test_resources/crop_datasets.yaml (the one
# list of the task's datasets), whole sections, exported and uploaded by
# scripts/create_resources/full_datasets.sh: run that first. INPUT_STATES, a space-separated list
# of state file globs, can name other inputs, e.g. common datasets published by the processing
# workflows of openproblems-bio/datasets (any state file whose `output_dataset` is a SpatialData
# store, AnnData zarr store or h5ad file with `layers['counts']` and `obsm['spatial']`).
# See docs/running_full_benchmark.md.

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

set -e

INPUT_STATES="${INPUT_STATES:-s3://openproblems-data/resources/task_spatial_denoising/full_inputs/**/state.yaml}"
REVISION="${REVISION:-build/main}"

# the globs are expanded by Nextflow, not by the shell
set -f
for input_states in $INPUT_STATES; do
  for spillover_frac in 0 0.2; do
    cat > /tmp/params.yaml << HERE
input_states: $input_states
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
done
