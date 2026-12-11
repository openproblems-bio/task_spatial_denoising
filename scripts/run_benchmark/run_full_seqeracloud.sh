#!/bin/bash

# Run the full benchmark on Seqera Cloud (AWS Batch), on the full datasets made by
# scripts/create_resources/resources.sh: every dataset of crop_datasets.yaml at full size, each once
# as it is and once with 20% simulated spillover (`<id>_spillover20`), cropped to at most 30,000
# observations by process_dataset. Unlike the quick check in GitHub Actions (run_test_local.sh with
# ci_paramsets.yaml), there are no small crops and no fast settings: the methods run with the
# parameter sets in full_paramsets.yaml: their own defaults and variants, with gene caps for SAVER
# and DenoIST.
#
# The methods with the `gpu` label (MIST, scVI, resolVI, STAGATE, SEDR) go to the GPU queue of
# common/nextflow_helpers/labels_tw.config; all others run on CPU nodes.
#
# Needs the Seqera Platform CLI (`tw`) with access to the OpenProblems workspace.
# REVISION (default build/main) is the branch or tag of the built repository to run.
# STORE_PREDICTIONS (default 1; empty to switch off) publishes every method's prediction next to
# the results (`<dataset>/<method>/<paramset>/prediction.anndata.zarr`, `--store_steps method`),
# which scripts/run_benchmark/fetch_full_run.sh and score_boards.py need for the leaderboards.
# See docs/running_full_benchmark.md.

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

set -e

REVISION="${REVISION:-build/main}"
STORE_PREDICTIONS="${STORE_PREDICTIONS-1}"

# generate a unique id
RUN_ID="run_$(date +%Y-%m-%d_%H-%M-%S)"
publish_dir="s3://openproblems-data/resources/task_spatial_denoising/results/${RUN_ID}"

# the parameter sets are read by the workflow on Seqera, so they are passed as a URL of the same
# revision (the build branches keep scripts/)
paramsets="https://raw.githubusercontent.com/openproblems-bio/task_spatial_denoising/${REVISION}/scripts/run_benchmark/full_paramsets.yaml"

# write the parameters to file
# (the `auto` entry passes only `settings` on to the workflow, so the parameter sets go there)
cat > /tmp/params.yaml << HERE
input_states: s3://openproblems-data/resources/task_spatial_denoising/datasets/**/state.yaml
rename_keys: 'input_train:output_train;input_solution:output_solution'
settings: '{"paramsets": "$paramsets"${STORE_PREDICTIONS:+, "store_steps": ["method"]}}'
output_state: "state.yaml"
publish_dir: "$publish_dir"
HERE

tw launch https://github.com/openproblems-bio/task_spatial_denoising.git \
  --revision "$REVISION" \
  --pull-latest \
  --main-script target/nextflow/workflows/run_benchmark/main.nf \
  --workspace 53907369739130 \
  --compute-env 7gRyww9YNGb0c6BUBtLhDP \
  --params-file /tmp/params.yaml \
  --entry-name auto \
  --config common/nextflow_helpers/labels_tw.config \
  --labels task_spatial_denoising,full
