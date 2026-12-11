#!/bin/bash

# Download a full run from S3 and lay it out as score_boards.py reads a run directory, so the
# leaderboards of a full run are made as those of the test runs:
#
#   scripts/run_benchmark/fetch_full_run.sh <run id> [<run dir>]
#   uv run scripts/run_benchmark/score_boards.py <run dir> <output dir>
#
# <run id> is the folder of the run in $RESULTS (e.g. run_2027-01-15_10-00-00, made by
# run_full_seqeracloud.sh with STORE_PREDICTIONS, the default). The run dir (default
# temp/full_runs/<run id>) gets:
#   published/                                   the run's results as published (scores, runs.yaml,
#                                                trace.txt, predictions)
#   temp/test_benchmark/<dataset>/               the dataset's train and solution, from $DATASETS
#   work/full/run/<dataset>/<method>/<paramset>.output.zarr -> the stored prediction
#   trace.txt                                    Nextflow's trace (runtime and memory columns)
# Needs the AWS CLI with read access to s3://openproblems-data. Predictions take up to a few GB
# each (dense, observations x genes); ONLY_DATASETS (an egrep pattern) limits the download.

set -e
cd "$(git rev-parse --show-toplevel)"

RUN_ID="${1:?usage: fetch_full_run.sh <run id> [<run dir>]}"
RUN_DIR="${2:-temp/full_runs/$RUN_ID}"
RESULTS="${RESULTS:-s3://openproblems-data/resources/task_spatial_denoising/results}"
DATASETS="${DATASETS:-s3://openproblems-data/resources/task_spatial_denoising/datasets}"

mkdir -p "$RUN_DIR/published"
aws s3 sync "$RESULTS/$RUN_ID" "$RUN_DIR/published" --no-progress --exclude "*/prediction.anndata.zarr/*"
cp "$RUN_DIR/published/trace.txt" "$RUN_DIR/trace.txt" 2>/dev/null || echo "No trace.txt in the run: no runtime and memory columns"

# the datasets of the run: the folders with stored predictions
datasets=$(aws s3 ls "$RESULTS/$RUN_ID/" | awk '/PRE/ {print $2}' | tr -d / | grep -E "${ONLY_DATASETS:-.}" || true)
for dataset in $datasets; do
  aws s3 sync "$RESULTS/$RUN_ID/$dataset" "$RUN_DIR/published/$dataset" --no-progress
  for split in train solution; do
    aws s3 sync "$DATASETS/$dataset/$split.anndata.zarr" \
      "$RUN_DIR/temp/test_benchmark/$dataset/$split.anndata.zarr" --no-progress
  done
  for prediction in "$RUN_DIR"/published/"$dataset"/*/*/prediction.anndata.zarr; do
    [ -e "$prediction" ] || continue
    paramset=$(basename "$(dirname "$prediction")")
    method=$(basename "$(dirname "$(dirname "$prediction")")")
    mkdir -p "$RUN_DIR/work/full/run/$dataset/$method"
    ln -sfn "$(realpath "$prediction")" "$RUN_DIR/work/full/run/$dataset/$method/$paramset.output.zarr"
  done
done
echo "Run dir: $RUN_DIR ($(echo "$datasets" | grep -c . ) datasets); next:"
echo "  uv run scripts/run_benchmark/score_boards.py $RUN_DIR <output dir>"
