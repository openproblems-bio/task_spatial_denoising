#!/bin/bash
# Run the benchmark of a branch on the test datasets (hosted ones plus LaminDB crops).
#   ~/bench.sh <branch>          results in ~/results/<branch>_<date>/, summary in summary.md
# Env: PARAMSETS (default the GitHub paramsets; "none" for every method's own defaults),
#      SPILLOVER_FRACS (as in run_test_local.sh)
# Runs one at a time: every branch builds images with the same tags, so a second run waits for
# the first (queued with flock). The Nextflow work dir is deleted afterwards; results are kept.
set -euo pipefail
BRANCH="${1:-main}"
exec 9> "$HOME/.bench.lock"
if ! flock -n 9; then echo ">> Another benchmark is running; $BRANCH waits in the queue"; flock 9; fi
export PATH="$HOME/bin:$PATH" NXF_VER=24.10.4 NXF_ANSI_LOG=false
REPO="$HOME/runs/${BRANCH//\//_}"
mkdir -p "$HOME/runs" "$HOME/results"
if [ ! -d "$REPO" ]; then
  git clone -q --recursive https://github.com/openproblems-bio/task_spatial_denoising.git "$REPO"
fi
cd "$REPO"
git fetch -q origin
git checkout -q --force --detach "origin/$BRANCH"
git submodule update -q --init --recursive
echo ">> $BRANCH at $(git log -1 --format='%h %s')"

# the test datasets are shared between branches
mkdir -p "$HOME/resources_test"
ln -sfn "$HOME/resources_test" resources_test
[ -d resources_test/common/mouse_brain_coronal ] || scripts/sync_resources.sh
[ -f scripts/create_test_resources/crop_datasets.py ] && uv run -q scripts/create_test_resources/crop_datasets.py

echo ">> Build"
viash ns build --parallel --setup cachedbuild > "$HOME/results/build_${BRANCH//\//_}.log" 2>&1 \
  || { echo "build failed, see ~/results/build_${BRANCH//\//_}.log"; tail -20 "$HOME/results/build_${BRANCH//\//_}.log"; exit 1; }

RUN="$HOME/results/${BRANCH//\//_}_$(date +%Y%m%d_%H%M)"
PARAMSETS="${PARAMSETS:-scripts/run_benchmark/ci_paramsets.yaml}"
[ "$PARAMSETS" = none ] && PARAMSETS=""
echo ">> Benchmark into $RUN"
PUBLISH_DIR="$RUN" PARAMSETS="$PARAMSETS" scripts/run_benchmark/run_test_local.sh
uv run -q scripts/run_benchmark/summarize_results.py "$RUN" "$RUN/scores.tsv" > "$RUN/summary.md"
# containers write some files as root
rm -rf work .nextflow temp/test_benchmark 2>/dev/null || sudo rm -rf work .nextflow temp/test_benchmark
echo ">> Done: $RUN/summary.md"
