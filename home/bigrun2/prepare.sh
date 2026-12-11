#!/bin/bash
# Assignment 2 run, stage 1: check out a branch into ~/runs/$RUN, crop, build, split only the datasets
# matching ONLY_DATASETS (required). Writes temp/test_benchmark/params.yaml for nf.sh.
#   RUN=bigrun2 ONLY_DATASETS='^(a|b)' ~/bigrun2/prepare.sh <branch>   env: N_OBS_LIMIT (500), SPILLOVER_FRACS (0.2)
set -euo pipefail
BRANCH="${1:-main}"
RUN="${RUN:-bigrun2}"
: "${ONLY_DATASETS:?set ONLY_DATASETS}"
export PATH="$HOME/bin:$HOME/.local/bin:$PATH" NXF_VER=24.10.4 NXF_ANSI_LOG=false
REPO="$HOME/runs/$RUN"; B="$HOME/bigrun2/$RUN"; mkdir -p "$B"
[ -d "$REPO" ] || git clone -q --recursive https://github.com/openproblems-bio/task_spatial_denoising.git "$REPO"
cd "$REPO"
git fetch -q origin
git checkout -q --force --detach "origin/$BRANCH"
git submodule update -q --init --recursive
echo ">> $BRANCH at $(git log -1 --format='%h %s')"
ln -sfn "$HOME/resources_test" resources_test
uv run -q scripts/create_test_resources/crop_datasets.py
echo ">> Build $(date -u +%T)"
viash ns build --parallel --setup cachedbuild > "$B/build.log" 2>&1 || { tail -30 "$B/build.log"; exit 1; }
echo ">> Split $(date -u +%T)"
mkdir -p "$HOME/bigrun2/fakebin"; printf '#!/bin/bash\necho "(nextflow skipped by prepare.sh)"\n' > "$HOME/bigrun2/fakebin/nextflow"; chmod +x "$HOME/bigrun2/fakebin/nextflow"
env -u METHODS PATH="$HOME/bigrun2/fakebin:$PATH" ONLY_DATASETS="$ONLY_DATASETS" N_OBS_LIMIT="${N_OBS_LIMIT:-500}" SPILLOVER_FRACS="${SPILLOVER_FRACS:-0.2}" \
  PUBLISH_DIR="$B/results" scripts/run_benchmark/run_test_local.sh
echo ">> Prepared $(grep -c '  - id:' temp/test_benchmark/params.yaml) datasets $(date -u +%T)"
