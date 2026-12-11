#!/bin/bash
# Big run, stage 1: check out a branch into ~/runs/bigrun, crop, build, split every dataset.
# Writes temp/test_benchmark/params.yaml; stage 2 (nf.sh) runs Nextflow and can be re-run with -resume.
#   ~/bigrun/prepare.sh <branch>     env: N_OBS_LIMIT (default 1000), SPILLOVER_FRACS (default 0.2)
set -euo pipefail
BRANCH="${1:-main}"
export PATH="$HOME/bin:$HOME/.local/bin:$PATH" NXF_VER=24.10.4 NXF_ANSI_LOG=false
REPO="$HOME/runs/bigrun"
[ -d "$REPO" ] || git clone -q --recursive https://github.com/openproblems-bio/task_spatial_denoising.git "$REPO"
cd "$REPO"
git fetch -q origin
git checkout -q --force --detach "origin/$BRANCH"
git submodule update -q --init --recursive
echo ">> $BRANCH at $(git log -1 --format='%h %s')"
ln -sfn "$HOME/resources_test" resources_test
uv run -q scripts/create_test_resources/crop_datasets.py
echo ">> Build $(date -u +%T)"
viash ns build --parallel --setup cachedbuild > "$HOME/bigrun/build.log" 2>&1 || { tail -30 "$HOME/bigrun/build.log"; exit 1; }
echo ">> Split $(date -u +%T)"
# run_test_local.sh with a Nextflow that does nothing: it only splits the datasets and writes params.yaml
mkdir -p "$HOME/bigrun/fakebin"; printf '#!/bin/bash\necho "(nextflow skipped by prepare.sh)"\n' > "$HOME/bigrun/fakebin/nextflow"; chmod +x "$HOME/bigrun/fakebin/nextflow"
env -u ONLY_DATASETS -u METHODS PATH="$HOME/bigrun/fakebin:$PATH" N_OBS_LIMIT="${N_OBS_LIMIT:-1000}" SPILLOVER_FRACS="${SPILLOVER_FRACS:-0.2}" \
  PUBLISH_DIR="$HOME/bigrun/results" scripts/run_benchmark/run_test_local.sh
echo ">> Prepared $(grep -c '  - id:' temp/test_benchmark/params.yaml) datasets $(date -u +%T)"
