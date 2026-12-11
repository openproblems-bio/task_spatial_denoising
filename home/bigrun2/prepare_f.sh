#!/bin/bash
# Section F: run new methods on ALL existing datasets with the SAME splits.
#   RUN=bigrun4f METHODS='sparc;decontx' ~/bigrun2/prepare_f.sh
# Clones main into ~/runs/$RUN, builds, and links temp/test_benchmark/<dataset> to the first earlier run
# that has it (the order score_boards.py uses), then writes params.yaml for nf_f.sh.
set -euo pipefail
RUN="${RUN:?}"; export PATH="$HOME/bin:$HOME/.local/bin:$PATH"
REPO="$HOME/runs/$RUN"; B="$HOME/bigrun2/$RUN"; mkdir -p "$B"
[ -d "$REPO" ] || git clone -q --recursive https://github.com/openproblems-bio/task_spatial_denoising.git "$REPO"
cd "$REPO"; git fetch -q origin; git checkout -q --force --detach origin/main; git submodule update -q --init --recursive
echo ">> main at $(git log -1 --format='%h %s')"
ln -sfn "$HOME/resources_test" resources_test
viash ns build --parallel --setup cachedbuild > "$B/build.log" 2>&1 || { tail -30 "$B/build.log"; exit 1; }
mkdir -p temp/test_benchmark; P=temp/test_benchmark/params.yaml; echo "param_list:" > $P
for src in bigrun bigrun2 bigrun2b bigrun2c bigrun3s bigrun3t; do
  for d in "$HOME/runs/$src/temp/test_benchmark"/*/; do
    id=$(basename "$d"); [ -e "$d/solution.anndata.zarr" ] || continue
    [ -e "temp/test_benchmark/$id" ] && continue
    ln -s "$d" "temp/test_benchmark/$id"
    printf '  - id: %s\n    input_train: temp/test_benchmark/%s/train.anndata.zarr\n    input_solution: temp/test_benchmark/%s/solution.anndata.zarr\n' "$id" "$id" "$id" >> $P
  done
done
echo ">> $(grep -c '  - id:' $P) datasets linked"
