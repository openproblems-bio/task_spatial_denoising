#!/bin/bash

# Run the benchmark on the spatial test datasets hosted by OpenProblems, and on the crops of larger
# OpenProblems datasets made by scripts/create_test_resources/crop_datasets.py.
# Needs Docker, Viash and Nextflow. First run:
#   scripts/sync_resources.sh                        # download the test datasets
#   scripts/project/build_all_docker_containers.sh   # build the components and their images

set -e
cd "$(git rev-parse --show-toplevel)"

# TODO: remove once viash generates configs the strict parser accepts, see viash-io/viash#806
export NXF_SYNTAX_PARSER="${NXF_SYNTAX_PARSER:-v1}"

RUN_ID="testrun_$(date +%Y-%m-%d_%H-%M-%S)"
publish_dir="${PUBLISH_DIR:-temp/results/${RUN_ID}}"
data_dir="temp/test_benchmark"

# "<id> <common dataset>" (a plain list, so this also runs with the bash 3 of macOS)
DATASETS="
mouse_brain_coronal resources_test/common/mouse_brain_coronal/dataset.spatialdata.zarr
mouse_brain_xenium resources_test/common/mouse_brain_xenium/dataset.spatialdata.zarr
vannan2025_lung_xenium resources_test/common/vannan2025_lung_xenium/dataset.spatialdata.zarr
slidetags_human_cortex resources_test/common/slidetags_human_cortex/dataset.spatialdata.zarr
whole_brain_atlas_test resources_test/common/whole_brain_atlas_test/dataset.anndata.zarr
"

# crops of larger OpenProblems datasets, made by scripts/create_test_resources/crop_datasets.py
for crop in resources_test/common/cropped/*/dataset.h5ad resources_test/common/cropped/*/dataset.spatialdata.zarr; do
  [ -e "$crop" ] || continue
  DATASETS="$DATASETS
$(basename "$(dirname "$crop")") $crop"
done

# SPLIT_METHOD: how to split the molecules, `poisson` (default) or `negative_binomial`
# SPILLOVER_FRACS: optionally a space-separated list of fractions (e.g. "0.2"). Every dataset is then
# also run with that fraction of its training molecules moved to spatial neighbours (simulated
# spillover); its dataset id gets the suffix "_spillover20". Each line is "<id> <common dataset> <fraction>".
DATASETS="$(echo "$DATASETS" | grep -v '^$' | while read -r id input; do
  echo "$id $input 0"
  for frac in ${SPILLOVER_FRACS:-}; do
    echo "${id}_spillover$(awk -v f="$frac" 'BEGIN { printf "%d", f * 100 + 0.5 }') $input $frac"
  done
done)"

# N_OBS_LIMIT: optionally crop every dataset to a spatially contiguous patch of this many observations
# ONLY_DATASETS: optionally an egrep pattern; only the datasets whose id matches are run
if [ -n "${ONLY_DATASETS:-}" ]; then
  DATASETS="$(echo "$DATASETS" | grep -v '^$' | awk '{print $1, $0}' | grep -E "^(${ONLY_DATASETS}) " | cut -d' ' -f2-)"
fi

# METHODS: optionally a ;-separated list of methods (or <method>.<paramset>) to run, the others are not
# PARAMSETS: the --paramsets file for run_benchmark, by default scripts/run_benchmark/ci_paramsets.yaml
# (settings that run in reasonable time, e.g. gene caps for DenoIST and MIST); `none` runs the
# variants of the methods' configs, scripts/run_benchmark/full_paramsets.yaml their full settings
PARAMSETS="${PARAMSETS-scripts/run_benchmark/ci_paramsets.yaml}"
[ "$PARAMSETS" = none ] && PARAMSETS=""
# with SHARD_COUNT > 1, only every SHARD_COUNT-th dataset from SHARD_INDEX (0-based) on is run, so
# that several jobs can share the datasets
SHARD_INDEX="${SHARD_INDEX:-0}"
SHARD_COUNT="${SHARD_COUNT:-1}"
DATASETS="$(echo "$DATASETS" | grep -v '^$' | awk -v i="$SHARD_INDEX" -v n="$SHARD_COUNT" '(NR - 1) % n == i')"
echo "Datasets (shard $SHARD_INDEX of $SHARD_COUNT):"
echo "$DATASETS"

# REPLICATE_PRIOR: experimental; if set (e.g. 1), the crops of a dataset with several sections of the
# same tissue (REPLICATE_GROUPS, prefixes of the crop names) get the other sections' crops as
# --replicates, and their solutions a replicate prior (docs/replicate_heldout_target.md). The split
# and the default scores do not change; score_boards.py uses the prior with HELDOUT_TARGET=replicate.
REPLICATE_GROUPS="${REPLICATE_GROUPS:-cosmx_colorectal_cancer merfish_mouse_brain greenwald2024_glioblastoma spamosaic_human_tonsil spamosaic_human_lymph_node visium_human_dlpfc visium_human_breast_cancer_block_a xenium_mouse_brain xenium_human_lung_fibrosis xenium_human_renal_cancer st_human_melanoma_mel1 st_human_melanoma_mel2 st_human_melanoma_mel3 st_human_melanoma_mel4}"
replicates_of() {
  local crop group others
  crop="$(basename "$(dirname "$1")")"
  for group in $REPLICATE_GROUPS; do
    case "$crop" in
      "${group}"_*)
        others="$(ls -d resources_test/common/cropped/"${group}"_*/dataset.* 2>/dev/null | grep -v "/${crop}/" | paste -sd';' -)"
        [ -n "$others" ] && echo "$others"
        return
        ;;
    esac
  done
}

# split every dataset into train and solution
params="$data_dir/params.yaml"
mkdir -p "$data_dir"
echo "param_list:" > "$params"
echo "$DATASETS" | while read -r id input frac; do
  [ -z "$id" ] && continue
  out="$data_dir/$id"
  rm -rf "$out" && mkdir -p "$out"
  replicates=""
  [ -n "${REPLICATE_PRIOR:-}" ] && replicates="$(replicates_of "$input")"
  # a dataset that fails to process is left out with a warning, so the others still run
  if ! viash run src/data_processors/process_dataset/config.vsh.yaml -- \
    --input "$input" \
    --output_train "$out/train.anndata.zarr" \
    --output_solution "$out/solution.anndata.zarr" \
    --split_method "${SPLIT_METHOD:-poisson}" \
    --spillover_frac "$frac" \
    ${N_OBS_LIMIT:+--n_obs_limit "$N_OBS_LIMIT"} \
    ${replicates:+--replicates "$replicates"} \
    --seed 123; then
    echo "WARNING: process_dataset failed on $id; it is left out of the benchmark" >&2
    continue
  fi
  cat >> "$params" << HERE
  - id: $id
    input_train: $out/train.anndata.zarr
    input_solution: $out/solution.anndata.zarr
HERE
done

nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker \
  -resume \
  -with-trace "$publish_dir/trace.txt" \
  -c common/nextflow_helpers/labels_ci.config \
  -c scripts/run_benchmark/continue_on_error.config \
  -params-file "$params" \
  ${PARAMSETS:+--paramsets "$PARAMSETS"} \
  ${METHODS:+--methods_include "$METHODS"} \
  --output_state state.yaml \
  --publish_dir "$publish_dir"
