#!/bin/bash

# Run the benchmark on the spatial test datasets hosted by OpenProblems.
# Needs Docker, Viash and Nextflow. First run:
#   scripts/sync_resources.sh                        # download the test datasets
#   scripts/project/build_all_docker_containers.sh   # build the components and their images

set -e
cd "$(git rev-parse --show-toplevel)"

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
spatialsimbench_mobnew resources_test/common/spatialsimbench_mobnew/dataset_sp.h5ad
"

# CosMx: a crop of a large OpenProblems dataset, made by scripts/create_test_resources/crop_cosmx.sh
cosmx="resources_test/common/cosmx_colorectal_cancer_crop/dataset.h5ad"
if [ -f "$cosmx" ]; then
  DATASETS="$DATASETS
cosmx_colorectal_cancer_crop $cosmx
"
fi

# split every dataset into train and solution
params="$data_dir/params.yaml"
mkdir -p "$data_dir"
echo "param_list:" > "$params"
echo "$DATASETS" | while read -r id input; do
  [ -z "$id" ] && continue
  out="$data_dir/$id"
  rm -rf "$out" && mkdir -p "$out"
  # a dataset that fails to process is left out with a warning, so the others still run
  if ! viash run src/data_processors/process_dataset/config.vsh.yaml -- \
    --input "$input" \
    --output_train "$out/train.anndata.zarr" \
    --output_solution "$out/solution.anndata.zarr" \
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
  --output_state state.yaml \
  --publish_dir "$publish_dir"
