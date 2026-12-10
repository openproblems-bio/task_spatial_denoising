#!/bin/bash

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

# NOTE: depending on the the datasets and components, you may need to launch this workflow
# on a different compute platform (e.g. a HPC, AWS Cloud, Azure Cloud, Google Cloud).
# please refer to the nextflow information for more details:
# https://www.nextflow.io/docs/latest/

set -e

# Runs the full benchmark locally on datasets made by process_datasets (see
# scripts/create_resources/resources.sh), with the parameter sets of full runs (no gene caps or fast
# settings). INPUT_STATES (default resources/datasets/**/state.yaml) is where their state files are.
# labels_ci.config gives each process 2 CPUs and 5 GB, the limits of a GitHub runner; on a larger
# machine, add a config with its resources (e.g. scripts/run_benchmark/cloud/cloud.config) with -c.
echo "Running the full benchmark"
echo "  Make sure to run 'scripts/project/build_all_docker_containers.sh'!"

# generate a unique id
RUN_ID="run_$(date +%Y-%m-%d_%H-%M-%S)"
publish_dir="resources/results/${RUN_ID}"

# write the parameters to file
cat > /tmp/params.yaml << HERE
input_states: ${INPUT_STATES:-resources/datasets/**/state.yaml}
rename_keys: 'input_train:output_train;input_solution:output_solution'
settings: '{"paramsets": "$REPO_ROOT/scripts/run_benchmark/full_paramsets.yaml"}'
output_state: "state.yaml"
publish_dir: "$publish_dir"
HERE

# run the benchmark
nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker \
  -resume \
  -entry auto \
  -c common/nextflow_helpers/labels_ci.config \
  -c scripts/run_benchmark/continue_on_error.config \
  -with-trace "$publish_dir/trace.txt" \
  -params-file /tmp/params.yaml
