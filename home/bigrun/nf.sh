#!/bin/bash
# Big run, stage 2: the Nextflow run of ~/runs/bigrun (resumable). Writes ~/bigrun/COMPLETE when Nextflow exits 0.
set -uo pipefail
export PATH="$HOME/bin:$HOME/.local/bin:$PATH" NXF_VER=24.10.4 NXF_ANSI_LOG=false
unset ONLY_DATASETS METHODS
cd "$HOME/runs/bigrun"
PARAMSETS="${PARAMSETS:-scripts/run_benchmark/ci_paramsets.yaml}"
mkdir -p "$HOME/bigrun/results"
nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker ${RESUME:+-resume} \
  -with-trace "$HOME/bigrun/results/trace_$(date +%H%M%S).txt" \
  -c common/nextflow_helpers/labels_ci.config \
  -c scripts/run_benchmark/continue_on_error.config \
  -c "$HOME/bigrun/limits.config" \
  -params-file temp/test_benchmark/params.yaml \
  --paramsets "$PARAMSETS" \
  --output_state state.yaml \
  --publish_dir "$HOME/bigrun/results"
rc=$?
echo "$(date -u +%FT%TZ) nextflow exit $rc" >> "$HOME/bigrun/nf_exits.log"
[ $rc -eq 0 ] && touch "$HOME/bigrun/COMPLETE"
exit $rc
