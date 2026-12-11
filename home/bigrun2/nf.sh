#!/bin/bash
# Assignment 2 run, stage 2: Nextflow on ~/runs/$RUN. Writes ~/bigrun2/$RUN/COMPLETE when Nextflow exits 0.
set -uo pipefail
RUN="${RUN:-bigrun2}"
export PATH="$HOME/bin:$HOME/.local/bin:$PATH" NXF_VER=24.10.4 NXF_ANSI_LOG=false
unset ONLY_DATASETS METHODS
B="$HOME/bigrun2/$RUN"; mkdir -p "$B/results"
cd "$HOME/runs/$RUN"
PARAMSETS="${PARAMSETS:-scripts/run_benchmark/ci_paramsets.yaml}"
nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker ${RESUME:+-resume} \
  -with-trace "$B/results/trace_$(date +%H%M%S).txt" \
  -c common/nextflow_helpers/labels_ci.config \
  -c scripts/run_benchmark/continue_on_error.config \
  -c "$HOME/bigrun2/limits.config" \
  -params-file temp/test_benchmark/params.yaml \
  --paramsets "$PARAMSETS" \
  --output_state state.yaml \
  --publish_dir "$B/results"
rc=$?
echo "$(date -u +%FT%TZ) nextflow exit $rc" >> "$B/nf_exits.log"
[ $rc -eq 0 ] && touch "$B/COMPLETE"
exit $rc
