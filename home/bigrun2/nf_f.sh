#!/bin/bash
# Section F stage 2: Nextflow with only $METHODS (and one cheap metric) on ~/runs/$RUN.
set -uo pipefail
RUN="${RUN:?}"; METHODS="${METHODS:?}"
export PATH="$HOME/bin:$HOME/.local/bin:$PATH" NXF_VER=24.10.4 NXF_ANSI_LOG=false
B="$HOME/bigrun2/$RUN"; mkdir -p "$B/results"; cd "$HOME/runs/$RUN"
nextflow run . -main-script target/nextflow/workflows/run_benchmark/main.nf -profile docker \
  -with-trace "$B/results/trace_$(date +%H%M%S).txt" \
  -c common/nextflow_helpers/labels_ci.config -c scripts/run_benchmark/continue_on_error.config -c "${LIMITS:-$HOME/bigrun2/limits.config}" \
  -params-file temp/test_benchmark/params.yaml --paramsets scripts/run_benchmark/ci_paramsets.yaml \
  --methods_include "$METHODS" --metrics_include mcv \
  --output_state state.yaml --publish_dir "$B/results"
rc=$?; echo "$(date -u +%FT%TZ) nextflow exit $rc" >> "$B/nf_exits.log"; [ $rc -eq 0 ] && touch "$B/COMPLETE"; exit $rc
