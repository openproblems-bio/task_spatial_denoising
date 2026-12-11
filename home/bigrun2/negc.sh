#!/bin/bash
# negcontrol board (background-aware MCV) over all runs incl. section F runs: ~/bigrun2/negc.sh <out>
set -euo pipefail
export PATH="$HOME/bin:$HOME/.local/bin:$PATH"; OUT="$1"; mkdir -p "$OUT"
runs=${RUNS:-"$HOME/runs/bigrun,$(ls -d "$HOME"/runs/bigrun2* "$HOME"/runs/bigrun3* "$HOME"/runs/bigrun4[a-z] 2>/dev/null | paste -sd, -)"}
traces="$(ls "$HOME"/bigrun/results/trace_*.txt "$HOME"/bigrun2/bigrun*/results/trace_*.txt | paste -sd, -)"
cd "$HOME/work/task_spatial_denoising"
uv run -q scripts/run_benchmark/score_boards.py "$runs" "$OUT" --subset negcontrol --negcontrol-dir "$HOME/work/bgmcv_tmp/negcontrol" --trace "$traces" > "$OUT.log" 2>&1
uv run -q scripts/run_benchmark/compare_background_mcv.py "$OUT" >> "$OUT.log" 2>&1
echo "negc done $OUT" >> "$OUT.log"
