#!/bin/bash
# Fold the assignment-2 runs into the big benchmark's boards.
#   ~/bigrun2/fold.sh <out dir>
# 1. scores the new runs (~/runs/bigrun2*) with score_boards.py, without the STpuppeteer simulations
#    (they get their own board), into <out>/new;
# 2. combines their per-dataset scores with those of the big run (~/results/bigrun_base = results/latest
#    of main before assignment 2; scaling is per dataset, so this equals scoring all run dirs together);
# 3. redraws the boards from the combined scores with every trace (--plot-only).
set -euo pipefail
export PATH="$HOME/bin:$HOME/.local/bin:$PATH"
OUT="$1"; mkdir -p "$OUT/new"
runs=${RUNS:-$(ls -d "$HOME"/runs/bigrun2* | paste -sd, -)}
new_traces=$(ls "$HOME"/bigrun2/*/results/trace_*.txt | paste -sd, -)
all_traces="$(ls "$HOME"/bigrun/results/trace_*.txt | paste -sd, -),$new_traces"
cd "$HOME/work/task_spatial_denoising"  # current main: its crop_datasets.yaml gives the assays
uv run -q scripts/run_benchmark/score_boards.py "$runs" "$OUT/new" '(?!stpuppeteer_).*' --trace "$new_traces" > "$OUT/new.log" 2>&1
uv run -q --with pandas python - "$OUT" <<'PY'
import sys, pandas as pd
out = sys.argv[1]; base = "/home/spacehack/results/bigrun_base"
for f in ["scaled_scores.tsv", "raw_scores.tsv"]:
  old = pd.read_csv(f"{base}/{f}", sep="\t"); new = pd.read_csv(f"{out}/new/{f}", sep="\t")
  old = old[~old["dataset"].isin(set(new["dataset"]))]
  pd.concat([old, new], ignore_index=True).to_csv(f"{out}/{f}", sep="\t", index=False)
  print(f, len(old), "+", len(new), "rows;", pd.concat([old, new])["dataset"].nunique(), "datasets")
PY
uv run -q scripts/run_benchmark/score_boards.py "$runs" "$OUT" --plot-only --trace "$all_traces" > "$OUT/plot.log" 2>&1
echo "folded into $OUT"
