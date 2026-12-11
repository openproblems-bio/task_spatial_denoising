#!/bin/bash
# Fold the assignment-3 runs (~/runs/bigrun3*) into the boards of main (base: ~/results/base_a3 = results/latest of main
# before assignment 3; scaling is per dataset, so this equals scoring all run dirs together).
#   ~/bigrun2/fold3.sh <out dir>
set -euo pipefail
export PATH="$HOME/bin:$HOME/.local/bin:$PATH"
OUT="$1"; mkdir -p "$OUT/new"
new_runs=${NEW_RUNS:-$(ls -d "$HOME"/runs/bigrun3* | paste -sd, -)}
all_runs="$HOME/runs/bigrun,$(ls -d "$HOME"/runs/bigrun2* | paste -sd, -),$new_runs"
new_traces=$(for r in ${new_runs//,/ }; do ls "$HOME"/bigrun2/$(basename $r)/results/trace_*.txt; done | paste -sd, -)
all_traces="$(ls "$HOME"/bigrun/results/trace_*.txt "$HOME"/bigrun2/bigrun2*/results/trace_*.txt | paste -sd, -),$new_traces"
cd "$HOME/work/task_spatial_denoising"  # main: its crop_datasets.yaml gives the assays
[ -n "${SKIP_SCORE:-}" ] || uv run -q scripts/run_benchmark/score_boards.py "$new_runs" "$OUT/new" '(?!stpuppeteer_).*' --trace "$new_traces" > "$OUT/new.log" 2>&1
uv run -q --with pandas python - "$OUT" <<'PY'
import sys, pandas as pd
out = sys.argv[1]; import os; base = os.environ.get("BASE", "/home/spacehack/results/base_a3")
for f in ["scaled_scores.tsv", "raw_scores.tsv"]:
  old = pd.read_csv(f"{base}/{f}", sep="\t"); new = pd.read_csv(f"{out}/new/{f}", sep="\t")
  old = old[~old["dataset"].isin(set(new["dataset"]))]
  both = pd.concat([old, new], ignore_index=True)
  both.to_csv(f"{out}/{f}", sep="\t", index=False)
  print(f, len(old), "+", len(new), "rows;", both["dataset"].nunique(), "datasets")
PY
for sub in all imaging sequencing molecules; do
  uv run -q scripts/run_benchmark/score_boards.py "$all_runs" "$OUT" --plot-only --subset $sub --trace "$all_traces" > "$OUT/plot_$sub.log" 2>&1
done
echo "folded into $OUT"
