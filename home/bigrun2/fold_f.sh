#!/bin/bash
# Section F final fold: rescore every real dataset with ALL runs (incl. the new-method runs bigrun4*), in 4 shards,
# combine, redraw main + subset boards; then the negcontrol boards. ~/bigrun2/fold_f.sh <out>
set -euo pipefail
export PATH="$HOME/bin:$HOME/.local/bin:$PATH"; OUT="$1"; mkdir -p "$OUT"
runs="$HOME/runs/bigrun,$(ls -d "$HOME"/runs/bigrun2* "$HOME"/runs/bigrun3* "$HOME"/runs/bigrun4[a-z] | paste -sd, -)"
traces="$(ls "$HOME"/bigrun/results/trace_*.txt "$HOME"/bigrun2/bigrun*/results/trace_*.txt | paste -sd, -)"
cd "$HOME/work/task_spatial_denoising"
# shards by first letter of the dataset id (stpuppeteer excluded: simulated-truth boards are separate)
pats=('(?!stpuppeteer_|scdesign3_)[a-g].*' '(?!stpuppeteer_|scdesign3_)[h-r].*' '(?!stpuppeteer_|scdesign3_)[s].*' '(?!stpuppeteer_|scdesign3_)[t-z].*')
for i in 0 1 2 3; do
  uv run -q scripts/run_benchmark/score_boards.py "$runs" "$OUT/shard$i" "${pats[$i]}" --trace "$traces" > "$OUT/shard$i.log" 2>&1 &
done
wait
uv run -q --with pandas python - "$OUT" <<'PY'
import sys, pandas as pd
out = sys.argv[1]
for f in ["scaled_scores.tsv", "raw_scores.tsv"]:
  parts = [pd.read_csv(f"{out}/shard{i}/{f}", sep="\t") for i in range(4)]
  both = pd.concat(parts, ignore_index=True)
  both.to_csv(f"{out}/{f}", sep="\t", index=False)
  print(f, len(both), "rows;", both["dataset"].nunique(), "datasets")
PY
for sub in all imaging sequencing molecules; do
  uv run -q scripts/run_benchmark/score_boards.py "$runs" "$OUT" --plot-only --subset $sub --trace "$traces" > "$OUT/plot_$sub.log" 2>&1
done
RUNS="$runs" ~/bigrun2/negc.sh "$OUT/negc"
# simulated-truth boards (kidney STpuppeteer, seeds 1-3), as in results/latest/simulated_truth/README.md
SIMRE='stpuppeteer_kidney_leak\d+_seed\d+(_spillover20)?'
mkdir -p "$OUT/simt"
uv run -q scripts/run_benchmark/score_boards.py "$runs" "$OUT/simt" "$SIMRE" --truth true_mu --trace "$traces" > "$OUT/simt.log" 2>&1
uv run -q scripts/run_benchmark/score_boards.py "$runs" "$OUT/simt/heldout" "$SIMRE" --trace "$traces" > "$OUT/simt_heldout.log" 2>&1
uv run -q scripts/run_benchmark/score_simulated_truth.py "$runs" "$OUT/simt/four_metrics" --only "$SIMRE" --compare "$OUT" > "$OUT/simt_four.log" 2>&1 || true
uv run -q scripts/run_benchmark/compare_simulated_truth.py "$OUT/simt" "$OUT/simt/heldout" "$OUT" "$OUT/simt/rank_comparison.tsv" > "$OUT/simt_compare.log" 2>&1
echo "fold_f done $OUT"
