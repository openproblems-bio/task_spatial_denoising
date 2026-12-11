#!/bin/bash
# extra shards for fold_f2: ~/bigrun2/shards.sh <out>
export PATH="$HOME/bin:$HOME/.local/bin:$PATH"; OUT="$1"
runs="$HOME/runs/bigrun,$(ls -d "$HOME"/runs/bigrun2* "$HOME"/runs/bigrun3* "$HOME"/runs/bigrun4[a-z] | paste -sd, -)"
traces="$(ls "$HOME"/bigrun/results/trace_*.txt "$HOME"/bigrun2/bigrun*/results/trace_*.txt | paste -sd, -)"
cd "$HOME/work/task_spatial_denoising"
declare -A P=([s1]='(sl|sp).*' [s2]='(st_|sta).*' [s3]='(ste|seq).*' [t1]='visium_human_dlpfc.*' [t2]='visium_(?!human_dlpfc).*' [t3]='(visiumhd|v[a-h]|w).*' [t4]='xenium.*')
for k in "${!P[@]}"; do
  uv run -q scripts/run_benchmark/score_boards.py "$runs" "$OUT/shard_$k" "${P[$k]}" --trace "$traces" > "$OUT/shard_$k.log" 2>&1 &
done
wait; echo SHARDS_DONE >> "$OUT/shards.log"
