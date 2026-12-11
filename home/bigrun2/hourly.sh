#!/bin/bash
# Hourly saving for assignment 2: score the new runs (~/runs/bigrun2*), commit boards, score tables and
# traces to branch autorun-results (results/autorun2/), push. Stops when ~/bigrun2/STOP_HOURLY exists.
export PATH="$HOME/bin:$HOME/.local/bin:$PATH"
W="$HOME/work/autorun"
[ -d "$W" ] || git clone -q https://github.com/openproblems-bio/task_spatial_denoising.git "$W"
while [ ! -e "$HOME/bigrun2/STOP_HOURLY" ]; do
  stamp=$(date -u +%Y-%m-%d_%H%M)
  out="$HOME/bigrun2/boards_partial"
  runs=$(ls -d "$HOME"/runs/bigrun2* 2>/dev/null | paste -sd, -)
  traces=$(ls "$HOME"/bigrun2/*/results/trace_*.txt 2>/dev/null | paste -sd, -)
  rm -rf "$out.new"
  if [ -n "$runs" ]; then
    (cd "$HOME/runs/bigrun2" && timeout 50m uv run -q scripts/run_benchmark/score_boards.py "$runs" "$out.new" ${traces:+--trace "$traces"}) > "$HOME/bigrun2/hourly_score.log" 2>&1
    if [ -d "$out.new" ]; then rm -rf "$out"; mv "$out.new" "$out"; fi
  fi
  cd "$W" && git fetch -q origin
  if git rev-parse -q --verify origin/autorun-results >/dev/null; then git checkout -q -B autorun-results origin/autorun-results; else git checkout -q -B autorun-results origin/main; fi
  mkdir -p results/autorun2 && rm -rf results/autorun2/*
  [ -d "$out" ] && find "$out" -maxdepth 1 -type f -size -50M -exec cp {} results/autorun2/ \;
  for t in $(echo "$traces" | tr , ' '); do cp "$t" "results/autorun2/$(basename "$(dirname "$(dirname "$t")")")_$(basename "$t")"; done
  git add -A results/autorun2
  if ! git diff --cached --quiet; then
    git commit -q -m "Partial results of the assignment 2 runs, $stamp" && git -c http.postBuffer=524288000 push -q origin autorun-results \
      && echo "- $(date -u +%H:%M) hourly save pushed to autorun-results" >> "$HOME/bigrun2/hourly.log"
  fi
  sleep 3600
done
