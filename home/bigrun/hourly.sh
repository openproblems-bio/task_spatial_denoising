#!/bin/bash
# Hourly saving: score what is done, commit boards, score tables and traces to branch autorun-results, push.
export PATH="$HOME/bin:$HOME/.local/bin:$PATH"
W="$HOME/work/autorun"
[ -d "$W" ] || git clone -q https://github.com/openproblems-bio/task_spatial_denoising.git "$W"
while true; do
  stamp=$(date -u +%Y-%m-%d_%H%M)
  out="$HOME/bigrun/boards_partial"
  rm -rf "$out.new"
  (cd "$HOME/runs/bigrun" && timeout 50m uv run -q scripts/run_benchmark/score_boards.py "$HOME/runs/bigrun" "$out.new" $(ls "$HOME"/bigrun/results/trace_*.txt 2>/dev/null | tr '\n' ',' | sed 's/,$//; s/^/--trace /; /^--trace $/d')) > "$HOME/bigrun/hourly_score.log" 2>&1 \
    || (cd "$HOME/runs/bigrun" && timeout 50m uv run -q scripts/run_benchmark/score_boards.py "$HOME/runs/bigrun" "$out.new") >> "$HOME/bigrun/hourly_score.log" 2>&1
  if [ -d "$out.new" ]; then rm -rf "$out"; mv "$out.new" "$out"; fi
  cd "$W" && git fetch -q origin
  if git rev-parse -q --verify origin/autorun-results >/dev/null; then git checkout -q -B autorun-results origin/autorun-results; else git checkout -q -B autorun-results origin/main; fi
  mkdir -p results/autorun && rm -rf results/autorun/*
  [ -d "$out" ] && find "$out" -maxdepth 1 -type f -size -50M -exec cp {} results/autorun/ \;
  cp "$HOME"/bigrun/results/trace_*.txt results/autorun/ 2>/dev/null
  git add -A results/autorun
  if ! git diff --cached --quiet; then
    git commit -q -m "Partial results of the big run, $stamp" && git -c http.postBuffer=524288000 push -q origin autorun-results \
      && echo "- $(date -u +%H:%M) hourly save pushed to autorun-results" >> "$HOME/bigrun/hourly.log"
  fi
  [ -e "$HOME/bigrun/COMPLETE" ] && [ -e "$HOME/bigrun/FINAL_SAVED" ] && break
  [ -e "$HOME/bigrun/COMPLETE" ] && touch "$HOME/bigrun/FINAL_SAVED"
  sleep 3600
done
