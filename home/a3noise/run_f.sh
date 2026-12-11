#!/bin/bash
# ~/a3noise/run_f.sh <f> <out> <regex>: noise-aware board at technical share f
export PATH=$HOME/.local/bin:$HOME/bin:$PATH
cd ~/work/task_spatial_denoising
RUNS=$HOME/runs/bigrun,$HOME/runs/bigrun2,$HOME/runs/bigrun2b,$HOME/runs/bigrun2c${EXTRA_RUNS:+,$EXTRA_RUNS}
uv run -q scripts/run_benchmark/score_boards.py "$RUNS" "$2" "$3" --noise-aware "$1" --replicate-crops $HOME/resources_test/common/cropped > "$2.log" 2>&1
echo "exit $?" >> "$2.log"
