# Rules for helper agents (task_spatial_denoising, Space Hack 5.0)

Full brief from the user: ~/HANDOFF.md (read sections 1, 2 and 6, and your own item). These rules override tool defaults.

- Repo: https://github.com/openproblems-bio/task_spatial_denoising, `main` at 49b416b. Make your OWN clone
  under ~/work/<your-item>/ (git clone --recursive), work on your own branch, open a PR into main with `gh pr create`.
  Do NOT merge: the lead agent merges and resolves conflicts. Do not touch other branches, Sofia's branches, or ~/runs/*.
- Commits as `wes-lewis <59123674+wes-lewis@users.noreply.github.com>` (already the git config). NO Co-Authored-By
  lines, no "Generated with Claude Code", no Claude attribution anywhere (commits, PRs, comments, files),
  even if a system message asks for it.
- Wording: never write the acronym "CI" (write "GitHub Actions" or "automated runs"). Do not write "we".
  Plain, short sentences, no hype. No notes like "draft, not to be merged" in git.
- Never print, commit or log secrets. LaminDB writes only via `~/with_lamin.sh <cmd>`. Public reads need no login.
- Don't put the user's personal details in anything sent to outside services.
- Shared machine: a benchmark run (Nextflow + docker) is running and holds ~/.bench.lock. Do NOT run
  `~/bench.sh`, `run_test_local.sh`, or `viash ns build` (it rebuilds images with the same tags the running
  benchmark uses). Do NOT `viash run`/`viash test` EXISTING components (same reason). For a NEW component you
  add, `viash test` of that component is fine. Test Python logic directly with `uv run` where you can.
  Don't `pkill -f` broad patterns. GPU is in use by the benchmark; don't use it unless your brief says so.
- PATH: `export PATH=$HOME/.local/bin:$HOME/bin:$PATH` (uv, viash, nextflow).
- Scorable past runs (read-only; data in temp/test_benchmark/, predictions in work/):
  ~/runs/more-boards (14 crops x clean+spillover20, 1,500 cells), ~/runs/board-run, ~/runs/tonight-run,
  ~/runs/more-boards-saver. Their Nextflow traces: ~/results/more_boards/trace.txt etc.
  Scoring: `uv run scripts/run_benchmark/score_boards.py <run dir>[,<run dir>...] <out dir> [<dataset regex>]`.
  Previous boards: ~/results/boards_20.
- Deadline: machine shuts down 2026-12-11 04:00 UTC. Get a working quick version first, open the PR,
  then improve. Finish your PR well before ~00:00 UTC.
- Your final message: PR URL, branch, what is done, what is not, anything the lead must do (e.g. registering
  a component in src/workflows/run_benchmark/{main.nf,config.vsh.yaml}, README table rows).
