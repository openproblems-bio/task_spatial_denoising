# Benchmark runs on a cloud machine

For a machine with Docker (with GPU support), Viash, Nextflow, Java and uv, e.g. the hackathon's
GPU machine. Runs the same benchmark as the GitHub Benchmark workflow (test datasets and crops),
with the machine's CPUs and memory, and the GPU for the methods labelled `gpu`.

Set up once, in the home directory of the machine:

    mkdir -p ~/bin
    cp bench.sh ~/bench.sh
    cp cloud.config ~/cloud.config
    cp nextflow ~/bin/nextflow      # adds ~/cloud.config to every `nextflow run`

Then, for any branch of this repository:

    ~/bench.sh <branch>                       # results in ~/results/<branch>_<date>/
    PARAMSETS=none ~/bench.sh <branch>        # every method with its own defaults
    SPILLOVER_FRACS=0.2 ~/bench.sh <branch>   # also with simulated spillover

Runs wait for each other (all branches build images with the same tags). `summary.md` in the
results directory has the tables of the GitHub run summary. Start long runs in tmux, e.g.
`tmux new -d -s bench "~/bench.sh main 2>&1 | tee bench.log"`.
