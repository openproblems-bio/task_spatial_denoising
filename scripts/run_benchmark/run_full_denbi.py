# /// script
# requires-python = ">=3.12,<3.15"
# dependencies = ["openproblems-common"]
#
# [tool.uv.sources]
# openproblems-common = { path = "../../common", editable = true }
# ///
"""Run the benchmark on de.NBI, publishing the results to LaminDB.

Launches the `run_benchmark` workflow of the given revision on every dataset in a collection,
by default the latest version of `task_spatial_denoising/datasets/<version>` made by
`scripts/create_resources/collect_datasets.py`. The results are published to
`task_spatial_denoising/runs/run_<timestamp>/`.

Each method and metric is registered as a transform in LaminDB first, so that every run in
`runs.yaml` records which version of the component it used.

Run from the root of the repository:

    uv run scripts/run_benchmark/run_full_denbi.py [--datasets <collection uid>] [--revision ...] [--dry-run]

With `--test`, it runs on the collection `task_spatial_denoising/datasets/test`, made by
`process_datasets.py --test` and `collect_datasets.py --test`. To try out a revision on the test
resources of the component tests, pass the uid of their collection in `_viash.yaml` as `--datasets`.

The methods run with `scripts/run_benchmark/full_paramsets.yaml` (their own settings, with
gene caps for SAVER's prediction and DenoIST), read from GitHub at the commit that runs. Set
PARAMSETS to the path of another file in the repository (e.g.
`scripts/run_benchmark/ci_paramsets.yaml`), or to `none` for the variants of the methods' configs.
"""

import os

import lamin_helpers as helpers

PARAMSETS = os.environ.get("PARAMSETS", "scripts/run_benchmark/full_paramsets.yaml")
_launch = helpers.launch


def launch(workflow, params, prefix, revision, **kwargs):
  """`helpers.launch()`, with the paramsets file of the commit that runs."""
  if PARAMSETS != "none":
    repo = helpers.REPO_URL.removeprefix("https://github.com/").removesuffix(".git")
    params = {**params, "paramsets": f"https://raw.githubusercontent.com/{repo}/{revision.commit}/{PARAMSETS}"}
  return _launch(workflow, params, prefix, revision, **kwargs)


# run_benchmark() calls the module's launch()
helpers.launch = launch

helpers.run_benchmark(
  __doc__,
  # the file of a dataset each input of the run_benchmark workflow gets
  inputs={
    "input_train": "train.anndata.zarr",
    "input_solution": "solution.anndata.zarr",
  },
  # the longest file the workflow publishes in a run, see --store_steps
  longest_output="prediction.anndata.zarr",
)
