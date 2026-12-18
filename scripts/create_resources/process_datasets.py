# /// script
# requires-python = ">=3.12,<3.15"
# dependencies = ["openproblems-common"]
#
# [tool.uv.sources]
# openproblems-common = { path = "../../common", editable = true }
# ///
"""Make the datasets of the task from the spatial common datasets, on de.NBI.

Finds the latest version of every spatial common dataset in the instance and launches the
`process_datasets` workflow of the given revision on each of them twice: as it is (`<id>`) and
with 20% simulated spillover in the training counts (`<id>_spillover20`, for the spillover
board). Each is a run of its own, so LaminDB links each task dataset to the one common dataset
it came from. Datasets with more than 30,000 observations are cropped to a contiguous patch of
that size (the default `--n_obs_limit` of `process_dataset`). The task datasets are published to
`task_spatial_denoising/datasets/<version>/<id>/`, where the version is `vMAJOR.MINOR` for a
release and `dev` otherwise.

Run from the root of the repository:

    uv run scripts/create_resources/process_datasets.py [--ids ...] [--no-spillover] [--revision ...] [--dry-run]

With `--test`, it runs on the common test datasets instead and publishes to
`task_spatial_denoising/datasets/test/<id>/`, to rehearse a full run on the staging instance.

Once the runs have finished, group the task datasets in a collection with
`scripts/create_resources/collect_datasets.py`.

The template's `helpers.process_datasets()` launches one run per common dataset; this task makes
two task datasets of each, so it calls `find_datasets()` and `launch()` itself.
"""

import lamin_helpers as helpers

# the common datasets this task uses, made by https://github.com/openproblems-bio/datasets, and
# its test resources in the same format
COMMON_DATASETS = r"datasets/spatial/(?P<id>.+)/dataset\.spatialdata\.zarr"
TEST_DATASETS = r"resources_test/datasets/(?P<id>.+)/dataset\.spatialdata\.zarr"
# the file each output of the process_datasets workflow writes
OUTPUTS = {
  "output_train": "train.anndata.zarr",
  "output_solution": "solution.anndata.zarr",
}
# the fraction of training molecules moved to neighbouring observations, by dataset id suffix
SPILLOVER = {"": 0, "_spillover20": 0.2}

parser = helpers.make_parser(__doc__)
parser.add_argument("--ids", type=lambda value: value.split(","), help="comma-separated common dataset ids (default: all)")
parser.add_argument("--no-spillover", action="store_true", help="only make the datasets as they are")
args = parser.parse_args()
revision = helpers.setup(args)

datasets = helpers.find_datasets(TEST_DATASETS if args.test else COMMON_DATASETS)
if args.ids:
  unknown = set(args.ids) - set(datasets)
  if unknown:
    raise SystemExit(f"Unknown dataset ids: {', '.join(sorted(unknown))}")
  datasets = {id: datasets[id] for id in args.ids}
if not datasets:
  raise SystemExit(f"No {'test' if args.test else 'common'} datasets in {helpers.INSTANCE}")

variants = {"": 0} if args.no_spillover else SPILLOVER
prefix = f"{helpers.TASK}/datasets/{helpers.dataset_version(revision, args.test)}"
for id, uri in sorted(datasets.items()):
  for suffix, spillover_frac in variants.items():
    task_id = f"{id}{suffix}"
    entry = {
      "id": task_id,
      "input": uri,
      **{arg: f"$id/{file}" for arg, file in OUTPUTS.items()},
      "spillover_frac": spillover_frac,
    }
    helpers.launch(
      "process_datasets",
      {"param_list": [entry]},
      prefix,
      revision,
      labels=",".join([helpers.TASK, "process_datasets", *(["test"] if args.test else [])]),
      dry_run=args.dry_run,
    )
