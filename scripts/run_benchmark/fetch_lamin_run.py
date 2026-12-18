# /// script
# requires-python = ">=3.12,<3.15"
# dependencies = ["openproblems-common"]
#
# [tool.uv.sources]
# openproblems-common = { path = "../../common", editable = true }
# ///
"""Download a full run from LaminDB and lay it out as score_boards.py reads a run directory.

The leaderboards of a full run are then made as those of the test runs:

    uv run scripts/run_benchmark/fetch_lamin_run.py <run id> [<run dir>] [--only <regex>] [--instance ...]
    uv run scripts/run_benchmark/score_boards.py <run dir> <output dir>

<run id> is the folder of the run under `task_spatial_denoising/runs/` in the instance (e.g.
run_2027-01-15_10-00-00, made by run_full_denbi.py with `--store-steps method`, so that the
predictions are published). The run dir (default temp/full_runs/<run id>) gets:

    published/                                  the run's results and report as published
    temp/test_benchmark/<dataset>/              the dataset's train and solution
    work/full/run/<dataset>/<method>/<paramset>.output.zarr -> the stored prediction

A dataset id with slashes (the common datasets, e.g. tenx_visium/visium/human_heart) becomes one
folder name with `__` for each slash. The datasets come from the collection the run used, the
latest `task_spatial_denoising/datasets/<version>` with the version of the run's revision; pass
`--datasets <collection uid>` for another one. Predictions are dense (observations x genes), up
to a few GB each: `--only` (a regular expression on the dataset id) limits the download. Runtime
and memory are in `published/results/runs.yaml`; score_boards.py reads them from a Nextflow
trace.txt, which de.NBI runs keep on the cluster (common/scripts/fetch_denbi_run fetches it).
"""

import argparse
import os
import re
from pathlib import Path

import lamin_helpers as helpers
import lamindb as ln

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("run_id")
parser.add_argument("run_dir", nargs="?")
parser.add_argument("--only", default=".*", help="regular expression on the dataset ids to fetch (default: all)")
parser.add_argument("--datasets", help="the uid of the collection of datasets the run used (default: the latest)")
parser.add_argument("--instance", help=f"the LaminDB instance (default: {helpers.DEFAULT_INSTANCE})")
args = parser.parse_args()

helpers.connect(args.instance)
run_dir = Path(args.run_dir or f"temp/full_runs/{args.run_id}")
prefix = f"{helpers.TASK}/runs/{args.run_id}/"


def folder(dataset_id):
  return dataset_id.replace("/", "__")


def link(target, path):
  path.parent.mkdir(parents=True, exist_ok=True)
  if path.is_symlink() or path.exists():
    path.unlink()
  os.symlink(Path(target).resolve(), path)


artifacts = list(ln.Artifact.filter(key__startswith=prefix, is_latest=True))
if not artifacts:
  raise SystemExit(f"No artifacts under {prefix} in {helpers.INSTANCE}")

# predictions: <prefix><dataset id>/<method>/<paramset>/prediction.anndata.zarr
prediction = re.compile(r"(?P<dataset>.+)/(?P<method>[^/]+)/(?P<paramset>[^/]+)/prediction\.anndata\.zarr")
datasets = set()
for artifact in artifacts:
  key = artifact.key.removeprefix(prefix)
  match = prediction.fullmatch(key)
  if match is None:
    # results and report: small files
    link(artifact.cache(), run_dir / "published" / key)
    continue
  if not re.fullmatch(args.only, match["dataset"]):
    continue
  datasets.add(match["dataset"])
  path = run_dir / "work/full/run" / folder(match["dataset"]) / match["method"] / f"{match['paramset']}.output.zarr"
  link(artifact.cache(), path)
  print(f"  {key}")

# the training and held-out data of the datasets of the run
if args.datasets:
  collection = ln.Collection.get(args.datasets)
else:
  collection = ln.Collection.filter(key__startswith=f"{helpers.TASK}/datasets/").order_by("-created_at").first()
for artifact in collection.ordered_artifacts:
  dataset, file = artifact.key.removeprefix(f"{collection.key}/").rsplit("/", 1)
  if dataset in datasets and file in ("train.anndata.zarr", "solution.anndata.zarr"):
    link(artifact.cache(), run_dir / "temp/test_benchmark" / folder(dataset) / file)

print(f"Run dir: {run_dir} ({len(datasets)} datasets, from {collection.key}); next:")
print(f"  uv run scripts/run_benchmark/score_boards.py {run_dir} <output dir>")
