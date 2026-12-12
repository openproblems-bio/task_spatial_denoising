# /// script
# requires-python = ">=3.10"
# dependencies = ["lamindb==2.12.2", "pyyaml"]
# ///
"""Check a small spatial dataset and store it in the OpenProblems LaminDB instance.

Adapted from scripts/upload_dataset.py in openproblems-bio/task_poc, which checks the slots of a
label projection dataset. This one reads a SpatialData zarr store (the table `tables/table`, with
the dataset metadata in the attributes of the store) or an AnnData zarr store, and checks what
this task needs:

* the required slots of a common dataset, read from src/api/file_common_dataset.yaml
  (raw counts in `layers['counts']`, coordinates in `obsm['spatial']`, the dataset metadata);
* that the counts are non-negative integers of a plausible size (molecule counts, not normalised
  values or intensities);
* that the coordinates are finite and not all the same;
* that the dataset is small (`--max_obs`), so the benchmark stays fast.

Then it records this script as the origin of the artifact with `ln.track()`, stores the dataset
and prints its uid. `--source` names the files the dataset was made from (e.g. the vendor's
download): each URL is registered as an artifact that points to it, without copying it (or the one
registered already is used), and recorded as an input of the upload, as the openproblems-bio/datasets
loaders record theirs. Storing needs write access to the instance (`lamin connect
openproblems-bio/openproblems-staging` once); run from the root of the repository. With
`--dry-run`, it only runs the checks.

    uv run scripts/upload_dataset.py \\
      --input my_dataset.spatialdata.zarr \\
      --key hackathon/spatial_denoising/my_dataset.spatialdata.zarr \\
      --dry-run
"""

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
import yaml

ROOT = Path(__file__).resolve().parents[1]
API = yaml.safe_load((ROOT / "src" / "api" / "file_common_dataset.yaml").read_text())["info"]["format"]
REQUIRED = {slot: [f["name"] for f in fields if f.get("required")] for slot, fields in API.items() if isinstance(fields, list)}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--input", required=True, help="a .spatialdata.zarr or .anndata.zarr store")
parser.add_argument("--key", required=True, help="where to store it in the instance, e.g. hackathon/spatial_denoising/<dataset_id>.spatialdata.zarr")
parser.add_argument("--description", help="one line about the dataset (default: its name and size)")
parser.add_argument("--source", nargs="+", default=[], metavar="URL", help="URLs of the files the dataset was made from, recorded as inputs of the upload")
parser.add_argument("--max_obs", type=int, default=5000, help="largest number of cells or spots to accept (default: 5000)")
parser.add_argument("--allow_high_counts", action="store_true", help="accept counts above 100 per gene per observation on average")
parser.add_argument("--dry-run", action="store_true", help="only run the checks, store nothing")
args = parser.parse_args()

path = Path(args.input)
if not path.name.endswith((".spatialdata.zarr", ".anndata.zarr")):
  raise SystemExit(f"{path} is not a .spatialdata.zarr or .anndata.zarr store (write an h5ad with adata.write_zarr())")
if not args.key.endswith(".spatialdata.zarr" if path.name.endswith(".spatialdata.zarr") else ".anndata.zarr"):
  raise SystemExit(f"The key {args.key} should end like the input, {path.name}")


def read(path):
  """The table of a SpatialData store, with the attributes of the store in .uns, or an AnnData store."""
  table = path / "tables" / "table"
  if not table.exists():
    return ad.read_zarr(path)
  adata = ad.read_zarr(table)
  for meta in ["zarr.json", ".zattrs"]:
    if (path / meta).exists():
      attrs = json.loads((path / meta).read_text())
      attrs = attrs.get("attributes", attrs)
      for key, value in attrs.items():
        if key.startswith("dataset_") and key not in adata.uns:
          adata.uns[key] = value
  return adata


adata = read(path)
problems = []

# the required slots of a common dataset
for slot, names in REQUIRED.items():
  present = getattr(adata, slot).keys() if slot != "obs" and slot != "var" else getattr(adata, slot).columns
  problems += [f"missing {slot}['{name}']" for name in names if name not in present]

# molecule counts: non-negative integers
if "counts" in adata.layers:
  counts = adata.layers["counts"]
  values = counts.data if sp.issparse(counts) else np.asarray(counts).ravel()
  values = values[: 10_000_000]
  if values.size and values.min() < 0:
    problems.append("layers['counts'] has negative values")
  if values.size and not np.allclose(values, np.round(values)):
    problems.append("layers['counts'] is not integer-valued: this task needs raw molecule counts")
  # integers can still be something else, e.g. summed intensities (the STARmap data on Zenodo has
  # ~15,000 per gene per cell); real molecule counts average a few per gene per cell
  per_gene = np.median(np.asarray(counts.sum(axis=1)).ravel()) / max(adata.n_vars, 1)
  if per_gene > 100 and not args.allow_high_counts:
    problems.append(
      f"layers['counts'] has a median of {per_gene:.0f} per gene per observation, too high for molecule "
      "counts (use --allow_high_counts if they are)"
    )

# coordinates
if "spatial" in adata.obsm:
  coords = np.asarray(adata.obsm["spatial"], dtype=float)
  if coords.ndim != 2 or coords.shape[1] < 2:
    problems.append(f"obsm['spatial'] should have at least 2 columns, has shape {coords.shape}")
  elif not np.isfinite(coords[:, :2]).all():
    problems.append("obsm['spatial'] has missing or infinite values")
  elif np.ptp(coords[:, :2], axis=0).max() == 0:
    problems.append("obsm['spatial'] is the same for every observation")

if adata.n_obs > args.max_obs:
  problems.append(f"{adata.n_obs} observations, more than --max_obs {args.max_obs}: crop it first")

dataset_id = str(adata.uns.get("dataset_id", ""))
print(f"{path.name}: {adata.n_obs} observations x {adata.n_vars} genes, dataset_id '{dataset_id}'")
if dataset_id and dataset_id not in args.key:
  print(f"  note: the key does not contain the dataset_id '{dataset_id}'")
if problems:
  raise SystemExit("Not stored:\n  " + "\n  ".join(problems))
print("  checks passed")

description = args.description or f"{adata.uns.get('dataset_name', dataset_id)}, {adata.n_obs} observations"
if args.dry_run:
  print(f"  dry run: would store it as {args.key} ('{description}')")
  for url in args.source:
    print(f"  dry run: would record {url} as its input")
  raise SystemExit(0)

import lamindb as ln  # noqa: E402

# the source files: registered by URL before the run, so that they are its inputs, not its outputs
sources = []
for url in args.source:
  found = ln.Artifact.filter(description=f"Input artifact at {url}").first()
  if found is None:
    found = ln.Artifact(url, description=f"Input artifact at {url}").save()  # the hash is the server's ETag
    print(f"Registered {url} as artifact {found.uid}")
  sources.append(found)

# record this script and its run as the origin of the artifact
ln.track()
for source in sources:
  ln.Artifact.get(source.uid, is_run_input=True)
artifact = ln.Artifact(str(path), key=args.key, description=description).save()
print(f"Stored as artifact {artifact.uid}" + (f", made from {', '.join(s.uid for s in sources)}" if sources else ""))
ln.finish()
