"""Component test that builds its own inputs from a public common test dataset.

Used as a test resource by every component (see `src/api/comp_*.yaml`) until task-specific
test resources (train/solution/prediction) are uploaded. It turns the public Visium test
dataset (`resources_test/common/mouse_brain_coronal/dataset.h5ad`, synced from
`s3://openproblems-data/resources_test/common/mouse_brain_coronal/`) into the inputs the
component needs, runs the component, and checks its output.
"""

import json
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
import yaml

## VIASH START
meta = {
  "executable": "target/executable/metrics/mcv/mcv",
  "config": "target/executable/metrics/mcv/.config.vsh.yaml",
  "resources_dir": ".",
  "temp_dir": "/tmp",
}
## VIASH END

DATASET = Path(meta["resources_dir"]) / "resources_test/common/mouse_brain_coronal/dataset.h5ad"
work = Path(meta["temp_dir"]) / "test_inputs"
work.mkdir(parents=True, exist_ok=True)

config = yaml.safe_load(Path(meta["config"]).read_text())
comp_type = config["info"]["type"]
print(f">> Testing {config['name']} ({comp_type})", flush=True)


def run(**args):
  cmd = [meta["executable"]]
  for name, value in args.items():
    cmd += [f"--{name}", str(value)]
  print(">> Running", " ".join(cmd), flush=True)
  subprocess.run(cmd, check=True)


# common dataset: counts, spatial coordinates and dataset metadata
source = ad.read_h5ad(DATASET)
counts = sp.csr_matrix(source.layers["counts"])
counts.data = np.rint(counts.data).astype(np.int64)
common = ad.AnnData(
  layers={"counts": counts},
  obs=source.obs[[]],
  var=source.var[[]],
  obsm={"spatial": np.asarray(source.obsm["spatial"], dtype=float)[:, :2]},
  uns={k: source.uns[k] for k in ["dataset_id", "dataset_name", "dataset_url", "dataset_reference",
                                    "dataset_summary", "dataset_description", "dataset_organism"]
       if k in source.uns},
)
common.write_zarr(work / "dataset.anndata.zarr")

if comp_type == "data_processor":
  run(input=work / "dataset.anndata.zarr", output_train=work / "train.anndata.zarr",
      output_solution=work / "solution.anndata.zarr", seed=1)
  train = ad.read_zarr(work / "train.anndata.zarr")
  solution = ad.read_zarr(work / "solution.anndata.zarr")
  assert train.shape == solution.shape, "train and solution differ in shape"
  assert {"counts"} <= set(train.layers) and "spatial" in train.obsm
  assert {"counts", "train_counts"} <= set(solution.layers) and "spatial" in solution.obsm
  assert {"dataset_id", "normalization_id", "train_sum", "train_frac"} <= set(solution.uns)
  assert solution.uns["train_sum"] == int(train.layers["counts"].sum())
  print(">> All checks succeeded", flush=True)
  raise SystemExit(0)

# train and solution, split as in process_dataset (binomial thinning, train_frac 0.9)
rng = np.random.RandomState(1)
train_counts = counts.copy()
train_counts.data = rng.binomial(counts.data, 0.9)
test_counts = counts.copy()
test_counts.data = counts.data - train_counts.data
train_counts.eliminate_zeros()
test_counts.eliminate_zeros()
common_uns = {"dataset_id": common.uns["dataset_id"], "normalization_id": "counts"}
train = ad.AnnData(layers={"counts": train_counts}, obs=common.obs, var=common.var,
                   obsm=dict(common.obsm), uns=dict(common_uns))
solution = ad.AnnData(
  layers={"counts": test_counts, "train_counts": train_counts}, obs=common.obs, var=common.var,
  obsm=dict(common.obsm),
  uns={**common.uns, **common_uns, "train_sum": int(train_counts.sum()), "train_frac": 0.9},
)
train.write_zarr(work / "train.anndata.zarr")
solution.write_zarr(work / "solution.anndata.zarr")

if comp_type in ["method", "control_method"]:
  args = dict(input_train=work / "train.anndata.zarr", output=work / "prediction.anndata.zarr")
  if comp_type == "control_method":
    args["input_solution"] = work / "solution.anndata.zarr"
  run(**args)
  pred = ad.read_zarr(work / "prediction.anndata.zarr")
  assert pred.shape == train.shape, f"prediction shape {pred.shape} != train shape {train.shape}"
  assert (pred.obs_names == train.obs_names).all() and (pred.var_names == train.var_names).all()
  denoised = pred.layers["denoised"]
  denoised = denoised.toarray() if sp.issparse(denoised) else np.asarray(denoised)
  assert np.isfinite(denoised).all() and (denoised >= 0).all(), "denoised must be finite and >= 0"
  assert pred.uns["method_id"] == config["name"]
  assert {"dataset_id", "normalization_id"} <= set(pred.uns)

elif comp_type == "metric":
  prediction = ad.AnnData(
    layers={"denoised": train_counts.astype(np.float64)}, obs=common.obs, var=common.var,
    uns={**common_uns, "method_id": "no_denoising"},
  )
  prediction.write_zarr(work / "prediction.anndata.zarr")
  run(input_solution=work / "solution.anndata.zarr", input_prediction=work / "prediction.anndata.zarr",
      output=work / "score.json")
  score = json.loads((work / "score.json").read_text())
  expected = [m["name"] for m in config["info"]["metrics"]]
  assert score["metric_ids"] == expected, f"metric ids {score['metric_ids']} != config {expected}"
  assert len(score["metric_values"]) == len(expected)
  assert all(np.isfinite(score["metric_values"])), f"non-finite metric values: {score['metric_values']}"
  assert {"dataset_id", "normalization_id", "method_id"} <= set(score)

else:
  raise ValueError(f"unknown component type {comp_type}")

print(">> All checks succeeded", flush=True)
