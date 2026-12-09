"""Test a component on every spatial test dataset hosted by OpenProblems.

The datasets are listed in `info.test_resources` of `_viash.yaml` and synced from LaminDB and S3
(locally with `scripts/sync_resources.sh`). For each dataset, this script builds the inputs the
component needs (as `process_dataset` would), runs the component and checks its output.
"""

import json
import subprocess
import sys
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

sys.path.append(meta["resources_dir"])
from spatial_mcv import cluster_observations, fill_dataset_metadata, read_anndata, spatial_coordinates  # noqa: E402

# assay -> path of the common dataset, relative to the test resources
DATASETS = {
  "Visium (mouse brain)": "resources_test/common/mouse_brain_coronal/dataset.spatialdata.zarr",
  "Xenium (mouse brain)": "resources_test/common/mouse_brain_xenium/dataset.spatialdata.zarr",
  "Xenium (human lung)": "resources_test/common/vannan2025_lung_xenium/dataset.spatialdata.zarr",
  "Slide-tags": "resources_test/common/slidetags_human_cortex/dataset.spatialdata.zarr",
  "MERFISH": "resources_test/common/whole_brain_atlas_test/dataset.anndata.zarr",
  "Visium (mouse olfactory bulb)": "resources_test/common/spatialsimbench_mobnew/dataset_sp.h5ad",
}

config = yaml.safe_load(Path(meta["config"]).read_text())
comp_type = config["info"]["type"]
print(f">> Testing {config['name']} ({comp_type})", flush=True)


def run(**args):
  cmd = [meta["executable"]]
  for name, value in args.items():
    cmd += [f"--{name}", str(value)]
  subprocess.run(cmd, check=True)


def make_inputs(path, work):
  """Train and solution as made by process_dataset: binomial thinning with train_frac 0.9."""
  source = read_anndata(path)
  counts = sp.csr_matrix(source.layers["counts"] if "counts" in source.layers else source.X)
  counts.data = np.rint(counts.data).astype(np.int64)
  rng = np.random.RandomState(1)
  train_counts = counts.copy()
  train_counts.data = rng.binomial(counts.data, 0.9)
  test_counts = counts.copy()
  test_counts.data = counts.data - train_counts.data
  train_counts.eliminate_zeros()
  test_counts.eliminate_zeros()

  obs = source.obs[[]]
  var = source.var[[]]
  var.index = var.index.astype(str)
  obsm = {"spatial": spatial_coordinates(source)}
  uns = fill_dataset_metadata({k: source.uns[k] for k in source.uns if k.startswith("dataset_")})
  ids = {"dataset_id": str(uns["dataset_id"]), "normalization_id": "counts"}
  train = ad.AnnData(layers={"counts": train_counts}, obs=obs, var=var, obsm=obsm, uns=dict(ids))
  # cell types for the metrics, as process_dataset makes them: labels, or clusters of the counts
  obs_solution = obs.copy()
  if "cell_type" in source.obs and source.obs["cell_type"].notna().all():
    obs_solution["cell_type"] = np.asarray(source.obs["cell_type"].astype(str), dtype=object)
  else:
    obs_solution["cell_type"] = np.asarray([f"cluster_{c}" for c in cluster_observations(counts, 8, seed=1)], dtype=object)
  solution = ad.AnnData(
    layers={"counts": test_counts, "train_counts": train_counts}, obs=obs_solution, var=var, obsm=obsm,
    uns={**uns, **ids, "train_sum": int(train_counts.sum()), "train_frac": 0.9},
  )
  train.write_zarr(work / "train.anndata.zarr")
  solution.write_zarr(work / "solution.anndata.zarr")
  return train, solution


def check(assay, path, work):
  if comp_type == "data_processor":
    run(input=path, output_train=work / "train.anndata.zarr", output_solution=work / "solution.anndata.zarr", seed=1)
    train = ad.read_zarr(work / "train.anndata.zarr")
    solution = ad.read_zarr(work / "solution.anndata.zarr")
    assert train.shape == solution.shape, "train and solution differ in shape"
    assert "counts" in train.layers and "spatial" in train.obsm
    assert {"counts", "train_counts"} <= set(solution.layers) and "spatial" in solution.obsm
    assert {"dataset_id", "dataset_name", "normalization_id", "train_sum", "train_frac"} <= set(solution.uns)
    assert solution.uns["train_sum"] == int(train.layers["counts"].sum())
    assert "cell_type" in solution.obs and "cell_type" not in train.obs, "cell types belong in the solution only"
    return

  train, solution = make_inputs(path, work)

  if comp_type in ["method", "control_method"]:
    args = dict(input_train=work / "train.anndata.zarr", output=work / "prediction.anndata.zarr")
    # lighter settings for slow methods, so the test fits in the time limit of the CI
    args.update(config["info"].get("test_arguments", {}))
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
      layers={"denoised": train.layers["counts"].astype(np.float64)}, obs=train.obs, var=train.var,
      uns={"dataset_id": train.uns["dataset_id"], "normalization_id": "counts", "method_id": "no_denoising"},
    )
    prediction.write_zarr(work / "prediction.anndata.zarr")
    run(input_solution=work / "solution.anndata.zarr", input_prediction=work / "prediction.anndata.zarr",
        output=work / "score.json")
    score = json.loads((work / "score.json").read_text())
    expected = [m["name"] for m in config["info"]["metrics"]]
    assert score["metric_ids"] == expected, f"metric ids {score['metric_ids']} != config {expected}"
    assert all(np.isfinite(score["metric_values"])), f"non-finite metric values: {score['metric_values']}"
    assert {"dataset_id", "normalization_id", "method_id"} <= set(score)
    print(f"   {dict(zip(score['metric_ids'], np.round(score['metric_values'], 4)))}", flush=True)

  else:
    raise ValueError(f"unknown component type {comp_type}")


failed = []
for i, (assay, rel_path) in enumerate(DATASETS.items()):
  path = Path(meta["resources_dir"]) / rel_path
  if not path.exists():
    failed.append(f"{assay}: test dataset not found at {rel_path} (run scripts/sync_resources.sh)")
    continue
  print(f">> {assay}: {rel_path}", flush=True)
  work = Path(meta["temp_dir"]) / f"test_{i}"
  work.mkdir(parents=True, exist_ok=True)
  try:
    check(assay, path, work)
    print(f"   {assay}: OK", flush=True)
  except Exception as e:  # report every dataset before failing
    failed.append(f"{assay}: {type(e).__name__}: {e}")
    print(f"   {assay}: FAILED: {e}", flush=True)

if failed:
  raise SystemExit("Failed on:\n  " + "\n  ".join(failed))
print(f">> All checks succeeded on {len(DATASETS)} datasets", flush=True)
