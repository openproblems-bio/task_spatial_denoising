"""Run every method and control method against every metric on the test datasets, without Docker or Nextflow.

A fast loop for developing and troubleshooting metrics. The components are built once as native
executables (`target/native`, running in the current Python environment), then every
(dataset, method or variant) prediction is scored with every metric, in parallel. The scores are
written to `temp/test_native/scores.tsv` and printed per metric as a table of datasets by
methods.

Run from the root of the repository (after `create_test_resources/spatial_test_datasets.py`):

    python scripts/run_benchmark/run_test_native.py
    python scripts/run_benchmark/run_test_native.py --metrics mcv_spatial_knn --datasets merfish_human_cortex
    python scripts/run_benchmark/run_test_native.py --split_method negative_binomial   # re-split first
    python scripts/run_benchmark/run_test_native.py --split_method negative_binomial --nb_dispersion global
    python scripts/run_benchmark/run_test_native.py --no_build    # reuse target/native
"""

import argparse
import json
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
TASK = "task_spatial_denoising"
BUILD_DIR = REPO_ROOT / "target" / "native"
# viash puts the executables in a subdirectory named after the runner
TARGET = BUILD_DIR / "executable"
OUT = REPO_ROOT / "temp" / "test_native"


def run(cmd, log):
  log.parent.mkdir(parents=True, exist_ok=True)
  with open(log, "w") as f:
    proc = subprocess.run([str(c) for c in cmd], cwd=REPO_ROOT, stdout=f, stderr=subprocess.STDOUT)
  return proc.returncode == 0


def components(namespace):
  return sorted(p.parent.name for p in (REPO_ROOT / "src" / namespace).glob("*/config.vsh.yaml"))


def variants(namespace, name):
  """(variant name, args) for each variant of a method, or the default arguments if it has none."""
  config = yaml.safe_load((REPO_ROOT / "src" / namespace / name / "config.vsh.yaml").read_text())
  found = (config.get("info") or {}).get("variants") or {}
  return [(v, args or {}) for v, args in found.items()] or [(name, {})]


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument("--datasets", nargs="*", help="Dataset ids (default: all in resources_test).")
  parser.add_argument("--methods", nargs="*", help="Method or control method names (default: all).")
  parser.add_argument("--metrics", nargs="*", help="Metric component names (default: all).")
  parser.add_argument("--split_method", choices=["poisson", "negative_binomial"], help="Re-split the common datasets with this method first.")
  parser.add_argument("--nb_dispersion", choices=["cluster", "global"], default="cluster", help="Used with --split_method negative_binomial.")
  parser.add_argument("--train_frac", type=float, default=0.9, help="Used with --split_method.")
  parser.add_argument("--no_build", action="store_true", help="Reuse target/native.")
  parser.add_argument("--jobs", type=int, default=8)
  args = parser.parse_args()

  if not args.no_build:
    print(">> Building components as native executables in target/native", flush=True)
    subprocess.run(
      ["viash", "ns", "build", "--parallel", "-q", "data_processors|methods|control_methods|metrics",
       "-c", '.engines += {type: "native"}', "--engine", "native", "--runner", "executable",
       "--target", str(BUILD_DIR)],
      cwd=REPO_ROOT, check=True,
    )

  test_dir = REPO_ROOT / "resources_test" / TASK
  datasets = args.datasets or sorted(p.name for p in test_dir.iterdir() if (p / "train.anndata.zarr").exists())
  method_list = [("control_methods", m) for m in components("control_methods")] + [("methods", m) for m in components("methods")]
  if args.methods:
    method_list = [(ns, m) for ns, m in method_list if m in args.methods]
  metrics = args.metrics or components("metrics")
  tag = args.split_method or "default"
  if args.split_method == "negative_binomial":
    tag += "_" + args.nb_dispersion
  out = OUT / tag

  def data_dir(ds):
    return out / ds if args.split_method else test_dir / ds

  # optionally re-split each common dataset
  if args.split_method:
    def resplit(ds):
      d = data_dir(ds)
      for f in ["train.anndata.zarr", "solution.anndata.zarr"]:
        if (d / f).exists():
          shutil.rmtree(d / f)
      ok = run([TARGET / "data_processors" / "process_dataset" / "process_dataset",
                "--input", REPO_ROOT / "resources_test" / "common" / ds / "dataset.anndata.zarr",
                "--split_method", args.split_method, "--nb_dispersion", args.nb_dispersion, "--train_frac", args.train_frac, "--seed", 123,
                "--output_train", d / "train.anndata.zarr", "--output_solution", d / "solution.anndata.zarr"],
               d / "process_dataset.log")
      print(f"   split {ds}: {'ok' if ok else 'FAILED, see ' + str(d / 'process_dataset.log')}", flush=True)
    print(f">> Re-splitting datasets ({args.split_method})", flush=True)
    with ThreadPoolExecutor(args.jobs) as pool:
      list(pool.map(resplit, datasets))

  # run methods
  method_runs = []
  for ds in datasets:
    for ns, m in method_list:
      for variant, vargs in variants(ns, m):
        method_runs.append((ds, ns, m, variant, vargs))

  def run_method(job):
    ds, ns, m, variant, vargs = job
    d = data_dir(ds)
    pred = out / ds / variant / "prediction.anndata.zarr"
    if pred.exists():
      shutil.rmtree(pred)
    cmd = [TARGET / ns / m / m, "--input_train", d / "train.anndata.zarr", "--output", pred]
    if ns == "control_methods":
      cmd += ["--input_solution", d / "solution.anndata.zarr"]
    for k, v in vargs.items():
      cmd += [f"--{k}", v]
    ok = run(cmd, out / ds / variant / "method.log")
    if not ok:
      print(f"   method FAILED: {ds} / {variant}  (log: {out / ds / variant / 'method.log'})", flush=True)
    return job, ok

  print(f">> Running {len(method_runs)} method runs", flush=True)
  with ThreadPoolExecutor(args.jobs) as pool:
    finished = [job for job, ok in pool.map(run_method, method_runs) if ok]

  # run metrics
  metric_runs = [(job, metric) for job in finished for metric in metrics]

  def run_metric(item):
    (ds, ns, m, variant, _), metric = item
    d = data_dir(ds)
    score = out / ds / variant / f"{metric}.json"
    ok = run([TARGET / "metrics" / metric / metric,
              "--input_solution", d / "solution.anndata.zarr",
              "--input_prediction", out / ds / variant / "prediction.anndata.zarr",
              "--output", score], out / ds / variant / f"{metric}.log")
    if not ok:
      print(f"   metric FAILED: {ds} / {variant} / {metric}  (log: {out / ds / variant / f'{metric}.log'})", flush=True)
      return []
    s = json.loads(score.read_text())
    return [dict(dataset=ds, method=variant, is_control=ns == "control_methods", metric=mid, value=val)
            for mid, val in zip(s["metric_ids"], s["metric_values"])]

  print(f">> Running {len(metric_runs)} metric runs", flush=True)
  with ThreadPoolExecutor(args.jobs) as pool:
    rows = [r for rows in pool.map(run_metric, metric_runs) for r in rows]

  scores = pd.DataFrame(rows)
  out.mkdir(parents=True, exist_ok=True)
  scores.to_csv(out / "scores.tsv", sep="\t", index=False)
  print(f"\n>> Scores written to {out / 'scores.tsv'}\n")

  pd.set_option("display.width", 250, "display.max_columns", 50, "display.float_format", "{:.4g}".format)
  order = [v for _, _, _, v, _ in method_runs[: len(method_runs) // max(len(datasets), 1)]]
  for metric, df in scores.groupby("metric", sort=False):
    table = df.pivot(index="dataset", columns="method", values="value")
    print(f"== {metric}")
    print(table[[c for c in order if c in table.columns]].to_string(), "\n")


if __name__ == "__main__":
  main()
