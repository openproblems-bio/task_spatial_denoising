# /// script
# requires-python = ">=3.10"
# dependencies = ["pyyaml"]
# ///
"""Summarise the results of a benchmark run as markdown tables and a tsv of all scores.

    uv run scripts/run_benchmark/summarize_results.py <publish_dir> [scores.tsv] > summary.md

`publish_dir` can hold the results of several runs (e.g. one per shard of the datasets): their
scores and runs are combined.

The markdown has one table with the mean of each metric over the datasets, one table per
headline metric with the score on each dataset, and the runs that failed.
"""

import sys
from collections import defaultdict
from pathlib import Path

import yaml

publish_dir = Path(sys.argv[1])
tsv_path = Path(sys.argv[2]) if len(sys.argv) > 2 else publish_dir / "scores.tsv"

HEADLINE = ["mcv_knn5_poisson_rel", "mcv_knn5_sqrt_mse_rel", "spatial_contrast_pearson", "marker_leakage_rel"]


def find(name):
  """All entries of every `name` under publish_dir, e.g. from the benchmark jobs of each shard."""
  entries = []
  for hit in sorted(publish_dir.rglob(name)):
    entries += yaml.safe_load(hit.read_text()) or []
  return entries


def method_name(entry):
  paramset = entry.get("paramset_name")
  return paramset if paramset and paramset != "default" else entry["method_id"]


scores = find("score_uns.yaml") or []
runs = find("runs.yaml") or []
datasets = sorted({s["dataset_id"] for s in scores})

# (method, metric) -> dataset -> value
table = defaultdict(dict)
rows = []
for s in scores:
  for metric_id, value in zip(s["metric_ids"], s["metric_values"]):
    method = method_name(s)
    table[(method, metric_id)][s["dataset_id"]] = value
    rows.append((s["dataset_id"], method, metric_id, value))

with open(tsv_path, "w") as f:
  f.write("dataset_id\tmethod\tmetric_id\tvalue\n")
  for row in sorted(rows):
    f.write("\t".join(str(x) for x in row) + "\n")

methods = sorted({m for m, _ in table})
metrics = sorted({k for _, k in table})


def fmt(v):
  return "" if v is None else f"{v:.3f}"


def mean(values):
  values = [v for v in values if v is not None]
  return sum(values) / len(values) if values else None


out = ["## Benchmark on the test datasets", ""]
if not scores:
  out.append("No scores were produced.")
else:
  out.append(f"{len(datasets)} datasets, {len(methods)} methods and variants, {len(metrics)} metrics. "
             "Each value is the mean over the datasets.")
  out.append("")
  out += ["| method | " + " | ".join(metrics) + " |", "|---" * (len(metrics) + 1) + "|"]
  for m in methods:
    out.append(f"| {m} | " + " | ".join(fmt(mean(table[(m, k)].values())) for k in metrics) + " |")

  for k in [k for k in HEADLINE if k in metrics]:
    out += ["", f"### {k}", ""]
    out += ["| method | " + " | ".join(datasets) + " | mean |", "|---" * (len(datasets) + 2) + "|"]
    by_mean = sorted(methods, key=lambda m: -(mean(table[(m, k)].values()) or -1e9))
    for m in by_mean:
      vals = [table[(m, k)].get(d) for d in datasets]
      out.append(f"| {m} | " + " | ".join(fmt(v) for v in vals) + f" | {fmt(mean(vals))} |")

failed = [r for r in runs if r.get("status") == "failed"]
out += ["", f"### Failed runs ({len(failed)} of {len(runs)})", ""]
for r in failed:
  what = r.get("metric_component") or method_name(r)
  error = (r.get("error") or "").strip().splitlines()
  out.append(f"- `{r['run_id']}` ({r['step']} {what}, exit code {r.get('exit_code', '?')})"
             + (f": `{error[-1][:200]}`" if error else ""))

print("\n".join(out))
