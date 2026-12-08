import json
import sys

import anndata as ad
import numpy as np

## VIASH START
par = {
  "input_solution": "resources_test/task_spatial_denoising/mouse_brain_xenium/solution.anndata.zarr",
  "input_prediction": "resources_test/task_spatial_denoising/mouse_brain_xenium/prediction.anndata.zarr",
  "output": "score.json",
}
meta = {"name": "double_positive", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

N_CLUSTERS = 8    # k-means clusters of the observed counts, as process_dataset makes without labels
SEED = 0
MAX_MARKERS = 3   # markers kept per cluster, the most enriched
FOLD = 3          # marker criteria, as in marker_leakage
MIN_DETECT = 0.1
MIN_CELLS = 20

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
pred = np.clip(check_prediction(solution, prediction), 0, None)
train = to_dense(solution.layers["train_counts"])
observed = train + to_dense(solution.layers["counts"])

# clusters are always inferred from the counts, even when the dataset has labels, so that the
# metric needs no annotation; they depend on the solution only, so are the same for every method
print(f">> {N_CLUSTERS} clusters of the observed counts", flush=True)
clusters = cluster_observations(observed, N_CLUSTERS, seed=SEED)
print(f"   sizes: {np.bincount(clusters).tolist()}", flush=True)

print(">> Markers", flush=True)
markers = select_markers(observed, clusters, FOLD, MIN_DETECT, MIN_CELLS, MAX_MARKERS)
genes, gene_types, pairs = marker_pairs(markers)
for t, m in markers.items():
  print(f"   cluster {t}: {', '.join(solution.var_names[m])}", flush=True)
print(f"   {len(pairs)} pairs of markers of different clusters", flush=True)

metric_values = [0.0, 0.0]
if len(markers) < 2:
  print(">> Fewer than two clusters with markers: the scores are 0", flush=True)
else:
  ref = double_positive_scores(train, genes, gene_types, clusters, pairs)
  defined = ~np.isnan(ref["double_positive"])
  dp_ref = ref["double_positive"][defined].mean() if defined.any() else 0.0
  own_ref = ref["own_positive"].mean()
  if dp_ref <= 0 or own_ref <= 0:
    print(">> No double positives (or no positives) in the training counts: the scores are 0", flush=True)
  else:
    res = double_positive_scores(pred, genes, gene_types, clusters, pairs)
    # a pair without positives in the prediction has no double positives
    dp = np.nan_to_num(res["double_positive"][defined], nan=0.0).mean()
    own = res["own_positive"].mean()
    print(f">> mean double-positive rate {dp:.4g} (no denoising {dp_ref:.4g}) over {defined.sum()} pairs, "
          f"marker-positive rate in own cluster {own:.4g} (no denoising {own_ref:.4g})", flush=True)
    metric_values = [1 - dp / dp_ref, own / own_ref - 1]

metric_ids = ["double_positive_rel", "marker_positive_retention_rel"]
print(dict(zip(metric_ids, metric_values)), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, metric_values), f, indent=2)
