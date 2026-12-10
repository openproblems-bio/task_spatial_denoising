# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib", "pandas", "pyyaml"]
# ///
"""Draw a leaderboard of a benchmark run, in the style of the OpenProblems task leaderboards.

    uv run scripts/run_benchmark/plot_leaderboard.py <scores.tsv> <output_dir> [--title ...]

`scores.tsv` is the table written by summarize_results.py (dataset_id, method, metric_id, value).
Scores are scaled per dataset and metric (metrics that are minimised are flipped first), piecewise
between three controls: shuffled profiles at 0, no denoising at `--anchor` (default 0.5) and the
held-out counts (perfect denoising) at 1, linear in between and clipped to [0, 1]. A method below
the anchor is worse than no denoising; a line on each bar marks it. Shuffled profiles are far worse than any method, so scaling
between the worst and best control (as on the OpenProblems website, `--anchor 0`) squeezes the
methods together. When the held-out counts are not clearly better than no denoising (less than 5%
of the distance from no denoising to shuffled; for marker leakage and own-marker retention on data
without simulated spillover, where real spillover is in both halves of the split), improvements
are scaled over the same distance as harms, mirrored, and the held-out counts get no score there
(n/a): they are no positive control for it. For marker leakage and own-marker retention on data
without simulated spillover this is always so; otherwise the 5% rule decides.
A method's score for a metric is the mean over datasets, its score for an assay the mean over the
metrics and datasets of that assay, and its overall score the mean over all metrics and datasets.
Datasets run with simulated spillover (`<id>_spillover20`) are left out of those and shown in a
group of their own: the overall score and marker leakage on them, scaled the same way.
Writes leaderboard.png, leaderboard.svg and leaderboard.tsv to the output directory.
"""

import argparse
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]

# the metrics that rank methods (others in the table are left out), in display order
# (molecular cross-validation twice, per cell and pooled over 15 neighbours, so that its variants
# don't outweigh the other questions)
RANKED = [
  "mcv_poisson", "mcv_knn15_poisson_rel",
  "spatial_contrast_pearson", "within_type_contrast_pearson",
  "marker_leakage_rel", "own_marker_retention_rel",
]
# short column labels
SHORT = {
  "mcv_poisson": "MCV Poisson", "mcv_sqrt_mse": "MCV sqrt MSE", "mcv_knn5_poisson_rel": "MCV, 5 neighbours",
  "mcv_knn15_poisson_rel": "MCV, 15 neighbours", "spatial_contrast_pearson": "Spatial contrast",
  "within_type_contrast_pearson": "Within-type contrast", "marker_leakage_rel": "Marker leakage",
  "own_marker_retention_rel": "Own-marker retention",
}
CONTROLS = ["perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising"]
# assay of the datasets hosted by OpenProblems; crops take theirs from crop_datasets.yaml
HOSTED = {
  "mouse_brain_coronal": "Visium", "spatialsimbench_mobnew": "Visium", "mouse_brain_xenium": "Xenium",
  "vannan2025": "Xenium", "slidetags_human_cortex": "Slide-tags", "whole_brain_atlas_test": "MERFISH",
}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("scores")
parser.add_argument("output_dir")
parser.add_argument("--title", default="Spatial denoising: test benchmark")
parser.add_argument("--anchor", type=float, default=0.5,
                    help="Scaled score of no denoising (0: scale between the worst and best control instead)")
args = parser.parse_args()
out = Path(args.output_dir)
out.mkdir(parents=True, exist_ok=True)

# metric labels and directions from the metric configs
metric_info = {}
for cfg in (ROOT / "src" / "metrics").glob("*/config.vsh.yaml"):
  for m in yaml.safe_load(cfg.read_text()).get("info", {}).get("metrics", []):
    metric_info[m["name"]] = {"label": m.get("label", m["name"]), "maximize": m.get("maximize", True)}

assays = dict(HOSTED)
crops = yaml.safe_load((ROOT / "scripts" / "create_test_resources" / "crop_datasets.yaml").read_text())
for spec in crops["datasets"]:
  assays[spec["id"]] = spec.get("assay", spec["id"])


def assay_of(dataset_id):
  dataset_id = re.sub(r"_spillover\d+$", "", dataset_id)
  for prefix in sorted(assays, key=len, reverse=True):
    if dataset_id == prefix or dataset_id.startswith(prefix):
      return assays[prefix]
  return "other"


scores = pd.read_csv(args.scores, sep="\t")
metrics = [m for m in RANKED if m in set(scores["metric_id"])]
scores = scores[scores["metric_id"].isin(metrics)].copy()
scores["value"] = pd.to_numeric(scores["value"], errors="coerce")

CLEAR = 0.05  # the held-out counts count as better than no denoising if at least this share of nd - shuffled
# metrics for which the held-out counts are no positive control on data without simulated spillover
# (real spillover is in both halves of the split)
NO_POSITIVE_CONTROL = {"marker_leakage_rel", "own_marker_retention_rel"}


def scale(values, methods, anchor, no_positive=False):
  """Scaled scores of one dataset and metric (see the docstring); None if the controls don't allow it."""
  by = dict(zip(methods, values))
  controls = values[methods.isin(CONTROLS)].dropna()
  if len(controls) < 2 or controls.max() == controls.min():
    return None
  if anchor <= 0 or any(pd.isna(by.get(c)) for c in ["no_denoising", "shuffled_denoising", "perfect_denoising"]):
    return ((values - controls.min()) / (controls.max() - controls.min())).clip(0, 1)
  nd, sh, pf = by["no_denoising"], by["shuffled_denoising"], by["perfect_denoising"]
  harm = nd - sh
  if harm <= 0:  # shuffled no worse than no denoising: fall back to the worst control
    harm = nd - controls.min()
  if harm <= 0:
    return None
  positive = not no_positive and pf - nd >= CLEAR * harm
  gain = pf - nd if positive else harm
  below = anchor * (1 - (nd - values) / harm)
  above = anchor + (1 - anchor) * (values - nd) / gain
  result = pd.Series(np.where(values >= nd, above, below), index=values.index).clip(0, 1)
  if not positive:  # the held-out counts are no positive control here: leave their score out
    result[methods == "perfect_denoising"] = np.nan
  return result


scaled = []
for (dataset, metric), group in scores.groupby(["dataset_id", "metric_id"]):
  values = group["value"] if metric_info.get(metric, {}).get("maximize", True) else -group["value"]
  clean = not re.search(r"_spillover\d+$", dataset)
  result = scale(values, group["method"], args.anchor, no_positive=clean and metric in NO_POSITIVE_CONTROL)
  if result is None:
    continue
  scaled.append(group.assign(scaled=result))
scaled = pd.concat(scaled)
is_spill = scaled["dataset_id"].str.contains(r"_spillover\d+$")
spill, scaled = scaled[is_spill], scaled[~is_spill]
scaled["assay"] = scaled["dataset_id"].map(assay_of)
n_datasets = scaled["dataset_id"].nunique()

overall = scaled.groupby("method")["scaled"].mean()
by_metric = scaled.groupby(["method", "metric_id"])["scaled"].mean().unstack()[metrics]
by_assay = scaled.groupby(["method", "assay"])["scaled"].mean().unstack()
assay_order = scaled.groupby("assay")["dataset_id"].nunique().sort_values(ascending=False).index.tolist()
by_assay = by_assay[assay_order]

methods = [m for m in overall.sort_values(ascending=False).index if m not in CONTROLS]
controls = [m for m in CONTROLS if m in overall.index]
rows = methods + controls
# with simulated spillover: the overall score and marker leakage on those datasets
spill_cols = {}
if len(spill):
  spill_cols["spillover: overall"] = spill.groupby("method")["scaled"].mean()
  leak = spill[spill["metric_id"] == "marker_leakage_rel"]
  if len(leak):
    spill_cols["spillover: marker_leakage_rel"] = leak.groupby("method")["scaled"].mean()
n_spill = spill["dataset_id"].nunique()
table = pd.concat([overall.rename("overall"), by_metric, by_assay.add_prefix("assay: "),
                   pd.DataFrame(spill_cols)], axis=1).loc[rows]
table.round(4).to_csv(out / "leaderboard.tsv", sep="\t")

# --- the figure -----------------------------------------------------------------------------------
# x in inches, y in rows; circles are drawn with scatter so that they stay round
ROW_IN = 0.34
value_cols = list(metrics) + [f"assay: {a}" for a in assay_order] + list(spill_cols)
n_value_cols = len(value_cols)
name_x, bar_x, bar_w = 0.1, 2.6, 1.1
# a small gap between the column groups
group_of = [0] * len(metrics) + [1] * len(assay_order) + [2] * len(spill_cols)
col_x = [bar_x + bar_w + 0.75 + 0.55 * i + 0.25 * g for i, g in enumerate(group_of)]
fig_w = col_x[-1] + 1.4  # room for the last rotated header
top, bottom = 5.7, 1.6  # rows above the first method (title, headers) and below the last (legend)
gap = 0.5
n_rows = len(rows) + gap
fig_h = ROW_IN * (top + n_rows + bottom)
fig = plt.figure(figsize=(fig_w, fig_h))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, fig_w)
ax.set_ylim(n_rows + bottom - 0.5, -top - 0.5)
ax.axis("off")
metric_cmap, assay_cmap, spill_cmap = plt.get_cmap("Blues"), plt.get_cmap("Greens"), plt.get_cmap("Oranges")
cmaps = [metric_cmap, assay_cmap, spill_cmap]
points_per_row = ROW_IN * 72

for i, method in enumerate(rows):
  is_control = method in controls
  y = i + (gap if is_control else 0)
  if i % 2 == 0:
    ax.add_patch(plt.Rectangle((0, y - 0.5), fig_w, 1, color="#f3f3f3", zorder=0, lw=0))
  ax.text(name_x, y, method.replace("_", " "), va="center", ha="left", fontsize=9,
          color="#777777" if is_control else "#111111", style="italic" if is_control else "normal")
  value = table.loc[method, "overall"]
  ax.add_patch(plt.Rectangle((bar_x, y - 0.3), bar_w, 0.6, color="#e4e4e4", lw=0, zorder=1))
  ax.add_patch(plt.Rectangle((bar_x, y - 0.3), bar_w * value, 0.6, color="#9a9a9a" if is_control else "#4a4a4a", lw=0, zorder=2))
  ax.text(bar_x + bar_w + 0.06, y, f"{value:.2f}", va="center", ha="left", fontsize=7.5, color="#333333")
  if args.anchor > 0:  # no denoising
    ax.plot([bar_x + bar_w * args.anchor] * 2, [y - 0.38, y + 0.38], color="#c0392b", lw=1, zorder=3)
  for j, column in enumerate(value_cols):
    value = table.loc[method, column]
    if pd.isna(value):
      ax.text(col_x[j], y, "n/a", ha="center", va="center", fontsize=6, color="#999999")
      continue
    cmap = cmaps[group_of[j]]
    diameter = points_per_row * (0.2 + 0.65 * value)
    ax.scatter([col_x[j]], [y], s=diameter ** 2, color=cmap(0.25 + 0.75 * value), lw=0, zorder=3)

# column headers
header_y = -0.75
ax.text(name_x, header_y, "Method", fontsize=9, fontweight="bold", va="bottom")
ax.text(bar_x, header_y, "Overall", fontsize=9, fontweight="bold", va="bottom")
labels = [SHORT.get(m, metric_info.get(m, {}).get("label", m)) for m in metrics]
labels += [f"{a} ({scaled.loc[scaled['assay'] == a, 'dataset_id'].nunique()})" for a in assay_order]
labels += ["Overall" if c == "spillover: overall" else "Marker leakage" for c in spill_cols]
for j, label in enumerate(labels):
  ax.text(col_x[j] - 0.05, header_y, label, rotation=45, fontsize=8, ha="left", va="bottom", rotation_mode="anchor")
ax.text(name_x, -top + 0.2, args.title, fontsize=12, fontweight="bold", va="center")
ax.text(name_x, -top + 0.85, f"{n_datasets} datasets{f' (and {n_spill} with simulated spillover)' if n_spill else ''}, {len(methods)} methods. " + (
        f"Scores are scaled per dataset and metric: shuffled profiles 0, no denoising {args.anchor:g} (red line), "
        "held-out counts 1 (n/a where they are\nno better than no denoising: marker metrics without simulated spillover, where real spillover is in both halves)." if args.anchor > 0 else
        "Scores are scaled per dataset and metric between the controls (0 to 1) and averaged."),
        fontsize=8, color="#555555", va="center")

# column groups, below the table
legend_y = n_rows + 0.2
groups = [("Metrics", 0, len(metrics) - 1, metric_cmap(0.8)),
          ("Assays (number of datasets)", len(metrics), len(metrics) + len(assay_order) - 1, assay_cmap(0.8))]
if spill_cols:
  groups.append((f"20% simulated spillover ({n_spill})", len(metrics) + len(assay_order), n_value_cols - 1, spill_cmap(0.8)))
for label, first, last, color in groups:
  ax.plot([col_x[first] - 0.2, col_x[last] + 0.2], [legend_y, legend_y], color=color, lw=3, solid_capstyle="butt")
  ax.text(col_x[first] - 0.2, legend_y + 0.55, label, fontsize=8, color=color, va="center")

fig.savefig(out / "leaderboard.png", dpi=200)
fig.savefig(out / "leaderboard.svg")
print(table.round(3).to_string())
