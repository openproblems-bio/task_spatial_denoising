# Perfect denoising

Positive control. It returns the held-out counts, the target of every metric. No method can see
them, so its scores are an optimistic ceiling.

## What it outputs

The held-out counts $y$ rescaled to the scale of the training counts:

$$\hat x = y \frac{T_\text{train}}{T_\text{test}}$$

with $T_\text{train}$ and $T_\text{test}$ the total training and held-out counts of the dataset.
The metrics rescale a prediction by $T_\text{test} / T_\text{train}$, so they see the held-out
counts exactly.

## Why it is a reference point

- It shows the best value each metric can take on a dataset. `mcv_poisson` reaches its minimum
  for the dataset, and the Poisson deviance of `mcv_knn*_poisson_rel` is 0 (score 1).
  `mcv_sqrt_mse` stays above 0, because its target includes the noise of the held-out counts.
- It also matches its own sampling noise, which no method can do. The noise correction of the
  contrast metrics overshoots for it, so they clip its scores to their range.
- On the leaderboard (`scripts/run_benchmark/score_boards.py`), its MCV losses are the ideal: a
  method's distance is its loss minus that of this control. For the other metrics, the ideal is a
  distance of 0. This control scores 1 on the MCV metrics and the marker metrics by construction,
  and 1 or close to it on the contrast metrics. It is shown as "held-out counts".
- How far a method gets above no denoising (0.5) matters more than how close it gets to this
  control.
