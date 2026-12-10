# No denoising

Baseline control. It returns the training counts unchanged, as the denoised values. Its scores
are what a user gets without any denoising.

## What it outputs

`layers['denoised']` is `layers['counts']` of the training data, as floating-point numbers. On
datasets with simulated spillover, these are the training counts after the spillover.

## Why it is a reference point

A denoising method should predict the held-out molecules better than the noisy training counts
do. Every method is judged against this control.

- The `_rel` metrics (`mcv_knn*_rel`, `spatial_contrast_mse_rel`, `within_type_contrast_mse_rel`,
  `marker_leakage_rel`, `own_marker_retention_rel`) are relative to no denoising. They compute it
  from `layers['train_counts']` of the solution, which holds the same counts, so this control
  scores 0 on them.
- On the leaderboard (`scripts/run_benchmark/score_boards.py`), each metric is a distance $d$ to
  its ideal. Per dataset and metric, no denoising is fixed at 0.5, shuffled profiles at 0 and the
  ideal (the held-out counts) at 1, piecewise linear in the distance:

  $$\text{score} = 1 - \frac{d}{2 d_\text{nd}} \quad \text{if } d \le d_\text{nd}, \qquad \text{score} = \frac{1}{2} \left( 1 - \frac{d - d_\text{nd}}{d_\text{sh} - d_\text{nd}} \right) \quad \text{otherwise,}$$

  clipped to $[0, 1]$, with $d_\text{nd}$ and $d_\text{sh}$ the distances of no denoising and of
  shuffled profiles. If no denoising is closer to the ideal than 5% of $d_\text{sh}$, that 5% is
  used as $d_\text{nd}$. The red line on the leaderboard marks 0.5.
- A method that scores below 0.5 does worse than leaving the data alone.
