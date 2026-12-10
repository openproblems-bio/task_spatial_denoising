# Observed counts

Positive control. It returns all observed counts of each cell or spot, training plus held-out,
rescaled to the scale of the training counts. It is less trivial than `perfect_denoising`.

## What it outputs

$$\hat x = \left( x^\text{train} + y \right) \frac{T_\text{train}}{T_\text{train} + T_\text{test}}$$

with $x^\text{train}$ the training counts, $y$ the held-out counts and $T$ their totals. On
datasets with simulated spillover, the training counts include the spillover.

## Why it is a reference point

- It contains the held-out molecules, so it should beat any method that only sees the training
  data. But it is not a copy of them: about 90% of it is the training counts, with their own
  noise.
- The gap between it and `perfect_denoising` shows how much of the ceiling comes from copying the
  held-out noise exactly, rather than from knowing the cell's expression.
- Like `perfect_denoising`, it shares noise with the held-out counts. The noise correction of the
  contrast metrics overshoots for it, so they clip its scores to their range.
- It is not used to scale scores. On the leaderboard (`scripts/run_benchmark/score_boards.py`) it
  is shown in the list of controls, scaled like a method.
