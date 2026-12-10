# Shuffled denoising

Negative control. The training expression profiles are randomly reassigned to the cells or spots.

## What it outputs

The rows of the training counts, permuted with a fixed seed (`--seed`, default 0). Every output
profile is a real profile of the dataset, but of another, random observation. The overall
expression distribution and every gene's total stay the same. The link between a profile and its
observation, and the spatial structure, are lost.

## Why it is a reference point

- It shows the score of a prediction with realistic values but no information about the cell.
  The MCV losses are much worse than for no denoising. The contrast correlations are near 0.
  Boundary cells get random profiles, often of another type, so their foreign-marker share goes
  up.
- On the leaderboard (`scripts/run_benchmark/score_boards.py`), it is fixed at 0 for each dataset
  and metric, with no denoising at 0.5 and the held-out counts at 1. Scores below 0 are clipped.
  If the shuffled profiles' distance to the ideal is 0 on a dataset and metric, that metric is
  left out for that dataset.
- A method that scores near 0 on a metric does as badly as random profiles.

## Arguments

| Argument | Default | Description |
|---|---|---|
| `--seed` | 0 | Seed for the permutation. |
