# Replicate-informed held-out target (experimental)

Status: experimental. Not used by the default split, metrics or leaderboards.

## Idea

The default truth is each cell's held-out molecules (binomial 10% split). They are unbiased but very
noisy: a CosMx cell has about 80 held-out counts over 2,000 genes. Some datasets have several
sections of the same tissue (CosMx colorectal, MERFISH mouse brain, the glioblastoma samples, the
spamosaic tonsil and lymph node sections). This option uses the other sections to make a less noisy
per-cell target. It is still not ground truth: it adds outside information, and with it a bias.

## Construction

1. Prior from the other sections (`replicate_prior` in `src/utils/spatial_mcv.py`). Pool the cells of
   the other sections. For cell type t and gene j, with n_i the counts of cell i:
   * mean share: m_tj = (sum_i x_ij + a p_j) / (sum_i n_i + a), with p_j the gene's share in all
     cells and a the median n_i (one pseudo-cell, so unseen genes keep a small mean);
   * overdispersion beyond Poisson (method of moments, x_ij ~ NB(n_i m_tj, phi_tj)):
     phi_tj = sum_i ((x_ij - n_i m_tj)^2 - n_i m_tj) / sum_i (n_i m_tj)^2, clipped to [0.01, 100].
     Where the type has fewer than 20 counts of the gene, the type's median phi is used.
     Differences between sections count as overdispersion, as they should for a new section.
   Types with fewer than 20 cells in the other sections get no prior.
2. Target (`replicate_heldout_target`). For cell i of type t, the prior mean of its held-out count is
   mu_ij = d_i m_tj, with d_i the cell's held-out depth. A gamma prior for the rate (mean mu_ij,
   overdispersion phi_tj) and Poisson held-out counts y_ij give the posterior mean

       T_ij = w_ij y_ij + (1 - w_ij) mu_ij,   w_ij = mu_ij phi_tj / (1 + mu_ij phi_tj).

   Cells keep their own counts where the type varies a lot between cells or the gene is well
   covered, and move toward the type's mean elsewhere. The noise variance used by the contrast
   metrics is w_ij^2 T_ij. Cells and genes without a prior keep their counts.

The training counts and the held-out counts do not change. Only the solution gets the prior
(`varm['replicate_mean']`, `varm['replicate_overdispersion']`, `uns['replicate_cell_types']`,
`uns['replicate_sections']`), so the same benchmark run gives both boards. It needs cell type
labels shared by the sections (not clusters).

## Use

* Processor: `--replicates <other section 1>;<other section 2>;...` (common datasets with
  `obs['cell_type']`).
* `run_test_local.sh`: `REPLICATE_PRIOR=1` gives each crop in `REPLICATE_GROUPS` the other crops of
  its group. The Stereo-seq mouse embryo crops are time points, not replicates, and are not in the
  default groups.
* Scoring: `uv run scripts/run_benchmark/score_boards.py <run dir> <out dir> --heldout-target replicate`
  (or `HELDOUT_TARGET=replicate`)
  scores only the datasets with a prior, with the target as the ideal (`replicate_target`) and the
  held-out counts as a control. `scripts/run_benchmark/compare_boards.py <board A> <board B>` compares
  the method rankings of two boards.

## Evaluation (2026-12-10)

Predictions of the `more-boards` run (1,500-cell crops, seed 123) on CosMx colorectal 120 and 232
(prior from the other 5 sections) and MERFISH mouse brain 036 (prior from 039 and 041), with and
without 20% spillover. The processor reproduces that run's split exactly, so the predictions are
valid for it. A pseudo-method `replicate_prior` (training depth times the type's mean share in the
other sections, using the true labels) was added to test for the bias.

Share of the held-out counts kept by the target (count-weighted mean of w): 0.12 (CosMx 120),
0.08 (CosMx 232), 0.17 (MERFISH). The target is mostly the type's mean.

Controls, mean scaled score over the 6 metrics, reconstruction board (default / replicate):

| control | default | replicate |
|---|---|---|
| ideal (held-out counts / replicate target) | 1.00 | 1.00 |
| observed counts | 0.81 | 0.56 |
| no denoising | 0.50 | 0.52 |
| held-out counts | 1.00 | 0.39 |
| shuffled | 0.00 | 0.00 |
| `replicate_prior` (type mean x depth) | 0.36 | 0.72 |

Rank agreement of the methods (Spearman, controls and `replicate_prior` left out), reconstruction
board: overall 0.88; MCV Poisson 0.97, MCV 15 neighbours 0.94, marker leakage 0.81, own-marker
retention 0.82, spatial contrast 0.75 (per dataset 0.38 to 0.77), within-type contrast 0.74 (0.41 to 0.86).
The lowest agreement is on CosMx 232, the crop with the fewest counts (w 0.08).
Spillover board: overall 0.90, spatial contrast 0.89.

`replicate_prior` on spatial contrast: rank 18 to 20 of 22 on every dataset with the default target,
rank 1 on every dataset with the replicate target. On within-type contrast it stays last (0.01 and
0.04), as the prior has no contrast between cells of one type.

## Conclusion

The replicate target does not avoid the problem of the earlier NB split. Each cell's held-out
counts carry little information, so the posterior is mostly the type's mean, and a prediction of
the type's mean (with the true labels) jumps from near the bottom to the top on spatial contrast,
MCV and marker leakage. The within-type contrast is protected from that (the prior has no
contrast within a type), but its ranking also changes, mostly where the counts are fewest. This is general: outside
information about a type cannot say anything about a single cell beyond its type, so a cleaner
per-cell target from replicates must lean toward the type mean. Also, MCV with the raw held-out
counts already ranks predictions without bias (its expected value is minimised by the true rate);
a shrunk target only lowers the variance of the scores, which is already small on 1,500 cells.
Keep the default target. The replicate board can be shown as a sensitivity check of the
within-type contrast, not as a leaderboard.
