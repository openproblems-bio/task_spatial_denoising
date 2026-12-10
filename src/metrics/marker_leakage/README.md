# Marker leakage

Whether a method removes other cell types' marker expression from cells at a boundary with
another type (spillover), without removing the cell's own markers. Molecules assigned to the
wrong cell are in both halves of the molecular cross-validation split, so the MCV metrics cannot
see their removal. This metric looks at it directly. Marker genes are chosen from the spatial data
itself, as no single-cell reference is available.

## How it is computed

1. **Cell types** are `obs['cell_type']` of the solution (see
   [Parameters](#parameters-in-this-benchmark)). Types with fewer than 20 observations get no
   markers.
2. **Markers.** On all observed counts $o = x^\text{train} + y$, the expression share of gene $j$
   in observation $i$ is $p_{ij} = o_{ij} / \sum_g o_{ig}$. Let $\bar p_{tj}$ be its mean over the
   observations of type $t$. Gene $j$ is a marker of type $t$ if

   $$\bar p_{tj} \ge 3 \max_{u \ne t} \bar p_{uj}, \qquad \bar p_{tj} \gt 0,$$

   and it is detected ($o_{ij} \gt 0$) in at least 10% of the observations of type $t$. $M_t$ is the
   set of markers of type $t$ and $M$ the union over all types.
3. **Boundary observations** $B$ have at least one observation of another type among their 6
   nearest spatial neighbours. Only those of a type with markers are scored.
4. For a boundary observation $i$ of type $t$ and a matrix $x$ on the scale of the training counts:

   $$f_i(x) = \frac{\sum_{j \in M \setminus M_t} x_{ij}}{\sum_g x_{ig}}, \qquad a_i(x) = \sum_{j \in M_t} x_{ij}$$

   The foreign markers are a share, so that scaling a cell down does not count as removing them.
   The own markers are an amount, so that removing other genes (which raises every share) does not
   count as keeping them. $F(x)$ and $A(x)$ are their means over the scored observations.
5. With $\hat x$ the prediction (negative values set to 0, not rescaled) and $x^\text{train}$ the
   training counts (no denoising):

   $$\text{marker leakage rel} = 1 - \frac{F(\hat x)}{F(x^\text{train})}, \qquad \text{own marker retention rel} = \frac{A(\hat x)}{A(x^\text{train})} - 1$$

- `marker_leakage_rel`: higher is better, at most 1. 0 is no change, 1 removes all foreign-marker
  expression, negative adds it (for example by averaging over neighbours of another type).
- `own_marker_retention_rel`: 0 keeps the cell's own markers, negative removes them, positive
  adds to them. The config declares it as higher is better (`maximize: true`), but 0 is the
  target: a positive value means own-marker expression was inflated.
- If fewer than two types have markers, or the training counts have no foreign or no own markers
  on the boundary, both scores are 0.

**On the leaderboard** (`scripts/run_benchmark/score_boards.py`), the truth is each boundary
cell's held-out counts, compared cell by cell, not the mean over cells of the training counts:

- Markers are chosen from the training counts before any simulated spillover plus the held-out
  counts (`train_counts_original + counts`). The component uses the training counts the methods
  saw, which on spillover datasets already contain the simulated spillover.
- The truth is $\tilde y = y T_\text{train} / T_\text{test}$, the held-out counts on the scale
  of the training counts. The distances are

  $$d_f = \frac{1}{\lvert C \rvert} \sum_{i \in C} \left( f_i(\hat x) - f_i(\tilde y) \right)^2, \qquad d_a = \frac{1}{\lvert C \rvert} \sum_{i \in C} \left( a_i(\hat x) - a_i(\tilde y) \right)^2$$

  over the scored cells $C$ (for $d_f$, cells whose prediction has a total of 0 are left out).
- Both are scaled per dataset with the controls (shuffled 0, no denoising 0.5, held-out counts
  1). The sign of the mean difference colours the leaderboard: blue below the held-out counts
  (markers removed), orange above (leakage added, own markers inflated).

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| Neighbours for the boundary | 6 | the first ring on a hexagonal Visium grid, and a cell's direct neighbours in imaging data |
| Fold over every other type | 3 | resolVI's cutoffs (detected in more than 5% of one type and less than 1% of every other, in a single-cell reference) find almost no markers in spatial data, where spillover makes markers detectable in neighbouring cells and panels are small |
| Detection in own type | at least 10% | keeps markers that are expressed often enough to be measured per cell |
| Smallest type | 20 observations | stable mean shares |

Cell types come from `process_dataset`: the dataset's labels (`--obs_cell_type`) if every
observation has one, otherwise 8 k-means clusters of the observed counts
(`--n_cell_type_clusters`). `uns['cell_type_source']` of the solution says which.

## Caveats

- Removing all expression also scores high on `marker_leakage_rel`. Read it with
  `own_marker_retention_rel` and the MCV metrics.
- On spot data (Visium, Stereo-seq bins), a spot at a domain boundary holds cells of both domains.
  Foreign markers there are partly real. Spots often mix types so much that fewer than two types
  have markers, and the scores are 0.
- With clusters instead of labels, the markers are those of clusters, which can be spatial
  domains rather than cell types.
- Both quantities depend on how sparse the output is. A method that sets small values to zero
  changes the shares of all genes. resolVI's scores here are affected by this.
- Markers are chosen on the observed counts, which contain the real spillover. It weakens the fold
  criterion, so leaky markers are less likely to be chosen.
- Real spillover is in the training and the held-out counts. In the component, removing it scores
  as an improvement. On the leaderboard, it moves the prediction away from the held-out counts and
  costs score. Simulated spillover (training counts only) is what the leaderboard can reward.
- Small crops have few boundary cells per type, and few types reach 20 observations.

## Reference

Inspired by the double-positive metrics of resolVI, without its single-cell reference and with
expression shares instead of counts of double-positive cells, as predictions are continuous:

Ergen, C., Yosef, N. ResolVI: addressing noise and bias in spatial transcriptomics. *Nature
Methods* 23, 2003–2014 (2026). [doi:10.1038/s41592-026-03212-9](https://doi.org/10.1038/s41592-026-03212-9).
Preprint: *bioRxiv* (2025), [doi:10.1101/2025.01.20.634005](https://doi.org/10.1101/2025.01.20.634005).

The simulated spillover of `process_dataset` follows SpotClean's model of spot swapping, with most
molecules going to the closest neighbours:

Ni, Z., Prasad, A., Chen, S., Halberg, R. B., Arkin, L. M., Drolet, B. A., Newton, M. A.,
Kendziorski, C. SpotClean adjusts for spot swapping in spatial transcriptomics data. *Nature
Communications* 13, 2971 (2022). [doi:10.1038/s41467-022-30587-y](https://doi.org/10.1038/s41467-022-30587-y)
