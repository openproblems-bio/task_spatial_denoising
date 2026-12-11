# Proseg

Proseg (**pro**babilistic **seg**mentation) segments cells from the positions of their molecules.
Its expected counts per cell are used here as denoised counts: molecules it moves to a neighbour or
to the background are removed from a cell, molecules it moves into a cell are added.

## Model

Space is divided into voxels; each voxel belongs to one cell or to none. The molecules of gene $g$
in cell $c$ are Poisson with rate

$$
x_{cg} \sim \mathrm{Poisson}\left(v_c \, s_c \, \lambda_{cg}\right), \qquad
\lambda_{cg} = \sum_{h=1}^{H} \phi_{ch} \, \theta_{hg}, \qquad
\phi_{ch} \sim \mathrm{Gamma}\left(r_{kh}, \beta_{kh}\right) \text{ for the cell's component } k = z_c,
$$

where $v_c$ is the cell's volume (number of voxels), $s_c$ a scale factor per cell, $\theta$ the
loadings of $H = 200$ latent factors on the genes (in Proseg 3; earlier versions modelled the genes
directly), and the components $z_c$ form a mixture with `ncomponents` components (10), so that
$x_{cg}$ is marginally a negative binomial mixture. Molecules not in any cell come from a
background rate $\lambda_{0g}$ per gene. Each molecule can also have moved (diffused) from where it
was made: with probability $p_\text{diff}$ (0.2) its true position is drawn around the observed one
with a wide standard deviation, otherwise with a narrow one.

A Metropolis-Hastings sampler alternates between the cell shapes (moving voxels between
neighbouring cells, with a prior that keeps cells compact and close to the prior segmentation)
and the parameters and assignments of the molecules. The expected count of cell $c$ and gene $g$
is the mean over the last $S$ recorded samples:

$$
\hat{x}_{cg} = \frac{1}{S} \sum_{s=1}^{S} x_{cg}^{(s)} .
$$

## In this benchmark

- **Input.** The training molecules (`uns['transcripts']` of the training data: cell, gene, x, y),
  written as a table for Proseg. Only training molecules are in it (the held-out ones are split off
  by `process_dataset`), and on spillover datasets the molecules carry their reassigned cells.
  Molecules outside cells are given as unassigned.
- **Prior segmentation.** Each molecule's cell (`--use-cell-initialization`), so Proseg starts from
  the dataset's cells and its output cells are the input cells (`original_cell_id`).
- **Mapping back.** Expected counts (`--output-expected-counts`) replace the training counts of the
  cells and genes Proseg returns. Cells Proseg drops (no molecules left) and genes without molecule
  positions keep their training counts; the numbers are logged. Training counts without a molecule
  position (a few at the edge of a crop) are not in Proseg's counts.
- **Datasets.** Only datasets with molecule positions: the Xenium kidney, breast cancer, lung cancer
  and mouse brain coronal crops, the CosMx colorectal cancer sections but 120, and the hosted Xenium
  test datasets (see `docs/dataset_provenance.md`). On all others, the training counts are returned unchanged, as `no_denoising`.
- **Coordinates.** Proseg works in microns. If the median distance between neighbouring cell
  centres is between 3 and 40, the coordinates are taken as microns; otherwise they are scaled so
  that it is 10 µm (`--coordinate_scale` sets the factor).

## Parameters

| Parameter | Value | Proseg default | Why |
|---|---|---|---|
| `--samples` | 200 | 200 | the defaults take about 2 min on a crop of 1,500 Xenium kidney cells (8 threads); halving all three saved 40% of the time but fit the held-out counts less well |
| `--burnin_samples` | 200 | 200 | as above |
| `--recorded_samples` | 100 | 100 | as above |
| `--voxel_layers` | 1 | 4 | the training molecules have no z coordinate |
| voxel sizes, diffusion, compactness, components | Proseg's defaults | | |

## Caveats

- Proseg is a segmentation method, not a denoiser. It changes which molecules belong to a cell, but
  does not smooth expression, so it cannot help with sampling noise; it addresses segmentation
  errors (the spillover datasets).
- It can add counts to a cell (molecules from outside cells, or from neighbours), so its output is
  not a thinning of the training counts.
- The run is stochastic (no seed option); results differ slightly from run to run.
- On datasets without molecule positions it is the same as `no_denoising`, which should be kept in
  mind when reading the leaderboards.

## On the Xenium kidney crop

1,481 cells, 403 genes, 296,153 training counts, 85,044 training molecules outside cells; Proseg
3.2.0 with the parameters above, 8 threads.

| | clean | 20% spillover |
|---|---|---|
| Proseg runtime | 121 s | 92 s |
| cells dropped (keep training counts) | 0 | 0 |
| training counts removed | 13.3% | 14.5% |
| counts added (mostly molecules from outside cells) | 20.1% | 21.4% |
| per-cell ratio of expected to training counts, median (5% to 95%) | 1.02 (0.70 to 1.89) | 1.01 (0.74 to 1.83) |
| Poisson loss per cell against the held-out counts (profiles scaled to the held-out depth), Proseg / training counts | 40.9 / 47.5 | 43.0 / 50.6 |

## Reference

Jones, D.C., Elz, A.E., Hadadianpour, A. et al. Cell simulation as cell segmentation.
Nature Methods (2025). https://doi.org/10.1038/s41592-025-02697-0

Code: https://github.com/dcjones/proseg (version 3.2.0).
