# DenoIST

Denoising Image-based Spatial Transcriptomics. DenoIST looks for counts in a cell that are more
likely contamination (from neighbouring cells or background) than the cell's own expression, and
sets them to 0. All other counts are kept as observed. It is built for imaging data with a cell
segmentation (Xenium, CosMx, MERFISH), but runs on any data with coordinates.

## How it works

1. Gene cap. In the benchmark runs only the genes with the most training counts are used (see
   below). The other genes keep their training counts.
2. Radius. The neighbourhood radius $r$ is `distance_nn` times the median distance from an
   observation to its nearest neighbour, so it adapts to the assay and the units of the
   coordinates. `distance` sets it directly instead (the paper uses 50 µm).
3. Molecule positions. DenoIST estimates the background from the positions of single molecules.
   For datasets with molecule positions, the training data has them in `uns['transcripts']`:
   the training molecules of each cell, plus a random share (the training fraction) of the
   molecules outside cells, all of quality value 20 or more. `process_dataset` takes them from
   the points of `dataset.spatialdata.zarr`; no held-out molecule is included. Counts without a
   position (for example at the edge of a crop), and all counts of datasets without molecule
   positions, are placed at the centroid of their cell.
4. Background. The molecules are binned in hexagons (`nbins` = 200 along x). A mixture of two
   Gaussians on the bin totals picks out the emptier bins. Their density of gene $j$ per unit
   area, times $\pi r^2$ and rounded up (at least 1), is the background $b_j$.
5. Offset. For cell $i$ and gene $j$, the offset (the exposure that scales the Poisson rates) is

   $$s_{ij} = c_{ij} + \sum_{n : d(i,n) \le r} c_{nj} + b_j ,$$

   the cell's own count, the counts of the cells within $r$, and the background.
6. Mixture. For each cell, the genes with $s_{ij} \gt 0$ are fitted by EM with a two-component
   Poisson mixture across genes:

   $$c_{ij} \sim \pi_i \ \text{Pois}\left(\lambda_{1i} s_{ij}\right) + (1 - \pi_i) \ \text{Pois}\left(\lambda_{2i} s_{ij}\right).$$

   The first component starts at the higher rate (the cell's own expression), the second at half
   of it (contamination). The best of `n_inits` random starts of $\pi_i$ is kept.
7. A count is kept if its posterior probability of the first component is at least 0.6, and set
   to 0 otherwise. If a cell would lose all its counts, or the two rates are nearly the same (less than 0.01 apart), the cell is
   kept unchanged.

The random seed is fixed (`set.seed(0)`), and cells are fitted in parallel on all CPU cores.

## Parameters in this benchmark

`scripts/run_benchmark/ci_paramsets.yaml` replaces the variants in `config.vsh.yaml`:

| Variant | Parameters | Why |
|---|---|---|
| `denoist_top_genes` | `max_genes: 2000`, `max_genes_transcriptome: 1000`, `n_inits: 1`, radius 5 spacings | DenoIST with all genes took one to two hours per test dataset. 2,000 genes covers all genes of imaging panels but Xenium Prime 5K; whole-transcriptome data (more than 10,000 genes) gets 1,000 (500 in the runs on the boards in `results/`), as DenoIST changes little there |
| `denoist_radius_1nn_top_genes` | the same, with `distance_nn: 1.05` | on a Visium grid a radius of 5 spacings takes in about 90 spots and DenoIST removes nothing; 1.05 takes in only the first ring of 6 |

Both use the molecule positions where the dataset has them (`use_transcripts: true`). The variants
in `config.vsh.yaml`, for runs without the parameter file, use all genes and 10 starts:

| Variant | Parameters |
|---|---|
| `denoist` | `use_transcripts: true` |
| `denoist_centroids` | `use_transcripts: false`: every molecule at its cell's centroid. It differs from `denoist` only on datasets with molecule positions |
| `denoist_radius_1nn` | `distance_nn: 1.05` |

Other defaults: `posterior_cutoff` 0.6, `nbins` 200 (DenoIST's defaults).

## Caveats

- Gene cap: the genes outside the cap keep their training counts.
- Only removes counts. It never adds expression, so it cannot fill in dropouts. Totals per cell go
  down.
- Without molecule positions, the background comes from centroids. The emptiest bins then hold
  few cells instead of free molecules, and the estimate is coarser.
- On spot data each spot already mixes several cells. On a Visium grid, with the default radius
  the offset is so large that DenoIST removes nothing: the output is the input. The `radius_1nn`
  variants are for this case.
- Molecular cross-validation cannot see spillover that is in both halves of the split, so it
  penalises the counts DenoIST removes (see the main [README](../../../README.md#open-questions)).
  `marker_leakage_rel` and the runs with simulated spillover show the effect better.
- DenoIST keeps a cell's counts when its fit fails, without an error. With some random seeds its
  background model fails for every cell, and the output is the input (CosMx section 221 with
  seed 0). The wrapper logs the number of failed cells and retries with seeds 1 to 3 when more
  than half failed.
- CPU only (`midtime`, `highmem`, `midcpu`). Run time grows with genes times cells.

## Reference

Kwok, A. W. C., Vannan, A., Banovich, N. E., Kropski, J. A., Shim, H., McCarthy, D. J. Denoising
image-based spatial transcriptomics data with DenoIST. *bioRxiv* (2025).
[doi:10.1101/2025.11.13.688387](https://doi.org/10.1101/2025.11.13.688387)

- Code: [aaronkwc/DenoIST](https://github.com/aaronkwc/DenoIST) (R, installed from the `master`
  branch).
- [resolVI](../resolvi/README.md) also models contamination from neighbours, but redistributes
  counts between genes instead of removing them.
