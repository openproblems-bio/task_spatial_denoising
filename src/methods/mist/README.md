# MIST

Missing data Imputation for Spatially resolved Transcriptomics. MIST splits the tissue into
regions of neighbouring observations with similar expression, then fills in the zeros within each
region with a low-rank (rank minimisation) imputation. Non-zero values are kept as observed. It
uses the spatial coordinates.

## How it works

1. Genes. Only the `max_genes` genes with the most training counts are imputed. The other genes,
   and observations without counts, keep their training counts.
2. The counts of those genes are turned into counts per million (CPM) of their total $L_i$.
3. Similarity. As in MIST's own preprocessing: $\log_2(\text{CPM} + 1)$, the 90% most variable
   genes, scaling, PCA (10 components by default), and the Spearman correlation between
   observations in PCA space.
4. Neighbours. Observations within a radius $r$ of each other are linked. By default $r$ is 1.5
   times the median distance to the nearest neighbour, in the units of the coordinates.
5. Regions. MIST removes links between neighbours whose similarity is below a threshold
   $\varepsilon$, and takes connected groups as regions. It tries $\varepsilon$ = 0.80, 0.85, 0.90
   and 0.95 and keeps the one with the best score of its region objective. Observations outside
   any region larger than `min_region_size` are "isolated".
6. Imputation. For each region, `n_experts` experts each impute the region together with a
   share of the isolated observations and of the other regions (one fold each). Each expert runs
   a rank minimisation that targets, with $\Omega$ the non-zero entries of the CPM matrix $D$
   (rounded to two decimals),

   $$\min_X \ \lambda \lVert X \rVert_\ast + \lVert P_\Omega(D - X) \rVert_F ,$$

   by soft-thresholding singular values, with $\lambda$ decreased step by step from 0.7 times the
   largest observed value and negative values set to 0. The experts are averaged. Isolated observations
   get the average over the experts that included them.
7. Non-zero CPM values are put back as observed, and the result is converted back to counts:
   $\hat c_{ij} = \text{CPM}_{ij} L_i / 10^6$.

## Parameters in this benchmark

| Variant | Parameters | Why |
|---|---|---|
| `mist_2000_genes` | `max_genes: 2000`, `n_experts: 3` | With all genes MIST takes one to two hours per test dataset. 2,000 genes cover every gene of most imaging panels and 54 to 90% of the counts elsewhere. Three experts instead of the default five: the paramsets file gives no reason, but fewer experts take less time. |

- Set in `scripts/run_benchmark/ci_paramsets.yaml`, which replaces the config defaults.
- Other defaults: `n_pcs: 10`, `min_region_size: 40` (at most a tenth of the observations, at
  least 5), `radius` from the data.
- The splits for the experts use MIST's fixed seeds.

## Caveats

- Only zeros change. Non-zero training counts are returned as they are, so MIST cannot remove
  spillover or reduce noise in expressed genes. On dense data (spots with many molecules, few
  zeros) it changes little.
- Genes beyond the first 2,000 keep their training counts. That covers whole imaging panels, but
  not whole-transcriptome data.
- Spot vs imaging data. MIST was written for Visium spots on an integer grid. Here the radius is
  set from the data, so it also works on irregular cell positions, but regions on imaging data are
  groups of nearby cells, not tissue domains of spots.
- Fallback. When there are fewer than two regions, or fewer isolated or other observations than
  experts, the ensemble cannot run. Rank minimisation then runs on all observations at once.
- GPU. Rank minimisation repeats full SVDs hundreds of times. The wrapper replaces MIST's
  `rankMinImpute` with a PyTorch version that takes the same steps in double precision on the GPU
  (Nextflow label `gpu`). Without a GPU it uses MIST's own NumPy code.
- MIST is not a package: the image downloads a fixed commit of its source, with a one-line patch
  for pandas 3. The neighbour graph is built with a KD-tree instead of comparing all pairs.

## Reference

Wang, L., Maletic-Savatic, M., Liu, Z. Region-specific denoising identifies spatial co-expression
patterns and intra-tissue heterogeneity in spatially resolved transcriptomics data. *Nature
Communications* 13, 6912 (2022).
[doi:10.1038/s41467-022-34567-0](https://doi.org/10.1038/s41467-022-34567-0)

- Code: [linhuawang/MIST](https://github.com/linhuawang/MIST) (Python, GPL-3.0), commit
  `39c8eb2`.
- Related components: [`spatial_knn_smoothing`](../spatial_knn_smoothing/README.md) is the
  spatial baseline the paper compares with. [`alra`](../alra/README.md) and
  [`truncated_svd`](../truncated_svd/README.md) are low-rank methods without regions.
