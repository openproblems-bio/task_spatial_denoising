# SpotClean

SpotClean corrects spot swapping in Visium data: molecules from one spot that bind to the barcodes
of other spots. It models the counts of every spot of the slide as what stays in the spot plus what
bleeds in from the other spots, and recovers each spot's own expression by EM.

SpotClean only applies to Visium spot grids. The wrapper recovers the grid from the coordinates
(see below). On all other data (imaging, Slide-seq, Stereo-seq, DBiT-seq, Slide-tags) it logs
`The coordinates are not a Visium spot grid` and returns the training counts.

## Model

Spot $t$ of the tissue has true expression $\mu_{gt}$ of gene $g$. A share $r_\beta$ (the
bleeding rate) of its molecules bleeds out. Of those, a share $r_\gamma$ (the distal rate) spreads
evenly over all $K$ spots of the slide, and the rest goes to the spots around it with a Gaussian
kernel:

$$S_{gt} \sim \text{Pois}\left(\mu_{gt}(1 - r_\beta)\right), \qquad
B_{gtj} \sim \text{Pois}\left(\mu_{gt}\, r_\beta \left[(1 - r_\gamma)\, w_{tj} + \frac{r_\gamma}{K}\right]\right),$$

$$w_{tj} = \frac{\exp\left(-d_{tj}^2 / 2\sigma^2\right)}{\sum_{j'} \exp\left(-d_{tj'}^2 / 2\sigma^2\right)} ,$$

where $d_{tj}$ is the distance between the spots. The observed count of spot $j$ is what stays
plus what comes in:

$$X_{gj} = S_{gj} + \sum_{t} B_{gtj} \sim \text{Pois}(\eta_{gj}), \qquad
\eta_{gj} = (1 - r_\beta)\,\mu_{gj} + r_\beta \sum_t \mu_{gt}\left[(1 - r_\gamma)\, w_{tj} + \frac{r_\gamma}{K}\right].$$

Spots without tissue have $\mu_{gj} = 0$ and only receive. SpotClean works in two steps:

1. Contamination parameters. $r_\beta$, $r_\gamma$ and $\sigma$ are fitted by least squares on
   the total counts of all spots, for candidate radii of 5 to 30 (in array columns; $\sigma$ is
   half the radius). The tissue-free spots carry this information: their counts are pure bleeding.
   The paper recommends at least 25% of the slide's spots without tissue.
2. Expression. With the parameters fixed, $\mu_{gt}$ is estimated by EM, which splits each
   observed count into the shares that came from each tissue spot (E step) and sums them per
   source spot (M step), for the highly expressed or highly variable genes (`keepHighGene`: the
   5,000 genes with the highest mean, then those with a mean of at least 1 or highly variable by
   Seurat's `mvp` method). It stops after 30 iterations or when no value changes by more than 1.

## What the wrapper does

1. Grid. The training data has no Visium array rows and columns, only `obsm['spatial']`. The
   wrapper finds the six nearest neighbours of each spot, the orientation of the grid and its two
   basis vectors, fits an affine map from integer grid positions to the coordinates (so slightly
   sheared grids, after registration to an image, still fit), and assigns array rows and columns in
   the Visium convention (neighbours in a row are 2 columns apart). The data is a Visium grid if at
   least 95% of the spots lie within 0.15 spacings of a grid point and no two spots share one. This
   holds for all Visium and Visium CytAssist crops checked (`mouse_brain_coronal`, SpaMosaic lymph
   node and tonsil, Greenwald glioblastoma), and for no other assay. The image coordinates given
   to SpotClean are those of the ideal grid. `spatialsimbench_mobnew`, simulated on a Visium
   layout, has jittered coordinates and is not taken as a grid.
2. No tissue-free spots. The crops hold only tissue spots, and SpotClean's own `spotclean()` fails
   on them: with no background spots its starting values are not defined (`non-finite value supplied
   by optim`), and without them the bleeding is not identifiable anyway. So step 1 is skipped and
   the contamination parameters are fixed to SpotClean's estimates on its own example slide, the
   10x Visium adult mouse brain section that comes with the package (`mbrain_raw`, 4,992 spots,
   2,702 of them in tissue, 100 genes), with all default settings: $r_\beta$ = 0.403,
   $r_\gamma$ = 0.359 and a radius of 10 array columns (14 minutes). On that slide this means
   that 37% of the counts of a tissue spot came from other spots, in line with the paper's "more
   than 30%".
3. Step 2 is SpotClean's own code (`keepHighGene` and the internal `.decont_EM`) on the crop, every
   spot a tissue spot, with SpotClean's defaults (30 iterations, tolerance 1). Genes with a mean of
   at most 0.1 (filtered by `createSlide`) and genes not selected by `keepHighGene` keep their
   training counts, as SpotClean does on a slide without tissue-free spots (its scale factor is 1).

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| `bleeding_rate` | 0.403 | SpotClean's estimate on its example Visium slide (the crops have no tissue-free spots to estimate it from) |
| `distal_rate` | 0.359 | the same |
| `contamination_radius` | 10 | the same (in array columns: a Gaussian standard deviation of 5 columns, 2.5 spot spacings) |
| `maxit`, `tol` | 30, 1 | SpotClean's defaults |

There is no paramset in `ci_paramsets.yaml`: SpotClean takes under a minute per test crop.

## Test runs

Run by hand with the built component on 500-spot crops of the benchmark (and one 2,500-spot
crop), on a shared machine under heavy load, so times are upper bounds. Peak memory is that of
the container.

| Dataset | Genes decontaminated | EM iterations | Time | Peak memory | Counts changed |
|---|---|---|---|---|---|
| `mouse_brain_coronal` (Visium) | 4,999 of 13,981 | 12 | 53 to 64 s | 1.3 GiB | 21% |
| `mouse_brain_coronal_spillover20` | 4,999 of 13,981 | 11 | 65 s | | 21% |
| `spamosaic_human_tonsil_s1` (Visium CytAssist) | 2,561 of 17,860 | 30 | 63 s | 1.2 GiB | 17% |
| `spamosaic_human_lymph_node_s1` (Visium CytAssist) | 839 of 17,999 | 12 | 25 s | | 6% |
| `greenwald2024_glioblastoma_zh916t1` (Visium) | 2,476 of 19,087 | 13 | 36 to 46 s | 1.2 GiB | 16% |
| `greenwald2024_glioblastoma_zh1007inf` (Visium) | 1,524 of 17,995 | 12 | 30 s | | 16% |
| `spamosaic_human_tonsil_s1`, 2,500-spot crop (size of the crop runs) | 2,008 of 18,055 | 30 | 265 s | 2.4 GiB | |
| `xenium_human_kidney`, `slideseqv2_mouse_olfactory_bulb`, `merfish_mouse_brain_c57bl6j_2_036` | none (not a grid) | | 14 to 20 s | 0.8 GiB | 0% |

"Counts changed" is the sum of absolute changes over the total count. In every case the output
has the same spots and genes as the input, no negative values, and the same total count; spot
totals change by a factor of about 0.5 to 1.2 (median 0.93 to 0.99), as molecules are moved back
to the spots they came from.

## Caveats

- The contamination parameters are not estimated from the data but taken from another Visium
  slide (mouse brain). Bleeding differs between tissues, permeabilisation times and Visium
  versions (CytAssist moves the transcripts from a standard slide to the Visium slide). Treat the
  results as SpotClean with typical Visium parameters, not as SpotClean as published.
- Edge of the crop. Molecules that bled in from spots outside the crop cannot be returned to them,
  and the kernel weights of the edge spots are renormalised over the crop. The distal share is
  spread over the crop's spots only.
- SpotClean moves molecules between spots: the total of each gene over the crop is kept, but
  spot totals change. It is designed for real spot swapping; the benchmark's simulated spillover
  (`_spillover20`) uses a different kernel.
- Molecular cross-validation cannot see spot swapping that is in both halves of the split (see the
  main [README](../../../README.md#open-questions)).
- Time grows with genes times spots squared per EM iteration, and memory with spots squared (dense
  spot-by-spot matrices; the image uses OpenBLAS). A whole Visium slide (about 5,000 spots, a few
  thousand selected genes) should take under an hour and well under 20 GB (`midtime`, `midmem`,
  `midcpu`).

## Reference

Ni Z, Prasad A, Chen S, Halberg RB, Arkin LM, Drolet BA, Newton MA, Kendziorski C. SpotClean
adjusts for spot swapping in spatial transcriptomics data. *Nature Communications* 13, 2971 (2022).
[10.1038/s41467-022-30587-y](https://doi.org/10.1038/s41467-022-30587-y).
Package: [Bioconductor SpotClean](https://bioconductor.org/packages/SpotClean)
(version 1.16.0 in the image, Bioconductor 3.24), repository
[github.com/zijianni/SpotClean](https://github.com/zijianni/SpotClean).
