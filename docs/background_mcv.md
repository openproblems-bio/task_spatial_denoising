# Background-aware MCV (`mcv_background`, `mcv_background_knn15`)

Imaging assays count molecules that no gene could have produced: negative-control probes (probes
against sequences absent from the sample) and codes that no gene uses (Xenium negative-control and
unassigned codewords, CosMx false codes). Their counts per cell estimate how many false detections
each gene's count contains. A gene's held-out count contains this background as well. The ordinary
MCV rewards a method that keeps the background in its output, because the background is in the
held-out molecules too. The background-aware MCV adds the background to every prediction. A method
that keeps the background then predicts it twice and is penalised. A method that removes exactly the
background is right.

## The background

Cell $i$'s background is the expected number of false detections of one gene's probe in that cell,
at the depth of the observed counts:

$$f_i = \frac{n^\text{probe}_i}{K_\text{probe}} + \frac{n^\text{code}_i}{K_\text{code}}$$

- $n^\text{probe}_i$: the cell's negative-control probe molecules.
- $n^\text{code}_i$: the cell's molecules of unused codes.
- $K_\text{probe}$ and $K_\text{code}$: the numbers of such species in the panel.

The background is the same for every gene: neither assay documents per-gene rates.

| Datasets | Probe molecules ($K_\text{probe}$) | Unused-code molecules ($K_\text{code}$) |
|---|---|---|
| CosMx human liver (normal, cancer) | `n_neg_probe` (10) | `n_false_code` (187: false codes and system controls) |
| Xenium human lung fibrosis (4 sections), hosted `vannan2025_lung_xenium` (same panel) | negative-control probes (20) | negative-control codewords and unassigned codewords (41 + 137 = 178) |
| Xenium human renal cancer (4 patients) | negative-control probes (20) | negative-control codewords and unassigned codewords (41 + 100 = 141) |
| Xenium mouse brain replicates 1-3, hosted `mouse_brain_xenium` (same panel) | `control_probe_counts` (27) | `control_codeword_counts` (41) |

Where the numbers of species come from:

- Xenium lung and renal: the panels' `cell_feature_matrix.h5` (GEO GSM7990537, figshare 10.6084/m9.figshare.29886158).
- CosMx liver: the molecule tables (`scripts/create_resources/cosmx_liver_transcripts.py`).
- Xenium mouse brain:
  - The molecule tables have 27 negative-control probe species and 41 negative-control codeword species.
  - `control_codeword_counts` counts only the negative-control codewords. Checked against the molecules (quality value at least 20) of 2,500 cells: the counts are equal for every cell.
  - The panel's ~220 BLANK codewords are not counted per cell, so they are left out.
  - The probe term is about 18 times the codeword term. Counting the BLANK codewords from the molecules of 2,500 cells would raise $f_i$ by about 5%.

No other dataset keeps per-cell negative-control counts:

- CosMx colorectal cancer: the counts were dropped when the molecules were converted.
- Xenium breast and lung cancer, Xenium mouse brain coronal, Xenium kidney, Xenium Prime ovarian cancer, MERFISH, seqFISH and STARmap: their tables have no such columns.

The background is small on the Xenium datasets and larger on CosMx. Mean $f_i$ per gene and cell,
before the split:

| Datasets | Mean $f_i$ |
|---|---|
| Xenium lung and renal | 0.0004-0.0016 |
| Xenium mouse brain | 0.008-0.011 |
| CosMx liver | 0.038 (normal), 0.066 (cancer) |

## The metrics

As for MCV (`src/metrics/mcv`), the training counts $x^\text{train}$ are a binomial share
$1 - s$ of the observed counts. The held-out counts $y$ are the rest, with $s = 0.1$, the
held-out fraction. A prediction $\hat x$ is rescaled to the held-out depth:
$\hat y = \frac{T_\text{test}}{T_\text{train}} \max(\hat x, 0)$.

The held-out counts contain the background at their depth, $s f_i$. `mcv_background` is the Poisson
loss of the held-out counts under the prediction plus that background:

$$L_\text{bg} = \frac{1}{nG} \sum_{i,j} \left( \hat y_{ij} + s f_i - y_{ij} \log(\hat y_{ij} + s f_i + 10^{-6}) \right)$$

`mcv_background_knn15` is the same after pooling each cell with its 14 nearest spatial neighbours,
as for `mcv_knn15`. The sums over the 15 cells are $A$, and the loss is a Poisson deviance:

$$D_\text{bg} = \frac{1}{nG} \sum_{i,j} \left( [A(\hat y + s f)]_{ij} - [Ay]_{ij} \log\frac{[A(\hat y + s f)]_{ij} + 10^{-6}}{[Ay]_{ij} + 10^{-6}} - [Ay]_{ij} \right)$$

The ideal is the held-out counts' own loss, as for the ordinary MCV ($L$ with $\hat y + s f$
replaced by $y$). The distance to it is scaled per dataset as on the other boards: shuffled
profiles 0, no denoising 0.5, held-out counts 1.

The ideal prediction changes as follows:

- Without denoising, the training counts carry the background, so the background is predicted twice.
- If a method removes the background exactly, $\hat y + s f$ is the expected held-out count. This is the best possible prediction.
- If a method removes more than the background (signal too), the loss rises as with the ordinary MCV.

## The board

    uv run scripts/run_benchmark/negcontrol_background.py <run dir>[,<run dir>...]
    uv run scripts/run_benchmark/score_boards.py <run dir>[,...] <out dir> --subset negcontrol [--trace ...]
    uv run scripts/run_benchmark/compare_background_mcv.py <out dir>

- **`negcontrol_background.py`** writes $f_i$ for the cells of each processed dataset to `resources_test/common/negcontrol/<dataset>.tsv`. It reads the negative-control columns of the full LaminDB table (anonymous read) at the rows of the crop's cells. For the hosted test datasets, it reads the run's `resources_test/common/<id>/`.
  - Newly cropped datasets do not need this step. `crop_datasets.py` writes `obs['negcontrol_background']` from `negative_controls` in `crop_datasets.yaml`, and `process_dataset` keeps it in the solution.
- **`score_boards.py --subset negcontrol`** scores only the datasets with a background.
  - It replaces the two MCV columns with `mcv_background` and `mcv_background_knn15`. The other five metrics are unchanged.
  - It writes `raw_scores_negcontrol.tsv`, `scaled_scores_negcontrol.tsv` and `leaderboard_*_negcontrol*`.
  - `raw_scores_negcontrol.tsv` also has the ordinary MCV columns, for the comparison.
  - The default boards are unchanged.
- **`compare_background_mcv.py`** checks the controls and compares the ranks of the two MCV versions.

## Results

See [results/latest/README.md](../results/latest/README.md#background-aware-mcv-on-datasets-with-negative-controls).
