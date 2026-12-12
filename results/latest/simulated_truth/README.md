# Boards against the true expression (simulations)

**Data.** 61 simulations with a known true expression on 12 real base datasets, each clean and with
the benchmark's 20% simulated spillover: 122 dataset versions, 61 per board.

- **STpuppeteer**, on 7 imaging datasets: the real cells (positions, types) with simulated RNA.
  - The Xenium kidney crop has leakage 0, 5, 10, 20 and 40% of each cell's molecules counted in a
    neighbour, with 3 seeds (`stpuppeteer_kidney_*`; `scripts/create_resources/stpuppeteer_leakage_truth.py`,
    simulations by the multimodal niche detection team).
  - Six more bases have leakage 0, 10 and 20%, with 2 seeds (`stpuppeteer_tissues.py`, public commit
    d2110ff): Xenium mouse brain, Xenium lung fibrosis, Xenium breast cancer, CosMx liver, CosMx
    colorectal, MERFISH human cortex.
  - The true expression is the expected own-cell count before the Gamma-Poisson noise and the leakage.
- **scDesign3**, on 5 spot and sequencing datasets, with 2 seeds (`scdesign3_spatial.py`): Visium
  DLPFC, Visium colorectal cancer, Visium HD lung metastasis, Slide-seqV2 hippocampus, Stereo-seq
  olfactory bulb.
  - Each gene is fitted with a negative binomial model with cell type plus a smooth spatial term, on
    the top ~500 genes.
  - The true expression is the fitted mean per cell and gene.

All sources and checks are in `docs/dataset_provenance.md`. Runs:

- The kidney simulations ran on the cloud machine on 11 December (seed 1 from `main` at 38cdd73,
  seeds 2-3 at 92582f8).
- The 46 others ran on 11 December on a second machine (sonnyrolans) from `main` at a4ccb68 (#104),
  with the same methods, `scripts/run_benchmark/ci_paramsets.yaml` and 500-cell crops.
- DCA was rerun on 13 of the 46 after the image fix of #106.
- The four methods added on 11 December (spARC, DecontX, SEDR, SpotClean) were scored on the kidney
  simulations from their LaminDB prediction backups.

These datasets are not part of the main boards.

**Scoring.** The same code and figure as the main boards: `scripts/run_benchmark/score_boards.py
--truth true_mu`. The seven metrics are the main boards' ones, with the true expression (scaled to
the total of the held-out counts) in place of the held-out counts as the truth:

- MCV Poisson and MCV over 15 neighbours: the Poisson loss against the true expression, minus the
  true expression's own loss.
- Spatial and within-type contrast: the calibration slope against the true contrast, exact
  (`|log beta|`; docs/contrast_metrics.md).
- Marker leakage and own-marker retention: each boundary cell's true share of other types' markers,
  and true amount of its own. The markers are chosen from the data, as on the main boards.
- Cell-cell geometry: the correlation with the true cell-cell inner products.

The truth has no noise, so no noise correction is applied, and the true expression scores 1 on
every metric. Scaling is per dataset, as on the main boards: shuffled 0, no denoising 0.5, true
expression 1.

**The held-out counts** (`perfect_denoising`, "held-out counts (10% sample)") are a control here: a
sparse 10% sample of each cell, not the ideal.

**Columns** after the metrics:

- each simulator's mean;
- one column per simulator and base dataset, averaged over its seeds and leakage levels;
- the tables also give each leakage level (`level: ...`), each base dataset and level (`detail: ...`)
  and each method's standard deviation across seeds (`*_sd_seeds`).

**Reconstruction** (each board is also drawn from no denoising, `*_from_baseline.png`):

[![Simulated truth, reconstruction](leaderboard_reconstruction.png)](leaderboard_reconstruction.svg)

**Spillover removal** (20% of the training molecules moved to neighbours):

[![Simulated truth, spillover](leaderboard_spillover.png)](leaderboard_spillover.svg)

## Boards on subsets

The same scores, averaged over the simulations whose base dataset is imaging-based (STpuppeteer on
the Xenium kidney, Xenium mouse brain, lung fibrosis and breast cancer, CosMx liver and colorectal,
and MERFISH cortex: 51 simulations) or sequencing-based (scDesign3 on Visium DLPFC and colorectal
cancer, Visium HD, Slide-seqV2 and Stereo-seq: 10 simulations). Every imaging simulation has simulated
molecule positions (`uns/transcripts`, the input of DenoIST and Proseg) and no sequencing one does,
so the imaging boards are also the boards of the simulations with molecule positions. Files:
`leaderboard_{reconstruction,spillover}_{imaging,sequencing}[_from_baseline].{png,svg}` and `.tsv`.

| Subset | Top methods (reconstruction) | No denoising | Proseg | DenoIST with molecules | DecontX |
|---|---|---|---|---|---|
| Imaging (51) | biPCA 0.83, MAGIC 0.78 (both), DCA 0.76, scVI 0.76 | 0.52 | 0.58 | 0.29 | 0.45 |
| Sequencing (10) | biPCA 0.76, spARC 0.76, MAGIC 0.75 (both), scVI 0.71 | 0.50 | 0.50 | 0.49 | 0.36 |

On the imaging simulations Proseg is above no denoising (0.58), unlike on the real data, where the
held-out counts carry the same segmentation as the training counts. On the sequencing simulations
Proseg and DenoIST have no molecules and return the counts nearly unchanged.

<details open>
<summary><b>Imaging-based base datasets (all with molecule positions)</b>: reconstruction and spillover removal</summary>

[![Simulated truth, reconstruction, imaging](leaderboard_reconstruction_imaging.png)](leaderboard_reconstruction_imaging.svg)

[![Simulated truth, spillover, imaging](leaderboard_spillover_imaging.png)](leaderboard_spillover_imaging.svg)

</details>

<details>
<summary><b>Sequencing-based base datasets</b>: reconstruction and spillover removal</summary>

[![Simulated truth, reconstruction, sequencing](leaderboard_reconstruction_sequencing.png)](leaderboard_reconstruction_sequencing.svg)

[![Simulated truth, spillover, sequencing](leaderboard_spillover_sequencing.png)](leaderboard_spillover_sequencing.svg)

</details>

## Findings

- **Ranking (reconstruction, all 61 simulations).**
  - Top: biPCA 0.82, MAGIC 0.78 (both versions), DCA and scVI 0.75, resolVI and expression kNN
    smoothing 0.74, spARC 0.73, SAVER 0.72.
  - No denoising scores 0.52.
  - Below it: DenoIST with molecules (0.30-0.32), DecontX (0.43), MIST and spatial kNN smoothing with
    10-15 neighbours (0.45-0.47).
- **The held-out metrics agree with the truth across tissues and technologies.** On the 46 new
  simulations, the methods' overall ranking against the held-out counts correlates with their
  ranking against the truth:
  - 0.94 for reconstruction (Spearman over 26 methods), and 0.86 for the main boards' real-data
    ranking;
  - per metric (reconstruction): MCV 0.98, contrast 0.91, geometry 0.91, marker leakage 0.70,
    own-marker retention 0.60;
  - per group (`rank_by_group.tsv`): STpuppeteer 0.97 overall, imaging assays 0.92-0.98 (Xenium,
    CosMx, MERFISH).
- **Exception: scDesign3 on Visium** (4 simulations).
  - The truth ranks spatial kNN smoothing first, and the held-out ranking agrees only at 0.13.
  - scDesign3's fitted mean on 55 µm spots is a smooth function of position, so a spatially smooth
    prediction is close to it. This is a property of that simulation's model, not evidence that
    smoothing recovers real Visium biology.
  - scDesign3 overall agrees at 0.60. On Slide-seqV2, Stereo-seq and Visium HD it agrees at
    0.45-0.84, with only 2 simulations each.
- **The kidney simulations alone** (earlier result, 22 methods; `rank_comparison.tsv`): held-out
  against truth 0.97 / 0.97. The leakage level does not change rankings, and no method corrects
  the leakage itself.
- **Caveats.**
  - 500-cell crops and 2-3 seeds per base.
  - Each simulator's model decides what counts as true: STpuppeteer's expression is smooth within
    types, and scDesign3's is smooth in space. Both favour some smoothing.
  - The simulated leakage moves molecules to neighbours, which may not match how DenoIST models
    contamination.

## Files

- `leaderboard_{reconstruction,spillover}[_from_baseline].{png,svg}` and `.tsv`: the boards, all 61
  simulations; `_imaging` and `_sequencing`: the subsets (`score_boards.py --truth true_mu --subset ...`).
- `raw_scores.tsv`, `scaled_scores.tsv`, `runtime_memory.tsv`: as for the main boards.
- `heldout_new/`: the 46 new simulations scored on the main boards' held-out metrics (plain
  `score_boards.py`).
- `rank_comparison_new_simulations.tsv`: per board and metric, the Spearman correlation of the 26
  methods' truth scores with their held-out scores, on the 46 new simulations and on the main boards.
- `rank_by_group.tsv`: the same per simulator, per base assay, and per simulator and assay.
  `compare_simulated_truth.py <truth> <held-out> results/latest <out> <by_group>`.
- `heldout/`, `rank_comparison.tsv`: the kidney simulations only (22 methods, before the four new
  methods).
- `four_metrics/`: the earlier secondary board on the kidney simulations
  (`scripts/run_benchmark/score_simulated_truth.py`).
