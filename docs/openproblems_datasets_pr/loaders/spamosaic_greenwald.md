# SpaMosaic and Greenwald: datasets of the multimodal niche detection task

The multimodal niche detection team built these stores (M. Pasen, M. Georges). The task reads
their RNA table (`tables/table`) and uses `obs['spatial_domain']` as labels. The builder scripts are
not public; only the upload scripts are in LaminDB (copies in `docs/provenance/lamin_transforms/`).
Since the stores are those of another task, the loaders should come from that team. This note only
records what task_spatial_denoising needs.

| Task datasets | Source | Licence | LaminDB |
|---|---|---|---|
| `spamosaic_human_tonsil_s1`-`_s3`, `spamosaic_human_lymph_node_s1`-`_s3` | SpaMosaic, Yan et al. 2026, Nat Genet, 10.1038/s41588-026-02573-3; Zenodo 10.5281/zenodo.12654113; first released with SpatialGlue (GEO GSE263617). Visium CytAssist whole transcriptome + antibody tags | CC BY 4.0 | `WdPqMdoaiPtqO0gX0002`, `NPi0s29SBVMLA4ui0002`, `NB8NH1URciXsen4Q0002`, `lgLnmBZwQyOY0pRs0002`, `0PdA74YFlJRIgVuF0002`, `AiObeuwKHmRNC7Zv0002` (`hackathon/multimodal_niche_detection/spamosaic_human_{tonsil,lymph_node}_s{1,2,3}.spatialdata.zarr`) |
| `greenwald2024_glioblastoma_zh916t1`, `_zh8811bbulk`, `_zh1007nec`, `_zh1007inf`, `_zh881t1` | Greenwald et al. 2024, Cell, 10.1016/j.cell.2024.03.029; Zenodo 10.5281/zenodo.8105466. Visium + CODEX on a near-adjacent section | CC BY 4.0 | `PnMW7NAyjEUSVrtR0001`, `1lyGqrGnCyfpPgey0001`, `V2jdJjT5qjg7nYSF0002`, `T6l6N9XFcxj3qRa40002`, `0kD8cl0ZYc4Yjiac0001` (`hackathon/multimodal_niche_detection/greenwald2024_<sample>.spatialdata.zarr`) |

## What task_spatial_denoising needs from a future loader

- Raw integer UMI counts of the RNA (the SpaMosaic stores have the authors' raw counts; the protein
  counts were "recovered from the rescaled source", per the upload description, but the task does not use
  protein).
- Spot centres in µm (`obsm['spatial']`).
- `spatial_domain`: SpaMosaic's expert H&E annotation (`final_annot`). For Greenwald, the domains of
  the store (their method is in the not-public builder).

## Possible routes

- SpaMosaic: the GEO GSE263617 Space Ranger outputs, if they include `spatial.tar.gz` and the filtered
  matrix, could go through `tenx_visium` (CytAssist 6.5 mm or 11 mm, `EFO:0022859`/`EFO:0022860`).
  The expert annotation would need an annotation argument (`tenx_visium` refuses labels now).
  Tissue: palatine tonsil `UBERON:0002373`, lymph node `UBERON:0000029` (labels checked on OLS4).
- Greenwald: Zenodo 8105466 holds the authors' processed Visium objects. A loader depends on their
  format (not checked). Tissue: brain `UBERON:0000955`, disease glioblastoma `MONDO:0018177`.

Draft audits are left to the team that builds the loaders. They know the sources.
