# Visium HD: SPAC-seq mouse lung metastasis

Task dataset `visiumhd_mouse_lung_metastasis`: LaminDB `OMolcBz70V1z2Yly0002`
(`hackathon/spatial_perturbation/spac_seq.anndata.zarr`). It has 530,001 image-segmented cells of 3 mice
(`section_id` M001-M003), 2,000 genes, a `counts` layer of raw integers and `cell_type`. The
spatial perturbation team made it with their SCOPE preprocessing (transform `M376gulq9Edl0002`, not
public).

Source: SPAC-seq, Zhang et al. 2026, Cell, 10.1016/j.cell.2026.04.049. Data from
https://spac.pku-genomics.org/#/download. Licence: unclear, check (the portal states none).

## Proposal: hold

Not for this PR yet:

- Licence: none stated. Ask the authors, or check whether the data are also in GEO/ArrayExpress with
  terms.
- Inputs: which files the portal offers (Space Ranger HD outputs with `binned_outputs`, a
  segmentation, or only processed objects) was not checked. A Visium HD loader would read the Space
  Ranger 3.x/4.x HD output (`spatialdata_io.visium_hd`), with the 2 µm / 8 µm bins or the
  segmented cells (Space Ranger 4 `segmented_outputs`). The hackathon copy's segmentation and
  choice of 2,000 genes come from SCOPE and cannot be reproduced.
- The CRISPR perturbation labels (SPAC-seq's point) belong in an annotation column with their
  evidence.

Entry, once the inputs are known: `organism` Mus musculus `NCBITaxon:10090`, `tissue` lung
`UBERON:0002048`, `assay` Visium HD `EFO:0920058` (label checked on OLS4; check that the repository
does not prefer a more specific Visium HD term), one dataset per mouse.
