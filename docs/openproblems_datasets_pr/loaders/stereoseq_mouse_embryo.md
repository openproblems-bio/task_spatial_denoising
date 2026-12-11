# Stereo-seq mouse embryo

Task dataset `stereoseq_mouse_embryo`: LaminDB `RCzdRraGSJoykk200000`
(`spatial_trajectory/stereoseq_mouseembryo_anndata.zarr`, description "Stereoseq mouse embryo from all
stages"). The spatial trajectory team uploaded it on 2026-12-08. It has 520,815 bins from eight time
points (E9.5 to E16.5), layer `count` and `obs['annotation']`.

**Provenance unknown.** The artifact has no transform, run, reference or `dataset_*` metadata. Its
layout matches the MOSTA mouse embryo atlas (Chen et al. 2022, Cell, 10.1016/j.cell.2022.04.003,
CNGB STOmics DB STDS0000058), but that is not confirmed. Which sections, bin size and filters it holds,
and its licence, are not known (docs/dataset_provenance.md section 5).

## Proposal

Do not add the hackathon file. Instead:

1. Ask the spatial trajectory team where the file comes from.
2. If it is MOSTA, write a loader for the MOSTA h5ad files (one per embryo section, e.g.
   `E9.5_E1S1.MOSTA.h5ad`, names to check; bin50 matrices with `annotation`, to check). It could be the `zenodo` loader if it
   reads an h5ad URL and the counts layer is `count`. Check the CNGB terms of use first.

Draft entry, if MOSTA:

```python
  {
    "id": "mosta/stereoseq/mouse_embryo_e9_5",
    "input": "TODO: CNGB / STOmics DB URL of E9.5_E1S1.MOSTA.h5ad",
    "counts_layer": "count",
    "observation_unit": "spot",
    "radius": "TODO (bin50: 25 µm if the DNB pitch is 500 nm)",
    "spatial_domain_column": "annotation",  # TODO: the MOSTA annotation is tissue/region-level
    "dataset_name": "Stereo-seq mouse embryo E9.5 (MOSTA)",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    "organism": "Mus musculus",
    "organism_ontology_term_id": "NCBITaxon:10090",
    "assay": "Stereo-seq",
    "assay_ontology_term_id": "EFO:0920125",
    "tissue": "embryo",
    "tissue_ontology_term_id": "UBERON:0000922",
  },
```

Licence: unclear, check. The task uses one crop per time point (`section_column: timepoint`).
