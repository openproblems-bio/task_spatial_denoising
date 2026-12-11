# Spatial Transcriptomics (ST, 100 µm spots): a new loader

Two datasets of the MIST paper (Wang et al. 2022, Supplementary Table 1) use the original
Spatial Transcriptomics arrays (Ståhl et al. 2016): 100 µm spots, 200 µm apart. openproblems-bio/datasets
has no loader for them. Both sources are plain count tables with the array position in the spot name.

| Task dataset | Source | Licence | LaminDB (hackathon copy) | Our script |
|---|---|---|---|---|
| `st_mouse_brain_alzheimer` (sections B06_E1, N06_D2) | Chen et al. 2020, Cell, 10.1016/j.cell.2020.06.038; GEO GSE152506, `GSE152506_raw_counts.txt.gz` | unclear, check (GEO states none) | `GztNAnCEoiAi9ga80000`, `hackathon/spatial_denoising/st_mouse_brain_alzheimer.anndata.zarr` | `scripts/create_resources/st_mouse_alzheimer.py` |
| `st_human_melanoma` (mel1-4, rep1-2) | Thrane et al. 2018, Cancer Res, 10.1158/0008-5472.CAN-18-0747; Zenodo 10.5281/zenodo.8215682, `Thrane_et_al_2018_CAN_RES.zip` | CC BY 4.0 (Zenodo record) | `KVEiVTKb4npBCrj90000`, `hackathon/spatial_denoising/st_human_melanoma.anndata.zarr` | `scripts/create_resources/st_human_melanoma.py` |

## What an `st_counts` loader would need

- `--input`: a count table (TSV/CSV, optionally gzipped, or a member of a zip), and its orientation
  (spots x genes for GSE152506; genes x spots for Thrane).
- `--spot_name_pattern`: a regex that gives the section and the array x and y from the spot name:
  `<section>__<x>_<y>` (GSE152506), `<x>x<y>` (Thrane, one file per section).
- `--section`: the section to keep (one dataset per section, the repository's convention). The task
  joins sections again as replicate groups.
- Gene names: Thrane's are `<symbol> <Ensembl id>`; match by Ensembl id, name by symbol. GSE152506's
  empty values (gene not in that section's matrix) become 0.
- Coordinates: array position x 200 µm (`micrometers_per_unit` 200; no image registration is
  published for GSE152506; Thrane's zip has H&E images, not used now). `spots` as circles of radius
  50 µm.
- No labels.

## Draft entries

```python
ST = {"assay": "Spatial Transcriptomics", "assay_ontology_term_id": "TODO"}
# TODO: EFO has no term for the original ST arrays that was found; "spatial transcriptomics by
# high-throughput sequencing" EFO:0030005 is the parent zenodo_slidetags.py uses for Slide-tags

DATASETS = [
  {
    "id": f"chen2020/st/mouse_brain_{section.lower()}",
    "input": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152506/suppl/GSE152506_raw_counts.txt.gz",
    "section": section,
    "dataset_name": f"ST mouse brain {section} ({genotype})",
    "dataset_summary": "Spatial Transcriptomics of mouse brain sections from an Alzheimer's disease model.",  # TODO: from GEO
    "dataset_description": "TODO",
    "organism": "Mus musculus",
    "organism_ontology_term_id": "NCBITaxon:10090",
    **ST,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",  # TODO: the sections are coronal hemispheres; a narrower term?
  }
  for section, genotype in [("B06_E1", "wild type, 12 months"), ("N06_D2", "App NL-G-F, 12 months")]
] + [
  {
    "id": f"thrane2018/st/human_melanoma_mel{p}_rep{r}",
    "input": "https://zenodo.org/api/records/8215682/files/Thrane_et_al_2018_CAN_RES.zip/content",
    "input_member": f"Count_data/ST_mel{p}_rep{r}_counts.tsv",
    "dataset_name": f"ST human melanoma patient {p} replicate {r}",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    "organism": "Homo sapiens",
    "organism_ontology_term_id": "NCBITaxon:9606",
    **ST,
    "tissue": "lymph node",  # TODO: check. Stage III melanoma, lymph node metastases per the paper? Do not use skin without evidence
    "tissue_ontology_term_id": "TODO",
    # disease candidate: melanoma MONDO:0005105
  }
  for p in [1, 2, 3, 4] for r in [1, 2]
]
```

Draft audit (melanoma, one section):

```yaml
id: thrane2018/st/human_melanoma_mel1_rep1
metadata:
  dataset_url: https://doi.org/10.5281/zenodo.8215682
  dataset_reference: [10.1158/0008-5472.CAN-18-0747]
  dataset_source_id: ["zenodo.record:8215682"]
  dataset_license: CC-BY-4.0
  dataset_license_url: https://zenodo.org/records/8215682
  dataset_data_access: open
  dataset_genome_reference: TODO
  dataset_gene_annotation: not_reported
  dataset_cell_filtering: TODO
  counts_source: author
  positions_source: author
evidence:
  dataset_license:
    - quote: "TODO: licence line of the record"
      url: https://zenodo.org/records/8215682
notes: |
  The original site (spatialtranscriptomicsresearch.org) is offline; MIST downloaded the data from it. The Zenodo record
  holds the authors' files.
```

For GSE152506 the audit would have `dataset_license: NOASSERTION`.

MIST's ST prostate data (Berglund et al. 2018) was not found anywhere, so it is not part of the task.
