# 10x Visium datasets of MIST: new entries for `tenx_visium`

The eight 10x Genomics Visium datasets that MIST (Wang et al. 2022, Nat Commun,
10.1038/s41467-022-34567-0, Supplementary Table 1) used and that the task converts with
`scripts/create_resources/tenx_visium_mist.py`. The ninth, `Visium_FFPE_Human_Breast_Cancer`, is
already `tenx_visium/visium/human_breast_cancer_2` (`BoLj50EyZ7nTpmz30000`). The task uses it as it is.

The existing loader `src/loaders/spatial/tenx_visium` reads exactly the inputs our script reads (the
Space Ranger `filtered_feature_bc_matrix.h5` and `spatial.tar.gz` of
`https://cf.10xgenomics.com/samples/spatial-exp/<version>/<sample>/`). All URLs below answered HTTP
200 on 2026-12-11. Only new `DATASETS` entries in `scripts/create_resources/tenx_visium.py` and one
audit file per entry are needed.

Differences from our conversion:

- Labels: our script keeps Space Ranger's graph-based clusters (`analysis.tar.gz`) as `cell_type`.
  The `tenx_visium` loader does not download the analysis tarball and refuses cell type arguments, so
  the common datasets have no labels. Their audits list the clusters as an `annotation_candidate`
  (algorithmic, not ground truth). The task can run without labels, but the label-based metrics then
  skip these datasets.
- Coordinates: ours are full-resolution pixels. The loader's `global` is also full-resolution pixels,
  with a scale to µm from the spot grid.
- Filters: set `spot_filter_min_genes`, `gene_filter_min_spots` and `remove_mitochondrial` as the other
  entries do (200 / 50 / True for human). Our conversion removes only empty spots and genes.
- Block A: two capture areas (serial sections) are two datasets here. The task joins them again as the
  replicate group `visium_human_breast_cancer_block_a`.

## Draft `DATASETS` entries (`scripts/create_resources/tenx_visium.py`)

`HUMAN`, `V1` and `space_ranger()` are the helpers already in the file. Descriptions are from our
`tenx_visium_mist.py` and still have to be replaced by the first paragraph of each dataset page, as
the other entries do. Diseases are left out until an audit has the evidence (`suggested_obs`).

```python
  {
    "id": "tenx_visium/visium/human_breast_cancer_block_a_section_1",
    **space_ranger("1.1.0/V1_Breast_Cancer_Block_A_Section_1"),
    "dataset_name": "10X Visium - Human Breast Cancer Block A Section 1",
    "dataset_summary": "TODO: summary line of the dataset page",
    "dataset_description": (
      "10x Genomics obtained fresh frozen human breast tissue (invasive ductal carcinoma, from BioIVT Asterand) "
      "and profiled two serial sections (Block A Section 1 and Section 2) with Visium Spatial Gene Expression. "
      "TODO: replace with the page text"
    ),
    **HUMAN,
    **V1,
    "tissue": "breast",
    "tissue_ontology_term_id": "UBERON:0000310",
    # disease: TODO from the audit's suggested_obs (the page says invasive ductal carcinoma?)
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_breast_cancer_block_a_section_2",
    **space_ranger("1.1.0/V1_Breast_Cancer_Block_A_Section_2"),
    "dataset_name": "10X Visium - Human Breast Cancer Block A Section 2",
    # ... as section 1
  },
  {
    "id": "tenx_visium/visium/human_prostate_acinar_cell_carcinoma",
    **space_ranger("1.3.0/Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma"),
    "dataset_name": "10X Visium - Human Prostate Acinar Cell Carcinoma (FFPE)",
    "dataset_summary": "TODO",
    "dataset_description": "TODO: page text (Visium for FFPE, Human Whole Transcriptome Probe Set, Space Ranger 1.3.0)",
    **HUMAN,
    **V1,  # probe-based Visium for FFPE on a V1 slide, as human_breast_cancer_2; check the web summary
    "tissue": "prostate gland",
    "tissue_ontology_term_id": "UBERON:0002367",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_prostate_adenocarcinoma",
    **space_ranger("1.3.0/Visium_FFPE_Human_Prostate_Cancer"),
    "dataset_name": "10X Visium - Human Prostate Adenocarcinoma with Invasive Carcinoma (FFPE)",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **V1,
    "tissue": "prostate gland",
    "tissue_ontology_term_id": "UBERON:0002367",
    # disease candidate: "prostate adenocarcinoma" MONDO:0005082 (label checked on OLS4), needs audit evidence
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_breast_idc_cd3",
    **space_ranger("1.2.0/V1_Human_Invasive_Ductal_Carcinoma"),
    "stain": "if",  # immunofluorescence (CD3, DAPI): stored as `image`, source `image_source`
    "dataset_name": "10X Visium - Human Invasive Ductal Carcinoma (CD3 immunofluorescence)",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **V1,
    "tissue": "breast",
    "tissue_ontology_term_id": "UBERON:0000310",
    # disease candidate: "invasive ductal breast carcinoma" MONDO:0004953, as human_breast_cancer_2
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_ovarian_cancer",
    **space_ranger("1.2.0/Parent_Visium_Human_OvarianCancer"),
    "stain": "if",  # DAPI, anti-PanCK, anti-CD45
    "dataset_name": "10X Visium - Human Ovarian Cancer (whole transcriptome)",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **V1,
    "tissue": "ovary",
    "tissue_ontology_term_id": "UBERON:0000992",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_glioblastoma",
    **space_ranger("1.2.0/Parent_Visium_Human_Glioblastoma"),
    "dataset_name": "10X Visium - Human Glioblastoma (whole transcriptome)",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **V1,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
    # disease candidate: "glioblastoma" MONDO:0018177, as human_brain_cancer
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_colorectal_cancer_wta",
    **space_ranger("1.2.0/Parent_Visium_Human_ColorectalCancer"),
    "dataset_name": "10X Visium - Human Colorectal Cancer (whole transcriptome)",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **V1,
    "tissue": "colorectum",  # TODO: check the page (colon UBERON:0001155 if it says colon)
    "tissue_ontology_term_id": "UBERON:0012652",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
```

The ids are proposals. The maintainers may prefer numbered ids (`human_breast_cancer_3`, ...), as
`human_breast_cancer_1`/`_2`.

## Draft audit file (one per entry), e.g. `audits/tenx_visium/visium/human_glioblastoma.yaml`

The same layout as `audits/tenx_visium/visium/human_breast_cancer_2.yaml`. Quotes marked `TODO` must be
copied from the page or the web summary before committing.

```yaml
id: tenx_visium/visium/human_glioblastoma
metadata:
  dataset_url: https://www.10xgenomics.com/datasets/human-glioblastoma-whole-transcriptome-analysis-1-standard-1-2-0
  dataset_license: CC-BY-4.0
  dataset_license_url: https://www.10xgenomics.com/datasets/human-glioblastoma-whole-transcriptome-analysis-1-standard-1-2-0
  dataset_data_access: open  # TODO: check whether the FASTQs are offered (human_breast_cancer_1's are withheld)
  dataset_genome_reference: GRCh38
  dataset_gene_annotation: TODO (from the web summary's reference path)
  dataset_cell_filtering: unfiltered
  he_image_source: vendor
  he_image_source_description: >-
    TODO: who obtained, sectioned, stained and imaged the tissue (page text); Space Ranger 1.2.0 downsampled the image.
  positions_source: vendor
  positions_source_description: >-
    Space Ranger 1.2.0, run by 10x Genomics, placed the spots on the H&E image and called the spots under tissue.
  counts_source: vendor
  counts_source_description: >-
    10x Genomics counted UMIs per spot with Space Ranger 1.2.0 (chemistry TODO from the web summary) against
    reference TODO; the matrix holds the spots under tissue.
evidence:
  dataset_url:
    - quote: "TODO: 'Spatial Gene Expression dataset analyzed using Space Ranger 1.2.0' or the file list entry"
      url: https://www.10xgenomics.com/datasets/human-glioblastoma-whole-transcriptome-analysis-1-standard-1-2-0
  dataset_license:
    - quote: "TODO: copy the licence sentence of this page (other 10x pages: 'This dataset is licensed under the Creative Commons Attribution 4.0 International (CC BY 4.0) license.')"
      url: https://www.10xgenomics.com/datasets/human-glioblastoma-whole-transcriptome-analysis-1-standard-1-2-0
  # dataset_data_access, dataset_genome_reference, dataset_gene_annotation, dataset_cell_filtering,
  # he_image_source, positions_source, counts_source: TODO, as in human_breast_cancer_2.yaml
annotation_candidates:
  - column: analysis/clustering/graphclust/clusters.csv
    what: >-
      Space Ranger's graph-based clusters, in the analysis tarball the loader does not download; algorithmic, not
      ground truth. The task_spatial_denoising conversion used them as labels.
    source: vendor
    method: algorithmic
    evidence:
      - quote: "TODO: file list entry of the analysis tarball"
        url: https://www.10xgenomics.com/datasets/human-glioblastoma-whole-transcriptome-analysis-1-standard-1-2-0
notes: |
  MIST dataset HG (Wang et al. 2022, Supplementary Table 1). Not the same sample as tenx_visium/visium/human_brain_cancer
  (CytAssist 11 mm FFPE glioblastoma).
```

Dataset pages (from docs/dataset_provenance.md section 2.5):

| Entry | Page |
|---|---|
| Block A Section 1 / 2 | https://www.10xgenomics.com/datasets/human-breast-cancer-block-a-section-1-1-standard-1-1-0, `...-section-2-1-standard-1-1-0` |
| Prostate acinar cell carcinoma | https://www.10xgenomics.com/datasets/human-prostate-cancer-acinar-cell-carcinoma-ffpe-1-standard |
| Prostate adenocarcinoma | https://www.10xgenomics.com/datasets/human-prostate-cancer-adenocarcinoma-with-invasive-carcinoma-ffpe-1-standard-1-3-0 |
| IDC CD3 | https://www.10xgenomics.com/datasets/invasive-ductal-carcinoma-stained-with-fluorescent-cd-3-antibody-1-standard-1-2-0 |
| Ovarian cancer | https://www.10xgenomics.com/datasets/human-ovarian-cancer-whole-transcriptome-analysis-stains-dapi-anti-pan-ck-anti-cd-45-1-standard-1-2-0 |
| Glioblastoma | https://www.10xgenomics.com/datasets/human-glioblastoma-whole-transcriptome-analysis-1-standard-1-2-0 |
| Colorectal cancer | https://www.10xgenomics.com/datasets/human-colorectal-cancer-whole-transcriptome-analysis-1-standard-1-2-0 |

All are CC BY 4.0 according to the dataset pages (docs/dataset_provenance.md).
