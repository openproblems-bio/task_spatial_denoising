# Xenium sections

The Xenium datasets of the task other than the ovarian cancer ([xenium_ovarian.md](xenium_ovarian.md)).
The task's own uploads were made by `scripts/create_resources/xenium_transcripts.py` (one section) and
`xenium_sections.py` (several sections). Both read `cell_feature_matrix.h5`, `cells.parquet` /
`cells.csv.gz` and `transcripts.parquet` / `.csv.gz`, keep molecules with QV >= 20, drop control
probes and codewords from the molecules (counting them per cell), and cut a square of cells to keep the
upload small. The common datasets should be whole sections instead. The task crops them itself.

The task needs these from each store: `tables/table` with raw counts, `obsm['spatial']`, `obs['cell_id']`,
`points/transcripts` with `x`, `y`, `feature_name`, `cell_id` (molecules outside cells included), and
per cell the negative control probe and codeword counts (the `tenx_xenium` stores have
`obs['control_probe_counts']` and `obs['control_codeword_counts']`; the task reads them through
`negative_controls` in `crop_datasets.yaml`).

| Task dataset | Proposal | Input |
|---|---|---|
| `xenium_mouse_brain_rep1`, `_rep2`, `_rep3` | already loaded (`tenx_xenium/xenium/mouse_brain_rep{1,2,3}`); nothing to do | |
| `xenium_human_breast_cancer` | new `tenx_xenium` entry, with the paper's cell types as `--input_annotations` | `https://cf.10xgenomics.com/samples/xenium/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1/Xenium_FFPE_Human_Breast_Cancer_Rep1_outs.zip` (HTTP 200 on 2026-12-11) |
| `xenium_human_lung_cancer` | new `tenx_xenium` entry | `https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_humanLung_Cancer_FFPE/Xenium_V1_humanLung_Cancer_FFPE_outs.zip` (HTTP 200) |
| `xenium_mouse_brain_coronal` | new `tenx_xenium` entry | `https://cf.10xgenomics.com/samples/xenium/1.0.2/Xenium_V1_FF_Mouse_Brain_Coronal/Xenium_V1_FF_Mouse_Brain_Coronal_outs.zip` (HTTP 200) |
| `xenium_human_kidney` | new `tenx_xenium` entry (whole section, not the 3,855-cell crop) | `https://cf.10xgenomics.com/samples/xenium/4.0.0/Xenium_V1_Human_Kidney_FFPE_Protein/Xenium_V1_Human_Kidney_FFPE_Protein_outs.zip` (HTTP 200; check that it is the file of the dataset page) |
| `xenium_human_lung_fibrosis` (4 samples) | 4 new `load_vannan2025_xenium` entries, with the authors' cell types | GEO, below |
| `xenium_human_renal_cancer` (4 regions) | not `tenx_xenium`: the figshare folders hold only `cell_feature_matrix.h5`, `cells.csv.gz` and `transcripts.csv.gz` (no `experiment.xenium`, no images; checked with the figshare API on 2026-12-11) | figshare 10.6084/m9.figshare.29886158 |

## Draft `DATASETS` entries (a new list in `scripts/create_resources/tenx_xenium.py`)

The ontology terms are the ones `tenx_xenium.py` already uses. Tissue terms were checked on OLS4.

```python
XENIUM_ASSAY = {"assay": "10x Xenium", "assay_ontology_term_id": "EFO:0022615"}
HUMAN = {"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:9606"}
MOUSE = {"organism": "Mus musculus", "organism_ontology_term_id": "NCBITaxon:10090"}

DATASETS += [
  {
    "id": "tenx_xenium/xenium/human_breast_cancer_rep1",
    "input": f"{TENX_XENIUM}/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1/Xenium_FFPE_Human_Breast_Cancer_Rep1_outs.zip",
    # the paper's supervised cell types: sheet "Xenium R1 Fig1-5 (supervised)" of
    # https://cdn.10xgenomics.com/raw/upload/v1695234604/Xenium%20Preview%20Data/Cell_Barcode_Type_Matrices.xlsx;
    # the loader takes a CSV, so this needs a converted CSV hosted somewhere, or xlsx support (TODO)
    "input_annotations": "TODO",
    "cell_type_column": "Cluster",  # TODO: check the column name of the sheet
    "dataset_name": "Xenium FFPE Human Breast Cancer replicate 1",
    "dataset_summary": "TODO: page summary",
    "dataset_description": "TODO: page text (Janesick et al. 2023, 313-gene panel)",
    **HUMAN,
    **XENIUM_ASSAY,
    "tissue": "breast",
    "tissue_ontology_term_id": "UBERON:0000310",
  },
  {
    "id": "tenx_xenium/xenium/human_lung_cancer_multimodal",
    "input": f"{TENX_XENIUM}/2.0.0/Xenium_V1_humanLung_Cancer_FFPE/Xenium_V1_humanLung_Cancer_FFPE_outs.zip",
    "dataset_name": "Xenium FFPE Human Lung Cancer with Multimodal Cell Segmentation",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **XENIUM_ASSAY,
    "tissue": "lung",
    "tissue_ontology_term_id": "UBERON:0002048",
  },
  {
    "id": "tenx_xenium/xenium/mouse_brain_coronal",
    "input": f"{TENX_XENIUM}/1.0.2/Xenium_V1_FF_Mouse_Brain_Coronal/Xenium_V1_FF_Mouse_Brain_Coronal_outs.zip",
    "dataset_name": "Xenium Fresh Frozen Mouse Brain coronal section (Xenium Explorer demo)",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **MOUSE,
    **XENIUM_ASSAY,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
  },
  {
    "id": "tenx_xenium/xenium/human_kidney_protein",
    "input": f"{TENX_XENIUM}/4.0.0/Xenium_V1_Human_Kidney_FFPE_Protein/Xenium_V1_Human_Kidney_FFPE_Protein_outs.zip",
    "dataset_name": "Xenium Protein FFPE Human Renal Carcinoma",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **XENIUM_ASSAY,
    "tissue": "kidney",
    "tissue_ontology_term_id": "UBERON:0002113",
    # disease candidate (needs audit evidence): "clear cell renal carcinoma" MONDO:0005005 or "kidney cancer" MONDO:0002367
  },
]
```

`TENX_XENIUM = "https://cf.10xgenomics.com/samples/xenium"`. The existing `XENIUM` constant of the
file is the 1.0.2 directory.

Open points for `tenx_xenium`:

- Xenium Onboard Analysis 2.0 (multimodal segmentation, lung) and 4.0 (protein, kidney): the loader
  is tested on 1.0.2 and on `Xenium_V1_Human_Ovary_tiny` (4.0.0). Whether it keeps the 27 protein
  channels of the kidney (the multimodal team's store has a separate `protein` table) is not known.
  The task needs only the RNA.
- Labels: the lung cancer and mouse brain coronal sections have no cell types (the task uses the 10x
  graph-based clusters of `analysis.tar.gz`, which the loader does not read). The kidney's pathology
  domains (Tumor / Necrosis / Immune / Adipose) in the multimodal team's store come from 10x pathology
  polygons mapped to cells by a script that is not public.
- The resolVI cell types of the mouse brain coronal section (Dryad 10.5061/dryad.z08kprrqd, CC0)
  could be an `--input_annotations` once someone with a Dryad login downloads them.

## Lung fibrosis: `load_vannan2025_xenium` entries

The workflow `src/workflows/spatial/load_vannan2025_xenium` (Xenium output + the authors' Seurat
object for `final_CT`) and the audit `audits/vannan2025/xenium/human_lung_vuhd116a.yaml` exist. There
is no launch script for it in `scripts/create_resources/` yet (VUHD116A is only a test resource). A
`vannan2025.py` launch script with these entries is proposed. File names were read from the GEO FTP
listings on 2026-12-11.

```python
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7990nnn"
RDS = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/"
       "GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds")
SAMPLES = {
  # sample: (GSM, archive)
  "VUHD069": ("GSM7990537", "GSM7990537_output-XETG00048__0003789__VUHD069__20230308__003731.tar.gz"),
  "VUHD095": ("GSM7990538", "GSM7990538_output-XETG00048__0003789__VUHD095__20230308__003731.tar.gz"),
  "VUILD91MA": ("GSM7990556", "GSM7990556_output-XETG00048__0003400__VUILD91MA__20230313__191400.tar.gz"),
  "VUILD102MA": ("GSM7990542", "GSM7990542_output-XETG00048__0003817__VUILD102MA__20230308__003730.tar.gz"),
}
DATASETS = [
  {
    "id": f"vannan2025/xenium/human_lung_{sample.lower()}",
    "input": f"{GEO}/{gsm}/suppl/{archive}",
    "input_rds": RDS,
    "sample": sample,
    "dataset_name": f"Vannan 2025 Xenium human lung {sample}",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    "organism": "Homo sapiens",
    "organism_ontology_term_id": "NCBITaxon:9606",
    "assay": "10x Xenium",
    "assay_ontology_term_id": "EFO:0022615",
    "tissue": "lung",
    "tissue_ontology_term_id": "UBERON:0002048",
    # disease: VUHD* unaffected donors (normal, PATO:0000461); VUILD* idiopathic pulmonary fibrosis:
    # TODO, MONDO:0008345 is obsolete on OLS4 (2026-12-11), find its replacement; "pulmonary fibrosis" is MONDO:0002771
  }
  for sample, (gsm, archive) in SAMPLES.items()
]
```

Audit files: copy `human_lung_vuhd116a.yaml` and change `dataset_source_id`, the sample quotes from the
SOFT file, the cell counts and the notes. Licence stays `NOASSERTION` (none stated). Check whether
the workflow's `arguments_crop.yaml` should crop these samples. The task wants whole samples.

## Renal cell carcinoma (figshare): what a loader needs

Proseg paper (Jones et al. 2025, Nat Methods, 10.1038/s41592-025-02697-0), figshare
10.6084/m9.figshare.29886158, "Xenium Renal Cell Carcinoma Unprocessed". The figshare record has no
licence (`license` empty in the API). It has 15 regions of 4 patients, each a folder
`xenium-rcc-unprocessed/<region>/` with `cell_feature_matrix.h5`, `cells.csv.gz` and
`transcripts.csv.gz` only. The task uses `tumor1_region4`, `tumor2_region4`, `tumor3_region1`
and `tumor4_region1`.

A loader for "Xenium output files without `experiment.xenium`" would read the same three files as
`xenium_sections.py`. Without the morphology image and `experiment.xenium` there is no image, no
segmentation masks or polygons, and no XOA version. The cell outlines are only in the full Xenium
output, which is not public. Ask the authors (licence, full outputs) before adding it.
