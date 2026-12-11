# Xenium Prime 5K human ovarian cancer

Task dataset `xenium_ovarian_cancer`: LaminDB `KRRiK6AmEOORuJVW0000`
(`hackathon/spatial_perturbation/ovarian_cancer_xenium.anndata.zarr`). The spatial perturbation
team's SCOPE preprocessing (not public) made it from the 10x Genomics example dataset
[Xenium Prime FFPE Human Ovarian Cancer](https://www.10xgenomics.com/datasets/xenium-prime-ffpe-human-ovarian-cancer)
(CC BY 4.0). That upload is 363,435 QC-passing cells x 5,101 genes (Prime 5K panel + 100 custom
genes), with QuPath histopathology domains and "DisCell-harmonized" broad cell types. The DisCell
reference (bioRxiv 10.1101/2025.05.09.653206) does not resolve. The upload has no molecule positions.

## Proposal: a `tenx_xenium` entry

Two output zips answer HTTP 200 (2026-12-11):

- `https://cf.10xgenomics.com/samples/xenium/3.0.0/Xenium_Prime_Ovarian_Cancer_FFPE/Xenium_Prime_Ovarian_Cancer_FFPE_outs.zip`
- `https://cf.10xgenomics.com/samples/xenium/3.0.0/Xenium_Prime_Ovarian_Cancer_FFPE_XRrun/Xenium_Prime_Ovarian_Cancer_FFPE_XRrun_outs.zip`
  (a Xenium Ranger re-run, presumably with another segmentation)

Check on the dataset page which one is the primary output. `tenx_xenium` refuses an output in which
Xenium Ranger imported outlines (`import-segmentation`). A `resegment` run may be accepted, but its
segmentation is still the vendor's.

```python
  {
    "id": "tenx_xenium/xenium_prime/human_ovarian_cancer",
    "input": f"{TENX_XENIUM}/3.0.0/Xenium_Prime_Ovarian_Cancer_FFPE/Xenium_Prime_Ovarian_Cancer_FFPE_outs.zip",
    "dataset_name": "Xenium Prime 5K FFPE Human Ovarian Cancer",
    "dataset_summary": "TODO: page summary",
    "dataset_description": "TODO: page text (the upload says stage III-B ovarian papillary serous carcinoma; quote the page)",
    "organism": "Homo sapiens",
    "organism_ontology_term_id": "NCBITaxon:9606",
    "assay": "10x Xenium",  # TODO: whether EFO has a Xenium Prime term; EFO:0022615 "10x Xenium" otherwise
    "assay_ontology_term_id": "EFO:0022615",
    "tissue": "ovary",
    "tissue_ontology_term_id": "UBERON:0000992",
    # disease candidate (needs audit evidence): "ovarian carcinoma" MONDO:0005140 (label checked on OLS4);
    # the page's "papillary serous" term: TODO
  },
```

Draft audit `audits/tenx_xenium/xenium_prime/human_ovarian_cancer.yaml`: as
`audits/tenx_xenium/xenium/mouse_brain_rep1.yaml`, with `dataset_gene_panel` "Xenium Prime 5K Human
Pan Tissue & Pathways Panel" plus the 100 custom genes (TODO: the add-on's name from
`gene_panel.json`), `dataset_license: CC-BY-4.0` with the page's licence sentence as evidence, every
item `vendor` (XOA 3.0), and the Xenium Onboard Analysis version and segmentation (Prime uses
multimodal cell segmentation) from `experiment.xenium`.

## Size

The Prime 5K section has about 363,000 cells and a large transcript table. The loader's `highmem`
label (100 GB on de.NBI) may not be enough; mark it `large` if the first run fails.

## What the task loses compared with the hackathon upload

The cell types and domains: DisCell and QuPath annotations are not public. The task then uses the
10x clusters or no labels. In return it gains the molecule positions, which the hackathon upload
lacks.
