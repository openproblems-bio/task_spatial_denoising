# CosMx SMI: a new loader

openproblems-bio/datasets has no CosMx loader. The task uses two CosMx sources:

| Task dataset | Source | Licence | LaminDB (hackathon copy) | Our script |
|---|---|---|---|---|
| `cosmx_colorectal_cancer` (6 sections, 5 patients; molecules for 5) | Crowell et al. 2025, bioRxiv 10.1101/2025.06.23.660674. Zenodo 10.5281/zenodo.15574384 (per-section `<section>.h5ad`, `.rds`, `.zip`), 10.5281/zenodo.15550908 (per-slide flat files `<slide>.zip`), Napari bundles with `targets.hdf5`: 15552301 (slide 23), 17927477 (24), 15555405 (22), 15556207 (21), 15585754 (12, truncated on Zenodo) | CC BY 4.0 (records 15574384 and 15550908, checked with the Zenodo API on 2026-12-11) | `vuDSjWB02UK0RMsX0001`; its table is that of `4KawUGShluIXdEDl0000` (SCOPE preprocessing, not public: QC and a choice of 2,000 genes) | `cosmx_colorectal_transcripts.py` (molecules only) |
| `cosmx_human_liver` (normal, cancer) | Bruker Spatial Biology (NanoString), CosMx SMI Human Liver FFPE Dataset (the CosMx data of resolVI). Ungated zips `https://smi-public.objects.liquidweb.services/NormalLiverFiles.zip` (375 GB) and `LiverCancerFiles.zip` (502 GB) | unclear, check (the page states none) | `Gud5JKM4CwlKLabA0000` | `cosmx_liver_transcripts.py` |

## What a `cosmx` loader would need

Inputs, per section:

- Counts per cell and gene. For the colorectal data, the authors' `<section>.h5ad` in 15574384 holds
  the counts. Check that it has raw counts for all genes and the cell ids used by the molecule files;
  the hackathon copy keeps 2,000 genes chosen by SCOPE. For the liver, the cells' molecules per gene:
  `cosmx_liver_transcripts.py` builds the counts from the molecule table, so the match is 1 by
  construction.
- Cell positions and FOV placement: `RunSummary/latest.fovs.csv` (liver) or `positions.csv.gz` in the
  slide zip of 15550908 (colorectal). The axis conventions differ between the two sources:
  - colorectal: global pixels x = FOV x + local x, y = FOV y - local y, times 0.12028 µm;
  - liver: x = local x * 0.12028 µm - stage X (mm) * 1000, y = local y * 0.12028 µm + stage Y (mm) * 1000.
    This is the only one of the 8 flips and swaps with molecule density continuous across FOV borders.
  A loader should take the convention as an argument and check density continuity across FOV borders,
  as `cosmx_liver_transcripts.py` does.
- Molecules: `*__complete_code_cell_target_call_coord.csv` per FOV (liver) or `targets.hdf5` (colorectal
  Napari bundles; slide 12's file is truncated on Zenodo, so section 120 has no molecules). Keep molecules
  outside cells (`CellId` 0) with an empty `cell_id`.
- Negative probes and false codes: drop them from the molecules and count them per cell
  (`obs['n_neg_probe']`, `obs['n_false_code']`). The task uses these counts for the background
  (`negative_controls` in `crop_datasets.yaml`: liver 10 probe species, 187 false codes).
- Reading the liver zips needs HTTP range requests (only about 14 GB of the 877 GB are needed). That
  part of `cosmx_liver_transcripts.py` (`download` step) can be moved into the loader.

Output: the same elements as `tenx_xenium` where available: `table`, `transcripts`, `cell_circles`
(no polygons unless the source has them; the liver zips have cell label images per FOV, not used now).

## Draft entries

```python
COSMX = {"assay": "CosMx SMI", "assay_ontology_term_id": "TODO"}
# OLS4 (2026-12-11) has both EFO:0022994 "CosMx" and EFO:0920059 "CosMx SMI"; ask which one the repository uses
HUMAN = {"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:9606"}

DATASETS = [
  {
    "id": f"crowell2025/cosmx/human_colorectal_{section}",
    "input_counts": f"https://zenodo.org/records/15574384/files/{section}.h5ad?download=1",
    "input_positions": f"https://zenodo.org/records/15550908/files/{slide}.zip?download=1",
    "input_molecules": TARGETS[slide],  # Napari bundle targets.hdf5.gz of the slide
    "dataset_name": f"CosMx human colorectal cancer section {section}",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **COSMX,
    "tissue": "TODO: colon UBERON:0001155 or colorectum UBERON:0012652, per section (reference mucosa and carcinoma)",
    "tissue_ontology_term_id": "TODO",
  }
  for section, slide in [("210", "21"), ("221", "22"), ("231", "23"), ("232", "23"), ("242", "24")]
  # section 120 (slide 12): no molecules (truncated targets file); add without molecules or leave out
] + [
  {
    "id": f"bruker/cosmx/human_liver_{name}",
    "input_zip": f"https://smi-public.objects.liquidweb.services/{zipname}",
    "dataset_name": f"CosMx SMI Human Liver FFPE ({name})",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **HUMAN,
    **COSMX,
    "tissue": "liver",
    "tissue_ontology_term_id": "UBERON:0002107",
    # cancer: "hepatocellular carcinoma" MONDO:0007256; normal: PATO:0000461 (both labels checked on OLS4; audit evidence TODO)
  }
  for name, zipname in [("normal", "NormalLiverFiles.zip"), ("cancer", "LiverCancerFiles.zip")]
]
```

## Draft audit (colorectal, one section)

```yaml
id: crowell2025/cosmx/human_colorectal_231
metadata:
  dataset_url: https://doi.org/10.5281/zenodo.15574384
  dataset_reference: [10.1101/2025.06.23.660674]
  dataset_source_id: ["zenodo.record:15574384", "zenodo.record:15550908", "zenodo.record:15552301"]
  dataset_license: CC-BY-4.0
  dataset_license_url: https://zenodo.org/records/15574384
  dataset_data_access: open
  dataset_genome_reference: not_applicable
  dataset_gene_annotation: not_reported
  dataset_gene_panel: TODO (CosMx whole transcriptome panel; name from the flat files)
  dataset_cell_filtering: TODO (whether the h5ad is filtered)
  counts_source: author  # TODO: or vendor (AtoMx export); check the paper's methods
  transcripts_source: vendor
  cell_segmentation_source: vendor
  cell_segmentation_method: algorithmic
evidence:
  dataset_license:
    - quote: "TODO: the record's licence line"
      url: https://zenodo.org/records/15574384
  # every other key: TODO
notes: |
  The upload of the spatial perturbation team cites bioRxiv 10.1101/2025.06.03.657566, which does not resolve; the
  preprint with that title (Crowell, Ruano, ..., Heyn) is 10.1101/2025.06.23.660674.
```

The liver audit would have `dataset_license: NOASSERTION` unless Bruker's terms are found.
