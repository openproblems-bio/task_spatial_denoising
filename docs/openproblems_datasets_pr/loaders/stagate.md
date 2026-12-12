# Datasets of the STAGATE paper

The spatial datasets of STAGATE (Dong & Zhang 2022, Nat Commun, 10.1038/s41467-022-29439-6), added
to the task with `scripts/create_resources/convert_dlpfc.py`, `convert_stagate.py` and
`convert_tenx_visium.py` (docs/dataset_provenance.md section 2.3).

| Task dataset | Proposal |
|---|---|
| `visium_mouse_brain_coronal_ff`, `visium_mouse_brain_sagittal_posterior` | new `tenx_visium` entries (below) |
| `slideseqv2_mouse_hippocampus` | already defined: `zenodo/slideseqv2/mouse_hippocampus_puck`, with the same labels ([zenodo_slidetags_already_defined.md](zenodo_slidetags_already_defined.md)) |
| `visium_human_dlpfc` (12 sections) | new loader, or `tenx_visium` with options for loose Space Ranger files and an annotation table |
| `stereoseq_mouse_olfactory_bulb` | new loader (Stereo-seq cell-bin GEM); licence unclear |
| `starmap_mouse_visual_cortex` | `zenodo` loader if it can take an h5ad from inside a zip; licence unclear |

## Visium mouse brain sections: `tenx_visium` entries

The input URLs answered HTTP 200 on 2026-12-11. Both are fresh frozen V1 sections, Space Ranger
1.1.0, CC BY 4.0. Our conversion keeps all genes and spots with counts and no labels, so the
loader's output has the same content apart from its filters.

```python
  {
    "id": "tenx_visium/visium/mouse_brain_coronal_ff",
    **space_ranger("1.1.0/V1_Adult_Mouse_Brain_Coronal_Section_1"),
    "dataset_name": "10X Visium - Adult Mouse Brain Coronal Section 1 (fresh frozen)",
    "dataset_summary": "TODO: summary line of the dataset page",
    "dataset_description": "TODO: first paragraph of the dataset page",
    **MOUSE,
    **V1,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": False,  # as the other mouse brain entries
  },
  {
    "id": "tenx_visium/visium/mouse_brain_sagittal_posterior",
    **space_ranger("1.1.0/V1_Mouse_Brain_Sagittal_Posterior"),
    "dataset_name": "10X Visium - Mouse Brain Sagittal Posterior Section 1",
    "dataset_summary": "TODO",
    "dataset_description": "TODO",
    **MOUSE,
    **V1,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": False,
  },
```

Audit pages: https://www.10xgenomics.com/datasets/adult-mouse-brain-coronal-section-1-fresh-frozen-1-standard-1-1-0
and https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-posterior-1-standard-1-1-0.
The audit files follow the layout in [tenx_visium_mist.md](tenx_visium_mist.md).

## DLPFC (spatialLIBD): what a loader needs

Maynard et al. 2021, Nat Neurosci, 10.1038/s41593-020-00787-0. Twelve sections of 3 donors (samples
151507-151510, 151669-151676). Inputs per sample, as `convert_dlpfc.py` reads them:

- `https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/<sample>_filtered_feature_bc_matrix.h5`
- `https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/<sample>/tissue_positions_list.txt`
- `https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/<sample>/scalefactors_json.json`
- `https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/barcode_level_layer_map.tsv`
  (manual layer per spot: L1-L6, WM)

`tenx_visium` takes a `spatial.tar.gz` or a `spatial` directory. A small step that builds a
`spatial/` directory from the two HumanPilot files (and the hires image, also in HumanPilot)
might be enough, plus a new argument for a per-spot annotation table (`spatial_domain`, manual,
`author`). That would make these datasets ground truth (`moderate`). The alternative is a dedicated
`spatiallibd` loader. Twelve entries, `id` e.g. `spatiallibd/visium/human_dlpfc_151507`, with
`tissue` "dorsolateral prefrontal cortex" `UBERON:0009834` (label checked on OLS4), `HUMAN`, `V1`.

Licence: unclear, check. The HumanPilot repository's code is Artistic-2.0. No licence was found for
the count matrices on the S3 bucket. spatialLIBD's documentation may state one (not checked).

Our conversion drops the 352 spots without a layer (as STAGATE does) and converts coordinates to µm
with the 55 µm spot diameter.

## Stereo-seq mouse olfactory bulb: what a loader needs

Chen et al. 2022, Cell, 10.1016/j.cell.2022.04.003 ("Dataset1_LiuLongQi_MouseOlfactoryBulb"). The
copy STAGATE used is in https://github.com/JinmiaoChenLab/SEDR_analyses (`data/Stero-seq.tar.gz`,
`data/used_barcodes.txt`). That repository states no licence. The original at CNGB (STOmics DB) was not
checked. Better: find the CNGB original and its licence first.

What `convert_stagate.py stereoseq_mouse_olfactory_bulb` does, and what a loader would have to do:

- Counts from `Cell_GetExp_gene.txt` (one row per DNB, gene and segmented cell, with its UMI count).
  The archive's `RNA_counts.tsv.gz` is not integer.
- Cells: the 19,109 of `used_barcodes.txt`. Centres from `position.tsv`. DNB units to µm (500 nm pitch).
- `points/transcripts`: one point per UMI at its DNB, with `cell_id`. Only DNBs inside cells are in
  the file, so there are no molecules outside cells.

Entry: `organism` Mus musculus `NCBITaxon:10090`, `tissue` olfactory bulb `UBERON:0002264`, `assay`
Stereo-seq `EFO:0920125` (as in `zenodo.py`).

## STARmap mouse visual cortex

Wang et al. 2018, Science, 10.1126/science.aat5691, experiment 20180505_BY3_1kgenes (1,207 cells,
1,020 genes). The authors' Dropbox is gone. The task reads the re-host in Zenodo 10.5281/zenodo.10698912
(X. M. Zhou, CC BY 4.0): `STARmap_mouse_visual_cortex.zip` with `STARmap_20180505_BY3_1k.h5ad` (integer
counts) and `gt/Annotation_STARmap_20180505_BY3_1k.txt` (16 cell types, layers).

`zenodo.py` deliberately leaves out the STARmap files of Zenodo 12785822, because "their values are
not counts". The file of 10698912 does have integer counts (they match `Total_counts` of the
annotation). The `zenodo` loader reads an h5ad URL, so it needs either an option to take a member of a
zip, or a pre-step. The cell types come from a separate text file (`input_labels` takes an h5ad, so
this needs another small option).

Entry: `organism` Mus musculus, `tissue` visual cortex `UBERON:0000411` (label checked on OLS4),
`assay` STARmap `EFO:0030000` (label checked on OLS4), `observation_unit` cell, `radius` TODO
(coordinates in pixels, unit not stated).

Licence: unclear, check. The original states none, and only the third-party re-host is CC BY 4.0.
