# Whole mouse brain MERFISH (Zhang et al. 2023)

| Task dataset | LaminDB (hackathon copy) | Made by |
|---|---|---|
| `merfish_mouse_brain` (sections C57BL6J-2.036, 2.039, 2.041; 1,120 genes) | `wbmorNzHvsq3yUDQ0000`, `hackathon/spatial_perturbation/whole_brain_atlas.anndata.zarr` | spatial perturbation team, SCOPE preprocessing (not public), uploaded by `docs/provenance/lamin_transforms/qvD5Wd8ZGhf00000_prepare_and_upload_lamin.py` |
| `whole_brain_atlas_test` (hosted; ~3,400 cells, 128 genes of section C57BL6J-2.039) | `JXXl6AKBD6hBfyaS0000`, `hackathon/spatial_perturbation/whole_brain_atlas_test.anndata.zarr` | same script, `build_brain_test_zarr` |

Source: Zhang et al. 2023, Nature, 10.1038/s41586-023-06808-9 (Zhuang lab whole mouse brain atlas,
CELLxGENE collection 0cca8620-8dee-45d0-aef5-23f032a5cf09). Licence: CC BY 4.0 (Brain Image Library
record, as docs/dataset_provenance.md notes).

## Proposal: the existing `allen_brain_cell_atlas_merfish` loader

openproblems-bio/datasets has the loader and launch script
(`scripts/create_resources/allen_brain_cell_atlas_merfish.py`, audits
`audits/allen_brain_cell_atlas/merfish/mouse{1,2}_coronal.yaml`, `mouse{3,4}_sagittal.yaml`). It loads one
coverslip per animal, with the DAPI image, cell polygons, transcripts and the ABC cell types. As its
docstring says, it has not run on real data yet (the Brain Image Library was unreachable). No new
entry is needed. It needs a first run, then `process_datasets.py spatial`.

What the task needs from it:

- Raw counts and cell positions: in the loader's table.
- `section_id`: the loader keeps `brain_section_label`. The task's `section_column` would become
  `brain_section_label`.
- Transcripts: kept, which the hackathon copy lacks.
- Cell types: `cell_type` (ABC subclass).

Open question: the hackathon sections are labelled C57BL6J-2.036, 2.039 and 2.041. Which ABC
experiment (coverslip) holds them, and whether `mouse1_coronal` or `mouse2_coronal` covers them, is not
known. If none does, either add an entry for that coverslip (`section(...)` takes the experiment id), or
accept other sections. The task does not depend on these particular sections.

`whole_brain_atlas_test` could then be replaced by a test resource cropped from the load, made by a
`scripts/create_test_resources/` script like the other hosted test datasets (thalamus / isocortex box).
