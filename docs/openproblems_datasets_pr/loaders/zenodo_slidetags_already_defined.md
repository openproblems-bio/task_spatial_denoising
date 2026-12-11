# Zenodo 12785822 and Slide-tags: launch entries that already exist

Every dataset here already has a launch entry and an audit file in openproblems-bio/datasets
(`scripts/create_resources/zenodo.py`, `scripts/create_resources/zenodo_slidetags.py`,
`scripts/create_resources/audits/zenodo*/...`). No new code, entry or audit is needed. They only need
a launch, then `process_datasets.py spatial`. As of 2026-12-11, only `zenodo/dbitseq/mouse_e10_whole_body`
and `zenodo_slidetags/slidetags/human_cortex` are loaded in `openproblems-bio/openproblems-staging`.

| Task dataset | openproblems-bio/datasets id | State | What the task needs |
|---|---|---|---|
| `dbitseq_mouse_embryo` | `zenodo/dbitseq/mouse_e10_whole_body` | loaded, `rsLuBXboIovK1ujY0000` | switch the uid in `crop_datasets.yaml`; check that the loader's filters (`spot_filter_min_genes` 10, `gene_filter_min_spots` 50, mitochondrial genes removed) are acceptable |
| `slideseqv2_mouse_olfactory_bulb` | `zenodo/slideseqv2/mouse_olfactory_bulb_puck` | defined | launch |
| `stereoseq_drosophila_embryo` | `zenodo/stereoseq/drosophila_embryo_e7` (`..._time_point_7.h5ad`, the file `convert_zenodo.py` reads) | defined | launch; counts from `layers['raw_counts']`, as here |
| `seqfish_mouse_organogenesis` | `zenodo/seqfish/mouse_organogenesis_z2` and `_z5` | defined | launch both. The task should then use the two planes as two datasets (or one), not the current mix of both planes (docs/dataset_provenance.md section 5) |
| `merfish_human_cortex` | `zenodo/merfish/human_cortex_1` | defined | launch |
| `slideseqv2_mouse_hippocampus` | `zenodo/slideseqv2/mouse_hippocampus_puck` (labels from the squidpy file, `input_labels`; the same choice as `convert_stagate.py`) | defined | launch |
| `slidetags_human_tonsil` | `zenodo_slidetags/slidetags/human_tonsil` | defined | launch |
| `slidetags_human_melanoma` | `zenodo_slidetags/slidetags/human_skin_melanoma` | defined | launch |
| `slidetags_mouse_embryo` | `zenodo_slidetags/slidetags/mouse_embryo` | defined | launch |
| `slidetags_human_cortex` (hosted) | `zenodo_slidetags/slidetags/human_cortex` | loaded, `R0hJ3MobvAqvmD3T0000` | nothing |

Launch (in openproblems-bio/datasets, by a maintainer with the Seqera setup of its
`scripts/create_resources/README.md`):

```bash
uv run scripts/create_resources/zenodo.py --ids zenodo/slideseqv2/mouse_olfactory_bulb_puck,zenodo/stereoseq/drosophila_embryo_e7,zenodo/seqfish/mouse_organogenesis_z2,zenodo/seqfish/mouse_organogenesis_z5,zenodo/merfish/human_cortex_1,zenodo/slideseqv2/mouse_hippocampus_puck
uv run scripts/create_resources/zenodo_slidetags.py --ids zenodo_slidetags/slidetags/human_tonsil,zenodo_slidetags/slidetags/human_skin_melanoma,zenodo_slidetags/slidetags/mouse_embryo
uv run scripts/create_resources/process_datasets.py spatial
```

Licences (from their audit files, as summarised in docs/dataset_provenance.md): MERFISH human cortex is
CC0 (Dryad). The Slide-seqV2 and Slide-tags originals are under the Single Cell Portal terms. The
Stereo-seq, DBiT-seq and seqFISH originals state no licence. The Zenodo record that re-hosts them is
CC BY 4.0, but that is the re-host's licence, not the original's.
