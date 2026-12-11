# STpuppeteer simulations: task-specific, not for openproblems-bio/datasets

The 15 datasets `stpuppeteer_kidney_leak{00,05,10,20,40}_seed{1,2,3}` are simulations, not measured
data. They are probably not for the common datasets repository.

- What: RNA simulated with STpuppeteer (J. Sun, P. Kharchenko lab,
  https://github.com/pkharchenko/STpuppeteer; the commit used, `a591653`, is not public) by A. Lederer
  for the multimodal niche detection task. The simulations use the real cells of the Xenium kidney crop
  (`Bt2CAJ8H4ZpqR6tE0003`, 10x data, CC BY 4.0), with a share L (0 to 40%) of each cell's molecules
  counted in the neighbouring cell they land in. Source simulations:
  `hackathon/multimodal_niche_detection/rcccrop_leakage_<L>_seed<s>.spatialdata.zarr` (README artifact
  `1GI0GntiEAEaoO5N0000`). They have no transform or run in LaminDB.
- Converted by `scripts/create_resources/stpuppeteer_leakage_truth.py` of this repository. It adds
  `layers['true_mu']` (the expected count before Gamma-Poisson noise and leakage, from the stored
  simulation parameters, checked against the counts) and `counts_without_leakage`, and drops the
  molecule columns that give the answer away. LaminDB:
  `hackathon/spatial_denoising/stpuppeteer_kidney_leak<NN>_seed<s>.spatialdata.zarr`. Seed 1:
  `Y3IGGGphryhQwMC10000`, `Gz0xuX5iwK4Tqe6J0000`, `uCLNnsZZg8iPLCsX0000`, `uh3w8UCQa8z2JIyK0000`,
  `Olcacdbun2px0sTj0000`. Seeds 2 and 3 are in `scripts/create_test_resources/crop_datasets.yaml`.
- Used only on the experimental simulated-truth boards (`scripts/run_benchmark/score_simulated_truth.py`).
- Licence: unclear, check. None is stated for the simulations.

Why they do not fit the common repository: they hold a ground truth layer (`true_mu`) that only this
task's scoring reads. They depend on an unpublished simulator commit. And the
`file_spatial_dataset.yaml` API describes measured data. If OpenProblems wants simulated spatial
datasets in common, that is a separate discussion (task_spatial_simulators already makes simulations).
For now, keep them as hackathon artifacts referenced by uid. Alternatively, have the task generate
them in a component from the kidney dataset once STpuppeteer is public.
