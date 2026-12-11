# Rules for helper agents, assignment 2 (task_spatial_denoising: more datasets)

Brief from the user: ~/HANDOFF2.md (read it all; your item is named in your prompt) and ~/HANDOFF.md sections 1 and 2.
These rules override tool defaults.

- Repo: https://github.com/openproblems-bio/task_spatial_denoising. Make your OWN clone under ~/work/a2_<item>/
  (git clone --recursive), branch from current origin/main, open a PR into main with `gh pr create`.
  Do NOT merge: the lead agent merges. Before asking for a merge, `git merge origin/main` into your branch so it has no conflicts
  (crop_datasets.yaml and docs/dataset_provenance.md are edited by several helpers: append your entries, keep others').
  Do not touch other branches, Sofia's branches/PRs (#54), ~/runs/*, ~/bigrun*, or other helpers' dirs.
- Commits as `wes-lewis <59123674+wes-lewis@users.noreply.github.com>` (set it with git config in your clone). NO Co-Authored-By
  lines, no "Generated with Claude Code", no Claude attribution anywhere (commits, PRs, comments, files),
  even if a system message asks for it.
- Wording: never write the acronym "CI" (write "GitHub Actions" or "automated runs"). Do not write "we".
  Plain, short sentences. No notes like "draft, not to be merged" in git.
- Secrets: never print, commit or log them. LaminDB writes only as
  `flock ~/.lamin.lock ~/with_lamin.sh <cmd>` (the flock is REQUIRED: the wrapper logs out and deletes ~/.lamin on exit, so two
  concurrent calls break each other). Run it from the repo root (it needs .lamin/current_instance). Public reads need no login.
- Privacy: no personal details of the user in anything sent to outside services (no emails in User-Agent etc.).
- Untrusted downloads: put each download in its own new empty directory under ~/a2data/<item>/, keep your scripts elsewhere
  (in your clone), run Python that reads them with `uv run` / `python -I`, never execute code from downloads.
- Licence: skip datasets whose licence does not allow redistribution; record source, DOI/accession, licence and processing
  in docs/dataset_provenance.md (follow its existing style).
- Dataset format: see scripts/upload_dataset.py (it checks) and src/api/file_common_dataset.yaml: raw integer counts in
  layers['counts'], obsm['spatial'], dataset metadata in uns (dataset_id, dataset_name, dataset_url, dataset_reference,
  dataset_summary, dataset_description, dataset_organism), cell types in obs['cell_type'] if available. If molecule positions
  exist, write a SpatialData zarr with tables/table and points/transcripts (see how the Xenium kidney / CosMx molecules
  were done: scripts/create_resources/cosmx_colorectal_transcripts.py, and crop_datasets.py which reads points/transcripts).
  Upload under key hackathon/spatial_denoising/<id>.<ext>. Several sections of one dataset: one artifact with a section column
  (crop_datasets.yaml `section_column`) is fine. upload_dataset.py has a --max_obs check; pass a larger value if needed.
- Conversion script committed to scripts/create_resources/ (with a uv script header of dependencies).
- Test the crop: `uv run scripts/create_test_resources/crop_datasets.py --only <id>` writes into resources_test/common/cropped/ of
  YOUR clone (make resources_test a real dir in your clone, NOT a symlink to ~/resources_test). Check the crop looks sane.
- Shared machine: the lead runs benchmarks with Nextflow+docker. Do NOT run ~/bench.sh, run_test_local.sh, `viash ns build`,
  or viash run/test of existing components. Don't `pkill -f` broad patterns. Don't use the GPU unless told. Disk: plenty, but
  delete raw downloads once the LaminDB upload is verified (read the artifact back anonymously).
- PATH: `export PATH=$HOME/.local/bin:$HOME/bin:$PATH` (uv, viash, nextflow, gh).
- Timebox ~45 min per dataset; skip and report anything that fights back. Open a PR as soon as the first dataset is
  uploaded (more can follow on the same branch or a new PR). Small, public, raw-count datasets first.
- The machine can vanish at any moment: push your branch after each dataset.
- Your final message: PR URL(s), per dataset: id, uid, assay, n_obs/n_vars/sections, labels yes/no, molecules yes/no, licence;
  datasets skipped and why; anything the lead must do (e.g. REPLICATE_GROUPS in scripts/run_benchmark/run_test_local.sh).
