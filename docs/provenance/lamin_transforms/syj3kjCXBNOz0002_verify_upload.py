"""Read back the GBM zarr stores, check them, plot them, and optionally upload to LaminDB.

Contract:
  in : out/greenwald2024_*.spatialdata.zarr
  out: check report on stdout; verify_<id>.png per dataset; with --upload, two LaminDB artifacts
Usage:
  uv run --with "lamindb[aws,bionty]" --with spatialdata --with matplotlib python verify_upload.py out/
  uv run --with "lamindb[aws,bionty]" --with spatialdata --with matplotlib python verify_upload.py out/ --upload
  add --only zh1007nec,zh916t1 to restrict to some datasets
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import spatialdata as sd

out = Path(sys.argv[1])
upload = "--upload" in sys.argv
PREFIX = "hackathon/multimodal_niche_detection/"

ok_all = True
paths = sorted(out.glob("greenwald2024_*.spatialdata.zarr"))
if "--only" in sys.argv:
    wanted = {f"greenwald2024_{x.lower()}" for x in sys.argv[sys.argv.index("--only") + 1].split(",")}
    paths = [p for p in paths if p.name.replace(".spatialdata.zarr", "") in wanted]
    print("only:", [p.name for p in paths])
for path in paths:
    did = path.name.replace(".spatialdata.zarr", "")
    sdata = sd.read_zarr(path)
    rna, prot, pc = sdata.tables["table"], sdata.tables["protein"], sdata.tables["protein_cells"]
    spots, cells = sdata.shapes["spots"], sdata.shapes["codex_cells"]
    checks = {
        "RNA and protein rows identical": list(rna.obs["cell_id"]) == list(prot.obs["cell_id"]),
        "every spot_index has a spot shape": set(rna.obs["spot_index"]) <= set(spots.index),
        "every cell_index has a cell shape": set(pc.obs["cell_index"]) <= set(cells.index),
        "no NaN in RNA or protein": not np.isnan(prot.X).any() and not np.isnan(np.asarray(rna.X.sum())),
        "ground truth on every spot": rna.obs["spatial_domain"].notna().all(),
        "ground truth only in table.obs": "pathology" not in pc.obs and "spatial_domain" not in prot.obs,
        "hypoxia scores as declared": (("hypoxia_rna" in rna.obs) == sdata.attrs["hypoxia_source"].startswith("RNA")),
        "raw values in layers['counts']": all("counts" in t.layers for t in (rna, prot, pc)),
        "H&E present": "he_image" in sdata.images,
    }
    print(f"\n=== {did} ===")
    print(sdata)
    for name, ok in checks.items():
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
        ok_all &= bool(ok)
    print("  attrs keys:", sorted(sdata.attrs))

    he = np.asarray(sdata.images["he_image"].values).transpose(1, 2, 0)
    xy = rna.obsm["spatial"]
    fig, ax = plt.subplots(1, 3, figsize=(18, 6))
    for a in ax:
        a.imshow(he)
        a.set_xticks([]); a.set_yticks([])
    lab = rna.obs["spatial_domain"].astype("category")
    for k, cat in enumerate(lab.cat.categories):
        m = (lab == cat).to_numpy()
        ax[0].scatter(xy[m, 0], xy[m, 1], s=8, color=f"C{k}", label=cat)
    ax[0].legend(fontsize=8, markerscale=2); ax[0].set_title("spatial_domain (pathology) on H&E")
    for a, col in [(ax[1], "hypoxia_rna"), (ax[2], "hypoxia_protein")]:
        if col in rna.obs:
            im = a.scatter(xy[:, 0], xy[:, 1], s=8, c=rna.obs[col], cmap="magma")
            plt.colorbar(im, ax=a, shrink=0.6); a.set_title(col)
        else:
            a.set_title(f"{col}: omitted (little hypoxia)")
    fig.suptitle(did)
    fig.savefig(f"verify_{did}.png", dpi=110, bbox_inches="tight")
    print(f"  saved verify_{did}.png")

if not upload:
    print("\nChecks", "all passed" if ok_all else "FAILED", "- rerun with --upload to push to LaminDB.")
    sys.exit(0 if ok_all else 1)
if not ok_all:
    sys.exit("Checks failed: not uploading.")

import lamindb as ln  # noqa: E402

ln.connect("openproblems-bio/openproblems-staging")
ln.track()
for path in paths:
    did = path.name.replace(".spatialdata.zarr", "")
    attrs = sd.read_zarr(path).attrs
    desc = (f"10X Visium RNA + CODEX protein (42 markers, near-adjacent section, aligned with STalign); "
            f"{attrs['dataset_summary'].split('. ')[0]}; pathology labels"
            f"{' + hypoxia scores' if attrs['hypoxia_source'].startswith('RNA') else ''}; "
            f"Greenwald et al. 2024 Cell, doi.org/10.1016/j.cell.2024.03.029")
    art = ln.Artifact(str(path), key=PREFIX + path.name, description=desc).save()
    print(f"uploaded {art.key} (uid {art.uid})")
ln.finish()