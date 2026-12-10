"""Upload the two RCC stores to the OpenProblems Lamin staging instance.

  full -> new version of  hackathon/multimodal_niche_detection/Xenium_V1_Human_Kidney_FFPE.spatialdata.zarr
  crop -> new version of Daria's key
                    hackathon/multimodal_niche_detection/Xenium_V1_Human_Kidney_FFPE.crop.spatialdata.zarr

Default is a dry run: it only reads Lamin (works without login) and prints what it would do.
The real upload needs `lamin login` (Martin's own API key) and `--upload`.

Usage:
  .venv/bin/python -I scripts/upload_rcc_to_lamin.py            # dry run
  .venv/bin/python -I scripts/upload_rcc_to_lamin.py --upload   # upload both
"""

import argparse
from pathlib import Path

import lamindb as ln

INSTANCE = "openproblems-bio/openproblems-staging"
PREFIX = "hackathon/multimodal_niche_detection"
ROOT = Path(__file__).resolve().parents[1] / "data" / "processed" / "rcc"

COMMON = (
    "10x Xenium RNA (405 genes) + protein (27 markers), same section, human renal cell carcinoma FFPE "
    "(10x example dataset, Xenium Onboard Analysis 4.0.0). Tables 'table' (RNA) and 'protein', both on "
    "'cell_boundaries'; global = micrometres. Ground truth: table.obs['spatial_domain'] "
    "(Tumor / Necrosis / Immune / Adipose tissue / unannotated; 10x pathology polygons mapped to cells, "
    "the two immune classes merged); raw 10x labels in spatial_domain_raw. Built by scripts/build_rcc_spatialdata.py (Martin Pasen)."
)
UPLOADS = [
    {
        "path": ROOT / "tenx_xenium_protein_kidney_rcc.spatialdata.zarr",
        "key": f"{PREFIX}/Xenium_V1_Human_Kidney_FFPE.spatialdata.zarr",
        "new_version": True,
        "description": "Full section, 465,228 cells. " + COMMON,
    },
    {
        "path": ROOT / "tenx_xenium_protein_kidney_rcc_crop.spatialdata.zarr",
        "key": f"{PREFIX}/Xenium_V1_Human_Kidney_FFPE.crop.spatialdata.zarr",
        "new_version": True,
        "description": "Crop x 5850-6650, y 0-800 um, 3,855 cells spanning Tumor, Necrosis, Immune and "
                       "unannotated; normalisation/PCA/kNN recomputed on the crop; includes transcripts. "
                       "" + COMMON,
    },
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--upload", action="store_true", help="really upload (needs lamin login)")
    args = ap.parse_args()

    ln.connect(INSTANCE)
    for u in UPLOADS:
        if not u["path"].exists():
            raise FileNotFoundError(u["path"])
        existing = ln.Artifact.filter(key=u["key"], is_latest=True).one_or_none()
        if u["new_version"] and existing is None:
            raise SystemExit(f"expected an existing artifact at {u['key']} to version, found none")
        if not u["new_version"] and existing is not None:
            raise SystemExit(f"{u['key']} already exists ({existing.uid}); refusing to version it by accident")
        what = f"new version of {existing.uid} ({existing.version})" if existing else "new artifact"
        print(f"{u['path'].name}\n  -> {u['key']}\n  {what}\n  {u['description'][:120]}...")

    if not args.upload:
        print("\nDry run only. Run with --upload after `lamin login`.")
        return

    ln.track()
    for u in UPLOADS:
        revises = ln.Artifact.filter(key=u["key"], is_latest=True).one() if u["new_version"] else None
        art = ln.Artifact(str(u["path"]), key=u["key"], description=u["description"], revises=revises).save()
        print("uploaded", art.uid, art.key, "version", art.version)
    ln.finish()


if __name__ == "__main__":
    main()
