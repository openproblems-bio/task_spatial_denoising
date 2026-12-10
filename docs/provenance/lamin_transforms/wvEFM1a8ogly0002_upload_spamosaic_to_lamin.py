"""Upload the six SpaMosaic tonsil / lymph node stores to the OpenProblems Lamin staging instance.

Keys: hackathon/multimodal_niche_detection/spamosaic_human_{tonsil,lymph_node}_s{1,2,3}.spatialdata.zarr
A key that already exists gets a new version only with --new-version; otherwise the script refuses.

Default is a dry run (reads Lamin only). The upload needs `lamin login` and --upload.

Usage:
  .venv/bin/python -I scripts/upload_spamosaic_to_lamin.py [--upload] [--new-version]
"""

import argparse
from pathlib import Path

import lamindb as ln
import spatialdata as sd

INSTANCE = "openproblems-bio/openproblems-staging"
PREFIX = "hackathon/multimodal_niche_detection"
ROOT = Path(__file__).resolve().parents[1] / "data" / "processed" / "spamosaic"


def describe(store: Path) -> str:
    s = sd.read_zarr(store, selection=("tables",))
    t, p = s.tables["table"], s.tables["protein"]
    classes = ", ".join(t.obs["spatial_domain"].cat.categories)
    return (f"{s.attrs['dataset_name']}: 10x Visium CytAssist whole transcriptome ({t.n_vars} genes, 'table') + "
            f"{p.n_vars} antibody tags incl. isotype controls ('protein'; raw UMI counts recovered from the rescaled source), same section, {t.n_obs} spots of 55 um on 'spots'; global = "
            f"micrometres. Ground truth table.obs['spatial_domain'] = expert H&E annotation 'final_annot' "
            f"({classes}). Source: SpaMosaic, Zenodo 12654113 (CC-BY-4.0). Built by "
            "scripts/convert_spamosaic_to_spatialdata.py (Martin Pasen); see attrs known_issues.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--upload", action="store_true")
    ap.add_argument("--new-version", action="store_true", help="allow new versions of existing keys")
    args = ap.parse_args()

    stores = sorted(ROOT.glob("spamosaic_human_*.spatialdata.zarr"))
    if len(stores) != 6:
        raise SystemExit(f"expected 6 stores in {ROOT}, found {len(stores)}")
    ln.connect(INSTANCE)
    plan = []
    for store in stores:
        key = f"{PREFIX}/{store.name}"
        existing = ln.Artifact.filter(key=key, is_latest=True).one_or_none()
        if existing is not None and not args.new_version:
            raise SystemExit(f"{key} already exists ({existing.uid}); pass --new-version to version it")
        plan.append((store, key, existing, describe(store)))
        print(f"{store.name}\n  -> {key}\n  {'new version of ' + existing.uid if existing else 'new artifact'}\n"
              f"  {plan[-1][3][:140]}...")

    if not args.upload:
        print("\nDry run only. Run with --upload after `lamin login`.")
        return
    ln.track()
    for store, key, existing, description in plan:
        art = ln.Artifact(str(store), key=key, description=description, revises=existing).save()
        print("uploaded", art.uid, art.key)
    ln.finish()


if __name__ == "__main__":
    main()
