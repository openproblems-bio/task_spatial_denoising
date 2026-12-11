# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "pandas", "pyarrow", "numpy", "scipy"]
# ///
"""CosMx human liver (normal and hepatocellular carcinoma), with molecule positions.

Source: the Bruker Spatial Biology (NanoString) "CosMx SMI Human Liver FFPE Dataset", the CosMx data
of the resolVI paper (Ergen and Yosef 2026, Nat Methods): one FFPE section of normal human liver and
one of hepatocellular carcinoma, Human Universal Cell Characterization panel (1,000 genes), commercial
CosMx SMI. Landing page:
https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/human-liver-rna-ffpe-dataset/
Its "All Data Files" button opens two zip files without a form:

  https://smi-public.objects.liquidweb.services/NormalLiverFiles.zip  (375 GB)
  https://smi-public.objects.liquidweb.services/LiverCancerFiles.zip  (502 GB)

Most of their size is morphology images. The server supports HTTP range requests, so the `download`
step reads the zip directory and extracts only the members needed (the other files on the page, the
Seurat object and TileDB array, are behind a form and are not used; so there are no cell types):

* RunSummary/latest.fovs.csv: the stage position of each field of view (FOV), columns slot, X (mm),
  Y (mm), Z, -, -, FOV;
* CellStatsDir/FOV<n>/*_Cell_Stats_F<n>.csv: the cells of each FOV (CellId, Area and CenterX/CenterY
  in pixels);
* AnalysisResults/*/FOV<n>/*__complete_code_cell_target_call_coord.csv: the molecules of each FOV
  (x, y in pixels, z, target, CellId, 0 outside cells, and CellComp), for the selected FOVs only;
* AnalysisResults/*/FOV<n>/*__total_unambiguous_complete_calls.csv: the total per target of each
  selected FOV (a check).

No licence is stated on the page; the data are publicly downloadable without login or form.

Processing, per section (`normal`, `cancer`):
* A central block of whole FOVs: FOVs sorted by their (Chebyshev) distance to the median FOV position,
  added until at least `--n_cells` (default 50,000) cells; FOVs are 0.512 mm squares, so the region is
  a near-square of about 3.6 mm.
* Positions in µm: x = local x * 0.12028 - stage X (mm) * 1000, y = local y * 0.12028 + stage Y (mm)
  * 1000. The pixel size 0.12028 µm matches the FOV spacing (0.512 mm for 4,256 pixels). The signs
  were chosen by testing the 8 axis flips and swaps: only this one makes the molecule density
  continuous across FOV borders (ratio of the density jump across borders to that within FOVs
  about 1.0 for normal, 1.2 for cancer, against 1.2 to 1.8 for the others).
* The table: the counts of each cell (CellId > 0 in its FOV) are the numbers of its molecules per
  gene, as in Bruker's flat files. Cells of Cell_Stats without molecules are kept with zero counts.
  Cell centres are CenterX/CenterY of Cell_Stats, placed like the molecules.
* Negative probes (`NegPrb*`) and false codes (`FalseCode*`, `SystemControl*`) are not genes: their
  molecules are counted per cell (`obs['n_neg_probe']`, `obs['n_false_code']`, for estimating the
  technical background), in total and outside cells (`molecule_stats`), and dropped from the table
  and from `points/transcripts`.
* Molecules outside cells in the selected FOVs are kept (cell_id ""), with `fov`, `z` and `CellComp`.
* Checks (in `molecule_stats`): the per-target molecule totals of every FOV equal
  total_unambiguous_complete_calls.csv; the molecule centroid of each cell is near its Cell_Stats
  centre.

    uv run scripts/create_resources/cosmx_liver_transcripts.py download --raw <download dir>
    uv run scripts/create_resources/cosmx_liver_transcripts.py assemble --raw <download dir> --out <out dir>
Then upload with scripts/upload_dataset.py (--max_obs 120000).
"""

import argparse
import io
import json
import os
import re
import shutil
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

PX_UM = 0.12028
SOURCES = {"normal": "https://smi-public.objects.liquidweb.services/NormalLiverFiles.zip",
           "cancer": "https://smi-public.objects.liquidweb.services/LiverCancerFiles.zip"}
DATASET_ID = "cosmx_human_liver"

parser = argparse.ArgumentParser()
parser.add_argument("step", choices=["download", "assemble"])
parser.add_argument("--raw", required=True, help="directory for the extracted zip members")
parser.add_argument("--out", help="output directory (assemble)")
parser.add_argument("--n_cells", type=int, default=50_000)
parser.add_argument("--threads", type=int, default=6)
args = parser.parse_args()
raw = Path(args.raw)


class HttpFile(io.RawIOBase):
  """A read-only, seekable file over HTTP range requests (enough for zipfile)."""

  def __init__(self, url):
    self.url, self.pos = url, 0
    with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as r:
      self.size = int(r.headers["Content-Length"])

  def seekable(self):
    return True

  def readable(self):
    return True

  def tell(self):
    return self.pos

  def seek(self, offset, whence=0):
    self.pos = {0: offset, 1: self.pos + offset, 2: self.size + offset}[whence]
    return self.pos

  def readinto(self, b):
    n = min(len(b), self.size - self.pos)
    if n <= 0:
      return 0
    req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"})
    with urllib.request.urlopen(req, timeout=600) as r:
      data = r.read()
    b[:len(data)] = data
    self.pos += len(data)
    return len(data)


def open_zip(url, buffer=1 << 20):
  return zipfile.ZipFile(io.BufferedReader(HttpFile(url), buffer_size=buffer))


def extract(url, names, dest):
  def one(name):
    target = dest / name
    if target.exists():
      return
    target.parent.mkdir(parents=True, exist_ok=True)
    z = open_zip(url, 32 << 20)
    with z.open(name) as src, open(f"{target}.part", "wb") as dst:
      shutil.copyfileobj(src, dst, 16 << 20)
    os.rename(f"{target}.part", target)

  with ThreadPoolExecutor(args.threads) as ex:
    list(ex.map(one, names))


def fov_positions(top):
  pos = pd.read_csv(top / "RunSummary" / "latest.fovs.csv", header=None, skipinitialspace=True)
  return pd.DataFrame({"x_mm": pos[1].to_numpy(float), "y_mm": pos[2].to_numpy(float)}, index=pos[6].astype(int).to_numpy())


def cell_stats(top):
  out = {}
  for f in sorted(top.glob("CellStatsDir/FOV*/*_Cell_Stats_F*.csv")):
    out[int(re.search(r"_F(\d+)\.csv$", f.name).group(1))] = f
  return out


def select_fovs(top):
  pos = fov_positions(top)
  stats = cell_stats(top)
  n = pd.Series({k: sum(1 for _ in open(f)) - 1 for k, f in stats.items()})
  pos = pos.loc[n.index]
  centre = pos.median()
  order = (pos - centre).abs().max(axis=1).sort_values(kind="stable").index
  cum = n.loc[order].cumsum()
  return sorted(order[: int((cum < args.n_cells).sum()) + 1].tolist()), int(n.sum()), len(n)


if args.step == "download":
  for section, url in SOURCES.items():
    top_name = Path(url).stem
    z = open_zip(url)
    names = [i.filename for i in z.infolist() if not i.filename.endswith("/")]
    small = [m for m in names if m.endswith("RunSummary/latest.fovs.csv") or re.search(r"_Cell_Stats_F\d+\.csv$", m)]
    extract(url, small, raw)
    fovs, _, _ = select_fovs(raw / top_name)
    pat = re.compile(r"/FOV(\d+)/[^/]*__(complete_code_cell_target_call_coord|total_unambiguous_complete_calls)\.csv$")
    big = [m for m in names if "/AnalysisResults/" in m and (mt := pat.search(m)) and int(mt.group(1)) in fovs]
    print(f">> {section}: {len(fovs)} FOVs selected, extracting {len(big)} files", flush=True)
    extract(url, big, raw)
  raise SystemExit(0)

# assemble
import anndata as ad  # noqa: E402
import scipy.sparse as sp  # noqa: E402

out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)
is_neg = lambda s: s.str.startswith("NegPrb")  # noqa: E731
is_false = lambda s: s.str.startswith("FalseCode") | s.str.startswith("SystemControl")  # noqa: E731

tables, points, stats = [], [], {}
for section, url in SOURCES.items():
  top = raw / Path(url).stem
  fovs, n_all, n_fov_all = select_fovs(top)
  pos = fov_positions(top)
  stat_files = cell_stats(top)
  s = {"fovs": fovs, "fovs_in_section": n_fov_all, "cells_in_section": n_all}
  print(f">> {section}: {len(fovs)} of {n_fov_all} FOVs", flush=True)
  cells, mols, totals_ok = [], [], []
  for fov in fovs:
    x0, y0 = -pos.loc[fov, "x_mm"] * 1000, pos.loc[fov, "y_mm"] * 1000
    c = pd.read_csv(stat_files[fov], usecols=["CellId", "Area", "CenterX", "CenterY"])
    cells.append(pd.DataFrame({"fov": fov, "cell": c["CellId"].to_numpy(int), "area_um2": c["Area"].to_numpy(float) * PX_UM ** 2,
                               "x": c["CenterX"].to_numpy(float) * PX_UM + x0, "y": c["CenterY"].to_numpy(float) * PX_UM + y0}))
    (f,) = top.glob(f"AnalysisResults/*/FOV{fov:03d}/*__complete_code_cell_target_call_coord.csv")
    m = pd.read_csv(f, usecols=["x", "y", "z", "target", "CellId", "CellComp"], engine="pyarrow")
    (g,) = top.glob(f"AnalysisResults/*/FOV{fov:03d}/*__total_unambiguous_complete_calls.csv")
    ref = pd.read_csv(g, header=None, index_col=0)[1]
    mine = m["target"].value_counts()
    totals_ok.append(bool(mine.reindex(ref.index, fill_value=0).eq(ref).all() and set(mine.index) <= set(ref.index)))
    mols.append(pd.DataFrame({"x": (m["x"].to_numpy() * PX_UM + x0).astype(np.float32), "y": (m["y"].to_numpy() * PX_UM + y0).astype(np.float32),
                              "z": m["z"].to_numpy(np.float32), "target": m["target"].astype(str), "fov": np.int16(fov),
                              "cell": m["CellId"].to_numpy(np.int32), "CellComp": m["CellComp"].astype(str)}))
  cells, tx = pd.concat(cells, ignore_index=True), pd.concat(mols, ignore_index=True)
  del mols
  s["fov_totals_equal_total_unambiguous_complete_calls"] = float(np.mean(totals_ok))
  cells["cell_id"] = section + ":" + cells["fov"].astype(str) + "_" + cells["cell"].astype(str)
  tx["cell_id"] = np.where(tx["cell"] > 0, section + ":" + tx["fov"].astype(str) + "_" + tx["cell"].astype(str), "")
  neg, false = is_neg(tx["target"]), is_false(tx["target"])
  gene = ~(neg | false)
  inside = tx["cell"] > 0
  s.update({"molecules": int(len(tx)), "molecules_outside_cells": int((~inside).sum()),
            "negative_probes": int(neg.sum()), "negative_probes_outside_cells": int((neg & ~inside).sum()),
            "false_codes": int(false.sum()), "false_codes_outside_cells": int((false & ~inside).sum()),
            "negative_probe_targets": int(tx.loc[neg, "target"].nunique()), "false_code_targets": int(tx.loc[false, "target"].nunique()),
            "gene_molecules": int(gene.sum()), "gene_molecules_outside_cells": int((gene & ~inside).sum())})
  unknown = set(tx.loc[inside, "cell_id"]) - set(cells["cell_id"])
  s["molecule_cells_not_in_cell_stats"] = len(unknown)
  per_cell = lambda mask: tx.loc[mask & inside, "cell_id"].value_counts().reindex(cells["cell_id"], fill_value=0).to_numpy()  # noqa: E731
  cells["n_neg_probe"], cells["n_false_code"] = per_cell(neg), per_cell(false)
  centroid = tx[inside & gene].groupby("cell_id")[["x", "y"]].mean().reindex(cells["cell_id"])
  s["median_centroid_offset_um"] = float(np.nanmedian(np.linalg.norm(centroid.to_numpy() - cells[["x", "y"]].to_numpy(), axis=1)))
  s["cells"] = int(len(cells))
  s["region_um"] = {"x": [float(tx["x"].min()), float(tx["x"].max())], "y": [float(tx["y"].min()), float(tx["y"].max())]}
  print(f">> {section}: {json.dumps(s)}", flush=True)
  stats[section] = s
  cells["section_id"] = section
  tables.append(cells)
  points.append(tx.loc[gene, ["x", "y", "z", "target", "cell_id", "fov", "CellComp"]].assign(section_id=section))
  del tx

cells = pd.concat(tables, ignore_index=True)
pts = pd.concat(points, ignore_index=True)
del points
genes = np.array(sorted(pts["target"].unique()))
pts["feature_name"] = pd.Categorical(pts.pop("target"), categories=genes)
for col in ["CellComp", "section_id"]:
  pts[col] = pts[col].astype("category")
row = pd.Index(cells["cell_id"]).get_indexer(pts.loc[pts["cell_id"] != "", "cell_id"])
assert (row >= 0).all()
X = sp.csr_matrix((np.ones(len(row), np.int32), (row, pts.loc[pts["cell_id"] != "", "feature_name"].cat.codes.to_numpy())),
                  shape=(len(cells), len(genes)))
X.sum_duplicates()
print(f">> table: {X.shape[0]} cells x {X.shape[1]} genes, {int(X.sum())} counts; {len(pts)} gene molecules", flush=True)

adata = ad.AnnData(
  layers={"counts": X},
  obs=pd.DataFrame({"cell_id": cells["cell_id"].to_numpy(), "section_id": cells["section_id"].to_numpy(),
                    "fov": cells["fov"].to_numpy(), "source_cell_id": cells["cell"].to_numpy(),
                    "area_um2": cells["area_um2"].to_numpy(), "n_neg_probe": cells["n_neg_probe"].to_numpy(),
                    "n_false_code": cells["n_false_code"].to_numpy()}, index=cells["cell_id"].to_numpy()),
  var=pd.DataFrame({"feature_name": genes}, index=genes),
  obsm={"spatial": cells[["x", "y"]].to_numpy(float)},
)
adata.obs["section_id"] = adata.obs["section_id"].astype("category")
n_cells = {k: v["cells"] for k, v in stats.items()}
adata.uns.update({
  "dataset_id": DATASET_ID,
  "dataset_name": "CosMx human liver, normal and hepatocellular carcinoma",
  "dataset_url": "https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/human-liver-rna-ffpe-dataset/",
  "dataset_reference": "10.1038/s41592-026-03212-9",
  "dataset_summary": f"CosMx SMI ({len(genes)} genes) FFPE human liver, a normal and a hepatocellular carcinoma section, with molecule positions.",
  "dataset_description": (
    "Bruker Spatial Biology (NanoString) CosMx SMI Human Liver FFPE dataset (Human Universal Cell Characterization "
    "panel), the CosMx data of the resolVI paper (Ergen and Yosef 2026, Nat Methods; the reference). Public download "
    "without a form, no licence stated. A central block of whole fields of view of each section "
    f"({n_cells['normal']} cells of normal liver, {n_cells['cancer']} of hepatocellular carcinoma; section_id). Counts "
    "are the cells' molecules per gene (negative probes and false codes dropped; their numbers per cell in "
    "obs['n_neg_probe'] and obs['n_false_code']). points/transcripts holds the gene molecules of the region, in µm, "
    "including those outside cells (cell_id empty). No cell types."),
  "dataset_organism": "homo_sapiens",
})

store = out / f"{DATASET_ID}.spatialdata.zarr"
shutil.rmtree(store, ignore_errors=True)
(store / "tables").mkdir(parents=True)
adata.write_zarr(store / "tables" / "table")
pdir = store / "points" / "transcripts" / "points.parquet"
pdir.mkdir(parents=True)
for i, (sec, part) in enumerate(pts.groupby("section_id", observed=True)):
  part.reset_index(drop=True).to_parquet(pdir / f"part.{i}.parquet", row_group_size=2_000_000)
axes = [{"name": a, "type": "space", "unit": "unit"} for a in ["x", "y"]]
(store / "points" / "transcripts" / "zarr.json").write_text(json.dumps({"attributes": {
  "encoding-type": "ngff:points", "axes": ["x", "y"],
  "coordinateTransformations": [{"type": "identity", "input": {"name": "xy", "axes": axes}, "output": {"name": "global", "axes": axes}}],
  "spatialdata_attrs": {"instance_key": "cell_id", "feature_key": "feature_name", "version": "0.2"},
}, "zarr_format": 3, "node_type": "group"}))
attrs = {k: v for k, v in adata.uns.items() if k.startswith("dataset_")}
attrs["molecule_stats"] = stats
(store / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": attrs}, default=str))
(out / "stats.json").write_text(json.dumps(stats, indent=2))
print(f">> Wrote {store}")
