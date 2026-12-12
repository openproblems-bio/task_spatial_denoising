# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "fsspec", "aiohttp", "requests", "numpy", "numcodecs", "pandas", "pyarrow", "scipy",
#   "anndata>=0.11", "zarr>=3",
# ]
# ///
"""Crop the 10x Atera WTA preview of human cervical cancer into a SpatialData store, without
downloading it.

The 10x output bundle is one 89 GB zip. This script reads only what a crop needs, with HTTP range
requests, from members that are stored uncompressed in it: `cells.parquet` (centroids),
`transcripts.zarr.zip` (molecules in 250 um tiles), `cells.zarr.zip` (the cell segmentation mask),
`cell_feature_matrix.zarr.zip` (the counts) and `analysis.zarr.zip` (graph-based clusters). It reads
well under 1 GB.

The crop is the square around the centre of the tissue that holds `--n_cells` cell centroids. The
tiles have no cell of each molecule, so molecules are assigned to cells with the cell mask, as
Xenium Onboard Analysis does. The store holds:

* `tables/table`: the 10x counts of the 18,028 genes (`layers['counts']`), cell centroids in um
  (`obsm['spatial']`), `obs['cell_id']`, the graph-based clusters (`obs['cluster_10x']`) and the
  dataset metadata (`uns`);
* `points/transcripts`: the molecules with a quality value of at least 20 of the genes, of the kept
  cells and those in no cell inside the square (`cell_id` UNASSIGNED); molecules of cells outside
  the crop are left out. Positions in um, as the table;
* the dataset metadata as attributes of the store.

The counts are checked against counts of the assigned molecules; the script stops if they differ.

    uv run scripts/create_test_resources/atera_cervical_cancer.py \\
      --output output/atera_human_cervical_cancer.spatialdata.zarr
"""

import argparse
import datetime
import io
import json
import shutil
import struct
import zipfile
from pathlib import Path

import anndata as ad
import fsspec
import numcodecs
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.sparse as sp

URL = (
  "https://s3-us-west-2.amazonaws.com/10x.files/samples/atera/dev/"
  "WTA_Preview_FFPE_Cervical_Cancer/WTA_Preview_FFPE_Cervical_Cancer_outs.zip"
)
PAGE = "https://www.10xgenomics.com/datasets/atera-wta-ffpe-human-cervical-cancer"
TILE = 250.0  # um, the size of the level-0 tiles of transcripts.zarr
MIN_QV = 20

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--output", required=True, help="the .spatialdata.zarr store to write")
parser.add_argument("--url", default=URL, help="the 10x output bundle (outs.zip)")
parser.add_argument("--n_cells", type=int, default=3000, help="cells to keep (default: 3000)")
parser.add_argument("--center", type=float, nargs=2, metavar=("X", "Y"), help="centre of the crop in um (default: the median cell centroid)")
parser.add_argument("--margin", type=float, default=30.0, help="um around the square in which molecules of kept cells are looked for (default: 30)")
args = parser.parse_args()

fs = fsspec.filesystem("http")


class Window(io.RawIOBase):
  """A read-only, seekable view of bytes [start, start + size) of a file."""

  def __init__(self, f, start, size):
    self.f, self.start, self.size, self.pos = f, start, size, 0

  def seekable(self):
    return True

  def readable(self):
    return True

  def tell(self):
    return self.pos

  def seek(self, off, whence=0):
    self.pos = {0: off, 1: self.pos + off, 2: self.size + off}[whence]
    return self.pos

  def read(self, n=-1):
    n = self.size - self.pos if n is None or n < 0 else min(n, self.size - self.pos)
    self.f.seek(self.start + self.pos)
    out = self.f.read(n)
    self.pos += len(out)
    return out

  def readinto(self, b):
    data = self.read(len(b))
    b[: len(data)] = data
    return len(data)


def local_header_sizes(blobs):
  """The lengths of the local file headers, from their first 30 bytes."""
  out = []
  for h in blobs:
    if h[:4] != b"PK\x03\x04":
      raise RuntimeError("not a zip local file header")
    n_name, n_extra = struct.unpack("<HH", h[26:30])
    out.append(30 + n_name + n_extra)
  return out


class RemoteZip:
  """A zip at `base` bytes into the file at `url`, read with range requests.

  Only members stored without compression are read in bulk (`fetch`), as every member of the zarr
  zips here is.
  """

  def __init__(self, url, base=0, size=None, raw=None):
    self.url, self.base = url, base
    self.raw = raw or fs.open(url, "rb", block_size=2**20, cache_type="readahead")
    size = size if size is not None else fs.size(url)
    self.zip = zipfile.ZipFile(Window(self.raw, base, size))
    self.info = {i.filename: i for i in self.zip.infolist()}

  def inner(self, name):
    """A zip stored inside this one."""
    i = self.info[name]
    if i.compress_type != zipfile.ZIP_STORED:
      raise RuntimeError(f"{name} is compressed: it cannot be read in parts")
    (header,) = local_header_sizes([self.fetch_raw([self.base + i.header_offset], [30])[0]])
    return RemoteZip(self.url, self.base + i.header_offset + header, i.file_size, raw=self.raw)

  def fetch_raw(self, starts, sizes, tries=5):
    """Byte ranges, fetched concurrently; ranges that fail (e.g. a dropped connection) are retried."""
    out = [None] * len(starts)
    todo = list(range(len(starts)))
    for attempt in range(tries):
      if not todo:
        break
      got = fs.cat_ranges([self.url] * len(todo), [starts[i] for i in todo], [starts[i] + sizes[i] for i in todo], batch_size=32)
      for i, g in zip(todo, got):
        if isinstance(g, bytes):
          out[i] = g
      todo = [i for i in todo if out[i] is None]
      if todo:
        print(f"   retrying {len(todo)} ranges ({type(got[0]).__name__ if not isinstance(got[0], bytes) else 'error'})", flush=True)
    if todo:
      raise RuntimeError(f"{len(todo)} ranges failed after {tries} tries")
    return out

  def fetch(self, names):
    """The bytes of several stored members, fetched concurrently."""
    infos = [self.info[n] for n in names]
    for i in infos:
      if i.compress_type != zipfile.ZIP_STORED:
        raise RuntimeError(f"{i.filename} is compressed")
    heads = self.fetch_raw([self.base + i.header_offset for i in infos], [30] * len(infos))
    starts = [self.base + i.header_offset + h for i, h in zip(infos, local_header_sizes(heads))]
    blobs = self.fetch_raw(starts, [i.file_size for i in infos])
    return dict(zip(names, blobs))

  def json(self, name):
    return json.loads(self.fetch([name])[name])


def decode(meta, blob):
  """One chunk of a zarr v2 array, as an array of the chunk's full shape."""
  raw = numcodecs.get_codec(meta["compressor"]).decode(blob) if meta["compressor"] else blob
  return np.frombuffer(raw, dtype=meta["dtype"]).reshape(meta["chunks"], order=meta["order"])


def read_arrays(z, paths, rows_only=True):
  """Whole zarr v2 arrays chunked along the first axis only, for several paths at once."""
  metas = {p: json.loads(b) for p, b in z.fetch([f"{p}/.zarray" for p in paths]).items()}
  metas = {p[: -len("/.zarray")]: m for p, m in metas.items()}
  keys = {}
  for p, m in metas.items():
    n_chunks = -(-m["shape"][0] // m["chunks"][0])
    if len(m["shape"]) > 1 and m["chunks"][1] != m["shape"][1]:
      raise RuntimeError(f"{p} is chunked along its second axis")
    sep = m.get("dimension_separator", ".")
    suffix = sep + sep.join("0" * (len(m["shape"]) - 1)) if len(m["shape"]) > 1 else ""
    keys[p] = [f"{p}/{i}{suffix}" for i in range(n_chunks)]
  blobs = z.fetch([k for ks in keys.values() for k in ks])
  return {p: np.concatenate([decode(metas[p], blobs[k]) for k in keys[p]])[: metas[p]["shape"][0]] for p in paths}


print(">> Cells", flush=True)
outer = RemoteZip(args.url)
cells = pq.read_table(io.BytesIO(outer.zip.read("cells.parquet"))).to_pandas()
experiment = json.loads(outer.zip.read("experiment.xenium"))
cx, cy = cells["x_centroid"].to_numpy(), cells["y_centroid"].to_numpy()
centre = np.array(args.center) if args.center else np.median(np.c_[cx, cy], axis=0)
cheb = np.maximum(np.abs(cx - centre[0]), np.abs(cy - centre[1]))
half = np.partition(cheb, args.n_cells - 1)[args.n_cells - 1]
kept = np.sort(np.where(cheb <= half)[0])
x0, x1, y0, y1 = centre[0] - half, centre[0] + half, centre[1] - half, centre[1] + half
print(f"   {len(cells)} cells; crop x {x0:.0f}-{x1:.0f}, y {y0:.0f}-{y1:.0f} um: {len(kept)} cells", flush=True)
ex0, ex1, ey0, ey1 = x0 - args.margin, x1 + args.margin, y0 - args.margin, y1 + args.margin

print(">> Molecules", flush=True)
tz = outer.inner("transcripts.zarr.zip")
root = tz.json(".zattrs")
grids = tz.json("grids/.zattrs")
assert grids["grid_key_names"] == ["grid_x_loc", "grid_y_loc"] and grids["grid_size"][0] == TILE, grids["grid_key_names"]
gene_names = np.array(root["gene_names"])
assert tz.json("gene_category/.zattrs")["column_names"][0] == "is_gene"
gmeta = tz.json("gene_category/.zarray")  # one chunk per category; chunk 0.0 is is_gene
assert gmeta["chunks"] == [gmeta["shape"][0], 1]
is_gene = decode(gmeta, tz.fetch(["gene_category/0.0"])["gene_category/0.0"])[:, 0].astype(bool)
tiles = [
  k for k in grids["grid_keys"][0]
  if ex0 < (int(k.split(",")[0]) + 1) * TILE and int(k.split(",")[0]) * TILE <= ex1
  and ey0 < (int(k.split(",")[1]) + 1) * TILE and int(k.split(",")[1]) * TILE <= ey1
]
fields = ["location", "gene_identity", "quality_score", "id"]
arrays = read_arrays(tz, [f"grids/0/{t}/{f}" for t in tiles for f in fields])
for t in tiles:  # the tile key is the tile's position in x, then in y
  i, j = map(int, t.split(","))
  tl = arrays[f"grids/0/{t}/location"]
  assert (tl[:, 0] >= i * TILE - 1).all() and (tl[:, 0] < (i + 1) * TILE + 1).all() and (tl[:, 1] >= j * TILE - 1).all() and (tl[:, 1] < (j + 1) * TILE + 1).all(), f"tile {t} holds molecules outside it"
tx = {f: np.concatenate([arrays[f"grids/0/{t}/{f}"] for t in tiles]) for f in fields}
del arrays
loc, gene, qv = tx["location"].astype(np.float64), tx["gene_identity"][:, 0], tx["quality_score"][:, 0]
n_read = len(loc)
keep = (loc[:, 0] >= ex0) & (loc[:, 0] < ex1) & (loc[:, 1] >= ey0) & (loc[:, 1] < ey1) & is_gene[gene] & (qv >= MIN_QV)
loc, gene, qv, ids = loc[keep], gene[keep], qv[keep], tx["id"][keep]
del tx
print(f"   {len(tiles)} tiles, {n_read} molecules read, {len(loc)} of the genes with qv >= {MIN_QV} near the crop", flush=True)

print(">> Cell mask", flush=True)
cz = outer.inner("cells.zarr.zip")
assert cz.json(".zattrs")["polygon_set_names"][1] == "cell"
to_px = read_arrays(cz, ["masks/homogeneous_transform"])["masks/homogeneous_transform"].reshape(4, 4)
assert to_px[0, 1] == to_px[1, 0] == to_px[0, 3] == to_px[1, 3] == 0, to_px
mmeta = cz.json("masks/1/.zarray")
(ch_r, ch_c), (n_r, n_c) = mmeta["chunks"], mmeta["shape"]
r0, r1 = int(ey0 * to_px[1, 1]) // ch_r, min(int(ey1 * to_px[1, 1]) // ch_r, (n_r - 1) // ch_r)
c0, c1 = int(ex0 * to_px[0, 0]) // ch_c, min(int(ex1 * to_px[0, 0]) // ch_c, (n_c - 1) // ch_c)
keys = {(r, c): f"masks/1/{r}.{c}" for r in range(r0, r1 + 1) for c in range(c0, c1 + 1)}
blobs = cz.fetch([k for k in keys.values() if k in cz.info])
mosaic = np.zeros(((r1 - r0 + 1) * ch_r, (c1 - c0 + 1) * ch_c), dtype=np.uint32)
for (r, c), k in keys.items():
  if k in blobs:  # a missing chunk is all background
    mosaic[(r - r0) * ch_r:(r - r0 + 1) * ch_r, (c - c0) * ch_c:(c - c0 + 1) * ch_c] = decode(mmeta, blobs[k])
col = np.floor(loc[:, 0] * to_px[0, 0]).astype(np.int64) - c0 * ch_c
row = np.floor(loc[:, 1] * to_px[1, 1]).astype(np.int64) - r0 * ch_r
label = mosaic[row, col].astype(np.int64)  # label k is the cell in row k - 1 of cells.parquet
# check the mask labels against the centroids of the kept cells
cpx = np.floor(cx[kept] * to_px[0, 0]).astype(np.int64) - c0 * ch_c, np.floor(cy[kept] * to_px[1, 1]).astype(np.int64) - r0 * ch_r
at_centroid = mosaic[cpx[1], cpx[0]].astype(np.int64) - 1
print(f"   {len(blobs)} mask chunks; the label at the centroid is the cell for {np.mean(at_centroid == kept):.1%} of the kept cells", flush=True)
assert np.mean(at_centroid == kept) > 0.9, "the mask labels do not match the cells"

cell_row = label - 1
pos = np.full(len(cells), -1)
pos[kept] = np.arange(len(kept))
in_kept = (cell_row >= 0) & (pos[np.maximum(cell_row, 0)] >= 0)
in_square = (loc[:, 0] >= x0) & (loc[:, 0] < x1) & (loc[:, 1] >= y0) & (loc[:, 1] < y1)
use = in_kept | ((label == 0) & in_square)
print(f"   {in_kept.sum()} molecules in the kept cells, {((label == 0) & in_square).sum()} in no cell inside the square", flush=True)

print(">> Counts", flush=True)
genes_kept = np.where(is_gene)[0]
gene_col = np.full(len(gene_names), -1)
gene_col[genes_kept] = np.arange(len(genes_kept))
from_molecules = sp.csr_matrix(
  (np.ones(in_kept.sum(), dtype=np.int32), (pos[cell_row[in_kept]], gene_col[gene[in_kept]])),
  shape=(len(kept), len(genes_kept)),
)
from_molecules.sum_duplicates()

mz = outer.inner("cell_feature_matrix.zarr.zip")
mattrs = mz.json("cell_features/.zattrs")
indptr = read_arrays(mz, ["cell_features/csc/indptr"])["cell_features/csc/indptr"].astype(np.int64)
dmeta, imeta = mz.json("cell_features/csc/data/.zarray"), mz.json("cell_features/csc/indices/.zarray")
chunk = dmeta["chunks"][0]
assert imeta["chunks"][0] == chunk and len(indptr) == len(cells) + 1
needed = sorted({c for k in kept for c in range(indptr[k] // chunk, (max(indptr[k + 1], indptr[k] + 1) - 1) // chunk + 1)})
blobs = mz.fetch([f"cell_features/csc/{a}/{c}" for a in ["data", "indices"] for c in needed])
dchunks = {c: decode(dmeta, blobs[f"cell_features/csc/data/{c}"]) for c in needed}
ichunks = {c: decode(imeta, blobs[f"cell_features/csc/indices/{c}"]) for c in needed}


def entries(chunks, a, b):
  return np.concatenate([chunks[c][max(a, c * chunk) - c * chunk:min(b, (c + 1) * chunk) - c * chunk] for c in range(a // chunk, (b - 1) // chunk + 1)]) if b > a else np.array([], dtype=np.int64)


feature_keys = np.array(mattrs["feature_keys"])
feature_types = np.array(mattrs["feature_types"])
feat_col = pd.Series(np.arange(len(genes_kept)), index=gene_names[genes_kept]).reindex(feature_keys).fillna(-1).astype(int).to_numpy()
assert set(feature_keys[feature_types == "gene"]) == set(gene_names[genes_kept]), "the genes of the matrix and the molecules differ"
rows, cols, vals = [], [], []
for r, k in enumerate(kept):
  f = entries(ichunks, indptr[k], indptr[k + 1]).astype(np.int64)
  v = entries(dchunks, indptr[k], indptr[k + 1])
  ok = feat_col[f] >= 0
  rows.append(np.full(ok.sum(), r)), cols.append(feat_col[f][ok]), vals.append(v[ok])
from_matrix = sp.csr_matrix((np.concatenate(vals).astype(np.int32), (np.concatenate(rows), np.concatenate(cols))), shape=from_molecules.shape)
diff = abs(from_matrix - from_molecules)
print(
  f"   10x counts: {from_matrix.sum()}, from the molecules: {from_molecules.sum()}; "
  f"{diff.sum()} differ ({diff.sum() / max(from_matrix.sum(), 1):.3%}), in {(np.asarray(diff.sum(axis=1)).ravel() > 0).mean():.1%} of the cells",
  flush=True,
)
assert diff.sum() <= 0.01 * from_matrix.sum(), "the 10x counts and the assigned molecules differ by more than 1%"

print(">> Clusters", flush=True)
az = outer.inner("analysis.zarr.zip")
groups = az.json("cell_groups/.zattrs")
g = groups["grouping_names"].index("gene_expression_graphclust")
arr = read_arrays(az, [f"cell_groups/{g}/indices", f"cell_groups/{g}/indptr"])
cluster = np.full(len(cells), "", dtype=object)
gi, gp = arr[f"cell_groups/{g}/indices"], arr[f"cell_groups/{g}/indptr"]
for c, name in enumerate(groups["group_names"][g]):
  cluster[gi[gp[c]:gp[c + 1]]] = name
print(f"   {len(set(cluster[kept]) - {''})} graph-based clusters in the crop", flush=True)

print(">> Write", flush=True)
n_genes = len(genes_kept)
today = datetime.date.today().isoformat()
uns = {
  "dataset_id": "atera_human_cervical_cancer",
  "dataset_name": "10x Atera WTA human cervical cancer (preview)",
  "dataset_url": PAGE,
  "dataset_summary": (
    f"Whole-transcriptome in situ imaging ({n_genes:,} genes) of FFPE human cervical cancer with a preproduction "
    f"version of 10x Atera: a crop of {len(kept):,} cells with the molecule positions."
  ),
  "dataset_description": (
    f"10x Genomics preview dataset of FFPE human cervical cancer measured with a preproduction version of the Atera "
    f"whole-transcriptome assay ({experiment.get('panel_name')}, {n_genes:,} genes, chemistry "
    f"{experiment.get('chemistry_version')}, analysis {experiment.get('analysis_sw_version')}), in outputs that "
    f"approximate Xenium Onboard Analysis v4; 10x may replace them with the final workflow's. The section has "
    f"{len(cells):,} cells. This is the square x {x0:.1f}-{x1:.1f}, y {y0:.1f}-{y1:.1f} um around the centre of the "
    f"tissue, with the {len(kept):,} cells whose centroid lies in it. Counts are 10x's cell-feature matrix of the "
    f"genes; molecules with a quality value of at least {MIN_QV}, of the kept cells and in no cell inside the square, "
    f"were assigned to cells with 10x's cell segmentation mask. Read from {args.url} on {today} by "
    f"scripts/create_test_resources/atera_cervical_cancer.py in openproblems-bio/task_spatial_denoising. "
    f"License CC BY 4.0."
  ),
  "dataset_organism": "homo_sapiens",
}

obs = pd.DataFrame({
  "cell_id": cells["cell_id"].to_numpy()[kept].astype(str),
  "transcript_counts": cells["transcript_counts"].to_numpy()[kept],
  "cell_area": cells["cell_area"].to_numpy()[kept],
  "nucleus_area": cells["nucleus_area"].to_numpy()[kept],
  "cluster_10x": pd.Categorical(cluster[kept].astype(str)),
  "organism": "Homo sapiens",
  "tissue": "cervix",
})
obs.index = obs["cell_id"].to_numpy()
feature_ids = pd.Series(mattrs["feature_ids"], index=feature_keys)
var = pd.DataFrame({"feature_id": feature_ids.reindex(gene_names[genes_kept]).to_numpy(), "feature_name": gene_names[genes_kept]})
var.index = var["feature_id"].to_numpy()
assert var.index.is_unique, "duplicate gene ids"
table = ad.AnnData(layers={"counts": from_matrix}, obs=obs, var=var, obsm={"spatial": np.c_[cx[kept], cy[kept]]}, uns=dict(uns))

cell_ids = cells["cell_id"].to_numpy().astype(str)
points = pd.DataFrame({
  "x": loc[use, 0].astype(np.float32),
  "y": loc[use, 1].astype(np.float32),
  "z_location": loc[use, 2].astype(np.float32),
  "feature_name": pd.Categorical(gene_names[gene[use]]),
  "cell_id": pd.Categorical(np.where(in_kept[use], cell_ids[np.maximum(cell_row[use], 0)], "UNASSIGNED")),
  "qv": qv[use].astype(np.float32),
  "transcript_id": (ids[use, 1].astype(np.uint64) << np.uint64(32)) | ids[use, 0].astype(np.uint64),
})
assert points["transcript_id"].is_unique, "duplicate molecule ids"

out = Path(args.output)
tmp = out.with_name(out.name + ".tmp")
shutil.rmtree(tmp, ignore_errors=True)
ad.settings.zarr_write_format = 3
(tmp / "tables").mkdir(parents=True)
table.write_zarr(tmp / "tables" / "table")
(tmp / "points" / "transcripts").mkdir(parents=True)
points.to_parquet(tmp / "points" / "transcripts" / "points.parquet", index=False)


def group(path, attributes=None):
  meta = {"zarr_format": 3, "node_type": "group", "attributes": attributes or {}}
  (path / "zarr.json").write_text(json.dumps(meta, indent=2))


xy = [{"name": "x", "type": "space", "unit": "micrometer"}, {"name": "y", "type": "space", "unit": "micrometer"}]
group(tmp, {"spatialdata_attrs": {"version": "0.2"}, **uns})
group(tmp / "tables")
group(tmp / "points")
group(tmp / "points" / "transcripts", {
  "encoding-type": "ngff:points",
  "axes": ["x", "y"],
  "coordinateTransformations": [{"type": "identity", "input": {"name": "xy", "axes": xy}, "output": {"name": "global", "axes": xy}}],
  "spatialdata_attrs": {"instance_key": "cell_id", "feature_key": "feature_name", "version": "0.2"},
})
shutil.rmtree(out, ignore_errors=True)
tmp.rename(out)
print(f">> Wrote {out}: {table.n_obs} cells x {table.n_vars} genes, {len(points)} molecules", flush=True)
