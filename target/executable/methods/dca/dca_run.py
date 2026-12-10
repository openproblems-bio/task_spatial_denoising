"""Run DCA in its own Python 3.8 environment: dca_run.py <counts.npz> <output.npy> <ae_type> <hidden sizes> <epochs> <threads>"""
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp
from dca.api import dca

counts_path, out_path, ae_type, hidden, epochs, threads = sys.argv[1:7]
adata = ad.AnnData(X=sp.load_npz(counts_path).astype(np.float32))
dca(
  adata,
  mode="denoise",
  ae_type=ae_type,
  hidden_size=tuple(int(h) for h in hidden.split(",")),
  epochs=int(epochs),
  threads=int(threads),
  random_state=0,
  verbose=False,
)
# in denoise mode, X is the fitted mean on the scale of the counts
np.save(out_path, np.asarray(adata.X, dtype=np.float64))
