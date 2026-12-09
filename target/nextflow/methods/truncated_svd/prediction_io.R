# Read the training counts and write a prediction from R methods.
#
# Reading uses anndataR. Writing goes through Python anndata (via reticulate), because anndataR
# writes scalar strings in `uns` as one-element arrays, which break the ids checked downstream.

read_train_counts <- function(path) {
  train <- anndataR::read_zarr(path)
  list(
    counts = as.matrix(train$layers[["counts"]]),
    obs_names = train$obs_names,
    var_names = train$var_names,
    spatial = as.matrix(train$obsm[["spatial"]])[, 1:2, drop = FALSE],
    dataset_id = train$uns[["dataset_id"]],
    normalization_id = train$uns[["normalization_id"]]
  )
}

write_prediction <- function(denoised, train, method_id, path) {
  reticulate::py_run_string("
import anndata as ad
import numpy as np
import pandas as pd

def _scalar(v):
  return str(np.asarray(v).ravel()[0])

def _write_prediction(x, obs_names, var_names, dataset_id, normalization_id, method_id, path):
  ad.AnnData(
    layers={'denoised': np.asarray(x, dtype=np.float64)},
    obs=pd.DataFrame(index=[str(v) for v in np.asarray(obs_names).ravel()]),
    var=pd.DataFrame(index=[str(v) for v in np.asarray(var_names).ravel()]),
    uns={
      'dataset_id': _scalar(dataset_id),
      'normalization_id': _scalar(normalization_id),
      'method_id': _scalar(method_id),
    },
  ).write_zarr(_scalar(path))
")
  reticulate::py$`_write_prediction`(
    denoised, train$obs_names, train$var_names, train$dataset_id,
    train$normalization_id, method_id, path
  )
}

# The positions of the training molecules (`uns['transcripts']`, only for datasets that have them),
# as a data frame with columns cell, gene, x, y and qv; NULL if there are none.
read_train_transcripts <- function(path) {
  reticulate::py_run_string("
import anndata as ad

def _read_transcripts(path):
  tx = ad.read_zarr(path).uns.get('transcripts')
  return None if tx is None else tx[['cell', 'gene', 'x', 'y', 'qv']].reset_index(drop=True)
")
  tx <- reticulate::py$`_read_transcripts`(path)
  if (is.null(tx)) NULL else as.data.frame(tx)
}
