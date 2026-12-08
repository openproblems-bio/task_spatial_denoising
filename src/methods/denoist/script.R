library(DenoIST, warn.conflicts = FALSE)
library(Matrix, warn.conflicts = FALSE)

## VIASH START
par <- list(
  input_train = "resources_test/task_spatial_denoising/mouse_brain_xenium/train.anndata.zarr",
  output = "prediction.anndata.zarr",
  distance = NULL,
  nbins = 200,
  posterior_cutoff = 0.6,
  n_inits = 10,
  max_genes = NULL
)
meta <- list(name = "denoist", resources_dir = "src/utils", cpus = NULL)
## VIASH END

source(file.path(meta$resources_dir, "prediction_io.R"))

cat(">> Load data\n")
train <- read_train_counts(par$input_train)
coords <- train$spatial
colnames(coords) <- c("x", "y")

distance <- par$distance
if (is.null(distance)) {
  nn <- dbscan::kNN(coords, k = 1)$dist[, 1]
  distance <- 5 * median(nn[nn > 0])
}
cat(">> Neighbourhood radius:", distance, "\n")

# genes x cells, as DenoIST expects
mat <- Matrix(t(train$counts), sparse = TRUE)
rownames(mat) <- train$var_names
colnames(mat) <- train$obs_names

# by default all genes; otherwise only the genes with the most counts, the others keep their
# observed counts
observed <- mat
if (!is.null(par$max_genes) && par$max_genes < nrow(mat)) {
  mat <- mat[order(Matrix::rowSums(mat), decreasing = TRUE)[seq_len(par$max_genes)], , drop = FALSE]
}

cat(">> Transcripts at cell centroids\n")
# one row per molecule, placed at the centroid of its cell
nz <- summary(as(mat, "TsparseMatrix"))
reps <- rep(seq_len(nrow(nz)), nz$x)
tx <- data.frame(
  x = coords[nz$j[reps], 1],
  y = coords[nz$j[reps], 2],
  gene = rownames(mat)[nz$i[reps]]
)

ncores <- if (is.null(meta$cpus)) parallel::detectCores() else meta$cpus
cat(">> Run DenoIST on", ncores, "cores\n")
set.seed(0)
res <- denoist(
  mat = mat,
  tx = tx,
  coords = as.data.frame(coords),
  distance = distance,
  nbins = par$nbins,
  posterior_cutoff = par$posterior_cutoff,
  n_inits = par$n_inits,
  cl = ncores
)

cat(">> Removed", round(100 * (1 - sum(res$adjusted_counts) / sum(mat)), 1), "% of the counts\n")
observed[rownames(mat), ] <- res$adjusted_counts
denoised <- t(as.matrix(observed))

cat(">> Write output\n")
write_prediction(denoised, train, meta$name, par$output)
