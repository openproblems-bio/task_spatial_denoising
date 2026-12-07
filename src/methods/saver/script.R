library(SAVER, warn.conflicts = FALSE)
library(Matrix, warn.conflicts = FALSE)

## VIASH START
par <- list(
  input_train = "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  output = "prediction.anndata.zarr",
  max_genes = NULL
)
meta <- list(name = "saver", resources_dir = "src/utils", cpus = NULL)
## VIASH END

source(file.path(meta$resources_dir, "prediction_io.R"))

cat(">> Load data\n")
train <- read_train_counts(par$input_train)
ncores <- if (is.null(meta$cpus)) parallel::detectCores() else meta$cpus

cat(">> Run SAVER on", ncores, "cores\n")
# SAVER takes genes x cells and returns the posterior mean on the scale of the input counts
# observations and genes without training counts are left at 0
keep_obs <- rowSums(train$counts) > 0
keep_var <- colSums(train$counts) > 0
# a sparse matrix: SAVER checks `class(x)`, which has two elements for a dense matrix in R >= 4
data <- as(t(train$counts[keep_obs, keep_var, drop = FALSE]), "CsparseMatrix")
rownames(data) <- train$var_names[keep_var]
colnames(data) <- train$obs_names[keep_obs]
denoised <- matrix(0, nrow(train$counts), ncol(train$counts))
if (is.null(par$max_genes) || par$max_genes >= nrow(data)) {
  estimate <- saver(data, ncores = ncores, estimates.only = TRUE)
  denoised[keep_obs, keep_var] <- t(as.matrix(estimate))
} else {
  # recover the genes with the most counts; the others keep their observed counts
  pred <- order(Matrix::rowSums(data), decreasing = TRUE)[seq_len(par$max_genes)]
  estimate <- saver(data, ncores = ncores, estimates.only = TRUE, pred.genes = pred, pred.genes.only = TRUE)
  observed <- t(as.matrix(data))
  observed[, pred] <- t(as.matrix(estimate))
  denoised[keep_obs, keep_var] <- observed
}

cat(">> Write output\n")
write_prediction(denoised, train, meta$name, par$output)
