library(SAVER, warn.conflicts = FALSE)
library(Matrix, warn.conflicts = FALSE)

## VIASH START
par <- list(
  input_train = "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  output = "prediction.anndata.zarr",
  max_genes = NULL,
  pred_genes = NULL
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
denoised[keep_obs, keep_var] <- t(as.matrix(data))
# by default all genes; otherwise only the genes with the most counts are used and recovered,
# and the others keep their observed counts
genes <- seq_len(nrow(data))
if (!is.null(par$max_genes) && par$max_genes < nrow(data)) {
  genes <- order(Matrix::rowSums(data), decreasing = TRUE)[seq_len(par$max_genes)]
}
# optionally, SAVER's own speed-up: the regression prediction only for the pred_genes genes with the
# most counts; the other genes get SAVER's estimate under its null model (shrunk towards their mean)
x <- data[genes, , drop = FALSE]
pred <- NULL
if (!is.null(par$pred_genes) && par$pred_genes < nrow(x)) {
  pred <- order(Matrix::rowSums(x), decreasing = TRUE)[seq_len(par$pred_genes)]
  cat(">> Regression prediction for the", par$pred_genes, "genes with the most counts\n")
}
estimate <- saver(x, ncores = ncores, estimates.only = TRUE, pred.genes = pred, pred.genes.only = FALSE)
denoised[keep_obs, which(keep_var)[genes]] <- t(as.matrix(estimate))

cat(">> Write output\n")
write_prediction(denoised, train, meta$name, par$output)
