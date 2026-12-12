library(decontX, warn.conflicts = FALSE)
library(Matrix, warn.conflicts = FALSE)

## VIASH START
par <- list(
  input_train = "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  output = "prediction.anndata.zarr"
)
meta <- list(name = "decontx", resources_dir = "src/utils")
## VIASH END

source(file.path(meta$resources_dir, "prediction_io.R"))

cat(">> Load data\n")
train <- read_train_counts(par$input_train)

# the cell type labels, if the training data has them (the training files of this task have none,
# so DecontX clusters the cells itself, its default)
obs <- anndataR::read_zarr(par$input_train)$obs
z <- if ("cell_type" %in% colnames(obs)) as.character(obs[["cell_type"]]) else NULL

# DecontX takes genes x cells; observations and genes without training counts are left at 0
keep_obs <- rowSums(train$counts) > 0
keep_var <- colSums(train$counts) > 0
data <- as(t(train$counts[keep_obs, keep_var, drop = FALSE]), "CsparseMatrix")
rownames(data) <- train$var_names[keep_var]
colnames(data) <- train$obs_names[keep_obs]
if (!is.null(z)) z <- z[keep_obs]

cat(">> Run DecontX", if (is.null(z)) "with its own clustering" else "with the cell type labels", "\n")
# the default parameters of decontX (no background matrix: the datasets have none)
result <- decontX(data, z = z)
cat(">> Median estimated contamination:", median(result$contamination), "\n")

denoised <- matrix(0, nrow(train$counts), ncol(train$counts))
denoised[keep_obs, keep_var] <- t(as.matrix(result$decontXcounts))

cat(">> Write output\n")
write_prediction(denoised, train, meta$name, par$output)
