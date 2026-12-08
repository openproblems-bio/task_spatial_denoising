library(ALRA, warn.conflicts = FALSE)

## VIASH START
par <- list(
  input_train = "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  output = "prediction.anndata.zarr",
  norm = "log"
)
meta <- list(name = "alra", resources_dir = "src/utils")
## VIASH END

source(file.path(meta$resources_dir, "prediction_io.R"))

cat(">> Load data\n")
train <- read_train_counts(par$input_train)

if (par$norm == "sqrt") {
  norm_fn <- sqrt
  denorm_fn <- function(x) x^2
} else {
  norm_fn <- log1p
  denorm_fn <- expm1
}

cat(">> Normalise\n")
lib <- rowSums(train$counts)
# counts per 10,000, as in the ALRA paper (the log of proportions would be nearly linear)
data <- norm_fn(1e4 * sweep(train$counts, 1, pmax(lib, 1), "/"))

cat(">> Run ALRA\n")
set.seed(0)
# ALRA picks the rank itself, but needs at least a few more genes and cells than that rank
K <- min(100, nrow(data) - 1, ncol(data) - 1)
k <- choose_k(data, K = K, noise_start = floor(0.8 * K))$k
data <- alra(data, k = k)$A_norm_rank_k_cor_sc

cat(">> Back to the scale of the training counts\n")
denoised <- sweep(pmax(denorm_fn(data), 0) / 1e4, 1, lib, "*")

cat(">> Write output\n")
write_prediction(denoised, train, meta$name, par$output)
