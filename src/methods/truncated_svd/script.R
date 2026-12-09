library(ALRA, warn.conflicts = FALSE)

## VIASH START
par <- list(
  input_train = "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  output = "prediction.anndata.zarr",
  norm = "sqrt"
)
meta <- list(name = "truncated_svd", resources_dir = "src/utils")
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
data <- norm_fn(sweep(train$counts, 1, pmax(lib, 1), "/"))

cat(">> Rank-k approximation (ALRA's choose_k and alra, without thresholding)\n")
set.seed(0)
K <- min(100, nrow(data) - 1, ncol(data) - 1)
k <- choose_k(data, K = K, noise_start = floor(0.8 * K))$k
cat("   rank", k, "\n")
data <- alra(data, k = k)$A_norm_rank_k

cat(">> Back to the scale of the training counts\n")
# square only the non-negative part, so that negative values become 0 rather than positive
denoised <- sweep(denorm_fn(pmax(data, 0)), 1, lib, "*")

cat(">> Write output\n")
write_prediction(denoised, train, meta$name, par$output)
