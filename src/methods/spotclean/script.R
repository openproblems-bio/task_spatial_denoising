suppressPackageStartupMessages({
  library(SpotClean)
  library(Matrix)
})

## VIASH START
par <- list(
  input_train = "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  output = "prediction.anndata.zarr",
  bleeding_rate = 0.403,
  distal_rate = 0.359,
  contamination_radius = 10,
  maxit = 30L,
  tol = 1
)
meta <- list(name = "spotclean", resources_dir = "src/utils")
## VIASH END

source(file.path(meta$resources_dir, "prediction_io.R"))

# Recover the Visium array rows and columns from the spot coordinates. Returns NULL if the
# coordinates do not form a hexagonal grid with one spot per grid point. A slight affine distortion
# (from registering the spots to an image) is allowed.
visium_grid <- function(xy, tol = 0.15, min_on_grid = 0.95) {
  if (nrow(xy) < 20) return(NULL)
  nn <- RANN::nn2(xy, k = 7)
  dist <- nn$nn.dists[, -1, drop = FALSE]
  id <- nn$nn.idx[, -1, drop = FALSE]
  d <- median(dist[, 1])
  if (!is.finite(d) || d <= 0) return(NULL)
  near <- abs(dist / d - 1) < tol
  # the spots inside a hexagonal grid have 6 neighbours at the same distance
  if (mean(rowSums(near) == 6) < 0.3) return(NULL)
  v <- xy[id[near], , drop = FALSE] - xy[row(id)[near], , drop = FALSE]
  theta <- atan2(v[, 2], v[, 1])
  theta0 <- atan2(mean(sin(6 * theta)), mean(cos(6 * theta))) / 6
  # the two basis vectors: along a row (theta0) and to the next row (theta0 + 60 degrees)
  basis <- sapply(c(theta0, theta0 + pi / 3), function(a) {
    da <- atan2(sin(theta - a), cos(theta - a))
    fwd <- abs(da) < pi / 12
    back <- abs(abs(da) - pi) < pi / 12
    apply(rbind(v[fwd, , drop = FALSE], -v[back, , drop = FALSE]), 2, median)
  })
  ij <- round(sweep(xy, 2, xy[1, ]) %*% t(solve(basis)))
  # refine with a least-squares affine fit of the coordinates on the integer grid positions
  coef <- lm.fit(cbind(1, ij), xy)$coefficients
  ij_real <- sweep(xy, 2, coef[1, ]) %*% t(solve(t(coef[2:3, ])))
  ij <- round(ij_real)
  on_grid <- mean(sqrt(rowSums((ij_real - ij)^2)) < tol)
  # Visium convention: neighbours in a row are 2 array columns apart, and every other row is
  # shifted by one column
  row <- ij[, 2]
  col <- 2 * ij[, 1] + ij[, 2]
  if (on_grid < min_on_grid || anyDuplicated(cbind(row, col)) > 0) return(NULL)
  spacing <- sqrt(sum(coef[2, ]^2))
  list(
    row = row - min(row), col = col - min(col),
    # positions on the ideal grid, rows along x as on a Visium image
    imagecol = (col - min(col)) * spacing / 2,
    imagerow = (row - min(row)) * spacing * sqrt(3) / 2,
    on_grid = on_grid
  )
}

cat(">> Load data\n")
train <- read_train_counts(par$input_train)
counts <- train$counts
denoised <- counts
storage.mode(denoised) <- "double"

grid <- visium_grid(train$spatial)
if (is.null(grid)) {
  cat(">> The coordinates are not a Visium spot grid: SpotClean does not apply, returning the training counts\n")
  write_prediction(denoised, train, meta$name, par$output)
  quit(save = "no")
}
cat(">> Visium grid recovered:", length(unique(grid$row)), "rows,", length(unique(grid$col)),
  "columns,", round(100 * grid$on_grid, 1), "% of spots on the grid\n")

# The slide: every spot of the crop is a tissue spot. SpotClean estimates the bleeding rate, the
# distal rate and the kernel radius from the counts of tissue-free spots, which the data does not
# have (spotclean() fails without them), so they are set by parameters. The rest follows
# SpotClean's .SpotClean(): its gene selection, kernel and EM.
barcodes <- paste0("spot", seq_len(nrow(counts)))
genes <- make.unique(as.character(train$var_names))
raw <- as(t(counts), "CsparseMatrix")
dimnames(raw) <- list(genes, barcodes)
slide <- data.frame(
  barcode = barcodes, tissue = 1L, row = grid$row, col = grid$col,
  imagerow = grid$imagerow, imagecol = grid$imagecol
)

# createSlide()'s filter: genes with mean count at most 0.1 are not decontaminated
good <- Matrix::rowMeans(raw) > 0.1 & Matrix::rowSums(raw) > 0
raw <- raw[good, , drop = FALSE]
# SpotClean's default gene selection: highly expressed or highly variable genes; on a slide with
# only tissue spots, the scale factor of the other genes is 1, so they keep their counts
gene_keep <- if (nrow(raw) > 0) keepHighGene(raw, verbose = FALSE) else character(0)
if (length(gene_keep) == 0) {
  cat(">> No gene to decontaminate, returning the training counts\n")
  write_prediction(denoised, train, meta$name, par$output)
  quit(save = "no")
}
cat(">> Decontaminating", length(gene_keep), "of", ncol(counts), "genes on", nrow(counts), "spots\n")

dist_mat <- as.matrix(dist(slide[, c("imagerow", "imagecol")]))
spot_distance <- abs(coef(lm(slide$imagecol ~ slide$col))[2])
sigma <- par$contamination_radius * spot_distance / 2
slide_weight <- exp(-dist_mat^2 / (2 * sigma^2))
slide_weight <- slide_weight / rowSums(slide_weight)

# dense matrices: the same result as sparse ones, in half the time
raw_keep <- as.matrix(raw[gene_keep, , drop = FALSE])
t0 <- Sys.time()
out <- SpotClean:::.decont_EM(
  raw_data = raw_keep,
  decont_data_init = raw_keep,
  bleed_rate = par$bleeding_rate,
  distal_rate = par$distal_rate,
  slide_weight = slide_weight,
  ts_idx = seq_len(ncol(raw)),
  maxit = par$maxit,
  tol = par$tol,
  verbose = FALSE
)
cat(">> EM finished after", length(out$loglh), "iterations in",
  round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n")

idx <- match(gene_keep, genes)
denoised[, idx] <- t(as.matrix(out$decont_data))
denoised[!is.finite(denoised)] <- 0
denoised[denoised < 0] <- 0

cat(">> Write output\n")
write_prediction(denoised, train, meta$name, par$output)
