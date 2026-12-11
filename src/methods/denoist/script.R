library(DenoIST, warn.conflicts = FALSE)
library(Matrix, warn.conflicts = FALSE)

## VIASH START
par <- list(
  input_train = "resources_test/task_spatial_denoising/mouse_brain_xenium/train.anndata.zarr",
  output = "prediction.anndata.zarr",
  distance = NULL,
  distance_nn = 5,
  nbins = 200,
  posterior_cutoff = 0.6,
  n_inits = 10,
  max_genes = NULL,
  max_genes_transcriptome = NULL,
  use_transcripts = TRUE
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
  distance <- par$distance_nn * median(nn[nn > 0])
}
cat(">> Neighbourhood radius:", distance, "\n")

# genes x cells, as DenoIST expects
mat <- Matrix(t(train$counts), sparse = TRUE)
rownames(mat) <- train$var_names
colnames(mat) <- train$obs_names

# by default all genes; otherwise only the genes with the most counts, the others keep their
# observed counts
observed <- mat
# whole-transcriptome data (sequencing-based, more than 10,000 genes) can use a gene cap of its own
max_genes <- par$max_genes
if (!is.null(par$max_genes_transcriptome) && nrow(mat) > 10000) {
  max_genes <- par$max_genes_transcriptome
}
if (!is.null(max_genes)) cat(">> Using the", min(max_genes, nrow(mat)), "genes with the most counts\n")
if (!is.null(max_genes) && max_genes < nrow(mat)) {
  mat <- mat[order(Matrix::rowSums(mat), decreasing = TRUE)[seq_len(max_genes)], , drop = FALSE]
}

# one row per molecule: the real positions of the training molecules if the dataset has them
# (Xenium), and the centroid of its cell for the others
centroid_molecules <- function(counts) {
  nz <- summary(as(counts, "TsparseMatrix"))
  nz <- nz[nz$x > 0, , drop = FALSE]
  reps <- rep(seq_len(nrow(nz)), nz$x)
  data.frame(
    x = coords[nz$j[reps], 1],
    y = coords[nz$j[reps], 2],
    gene = rownames(counts)[nz$i[reps]],
    qv = rep(40, length(reps))
  )
}

positions <- if (isTRUE(par$use_transcripts)) read_train_transcripts(par$input_train) else NULL
if (is.null(positions)) {
  cat(">> Transcripts at cell centroids\n")
  tx <- centroid_molecules(mat)
} else {
  positions <- positions[positions$gene %in% rownames(mat), , drop = FALSE]
  in_cell <- positions$cell != ""
  # molecules of each cell and gene that have a position
  placed <- Matrix::sparseMatrix(
    i = match(positions$gene[in_cell], rownames(mat)),
    j = match(positions$cell[in_cell], colnames(mat)),
    x = 1, dims = dim(mat)
  )
  missing <- mat - placed
  missing[missing < 0] <- 0
  tx <- rbind(
    data.frame(x = positions$x, y = positions$y, gene = positions$gene, qv = positions$qv),
    centroid_molecules(missing)
  )
  cat(">> Molecule positions:", sum(in_cell), "in cells,", sum(!in_cell), "outside cells,",
      sum(missing), "at cell centroids\n")
}

ncores <- if (is.null(meta$cpus)) parallel::detectCores() else meta$cpus
cat(">> Run DenoIST on", ncores, "cores\n")
# DenoIST catches the error of each cell's fit and then keeps that cell's counts as they are. With
# some random seeds its background model gives missing offsets and every cell fails, so the
# output equals the input (seen on CosMx section 221 with seed 0). Retry with other seeds then.
run_denoist <- function(seed) {
  set.seed(seed)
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
  res$n_failed <- sum(vapply(res$params, function(p) length(p$pi) == 1 && is.na(p$pi), logical(1)))
  cat(">> Seed ", seed, ": the fit failed for ", res$n_failed, " of ", ncol(mat), " cells\n", sep = "")
  res
}
res <- run_denoist(0)
for (seed in 1:3) {
  if (res$n_failed <= 0.5 * ncol(mat)) break
  res <- run_denoist(seed)
}
if (res$n_failed > 0.5 * ncol(mat)) {
  warning("DenoIST failed for most cells with every seed tried; those cells keep their counts")
}

cat(">> Removed", round(100 * (1 - sum(res$adjusted_counts) / sum(mat)), 1), "% of the counts\n")
observed[rownames(mat), ] <- res$adjusted_counts
denoised <- t(as.matrix(observed))

cat(">> Write output\n")
write_prediction(denoised, train, meta$name, par$output)
