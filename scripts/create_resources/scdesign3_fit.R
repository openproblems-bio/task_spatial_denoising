# Fit scDesign3 to one spot or sequencing-based crop and draw counts from the fit
# (scripts/create_resources/scdesign3_spatial.py writes the input and reads the output).
#
#   Rscript scripts/create_resources/scdesign3_fit.R <dir> <n_cores> <seed> [<seed> ...]
#
# <dir>/counts.mtx (genes x spots), <dir>/genes.txt, <dir>/obs.csv (spot, cell_type, x, y).
# Model per gene, as the scDesign3 spatial examples: a negative binomial GAM with
#   mu ~ cell_type + s(x, y, bs = "gp", k = 50)
# (mgcv), and a Gaussian copula for the gene-gene correlation. Writes <dir>/true_mu.csv.gz (the fitted
# mean of each spot and gene, extract_para()'s mean_mat), <dir>/sigma.csv.gz and, per seed,
# <dir>/counts_seed<s>.mtx (simu_new() on the same spots).
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
n_cores <- as.integer(args[2])
seeds <- as.integer(args[-(1:2)])
lib <- Sys.getenv("R_SCDESIGN3_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({
  library(scDesign3)
  library(SingleCellExperiment)
  library(Matrix)
})
cat("scDesign3", as.character(packageVersion("scDesign3")), "\n")

counts <- as(readMM(file.path(dir, "counts.mtx")), "CsparseMatrix")
genes <- readLines(file.path(dir, "genes.txt"))
obs <- read.csv(file.path(dir, "obs.csv"), stringsAsFactors = FALSE)
rownames(counts) <- genes
colnames(counts) <- obs$spot
# coordinates scaled to [0, 1] for the smooth
rng <- max(diff(range(obs$x)), diff(range(obs$y)))
cd <- data.frame(cell_type = factor(obs$cell_type),
                 spatial1 = (obs$x - min(obs$x)) / rng,
                 spatial2 = (obs$y - min(obs$y)) / rng,
                 row.names = obs$spot)
sce <- SingleCellExperiment(list(counts = counts), colData = cd)

mu_formula <- "cell_type + s(spatial1, spatial2, bs = 'gp', k = 50)"
t0 <- Sys.time()
data <- construct_data(sce = sce, assay_use = "counts", celltype = "cell_type", pseudotime = NULL,
                       spatial = c("spatial1", "spatial2"), other_covariates = NULL, corr_by = "1")
marginal <- fit_marginal(data = data, predictor = "gene", mu_formula = mu_formula, sigma_formula = "1",
                         family_use = "nb", n_cores = n_cores, usebam = FALSE, parallelization = "mcmapply")
cat("marginals fitted in", format(Sys.time() - t0), "\n")
para <- extract_para(sce = sce, marginal_list = marginal, n_cores = n_cores, family_use = "nb",
                     new_covariate = data$newCovariate, data = data$dat, parallelization = "mcmapply")
mean_mat <- para$mean_mat  # spots x genes
stopifnot(all(rownames(mean_mat) == obs$spot))  # genes scDesign3 filters out are missing
write.csv(mean_mat, gzfile(file.path(dir, "true_mu.csv.gz")))
write.csv(para$sigma_mat, gzfile(file.path(dir, "sigma.csv.gz")))
for (seed in seeds) {
  set.seed(seed)
  copula <- fit_copula(sce = sce, assay_use = "counts", marginal_list = marginal, family_use = "nb",
                       copula = "gaussian", n_cores = n_cores, input_data = data$dat,
                       parallelization = "mcmapply")
  set.seed(seed)
  new_count <- simu_new(sce = sce, mean_mat = mean_mat, sigma_mat = para$sigma_mat, zero_mat = para$zero_mat,
                        quantile_mat = NULL, copula_list = copula$copula_list, n_cores = n_cores,
                        family_use = "nb", input_data = data$dat, new_covariate = data$newCovariate,
                        important_feature = copula$important_feature, filtered_gene = data$filtered_gene,
                        parallelization = "mcmapply")  # genes x spots
  stopifnot(all(colnames(new_count) == obs$spot))
  writeMM(as(new_count, "CsparseMatrix"), file.path(dir, sprintf("counts_seed%d.mtx", seed)))
  writeLines(rownames(new_count), file.path(dir, sprintf("genes_seed%d.txt", seed)))
  cat("seed", seed, "drawn\n")
}
cat("done in", format(Sys.time() - t0), "\n")
