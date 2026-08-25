## eden_normalize.R - main entry points

#' Normalize eDNA counts with EDEN / EDEN-P
#'
#' Drop-in alternative to rarefaction. Trains the EDEN variational
#' autoencoder on a phyloseq object, tests for phylogenetic signal in
#' dispersion (Pagel's lambda), and conditionally applies the phylogenetic
#' extension EDEN-P. Returns both a reconstructed-count phyloseq object and
#' the depth-invariant latent embedding so the user can choose the
#' representation appropriate to their downstream analysis.
#'
#' @param ps A phyloseq object containing an otu_table and (for EDEN-P) a
#'   phy_tree. Use \code{eden_normalize} with QIIME2 files via
#'   \code{table_qza}/\code{tree_qza} as a convenience wrapper instead.
#' @param model One of "auto" (default; Pagel test decides), "EDEN", or
#'   "EDEN-P".
#' @param n_latent Latent dimensionality (default 10).
#' @param epochs Training epochs (default 400).
#' @param warmup KL warmup epochs (default 100).
#' @param batch Mini-batch size for training (default 32).
#' @param lambda_threshold,p_threshold Pagel decision thresholds
#'   (defaults 0.30 and 0.05).
#' @param seed Random seed (default 42).
#' @param verbose Print progress (default TRUE).
#' @return An object of class \code{eden_result}: a list with
#'   \code{phyloseq} (reconstructed counts + tree),
#'   \code{latent} (depth-invariant embedding, samples x n_latent),
#'   \code{uncertainty} (per-sample posterior sigma_z),
#'   \code{model_used}, and \code{pagel} (lambda, pvalue).
#' @export
eden_from_phyloseq <- function(ps, model = c("auto", "EDEN", "EDEN-P"),
                               n_latent = 10L, epochs = 400L, warmup = 100L,
                               batch = 32L,
                               lambda_threshold = 0.30, p_threshold = 0.05,
                               seed = 42L, verbose = TRUE) {
  model <- match.arg(model)
  .eden_require_python()

  np    <- reticulate::import("numpy", convert = FALSE)
  train <- .eden_import("eden_train_api")  # thin API wrapper, see inst/python

  counts <- .eden_counts_from_ps(ps)
  samples <- rownames(counts); asvs <- colnames(counts)
  libs <- rowSums(counts)

  has_tree <- !is.null(phyloseq::phy_tree(ps, errorIfNULL = FALSE))
  if (model == "EDEN-P" && !has_tree)
    stop("model = 'EDEN-P' requires a phylogenetic tree in the phyloseq object.")

  if (verbose) message(sprintf(
    "EDEN: %d samples, %d ASVs, %.1f%% zeros, library %.0f-%.0f (%.1fx)",
    nrow(counts), ncol(counts), 100 * mean(counts == 0),
    min(libs), max(libs), max(libs) / min(libs)))

  ## --- 1. train base EDEN to get dispersion theta for the Pagel test ---
  if (verbose) message("EDEN: training base model ...")
  base <- train$train_eden(
    counts = np$array(counts, dtype = "float32"),
    libs   = np$array(as.numeric(libs), dtype = "float32"),
    model  = "EDEN", n_latent = as.integer(n_latent),
    epochs = as.integer(epochs), warmup = as.integer(warmup),
    batch  = as.integer(batch),
    seed   = as.integer(seed))
  theta <- as.numeric(reticulate::py_to_r(base$theta))

  ## --- 2. decide model ---
  pagel <- list(lambda = NA_real_, pvalue = NA_real_, use_p = FALSE)
  chosen <- "EDEN"
  if (model %in% c("auto", "EDEN-P") && has_tree) {
    tree <- phyloseq::phy_tree(ps)
    pagel <- .eden_pagel(theta, asvs, tree, lambda_threshold, p_threshold)
    if (verbose && !is.na(pagel$lambda))
      message(sprintf("EDEN: Pagel lambda = %.4f (p = %.3g)",
                      pagel$lambda, pagel$pvalue))
    if (model == "EDEN-P") chosen <- "EDEN-P"
    else if (model == "auto" && isTRUE(pagel$use_p)) chosen <- "EDEN-P"
  }

  ## --- 3. final fit (reuse base if plain EDEN; else fit EDEN-P) ---
  if (chosen == "EDEN") {
    fit <- base
  } else {
    if (verbose) message("EDEN: phylogenetic signal selected -> training EDEN-P ...")
    C <- .eden_build_kernel(pagel$tree_pruned, asvs, pagel$common_asvs)
    fit <- train$train_eden(
      counts = np$array(counts, dtype = "float32"),
      libs   = np$array(as.numeric(libs), dtype = "float32"),
      model  = "EDEN-P", n_latent = as.integer(n_latent),
      epochs = as.integer(epochs), warmup = as.integer(warmup),
      batch  = as.integer(batch),
      seed   = as.integer(seed),
      kernel = np$array(C, dtype = "float32"))
  }

  latent <- as.matrix(reticulate::py_to_r(fit$latent))
  unc    <- as.matrix(reticulate::py_to_r(fit$uncertainty))
  recon  <- as.matrix(reticulate::py_to_r(fit$reconstructed))
  rownames(latent) <- samples; colnames(latent) <- paste0("Dim", seq_len(ncol(latent)))
  rownames(unc)    <- samples
  rownames(recon)  <- samples; colnames(recon) <- asvs

  ## --- 4. build reconstructed-count phyloseq (drop-in replacement) ---
  rec_int <- round(recon); rec_int[rec_int < 0] <- 0
  otu_new <- phyloseq::otu_table(t(rec_int), taxa_are_rows = TRUE)
  parts <- list(otu_new, phyloseq::sample_data(ps))
  if (has_tree) parts <- c(parts, list(phyloseq::phy_tree(ps)))
  tt <- phyloseq::tax_table(ps, errorIfNULL = FALSE)
  if (!is.null(tt)) parts <- c(parts, list(tt))
  ps_eden <- do.call(phyloseq::merge_phyloseq, parts)

  out <- list(phyloseq = ps_eden, latent = latent, uncertainty = unc,
              reconstructed_counts = rec_int, model_used = chosen,
              pagel = list(lambda = pagel$lambda, pvalue = pagel$pvalue))
  class(out) <- c("eden_result", "list")
  out
}

#' Normalize eDNA counts from QIIME2 artifacts with EDEN / EDEN-P
#'
#' Convenience wrapper that reads QIIME2 \code{.qza} files into a phyloseq
#' object (via qiime2R) and calls \code{eden_from_phyloseq}.
#'
#' @param table_qza Path to a feature table .qza.
#' @param tree_qza Path to a rooted tree .qza (optional; enables EDEN-P).
#' @param taxonomy_qza Path to a taxonomy .qza (optional).
#' @param metadata Path to a sample metadata .tsv (optional).
#' @param ... Passed to \code{eden_from_phyloseq}.
#' @return An \code{eden_result} object.
#' @export
eden_normalize <- function(table_qza, tree_qza = NULL, taxonomy_qza = NULL,
                           metadata = NULL, ...) {
  if (!requireNamespace("qiime2R", quietly = TRUE))
    stop("Reading .qza files needs qiime2R: ",
         "remotes::install_github('jbisanz/qiime2R')")
  args <- list(features = table_qza)
  if (!is.null(tree_qza))     args$tree     <- tree_qza
  if (!is.null(taxonomy_qza)) args$taxonomy <- taxonomy_qza
  if (!is.null(metadata))     args$metadata <- metadata
  ps <- do.call(qiime2R::qza_to_phyloseq, args)
  res <- eden_from_phyloseq(ps, ...)
  ## qza_to_phyloseq attaches taxonomy to the INPUT; re-attach to the
  ## normalized output too so it survives EDEN reconstruction
  if (!is.null(taxonomy_qza))
    res <- eden_add_taxonomy(res, taxonomy_qza = taxonomy_qza)
  res
}
