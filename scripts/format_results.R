format_results <- function(cao, gene_ids) {

  # Extract cluster-free DE results
  res <- cao$test.results[["cluster.free.de"]]
  z <- res$z
  z_adj <- res$z.adj

  stopifnot(identical(dimnames(z), dimnames(z_adj)))

  # Aggregate absolute Z-scores
  scores_raw <- Matrix::colSums(abs(z), na.rm = TRUE)
  scores_adj <- Matrix::colSums(abs(z_adj), na.rm = TRUE)

  # Identify genes with valid local comparisons
  cm <- cao$getJointCountMatrix(raw = FALSE)

  if (!identical(rownames(cm), rownames(z))) {
    cm <- cm[rownames(z), , drop = FALSE]
  }

  n_expressed <- Matrix::colSums(
    cm > .Machine$double.eps
  )[colnames(z)]

  n_invalid <- Matrix::colSums(is.na(z))

  stopifnot(all(n_invalid <= n_expressed))

  tested_genes <- n_expressed > n_invalid

  # Align results with original gene IDs
  score <- unname(scores_raw[gene_ids])
  score_adj <- unname(scores_adj[gene_ids])
  tested <- unname(tested_genes[gene_ids])

  # Mark untested genes
  tested[is.na(tested)] <- FALSE
  score[!tested] <- NA_real_
  score_adj[!tested] <- NA_real_

  data.frame(
    gene = gene_ids,
    padj = NA_real_,
    tested = tested,
    score = score,
    score_adj = score_adj
  )
}
