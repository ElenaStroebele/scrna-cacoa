format_results <- function(cao, gene_ids) {

  scores_raw <- cao$getMostChangedGenes(
    n = length(gene_ids),
    method = "z"
  )

  scores_adj <- cao$getMostChangedGenes(
    n = length(gene_ids),
    method = "z.adj"
  )

  score <- unname(scores_raw[gene_ids])
  score_adj <- unname(scores_adj[gene_ids])

  data.frame(
    gene = gene_ids,
    padj = NA_real_,
    tested = !is.na(score),
    score = score,
    score_adj = score_adj
  )
}
