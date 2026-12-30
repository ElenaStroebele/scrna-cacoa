library(cacoa)

run_cacoa <- function(input, threads = 2) {

  cao <- Cacoa$new(
    input$seurat,
    sample.groups = input$sample.groups,
    cell.groups = input$cell.groups,
    sample.per.cell = input$sample.per.cell,
    ref.level = "reference",
    target.level = "query",
    graph.name = "RNA_nn",
    embedding = input$embedding
  )

  cao$estimateClusterFreeDE(
    n.top.genes = input$n_genes,
    min.expr.frac = 0,
    adjust.pvalues = TRUE,
    smooth = TRUE,
    n.cores = threads,
    verbose = TRUE
  )

  return(cao)
}
