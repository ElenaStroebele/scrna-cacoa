library(SingleCellExperiment)
library(Seurat)
library(Matrix)

prepare_input <- function(sce, knn = 50) {

  options(Seurat.object.assay.version = "v3")

  stopifnot(
    "embedding" %in% reducedDimNames(sce),
    !anyNA(sce$sample),
    !anyNA(sce$condition),
    setequal(unique(as.character(sce$condition)),
             c("reference", "query"))
  )

  if (!"logcounts" %in% assayNames(sce)) {
    sce <- scuttle::logNormCounts(sce)
  }

  seurat <- CreateSeuratObject(
    counts = as(counts(sce), "dgCMatrix")
  )

  seurat[["RNA"]]@data <- as(
    logcounts(sce), "dgCMatrix"
  )

  embedding <- reducedDim(sce, "embedding")

  rownames(embedding) <- colnames(sce)
  colnames(embedding) <- paste0(
    "PC_", seq_len(ncol(embedding))
  )

  seurat[["pca"]] <- CreateDimReducObject(
    embeddings = embedding,
    key = "PC_",
    assay = "RNA"
  )

  seurat <- FindNeighbors(
    seurat,
    reduction = "pca",
    dims = seq_len(ncol(embedding)),
    k.param = knn
  )

  metadata <- unique(data.frame(
    sample = as.character(sce$sample),
    condition = as.character(sce$condition)
  ))

  stopifnot(!anyDuplicated(metadata$sample))

  list(
    seurat = seurat,
    embedding = embedding,
    n_genes = nrow(sce),

    sample.groups = setNames(
      metadata$condition,
      metadata$sample
    ),

    sample.per.cell = setNames(
      as.character(sce$sample),
      colnames(sce)
    ),

    cell.groups = setNames(
      rep("combined", ncol(sce)),
      colnames(sce)
    )
  )
}
