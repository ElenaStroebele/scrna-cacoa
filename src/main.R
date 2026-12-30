source("scripts/prepare_input.R")
source("scripts/run_cacoa.R")
source("scripts/format_results.R")

resolve_output_file <- function(args) {

  outputs <- as.character(
    unlist(args[["output_specs"]], use.names = FALSE)
  )
  outputs <- outputs[!is.na(outputs) & nzchar(outputs)]
  if (length(outputs) == 0L) {

    return(file.path(
      args$output_dir,
      paste0(args$name, ".de_genes.tsv")
    ))
  }

  prefix <- "methods.de_genes="

  output <- outputs[
    base::startsWith(outputs, prefix)
  ]

  if (length(output) != 1L) {
    stop(
      "Expected exactly one methods.de_genes output. Received: ",
      paste(outputs, collapse = ", ")
    )
  }

  output_file <- substring(
    output[[1]],
    nchar(prefix) + 1L
  )

  stopifnot(nzchar(output_file))

  return(output_file)
}


process_data <- function(args) {

  set.seed(32)

  # Validate output before expensive computations
  output_file <- resolve_output_file(args)

  cat("Output file:", output_file, "\n")

  # Test mode
  if (isTRUE(args$check_output)) {
    print(args)
    return(invisible(output_file))
  }

  dir.create(
    args$output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  dir.create(
    dirname(output_file),
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Read input
  sce <- readRDS(args$data_sce)

  print(dim(sce))
  print(table(sce$sample, sce$condition))

  gene_ids <- rownames(sce)

  # Prepare method-specific input
  input <- prepare_input(
    sce,
    knn = args$knn
  )

  rm(sce)
  gc()

  # Run Cacoa
  cao <- run_cacoa(
    input,
    threads = args$threads
  )

  # Gene-level results
  de_genes <- format_results(
    cao,
    gene_ids
  )

  # Write output
  write.table(
    de_genes,
    file = output_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

  cat("Results written to:", output_file, "\n")
}
