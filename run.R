#!/usr/bin/env Rscript

library(argparse)

source("src/main.R")

parser <- ArgumentParser(
  description = "Cluster-free differential expression using Cacoa"
)

parser$add_argument(
  "--output_dir",
  type = "character",
  required = TRUE
)

parser$add_argument(
  "--name",
  type = "character",
  required = TRUE
)

parser$add_argument(
  "--data.sce",
  dest = "data_sce",
  type = "character",
  required = TRUE
)

parser$add_argument(
  "--output",
  dest = "output_specs",
  type = "character",
  action = "append",
  default = NULL
)

parser$add_argument(
  "--knn",
  type = "integer",
  default = 50
)

parser$add_argument(
  "--threads",
  type = "integer",
  default = 2
)

parser$add_argument(
  "--check-output",
  dest = "check_output",
  action = "store_true",
  default = FALSE
)

args <- parser$parse_args()

process_data(args)
