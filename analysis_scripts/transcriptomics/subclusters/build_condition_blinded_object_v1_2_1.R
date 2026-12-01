#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1, width = 180)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
})

args_root <- commandArgs(TRUE)
if (length(args_root) != 1L) stop("Supply the prepared analysis project root")
root <- normalizePath(args_root[1], mustWork=TRUE)
release_root <- file.path(root, "CURRENT_ANALYSIS_READY_ANNOTATION")
source_object <- file.path(release_root, "atlas_reviewed_lightweight_v1_2_1.rds")
source_validation <- file.path(release_root, "VALIDATION_v1_2_1.tsv")
build_dir <- file.path(root, "03_derived_data_condition_blinded_v1_2_1.building")
final_dir <- file.path(root, "03_derived_data_condition_blinded_v1_2_1")
output_name <- "condition_blinded_counts_v1_2_1.rds"
log_dir <- file.path(root, "99_logs", "v1_2_1_downstream")
log_file <- file.path(log_dir, "build_condition_blinded_object_v1_2_1.log")

if (dir.exists(final_dir)) stop("Published condition-blinded object already exists")
if (dir.exists(build_dir)) stop("Condition-blinded building directory already exists")
dir.create(build_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

stamp <- function(...) {
  msg <- sprintf("[%s] %s", format(Sys.time(), "%F %T %z"), paste0(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}

stopifnot(file.exists(source_object), file.exists(source_validation))
release_checks <- fread(source_validation)
stopifnot(all(release_checks$pass))

stamp("Reading frozen v1.2.1 source object")
source <- readRDS(source_object)
stopifnot(inherits(source, "Seurat"), nrow(source) == 31414L, ncol(source) == 985486L)
stopifnot("RNA" %in% names(source@assays))

stamp("Extracting count layer and removing biological metadata")
counts <- LayerData(source[["RNA"]], layer = "counts")
stopifnot(inherits(counts, "sparseMatrix"), nrow(counts) == 31414L, ncol(counts) == 985486L)
source_barcodes <- colnames(source)
rm(source)
invisible(gc(verbose = FALSE))

blind <- CreateSeuratObject(counts = counts, assay = "RNA", min.cells = 0, min.features = 0,
                            project = "condition_blinded_v1_2_1")
stopifnot(identical(colnames(blind), source_barcodes))
technical_md <- blind[[]][, c("nCount_RNA", "nFeature_RNA"), drop = FALSE]
blind@meta.data <- technical_md
blind@active.ident <- factor(rep("blind", ncol(blind)), levels = "blind")
names(blind@active.ident) <- colnames(blind)
blind@reductions <- list()
blind@graphs <- list()
blind@neighbors <- list()
blind@commands <- list()
blind@misc <- list(annotation_version = "v1.2.1_expression_only_condition_blinded",
                   condition_fields_present = FALSE)

forbidden <- grepl("condition|animal|sample|cohort|GF|SPF|celltype|label|subclass|cluster",
                   names(blind[[]]), ignore.case = TRUE)
stopifnot(!any(forbidden), identical(names(blind@assays), "RNA"),
          nrow(blind) == 31414L, ncol(blind) == 985486L,
          identical(colnames(blind), source_barcodes))

stamp("Serializing count-only object with parallel gzip")
out_path <- file.path(build_dir, output_name)
tmp_path <- paste0(out_path, ".tmp.", Sys.getpid())
cmd <- sprintf("pigz -1 -p 16 > %s", shQuote(tmp_path))
con <- pipe(cmd, open = "wb")
serialize(blind, con, ascii = FALSE, xdr = TRUE, version = 3)
close(con)
stopifnot(file.exists(tmp_path), file.info(tmp_path)$size > 0)
stopifnot(file.rename(tmp_path, out_path))
rm(blind, counts)
invisible(gc(verbose = FALSE))

stamp("Performing full read-back validation")
reloaded <- readRDS(out_path)
reloaded_md <- reloaded[[]]
validation <- data.table(
  check = c("seurat_object", "genes_31414", "cells_985486", "barcode_order_preserved",
            "RNA_only", "counts_layer_present", "condition_fields_absent", "only_technical_metadata",
            "no_reductions", "no_graphs", "no_neighbors"),
  value = c(
    inherits(reloaded, "Seurat"), nrow(reloaded) == 31414L, ncol(reloaded) == 985486L,
    identical(colnames(reloaded), source_barcodes), identical(names(reloaded@assays), "RNA"),
    "counts" %in% Layers(reloaded[["RNA"]]),
    !any(grepl("condition|animal|sample|cohort|GF|SPF|celltype|label|subclass|cluster",
               names(reloaded_md), ignore.case = TRUE)),
    setequal(names(reloaded_md), c("nCount_RNA", "nFeature_RNA")),
    length(reloaded@reductions) == 0L, length(reloaded@graphs) == 0L, length(reloaded@neighbors) == 0L
  )
)
validation[, pass := as.logical(value)]
fwrite(validation, file.path(build_dir, "condition_blinded_object_validation_v1_2_1.tsv"), sep = "\t", quote = FALSE)
if (!all(validation$pass)) stop("Condition-blinded object validation failed")
rm(reloaded, reloaded_md)
invisible(gc(verbose = FALSE))

writeLines(c(
  "# Condition-blinded expression object v1.2.1",
  "",
  "This object contains the frozen v1.2.1 cell universe and RNA count layer.",
  "Its metadata contains nCount_RNA and nFeature_RNA only.",
  "Condition, animal, sample, cohort, cell label and prior clustering fields are absent."
), file.path(build_dir, "README.md"))
writeLines(capture.output(sessionInfo()), file.path(build_dir, "sessionInfo_v1_2_1.txt"))
files <- list.files(build_dir, full.names = FALSE)
oldwd <- getwd(); setwd(build_dir)
sha <- system2("sha256sum", c("--", files), stdout = TRUE, stderr = TRUE)
setwd(oldwd)
writeLines(sha, file.path(build_dir, "SHA256SUMS.txt"))
writeLines(format(Sys.time(), "%F %T %z"), file.path(build_dir, "CONDITION_BLINDED_OBJECT_COMPLETE"))
stamp("Condition-blinded object complete")
stopifnot(file.rename(build_dir, final_dir))
