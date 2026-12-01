#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
# Install msigdbr in the active R environment.
stopifnot(as.character(packageVersion('msigdbr')) == '26.1.1')
suppressPackageStartupMessages({
  library(data.table)
  library(msigdbr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: build_ranked_gsea_genesets_v1_0.R <edgeR_release_dir> <output_building_dir>")
}

edgeR_dir <- normalizePath(args[[1L]], mustWork = TRUE)
output_dir <- args[[2L]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sink(file.path(output_dir, "geneset_build_console.log"), split = TRUE)
on.exit(sink(), add = TRUE)
cat("started_at\t", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), "\n", sep = "")

result_file <- file.path(edgeR_dir, "all_gene_edgeR_results.tsv.gz")
stopifnot(file.exists(result_file))
tested_gene_universe <- unique(fread(result_file, select = "gene")$gene)

specifications <- list(
  Hallmark = list(collection = "H", subcollection = NULL),
  Reactome = list(collection = "C2", subcollection = "CP:REACTOME"),
  GO_BP = list(collection = "C5", subcollection = "GO:BP")
)

gene_sets <- list()
metadata_tables <- list()
mapping_tables <- list()

for (database in names(specifications)) {
  specification <- specifications[[database]]
  cat("Building ", database, "...\n", sep = "")
  query <- list(
    db_species = "HS",
    species = "Mus musculus",
    collection = specification$collection
  )
  if (!is.null(specification$subcollection)) {
    query$subcollection <- specification$subcollection
  }
  raw <- as.data.table(do.call(msigdbr::msigdbr, query))
  required <- c(
    "gene_symbol", "gs_id", "gs_name", "gs_description", "gs_source_species",
    "gs_url", "db_version", "db_target_species", "ortholog_sources",
    "num_ortholog_sources"
  )
  if (!all(required %in% names(raw))) stop("msigdbr result schema changed for ", database)
  if (uniqueN(raw$db_version) != 1L || uniqueN(raw$db_target_species) != 1L) {
    stop("MSigDB version or target-species ambiguity for ", database)
  }

  mapping <- unique(raw[, .(
    database,
    pathway_id = gs_id,
    pathway = gs_name,
    gene = gene_symbol,
    source_gene = db_gene_symbol,
    ortholog_sources,
    num_ortholog_sources
  )])
  setorder(mapping, pathway, gene)
  pathways <- split(mapping$gene, mapping$pathway)
  pathways <- lapply(pathways, unique)
  gene_sets[[database]] <- pathways

  metadata <- unique(raw[, .(
    pathway_id = gs_id,
    pathway = gs_name,
    pathway_description = gs_description,
    source_species = gs_source_species,
    pathway_url = gs_url,
    db_version,
    db_target_species
  )])
  if (anyDuplicated(metadata$pathway)) stop("Pathway names are not unique within ", database)
  sizes <- mapping[, .(
    geneset_size_mapped_mouse = uniqueN(gene),
    geneset_size_in_tested_gene_union = uniqueN(gene[gene %chin% tested_gene_universe]),
    median_ortholog_source_count = median(num_ortholog_sources, na.rm = TRUE),
    minimum_ortholog_source_count = min(num_ortholog_sources, na.rm = TRUE)
  ), by = pathway]
  metadata <- merge(metadata, sizes, by = "pathway", all.x = TRUE, sort = FALSE)
  metadata[, database := database]
  setcolorder(metadata, c("database", setdiff(names(metadata), "database")))
  setorder(metadata, pathway)

  metadata_tables[[database]] <- metadata
  mapping_tables[[database]] <- mapping
  fwrite(metadata, file.path(output_dir, paste0("geneset_metadata_", database, ".tsv")), sep = "\t")
  fwrite(mapping, file.path(output_dir, paste0("geneset_mouse_mapping_", database, ".tsv.gz")), sep = "\t", compress = "gzip")
  cat(
    database, "\tpathways=", length(pathways), "\tunique_mouse_genes=",
    uniqueN(mapping$gene), "\n", sep = ""
  )
  rm(raw, mapping, metadata)
  invisible(gc())
}

all_metadata <- rbindlist(metadata_tables, use.names = TRUE, fill = TRUE)
fwrite(all_metadata, file.path(output_dir, "geneset_metadata_all_databases.tsv"), sep = "\t")

bundle <- list(
  schema_version = "ranked_gsea_genesets_v1_0_corrected_msigdr_26.1.1_20260928",
  created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  msigdbr_version = as.character(packageVersion("msigdbr")),
  msigdb_version = unique(all_metadata$db_version),
  source_database_species = "Homo sapiens (MSigDB HS collections)",
  target_species = "Mus musculus",
  ortholog_mapping = "msigdbr human-to-mouse ortholog mapping",
  collections = list(
    Hallmark = "H",
    Reactome = "C2:CP:REACTOME",
    GO_BP = "C5:GO:BP"
  ),
  minSize = 15L,
  maxSize = 500L,
  tested_gene_union_size = length(tested_gene_universe),
  pathways = gene_sets,
  metadata = metadata_tables
)
saveRDS(bundle, file.path(output_dir, "ranked_gsea_genesets_v1_0.rds"), compress = "xz")

summary <- all_metadata[, .(
  pathways = .N,
  minimum_mapped_size = min(geneset_size_mapped_mouse),
  median_mapped_size = as.numeric(median(geneset_size_mapped_mouse)),
  maximum_mapped_size = max(geneset_size_mapped_mouse),
  pathways_with_at_least_15_genes_in_tested_union = sum(geneset_size_in_tested_gene_union >= 15),
  pathways_with_15_to_500_genes_in_tested_union = sum(
    geneset_size_in_tested_gene_union >= 15 & geneset_size_in_tested_gene_union <= 500
  )
), by = database]
fwrite(summary, file.path(output_dir, "geneset_build_summary.tsv"), sep = "\t")

validation <- data.table(
  check = c(
    "exactly_three_databases",
    "exactly_50_Hallmark_pathways",
    "at_least_1800_Reactome_pathways",
    "at_least_7000_GO_BP_pathways",
    "all_pathways_have_unique_names_within_database",
    "single_MSigDB_version",
    "source_database_HS_and_mapped_target_is_mouse",
    "geneset_bundle_written"
  ),
  value = c(
    length(gene_sets) == 3L,
    length(gene_sets$Hallmark) == 50L,
    length(gene_sets$Reactome) >= 1800L,
    length(gene_sets$GO_BP) >= 7000L,
    all(vapply(gene_sets, function(x) !anyDuplicated(names(x)), logical(1L))),
    uniqueN(all_metadata$db_version) == 1L,
    all(all_metadata$db_target_species == "HS") && identical(bundle$target_species, "Mus musculus"),
    file.exists(file.path(output_dir, "ranked_gsea_genesets_v1_0.rds"))
  )
)
fwrite(validation, file.path(output_dir, "geneset_build_validation.tsv"), sep = "\t")
if (!all(validation$value)) stop("Gene-set build validation failed")

writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo_genesets.txt"))
print(summary)
cat("completed_at\t", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), "\n", sep = "")
