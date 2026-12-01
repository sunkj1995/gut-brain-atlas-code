#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1, width = 200)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(jsonlite)
  library(mclust)
  library(parallel)
})

args_root <- commandArgs(TRUE)
if (length(args_root) != 1L) stop("Supply the prepared analysis project root")
root <- normalizePath(args_root[1], mustWork=TRUE)
reannotation_root <- root
build_dir <- file.path(root, "50_nature_strategy", "strategy2_multireference_v1_2_1.building")
preflight_dir <- file.path(root, "05_annotation_qc_multireference_v1_2_1", "downstream_inputs")
stage_dir <- file.path(build_dir, "01_blinded_high_resolution_subclusters")
checkpoint_dir <- file.path(stage_dir, "checkpoints")
freeze_dir <- file.path(build_dir, "02_frozen_subclusters")
worker_log_dir <- file.path(build_dir, "logs", "subcluster_workers")
status_dir <- file.path(reannotation_root, "99_logs", "v1_2_1_downstream")
status_path <- file.path(status_dir, "strategy2_blinded_subclustering_status_v1_2_1.json")
log_path <- file.path(status_dir, "strategy2_blinded_subclustering_v1_2_1.log")
blinded_object_path <- file.path(root, "03_derived_data_condition_blinded_v1_2_1", "condition_blinded_counts_v1_2_1.rds")

dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(freeze_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(worker_log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(status_dir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(freeze_dir, "freeze_complete_v1_2_1.json"))) {
  stop("Frozen strategy-2 subclusters already exist; refusing to overwrite")
}

finished <- FALSE
write_status <- function(state, detail = NA_character_) {
  payload <- list(state = state, detail = detail, updated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
  write_json(payload, status_path, auto_unbox = TRUE, pretty = TRUE)
  cat(sprintf("[%s] %s | %s\n", payload$updated, state, detail), file = log_path, append = TRUE)
}
options(error = function() {
  if (!finished) try(write_status("failed", "See strategy2_blinded_subclustering_v1_2_1.log; checkpoints preserved"), silent = TRUE)
})

required <- c(
  blinded_object_path,
  file.path(preflight_dir, "strategy2_parent_registry_v1_2_1.tsv"),
  file.path(preflight_dir, "strategy2_blinded_eligible_cells_v1_2_1.rds"),
  file.path(preflight_dir, "downstream_input_validation_v1_2_1.tsv")
)
if (!all(file.exists(required))) stop("Blinded preflight or source object is incomplete")

write_status("verifying_blinded_preflight", preflight_dir)
preflight_validation <- fread(file.path(preflight_dir, "downstream_input_validation_v1_2_1.tsv"))
if (!all(preflight_validation$pass)) stop("Blinded preflight validation failed")

parent_registry <- fread(file.path(preflight_dir, "strategy2_parent_registry_v1_2_1.tsv"), na.strings = c("NA", ""))
cell_registry <- as.data.table(readRDS(file.path(preflight_dir, "strategy2_blinded_eligible_cells_v1_2_1.rds")))
parents <- parent_registry[strategy2_parent_eligible == TRUE]
setorder(parents, parent_id)
if (nrow(parents) < 1L || uniqueN(cell_registry$parent_id) != nrow(parents)) stop("Eligible parent registry validation failed")
trial_parent_limit <- suppressWarnings(as.integer(Sys.getenv("STRATEGY2_TRIAL_PARENT_LIMIT", "0")))
trial_mode <- is.finite(trial_parent_limit) && trial_parent_limit > 0L
if (trial_mode) {
  parents <- head(parents, trial_parent_limit)
  cell_registry <- cell_registry[parent_id %in% parents$parent_id]
}
forbidden <- grepl("condition|animal_id|GF|SPF", names(cell_registry), ignore.case = TRUE)
if (any(forbidden)) stop("A forbidden field is present in the clustering registry")
if (anyNA(cell_registry$blind_sample_token) || uniqueN(cell_registry$barcode) != nrow(cell_registry)) {
  stop("Blinded eligible-cell registry is invalid")
}

normalize_sparse <- function(x, library_size) {
  if (!inherits(x, "dgCMatrix")) x <- as(x, "dgCMatrix")
  if (any(!is.finite(library_size)) || any(library_size <= 0)) stop("Invalid library size")
  x <- x %*% Diagonal(x = 10000 / library_size)
  x@x <- log1p(x@x)
  x
}
row_sd_sparse <- function(x) {
  n <- ncol(x)
  mu <- Matrix::rowMeans(x)
  ex2 <- Matrix::rowMeans(x ^ 2)
  sqrt(pmax((ex2 - mu ^ 2) * n / max(1, n - 1), 0))
}
nearest_centroid <- function(embedding, centroids) {
  d2 <- outer(rowSums(embedding ^ 2), rowSums(centroids ^ 2), "+") - 2 * tcrossprod(embedding, centroids)
  d2[d2 < 0 & d2 > -1e-8] <- 0
  first <- max.col(-d2, ties.method = "first")
  first_distance <- sqrt(pmax(d2[cbind(seq_len(nrow(d2)), first)], 0))
  if (nrow(centroids) == 1L) {
    return(list(first = first, second = rep(NA_integer_, length(first)), distance = first_distance,
                margin = rep(NA_real_, length(first))))
  }
  d2[cbind(seq_len(nrow(d2)), first)] <- Inf
  second <- max.col(-d2, ties.method = "first")
  second_distance <- sqrt(pmax(d2[cbind(seq_len(nrow(d2)), second)], 0))
  margin <- (second_distance - first_distance) / pmax(second_distance, 1e-8)
  list(first = first, second = second, distance = first_distance, margin = margin)
}
resolution_for <- function(n) {
  if (n >= 10000L) 1.2 else if (n >= 5000L) 1.0 else if (n >= 2000L) 0.8 else if (n >= 600L) 0.6 else 0.4
}
numeric_cluster_order <- function(x) {
  z <- suppressWarnings(as.numeric(x))
  if (all(is.finite(z))) order(z) else order(x)
}
best_jaccard <- function(reference_labels, comparison_labels, target) {
  in_ref <- reference_labels == target
  n_ref <- sum(in_ref)
  other_levels <- unique(comparison_labels)
  vals <- vapply(other_levels, function(z) {
    in_other <- comparison_labels == z
    intersection <- sum(in_ref & in_other)
    union <- n_ref + sum(in_other) - intersection
    if (union == 0L) 0 else intersection / union
  }, numeric(1))
  max(vals)
}
safe_adjusted_rand <- function(x, y) {
  value <- adjustedRandIndex(x, y)
  if (is.finite(value)) return(value)
  if (uniqueN(x) == 1L && uniqueN(y) == 1L) 1 else 0
}
make_reasons <- function(n_cells, n_clusters, mean_jaccard, n_markers, max_sample_fraction) {
  out <- character(length(n_cells))
  for (i in seq_along(out)) {
    why <- character()
    if (n_clusters[[i]] < 2L) why <- c(why, "parent_has_fewer_than_two_subclusters")
    if (n_cells[[i]] < 100L) why <- c(why, "subcluster_below_100_cells")
    if (!is.finite(mean_jaccard[[i]]) || mean_jaccard[[i]] < 0.60) why <- c(why, "mean_best_jaccard_below_0.60")
    if (n_markers[[i]] < 5L) why <- c(why, "fewer_than_five_distinctive_markers")
    if (max_sample_fraction[[i]] > 0.80) why <- c(why, "single_blind_sample_fraction_above_0.80")
    out[[i]] <- paste(why, collapse = ";")
  }
  out
}

write_status("loading_condition_blinded_expression_object", blinded_object_path)
obj <- readRDS(blinded_object_path)
if (!inherits(obj, "Seurat") || nrow(obj) != 31414L || ncol(obj) != 985486L) stop("Unexpected blinded object dimensions")
object_md <- obj[[]]
object_forbidden <- grepl("condition|celltype|subclass|final_label|animal_id|GF|SPF", names(object_md), ignore.case = TRUE)
if (any(object_forbidden)) stop("Source expression object is not condition-blinded")
if (!"nCount_RNA" %in% names(object_md)) stop("Blinded object lacks required technical metadata")
if (!all(cell_registry$barcode %in% colnames(obj))) stop("One or more eligible v1.2.1 cells are absent from blinded object")
lib_size_lookup <- setNames(object_md$nCount_RNA, rownames(object_md))
rm(object_md)
invisible(gc(verbose = FALSE))

run_seed <- function(parent_cells, sample_tokens, seed_value) {
  seed_md <- data.table(barcode = parent_cells, blind_sample_token = sample_tokens)
  per_sample <- seed_md[, .N, by = blind_sample_token]
  n_per_sample <- min(2000L, min(per_sample$N))
  if (n_per_sample < 50L) stop("Blinded parent no longer meets the per-sample threshold")
  set.seed(seed_value)
  sketch_cells <- seed_md[, .(barcode = sample(barcode, n_per_sample, replace = FALSE)), by = blind_sample_token]$barcode
  sketch_cells <- sort(sketch_cells)
  sketch_counts <- LayerData(obj[["RNA"]], layer = "counts", cells = sketch_cells)
  sketch <- CreateSeuratObject(counts = sketch_counts, min.cells = 0, min.features = 0)
  sketch <- NormalizeData(sketch, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  sketch <- FindVariableFeatures(sketch, selection.method = "vst", nfeatures = min(3000L, nrow(sketch) - 1L), verbose = FALSE)
  variable_features <- VariableFeatures(sketch)
  remove_housekeeping <- grepl("^(mt-|Rpl|Rps|Hb[ab])", variable_features, ignore.case = TRUE)
  if (sum(!remove_housekeeping) >= 1000L) variable_features <- variable_features[!remove_housekeeping]
  if (length(variable_features) < 200L) stop("Too few variable features")
  sketch <- ScaleData(sketch, features = variable_features, verbose = FALSE)
  npcs <- min(30L, length(variable_features) - 1L, ncol(sketch) - 1L)
  sketch <- RunPCA(sketch, features = variable_features, npcs = npcs, seed.use = seed_value, verbose = FALSE)
  sketch <- FindNeighbors(sketch, reduction = "pca", dims = seq_len(npcs),
                          k.param = min(30L, max(5L, floor(sqrt(ncol(sketch))))), verbose = FALSE)
  resolution <- resolution_for(ncol(sketch))
  sketch <- FindClusters(sketch, resolution = resolution, algorithm = 1L, random.seed = seed_value, verbose = FALSE)
  sketch_cluster <- as.character(Idents(sketch)); names(sketch_cluster) <- colnames(sketch)

  sketch_log <- LayerData(sketch[["RNA"]], layer = "data", features = variable_features)
  feature_mean <- Matrix::rowMeans(sketch_log)
  feature_sd <- row_sd_sparse(sketch_log)
  good <- is.finite(feature_sd) & feature_sd > 1e-8
  variable_features <- variable_features[good]
  feature_mean <- feature_mean[good]
  feature_sd <- feature_sd[good]
  loadings <- Loadings(sketch[["pca"]])[variable_features, seq_len(npcs), drop = FALSE]
  sketch_embedding <- Embeddings(sketch[["pca"]])[, seq_len(npcs), drop = FALSE]
  levels_now <- unique(sketch_cluster)
  levels_now <- levels_now[numeric_cluster_order(levels_now)]
  centroids <- t(vapply(levels_now, function(z) colMeans(sketch_embedding[sketch_cluster == z, , drop = FALSE]), numeric(npcs)))
  rownames(centroids) <- levels_now

  chunks <- split(parent_cells, ceiling(seq_along(parent_cells) / 5000L))
  projected <- lapply(chunks, function(chunk_cells) {
    counts <- LayerData(obj[["RNA"]], layer = "counts", features = variable_features, cells = chunk_cells)
    lib_size <- lib_size_lookup[colnames(counts)]
    norm <- normalize_sparse(counts, lib_size)
    scaled <- as.matrix(norm)
    scaled <- sweep(scaled, 1L, feature_mean, "-")
    scaled <- sweep(scaled, 1L, feature_sd, "/")
    scaled[scaled > 10] <- 10
    embedding <- t(scaled) %*% loadings
    nearest <- nearest_centroid(embedding, centroids)
    data.table(
      barcode = colnames(counts),
      raw_cluster = levels_now[nearest$first],
      second_raw_cluster = if (nrow(centroids) == 1L) NA_character_ else levels_now[nearest$second],
      projection_distance = nearest$distance,
      projection_margin = nearest$margin
    )
  })
  assignment <- rbindlist(projected)
  setkey(assignment, barcode)
  assignment <- assignment[parent_cells]
  if (!identical(assignment$barcode, parent_cells)) stop("Projection order mismatch")
  sketch_projected <- assignment[names(sketch_cluster)]
  centroid_agreement <- mean(sketch_projected$raw_cluster == unname(sketch_cluster[sketch_projected$barcode]))
  list(
    assignment = assignment,
    audit = data.table(seed = seed_value, n_sketch_cells = length(sketch_cells), n_per_sample = n_per_sample,
                       n_variable_features = length(variable_features), n_pcs = npcs, resolution = resolution,
                       n_clusters = uniqueN(assignment$raw_cluster), centroid_agreement = centroid_agreement,
                       median_projection_margin = median(assignment$projection_margin, na.rm = TRUE))
  )
}

process_parent <- function(parent_index) {
  pid <- parents$parent_id[[parent_index]]
  checkpoint <- file.path(checkpoint_dir, paste0(pid, "_blinded_subclusters_v1_2_1.rds"))
  if (file.exists(checkpoint)) {
    chk <- try(readRDS(checkpoint), silent = TRUE)
    if (!inherits(chk, "try-error") && identical(chk$parent_id, pid) &&
        nrow(chk$assignment) == parents$total_cells[[parent_index]]) {
      return(data.table(parent_id = pid, state = "checkpoint_reused", detail = ""))
    }
    stop("Invalid existing checkpoint: ", checkpoint)
  }
  worker_log <- file.path(worker_log_dir, paste0(pid, ".log"))
  cat(sprintf("[%s] start %s cells=%d\n", Sys.time(), pid, parents$total_cells[[parent_index]]), file = worker_log, append = TRUE)
  tryCatch({
    reg <- cell_registry[parent_id == pid]
    setorder(reg, barcode)
    parent_cells <- reg$barcode
    sample_tokens <- reg$blind_sample_token
    base_seed <- 202608060L + as.integer(sub("^P", "", pid)) * 100L
    seed_values <- base_seed + seq_len(5L)
    seed_results <- lapply(seed_values, function(z) run_seed(parent_cells, sample_tokens, z))
    assignment_matrix <- do.call(cbind, lapply(seed_results, function(z) z$assignment$raw_cluster))
    colnames(assignment_matrix) <- paste0("seed", seq_len(ncol(assignment_matrix)))

    pairs <- combn(seq_along(seed_values), 2L)
    pairwise <- rbindlist(lapply(seq_len(ncol(pairs)), function(j) {
      a <- pairs[1L, j]; b <- pairs[2L, j]
      data.table(seed_a = seed_values[[a]], seed_b = seed_values[[b]],
                 adjusted_rand_index = safe_adjusted_rand(assignment_matrix[, a], assignment_matrix[, b]))
    }))
    seed_mean_ari <- vapply(seq_along(seed_values), function(j) {
      mean(pairwise[seed_a == seed_values[[j]] | seed_b == seed_values[[j]]]$adjusted_rand_index)
    }, numeric(1))
    reference_index <- which.max(seed_mean_ari)
    reference_seed <- seed_values[[reference_index]]
    reference <- seed_results[[reference_index]]$assignment
    reference_labels <- reference$raw_cluster
    ref_levels <- unique(reference_labels); ref_levels <- ref_levels[numeric_cluster_order(ref_levels)]
    frozen_map <- setNames(sprintf("%s::SC%02d", pid, seq_along(ref_levels)), ref_levels)
    reference[, frozen_subcluster_v1_2_1 := unname(frozen_map[raw_cluster])]

    stability <- rbindlist(lapply(ref_levels, function(target) {
      other_jaccards <- vapply(setdiff(seq_along(seed_values), reference_index), function(j) {
        best_jaccard(reference_labels, assignment_matrix[, j], target)
      }, numeric(1))
      data.table(
        raw_cluster = target,
        frozen_subcluster_v1_2_1 = unname(frozen_map[target]),
        mean_best_jaccard = mean(other_jaccards),
        min_best_jaccard = min(other_jaccards),
        max_best_jaccard = max(other_jaccards)
      )
    }))

    assignment <- reference[, .(barcode, frozen_subcluster_v1_2_1, projection_distance, projection_margin)]
    assignment[, `:=`(parent_id = pid, blind_sample_token = sample_tokens,
                      reference_seed = reference_seed)]
    setcolorder(assignment, c("barcode", "parent_id", "blind_sample_token", "frozen_subcluster_v1_2_1",
                             "reference_seed", "projection_distance", "projection_margin"))
    sample_counts <- assignment[, .N, by = .(frozen_subcluster_v1_2_1, blind_sample_token)]
    cluster_counts <- sample_counts[, .(
      n_cells = sum(N),
      n_blind_samples_detected = uniqueN(blind_sample_token),
      max_single_blind_sample_fraction = max(N) / sum(N)
    ), by = frozen_subcluster_v1_2_1]

    parent_counts <- LayerData(obj[["RNA"]], layer = "counts", cells = parent_cells)
    if (!identical(colnames(parent_counts), assignment$barcode)) stop("Marker matrix and frozen assignments are misordered")
    parent_norm <- normalize_sparse(parent_counts, lib_size_lookup[colnames(parent_counts)])
    marker_tables <- vector("list", length(ref_levels))
    marker_summary <- vector("list", length(ref_levels))
    cluster_ids <- unname(frozen_map[ref_levels])
    if (length(cluster_ids) >= 2L) {
      for (k in seq_along(cluster_ids)) {
        cluster_id <- cluster_ids[[k]]
        in_cluster <- assignment$frozen_subcluster_v1_2_1 == cluster_id
        avg_in <- Matrix::rowMeans(parent_norm[, in_cluster, drop = FALSE])
        avg_out <- Matrix::rowMeans(parent_norm[, !in_cluster, drop = FALSE])
        pct_in <- Matrix::rowMeans(parent_counts[, in_cluster, drop = FALSE] > 0)
        pct_out <- Matrix::rowMeans(parent_counts[, !in_cluster, drop = FALSE] > 0)
        marker <- data.table(
          gene = rownames(parent_counts), avg_log_expression = avg_in,
          rest_avg_log_expression = avg_out, delta_avg_log_expression = avg_in - avg_out,
          pct_expressing = pct_in, rest_pct_expressing = pct_out,
          delta_pct_expressing = pct_in - pct_out
        )
        marker[, distinctive_marker := delta_avg_log_expression >= 0.25 & pct_expressing >= 0.25 &
                 delta_pct_expressing >= 0.10 & !grepl("^(mt-|Rpl|Rps|Hb[ab])", gene, ignore.case = TRUE)]
        n_distinctive <- marker[distinctive_marker == TRUE, .N]
        setorderv(marker, c("distinctive_marker", "delta_avg_log_expression", "delta_pct_expressing"), c(-1L, -1L, -1L))
        marker <- marker[seq_len(min(50L, .N))]
        marker[, `:=`(parent_id = pid, frozen_subcluster_v1_2_1 = cluster_id, rank = seq_len(.N))]
        setcolorder(marker, c("parent_id", "frozen_subcluster_v1_2_1", "rank", "gene"))
        marker_tables[[k]] <- marker
        marker_summary[[k]] <- data.table(frozen_subcluster_v1_2_1 = cluster_id,
                                          n_distinctive_markers = n_distinctive)
      }
    } else {
      marker_summary[[1L]] <- data.table(frozen_subcluster_v1_2_1 = cluster_ids[[1L]], n_distinctive_markers = 0L)
    }
    markers <- rbindlist(marker_tables, fill = TRUE)
    marker_summary <- rbindlist(marker_summary)

    cluster_registry <- Reduce(function(x, y) merge(x, y, by = "frozen_subcluster_v1_2_1", all = TRUE),
                               list(cluster_counts, stability[, !"raw_cluster"], marker_summary))
    cluster_registry[, `:=`(
      parent_id = pid,
      n_frozen_subclusters_in_parent = length(cluster_ids),
      parent_mean_pairwise_ari = mean(pairwise$adjusted_rand_index),
      reference_seed = reference_seed
    )]
    cluster_registry[, strategy2_cluster_exclusion_reason := make_reasons(
      n_cells, n_frozen_subclusters_in_parent, mean_best_jaccard,
      n_distinctive_markers, max_single_blind_sample_fraction
    )]
    cluster_registry[, strategy2_cluster_eligible := strategy2_cluster_exclusion_reason == ""]
    setorder(cluster_registry, frozen_subcluster_v1_2_1)

    seed_audit <- rbindlist(lapply(seq_along(seed_results), function(j) {
      x <- copy(seed_results[[j]]$audit)
      x[, `:=`(parent_id = pid, seed_index = j, mean_ari_to_other_seeds = seed_mean_ari[[j]],
               selected_reference_seed = seed_values[[j]] == reference_seed)]
      x
    }))
    parent_audit <- data.table(
      parent_id = pid, n_cells = length(parent_cells), n_blind_samples = uniqueN(sample_tokens),
      n_frozen_subclusters = length(cluster_ids), n_eligible_subclusters = sum(cluster_registry$strategy2_cluster_eligible),
      mean_pairwise_ari = mean(pairwise$adjusted_rand_index), reference_seed = reference_seed,
      reference_seed_mean_ari = seed_mean_ari[[reference_index]]
    )

    payload <- list(parent_id = pid, assignment = assignment, cluster_registry = cluster_registry,
                    markers = markers, seed_audit = seed_audit, pairwise_ari = pairwise,
                    parent_audit = parent_audit)
    temp <- paste0(checkpoint, ".tmp.", Sys.getpid())
    saveRDS(payload, temp, compress = "gzip")
    if (!file.rename(temp, checkpoint)) stop("Could not finalize checkpoint")
    cat(sprintf("[%s] complete %s clusters=%d eligible=%d\n", Sys.time(), pid, length(cluster_ids),
                sum(cluster_registry$strategy2_cluster_eligible)), file = worker_log, append = TRUE)
    rm(parent_counts, parent_norm, seed_results, assignment_matrix, payload)
    invisible(gc(verbose = FALSE))
    data.table(parent_id = pid, state = "complete", detail = "")
  }, error = function(e) {
    msg <- conditionMessage(e)
    cat(sprintf("[%s] failed %s %s\n", Sys.time(), pid, msg), file = worker_log, append = TRUE)
    data.table(parent_id = pid, state = "failed", detail = msg)
  })
}

cores <- min(48L, nrow(parents))
write_status("running_blinded_multiseed_subclustering", sprintf("parents=%d seeds=5 cores=%d", nrow(parents), cores))
worker_results <- rbindlist(mclapply(seq_len(nrow(parents)), process_parent, mc.cores = cores, mc.preschedule = FALSE))
fwrite(worker_results, file.path(stage_dir, "blinded_subclustering_worker_results_v1_2_1.tsv"), sep = "\t", quote = FALSE)
if (any(worker_results$state == "failed") || !all(file.exists(file.path(checkpoint_dir, paste0(parents$parent_id, "_blinded_subclusters_v1_2_1.rds"))))) {
  stop("One or more blinded parent clustering jobs failed; checkpoints preserved")
}
if (trial_mode) {
  finished <- TRUE
  write_status("trial_complete", sprintf("parents=%d checkpoints=%d; no freeze outputs published", nrow(parents), nrow(worker_results)))
  quit(save = "no", status = 0L)
}

write_status("assembling_and_freezing_subclusters", sprintf("parents=%d", nrow(parents)))
checkpoint_paths <- file.path(checkpoint_dir, paste0(parents$parent_id, "_blinded_subclusters_v1_2_1.rds"))
payloads <- lapply(checkpoint_paths, readRDS)
assignments <- rbindlist(lapply(payloads, `[[`, "assignment"))
cluster_registry <- rbindlist(lapply(payloads, `[[`, "cluster_registry"), fill = TRUE)
markers <- rbindlist(lapply(payloads, `[[`, "markers"), fill = TRUE)
seed_audit <- rbindlist(lapply(payloads, `[[`, "seed_audit"), fill = TRUE)
pairwise_ari <- rbindlist(lapply(seq_along(payloads), function(i) {
  x <- copy(payloads[[i]]$pairwise_ari); x[, parent_id := payloads[[i]]$parent_id]; x
}))
parent_audit <- rbindlist(lapply(payloads, `[[`, "parent_audit"))

if (nrow(assignments) != nrow(cell_registry) || uniqueN(assignments$barcode) != nrow(cell_registry) ||
    !setequal(assignments$barcode, cell_registry$barcode)) stop("Frozen assignment cell universe failed")
if (any(grepl("condition|animal_id|GF|SPF", names(assignments), ignore.case = TRUE))) stop("Forbidden field in frozen assignments")
if (uniqueN(seed_audit[, .(parent_id, seed)]) != nrow(parents) * 5L) stop("Seed audit is incomplete")
if (uniqueN(pairwise_ari[, .(parent_id, seed_a, seed_b)]) != nrow(parents) * 10L) stop("Pairwise stability audit is incomplete")

identity <- parents[, .(parent_id, analysis_unit_v1_2_1, compartment, celltype_major_v1_2_1, tissue_or_region,
                        assay_modality, analysis_label_v1_2_1, total_cells)]
cluster_registry <- identity[cluster_registry, on = "parent_id"]
parent_audit <- identity[parent_audit, on = "parent_id"]
setorder(assignments, parent_id, barcode)
setorder(cluster_registry, parent_id, frozen_subcluster_v1_2_1)

saveRDS(assignments, file.path(freeze_dir, "frozen_subcluster_cell_assignments_v1_2_1.rds"), compress = "gzip")
fwrite(assignments, file.path(freeze_dir, "frozen_subcluster_cell_assignments_v1_2_1.tsv.gz"),
       sep = "\t", quote = FALSE, compress = "gzip")
fwrite(cluster_registry, file.path(freeze_dir, "frozen_subcluster_registry_v1_2_1.tsv"), sep = "\t", quote = FALSE)
fwrite(markers, file.path(freeze_dir, "frozen_subcluster_top_markers_v1_2_1.tsv.gz"),
       sep = "\t", quote = FALSE, compress = "gzip")
fwrite(seed_audit, file.path(freeze_dir, "multiseed_clustering_audit_v1_2_1.tsv"), sep = "\t", quote = FALSE)
fwrite(pairwise_ari, file.path(freeze_dir, "multiseed_pairwise_ari_v1_2_1.tsv"), sep = "\t", quote = FALSE)
fwrite(parent_audit, file.path(freeze_dir, "blinded_parent_subclustering_audit_v1_2_1.tsv"), sep = "\t", quote = FALSE)

validation <- data.table(
  check = c("eligible_parent_units", "frozen_cells", "unique_frozen_cells", "five_seeds_per_parent",
            "ten_seed_pairs_per_parent", "condition_fields_absent", "eligible_subclusters"),
  value = c(nrow(parents), nrow(assignments), uniqueN(assignments$barcode),
            uniqueN(seed_audit[, .(parent_id, seed)]), uniqueN(pairwise_ari[, .(parent_id, seed_a, seed_b)]),
            !any(grepl("condition|animal_id|GF|SPF", names(assignments), ignore.case = TRUE)),
            sum(cluster_registry$strategy2_cluster_eligible)),
  expected = c(nrow(parents), nrow(cell_registry), nrow(cell_registry), nrow(parents) * 5L,
               nrow(parents) * 10L, TRUE, NA)
)
validation[, pass := fifelse(is.na(expected), value > 0, as.character(value) == as.character(expected))]
fwrite(validation, file.path(freeze_dir, "subcluster_freeze_validation_v1_2_1.tsv"), sep = "\t", quote = FALSE)
if (!all(validation$pass)) stop("Frozen subcluster validation failed")
writeLines(capture.output(sessionInfo()), file.path(freeze_dir, "sessionInfo_blinded_subclustering_v1_2_1.txt"))

freeze_artifacts <- list.files(freeze_dir, full.names = FALSE)
oldwd <- getwd(); setwd(freeze_dir)
sha <- system2("sha256sum", c("--", freeze_artifacts), stdout = TRUE, stderr = TRUE)
setwd(oldwd)
writeLines(sha, file.path(freeze_dir, "sha256_manifest_frozen_subclusters_v1_2_1.txt"))

freeze_status <- list(
  state = "complete_and_frozen",
  detail = sprintf("parents=%d cells=%d frozen_subclusters=%d eligible_subclusters=%d",
                   nrow(parents), nrow(assignments), uniqueN(assignments$frozen_subcluster_v1_2_1),
                   sum(cluster_registry$strategy2_cluster_eligible)),
  condition_fields_used = FALSE,
  updated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
write_json(freeze_status, file.path(freeze_dir, "freeze_complete_v1_2_1.json"), auto_unbox = TRUE, pretty = TRUE)
finished <- TRUE
write_status("complete_and_frozen", freeze_status$detail)

