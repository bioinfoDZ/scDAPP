# Label transfer from a reference, one sample at a time.

# The reference, kept by each worker for its next samples, because it can take long to read.
.label_reference <- new.env(parent = emptyenv())

.read_label_reference <- function(path) {
  if (!identical(.label_reference$path, path)) {
    reference <- read_scdapp_object(path, nthreads = 1L)
    # Seurat replaces underscores in the names of the predictions assay
    if (any(grepl("_", reference$Celltype))) {
      type <- gsub("_", "-", as.character(reference$Celltype))
      reference$Celltype <- factor(type, levels = names(sort(table(type), decreasing = TRUE)))
    }
    .label_reference$object <- reference
    .label_reference$path <- path
  }
  .label_reference$object
}

# Adds the predictions assay and the calls to the object in sobj_path, and writes the cell type of each
# cluster to cluster_map_file.
.per_sample_label_transfer <- function(sobj_path, reference_path, cluster_map_file, verbose = FALSE, saving_algorithm = "qs2") {
  .per_sample_worker_setup()
  reference <- .read_label_reference(reference_path)
  sobj <- read_scdapp_object(sobj_path, nthreads = 1L)
  message("Label transfer for ", sobj@project.name)

  anchors <- Seurat::FindTransferAnchors(reference = reference, query = sobj, normalization.method = "SCT", verbose = verbose)
  transfer <- function(...) {
    Seurat::TransferData(
      anchorset = anchors, refdata = reference$Celltype, weight.reduction = sobj[["pca"]], dims = 1:30,
      verbose = verbose, ...
    )
  }
  predictions <- transfer(prediction.assay = TRUE)
  calls <- transfer(prediction.assay = FALSE)
  sobj[["predictions"]] <- predictions
  sobj$top_celltype_call_seurat <- factor(calls$predicted.id, levels = names(sort(table(calls$predicted.id), decreasing = TRUE)))
  sobj$top_celltype_call_seurat_score <- calls$prediction.score.max
  thresholded <- sobj$top_celltype_call_seurat
  thresholded[sobj$top_celltype_call_seurat_score < 0.3] <- NA
  sobj$top_celltype_thresholded <- thresholded

  # The cell type of a cluster has the highest mean score in it. The last row of the scores is their maximum.
  scores <- sobj[["predictions"]]@data
  scores <- scores[-nrow(scores), , drop = FALSE]
  cluster_map <- dplyr::bind_rows(lapply(levels(sobj$seurat_clusters), function(cluster) {
    means <- Matrix::rowMeans(scores[, colnames(sobj)[sobj$seurat_clusters == cluster], drop = FALSE])
    best <- which.max(means)
    data.frame(cluster = cluster, max = names(best), score = unname(means[best]))
  }))
  cluster_map$label <- cluster_map$max
  cluster_map$label[cluster_map$score < 0.3] <- NA
  unsure <- cluster_map$score >= 0.3 & cluster_map$score < 0.5
  cluster_map$label[unsure] <- paste0(cluster_map$label[unsure], "_putative")
  sobj$celltype_cluster_prediction <- plyr::mapvalues(sobj$seurat_clusters, from = cluster_map$cluster, to = cluster_map$label)

  dir.create(dirname(cluster_map_file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(cluster_map, cluster_map_file, row.names = FALSE, quote = FALSE)
  write_scdapp_object(sobj, sobj_path, saving_algorithm = saving_algorithm, nthreads = 1L)
  invisible(NULL)
}
