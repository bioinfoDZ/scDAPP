# Which clusterings of a stability sweep are used.
#
# The best score nearly always belongs to a few large clusters, because they are the easiest to find again. So
# the score is used as a minimum: for each cutoff, the combination of PCs and resolution with the most clusters
# is taken among those that reach it. One cutoff is the main one. Its clusters are used in every later step.
# The clusters of the others are more columns of the same object, each with the embedding and UMAP they were
# made from, and are shown in the report.

# A cluster counts if its mean Jaccard overlap over the bootstraps is at least this. Otherwise a low cutoff
# takes combinations that split clusters into parts that are not found again.
.reproducible_jaccard <- 0.6

# Checks the two settings. NULL as cutoffs means the highest score, without any cutoff.
.check_stability_cutoffs <- function(cutoffs, main) {
  if (!length(cutoffs)) return(list(cutoffs = NULL, main = NULL))
  if (!is.numeric(cutoffs) || anyNA(cutoffs) || any(cutoffs <= 0 | cutoffs >= 1)) {
    stop("stability_cutoffs must be numbers between 0 and 1, such as c(0.6, 0.75, 0.9), or NULL for the highest score.", call. = FALSE)
  }
  cutoffs <- sort(unique(cutoffs))
  if (length(cutoffs) == 1L) return(list(cutoffs = cutoffs, main = cutoffs))
  at <- if (is.numeric(main) && length(main) == 1L) which(abs(cutoffs - main) < 1e-8)
  if (!length(at)) {
    stop(
      "stability_main_cutoff is ", paste(format(main), collapse = ", "), ", which is not one of stability_cutoffs (", paste(cutoffs, collapse = ", "),
      "). Set it to the cutoff whose clusters are used for DE, pathways and the other comparisons.",
      call. = FALSE
    )
  }
  list(cutoffs = cutoffs, main = cutoffs[at])
}

# One row per cutoff: the combination that is used for it. reached is FALSE if no combination has that score. The
# best one is then used.
# scores, jaccard: the tables perparam_meanscores and perclust_jaccard_mean_acrossbootstraps of the sweep.
.stability_picks <- function(scores, jaccard, cutoffs = NULL, main = NULL) {
  if (!nrow(scores)) stop("Stability sweep produced no parameter scores.", call. = FALSE)
  wanted <- .check_stability_cutoffs(cutoffs, main)
  params <- as.character(scores$params_i)
  score <- 0.5 * scores$ARI_mean + 0.5 * scores$Jaccard_mean_of_clustermeans
  n <- scores$nClust_Ref
  reproducible <- tapply(jaccard$perclust_jaccard_mean >= .reproducible_jaccard, as.character(jaccard$cparams_i), sum, na.rm = TRUE)
  reproducible <- as.integer(reproducible[params])
  usable <- if (any(n > 1)) which(n > 1) else seq_along(n)   # one single cluster always has the highest score
  best <- usable[which.max(score[usable])]

  pick <- function(cutoff) {
    reach <- if (is.na(cutoff)) best else usable[score[usable] >= cutoff]
    i <- if (length(reach)) reach[order(-reproducible[reach], -score[reach])][1] else best
    setting <- .parse_stability_param_id(params[i])
    data.frame(
      cutoff = cutoff, main = is.na(cutoff) || cutoff == wanted$main, reached = length(reach) > 0L,
      params_i = params[i], pcs_int = setting$pcs_int, res_int = setting$res_int, score = score[i],
      n_clusters = n[i], n_reproducible = reproducible[i]
    )
  }
  picks <- do.call(rbind, lapply(if (is.null(wanted$cutoffs)) NA_real_ else wanted$cutoffs, pick))
  if (any(!picks$reached & picks$main)) {
    .warn(
      "No combination of the stability sweep reaches the main cutoff of ", wanted$main, ". The best one is used, with a score of ",
      round(score[best], 2), "."
    )
  }
  picks
}

.main_pick <- function(picks) picks[picks$main, , drop = FALSE]
# Combinations that are only used for other cutoffs, once each
.other_picks <- function(picks) picks[!duplicated(picks$params_i) & picks$params_i != .main_pick(picks)$params_i, , drop = FALSE]

.write_stability_picks <- function(picks, stability_dir) {
  utils::write.csv(picks, file.path(stability_dir, "stability_cutoffs.csv"), row.names = FALSE, quote = FALSE)
}

# ---- what is kept of a sweep ----

# cluster_stability/reference/ has the clusters of the full data for every combination, and the embedding for
# every number of PCs. With them, other cutoffs can be set later without another sweep.
.stability_reference_file <- function(stability_dir, name, saving_algorithm = "qs2") {
  scdapp_object_path(file.path(stability_dir, "reference", name), saving_algorithm)
}

.save_stability_reference <- function(rawoutsdir, stability_dir, paramfield, saving_algorithm = "qs2") {
  unlink(file.path(stability_dir, "reference"), recursive = TRUE)
  files <- .object_files(file.path(rawoutsdir, "GlobalReferenceClustering"), paramfield, saving_algorithm)
  files <- files[file.exists(files)]
  cells <- NULL
  clusters <- lapply(files, function(f) {
    x <- read_scdapp_object(f)
    if (is.null(cells)) cells <<- x$barcode
    as.integer(.remap_clusters_by_size(x$cluster))[match(cells, x$barcode)]
  })
  write_scdapp_object(
    data.frame(clusters, row.names = cells, check.names = FALSE),
    .stability_reference_file(stability_dir, "clusters", saving_algorithm), saving_algorithm = saving_algorithm
  )
  embeddings <- list.files(file.path(rawoutsdir, "GlobalReferenceEmbedding"), full.names = TRUE)
  if (length(embeddings)) file.rename(embeddings, file.path(stability_dir, "reference", paste0("embedding-", basename(embeddings))))
  invisible(NULL)
}

.has_stability_reference <- function(stability_dir, saving_algorithm = "qs2") {
  file.exists(.stability_reference_file(stability_dir, "clusters", saving_algorithm))
}

# ---- in the integrated object ----

# Columns and reductions of each pick. Only the number of PCs changes an embedding, so picks with the same
# number share it. one_embedding: all of them use the first PCs of the same reduction.
.pick_names <- function(picks, config, one_embedding = FALSE) {
  main_pcs <- .main_pick(picks)$pcs_int
  of_pcs <- function(name) ifelse(picks$pcs_int == main_pcs, name, paste0(name, "_npc", picks$pcs_int))
  picks$column <- vapply(seq_len(nrow(picks)), function(i) {
    .integration_cluster_column(list(cluster_column_prefix = config$cluster_column_prefix, pcs_int = picks$pcs_int[i], res_int = picks$res_int[i]))
  }, "")
  picks$cluster_reduction <- if (one_embedding) config$cluster_reduction else of_pcs(config$cluster_reduction)
  picks$umap_reduction <- of_pcs(config$umap_reduction)
  picks
}

# Adds the clusters of every cutoff to an integrated object that has the main ones, and takes out those of
# cutoffs that are not set any more. picks: from .stability_picks(). changed in the result says if the object
# is not the same as before.
.add_stability_clusters <- function(obj, picks, config, stability_dir, saving_algorithm = "qs2", one_embedding = FALSE) {
  picks <- .pick_names(picks, config, one_embedding)
  before <- obj@misc$scDAPP$stability_cutoffs
  clusters <- read_scdapp_object(.stability_reference_file(stability_dir, "clusters", saving_algorithm))
  if (!all(colnames(obj) %in% rownames(clusters))) {
    stop("The clusters in ", stability_dir, " are not those of the cells of this object.", call. = FALSE)
  }
  clusters <- clusters[colnames(obj), , drop = FALSE]
  as_clusters <- function(params_i) factor(clusters[[params_i]], levels = sort(unique(clusters[[params_i]])))

  main <- .main_pick(picks)
  scored <- as_clusters(main$params_i)
  if (!identical(as.character(obj@meta.data[[main$column]]), as.character(scored))) {
    # The scores and the plots of the sweep are about these clusters
    .warn("The final integration gave slightly different clusters than the stability sweep with the same settings. The clusters of the sweep are used.")
    obj@meta.data[[main$column]] <- obj@meta.data$seurat_clusters <- scored
    obj <- Seurat::SetIdent(obj, value = main$column)
  }

  gone <- setdiff(before$column, picks$column)
  obj@meta.data[intersect(gone, colnames(obj@meta.data))] <- NULL
  for (r in setdiff(c(before$cluster_reduction, before$umap_reduction), c(picks$cluster_reduction, picks$umap_reduction))) obj[[r]] <- NULL

  # What the object has from before is known from its own list. The parent of a subset can have columns and
  # reductions with the same names, for other clusters.
  has <- union(before$cluster_reduction, before$umap_reduction)
  has <- c(config$cluster_reduction, config$umap_reduction, intersect(has, names(obj@reductions)))
  for (i in which(!picks$main)) {
    p <- picks[i, ]
    if (p$column != main$column) obj@meta.data[[p$column]] <- as_clusters(p$params_i)
    if (!p$cluster_reduction %in% has) {
      embedding <- read_scdapp_object(.stability_reference_file(stability_dir, paste0("embedding-PCs_1-", p$pcs_int), saving_algorithm))
      like <- obj[[config$cluster_reduction]]
      obj[[p$cluster_reduction]] <- suppressWarnings(Seurat::CreateDimReducObject(
        embedding[colnames(obj), , drop = FALSE], assay = Seurat::DefaultAssay(like), key = sub("_$", paste0("npc", p$pcs_int, "_"), Seurat::Key(like))
      ))
    }
    if (!p$umap_reduction %in% has) obj <- .umap_like_main(obj, config, p$cluster_reduction, p$pcs_int, p$umap_reduction)
    has <- c(has, p$cluster_reduction, p$umap_reduction)
  }
  obj@misc$scDAPP$stability_cutoffs <- picks
  list(obj = obj, picks = picks, changed = !identical(before, picks))
}

# For a subset with an embedding of its own: the clusters of the parent stay as columns, but its cutoffs and
# their embeddings are not those of the subset.
.forget_stability_cutoffs <- function(obj) {
  picks <- obj@misc$scDAPP$stability_cutoffs
  others <- picks[!picks$pcs_int %in% .main_pick(picks)$pcs_int, , drop = FALSE]
  for (r in c(others$cluster_reduction, others$umap_reduction)) if (r %in% names(obj@reductions)) obj[[r]] <- NULL
  obj@misc$scDAPP$stability_cutoffs <- NULL
  obj
}

# A UMAP of another embedding, made as the main one of the same method.
.umap_like_main <- function(obj, config, reduction, pcs, name) {
  dims <- seq_len(min(pcs, ncol(Seurat::Embeddings(obj, reduction))))
  like <- obj[[config$umap_reduction]]
  key <- sub("_$", paste0("npc", pcs, "_"), Seurat::Key(like))
  if (identical(config$engine, "RISC")) {
    risc <- methods::new(methods::getClassDef("RISCdata", package = "RISC"))
    risc@DimReduction[["cell.pls"]] <- Seurat::Embeddings(obj, reduction)
    umap <- RISC::scUMAP(risc, npc = max(dims), use = "PLS")@DimReduction$cell.umap
    obj[[name]] <- suppressWarnings(Seurat::CreateDimReducObject(umap, assay = Seurat::DefaultAssay(like), key = key))
    return(obj)
  }
  Seurat::RunUMAP(
    obj, reduction = reduction, dims = dims, n.neighbors = min(30L, ncol(obj) - 1L), reduction.name = name,
    reduction.key = key, verbose = FALSE
  )
}

# The pick that a metadata column was made for, or NULL.
.pick_of_column <- function(obj, column) {
  picks <- obj@misc$scDAPP$stability_cutoffs
  if (is.null(picks) || !column %in% picks$column) return(NULL)
  picks[match(column, picks$column), , drop = FALSE]
}

# ---- in the reports ----

# Marker genes of the clusters in a metadata column, with the score that picks the ones to draw.
.cluster_markers <- function(obj, column, file) {
  markers <- Seurat::FindAllMarkers(Seurat::SetIdent(obj, value = column), only.pos = TRUE, verbose = FALSE)
  if (nrow(markers)) markers$score <- (markers$pct.1 - markers$pct.2) * markers$avg_log2FC
  .make_dir(dirname(file))
  utils::write.csv(markers, file, quote = FALSE, row.names = FALSE)
  markers
}

# Markers for the clusters of the other cutoffs. A list named with their columns. file: start of the file names.
.other_pick_markers <- function(obj, picks, file) {
  others <- .other_picks(picks)
  lapply(stats::setNames(seq_len(nrow(others)), others$column), function(i) {
    .cluster_markers(obj, others$column[i], paste0(file, "-npc", others$pcs_int[i], "-res", others$res_int[i], ".csv"))
  })
}

# What the report shows about the clusters of the other cutoffs. One list per combination.
# jaccard: the table perclust_jaccard_mean_acrossbootstraps. markers: from .other_pick_markers().
.other_pick_plots <- function(obj, picks, jaccard, markers, plot_assay) {
  others <- .other_picks(picks)
  main <- .main_pick(picks)
  lapply(seq_len(nrow(others)), function(i) {
    p <- others[i, ]
    cutoffs <- picks$cutoff[picks$params_i == p$params_i]
    clusters <- obj@meta.data[[p$column]]
    found_again <- jaccard[as.character(jaccard$cparams_i) == p$params_i, ]
    overview <- data.frame(Cluster = levels(clusters), Cells = as.integer(table(clusters)))
    overview$Reproducibility <- found_again$perclust_jaccard_mean[match(overview$Cluster, as.character(found_again$cluster))]
    cell_types <- .subset_label_transfer_summary(obj, p$column)$summary
    if (!is.null(cell_types)) {
      cell_types <- cell_types[match(overview$Cluster, cell_types$cluster), ]
      overview[c("Cell type", "Cell type score")] <- list(cell_types$label, cell_types$score)
    }
    list(
      pick = p,
      cutoffs = cutoffs,
      table = overview,
      umap = .finished_drawing(Seurat::DimPlot(obj, reduction = p$umap_reduction, group.by = p$column, label = TRUE, repel = TRUE)),
      from_main = twt_colored_heatmap(
        obj@meta.data[c(main$column, p$column)],
        xaxis.title = paste0("Main clusters (cutoff ", main$cutoff, ")"), yaxis.title = paste("Clusters at cutoff", paste(cutoffs, collapse = " and "))
      ),
      markers = .marker_average_heatmap(obj, markers[[p$column]], p$column, plot_assay)
    )
  })
}

# Mean expression of the top markers of each cluster, scaled over the cells. NULL without markers.
.marker_average_heatmap <- function(obj, markers, column, plot_assay, n = 5L) {
  if (is.null(markers) || !nrow(markers)) return(NULL)
  top <- as.data.frame(dplyr::top_n(dplyr::group_by(markers, .data$cluster), n = n, wt = .data$score))
  top <- top[top$gene %in% rownames(obj[[plot_assay]]), , drop = FALSE]
  if (!nrow(top)) return(NULL)
  scaled <- Seurat::ScaleData(obj, assay = plot_assay, features = unique(top$gene), verbose = FALSE)
  values <- Seurat::GetAssayData(scaled, assay = plot_assay, layer = "scale.data")
  rm(scaled)
  top <- top[top$gene %in% rownames(values), , drop = FALSE]
  values <- values[top$gene, , drop = FALSE]
  values[values > 5] <- 5
  values[values < -5] <- -5
  of_cells <- obj@meta.data[[column]]
  clusters <- levels(droplevels(of_cells))
  averages <- vapply(clusters, function(cl) rowMeans(values[, of_cells == cl, drop = FALSE]), numeric(nrow(values)))
  averages <- matrix(averages, nrow(values), dimnames = list(top$gene, clusters))
  colors <- stats::setNames(scales::hue_pal()(length(clusters)), clusters)
  marker_of <- factor(top$cluster, levels = clusters)
  ComplexHeatmap::Heatmap(
    averages,
    name = "Scaled\nExpression",
    row_names_gp = grid::gpar(fontsize = 6), column_names_rot = 0,
    row_split = marker_of, row_title_gp = grid::gpar(fontsize = 6), row_title_rot = 0,
    row_gap = grid::unit(0.5, "mm"),
    cluster_columns = FALSE, cluster_rows = FALSE,
    top_annotation = ComplexHeatmap::HeatmapAnnotation(Cluster = factor(clusters, levels = clusters), col = list(Cluster = colors), show_legend = FALSE),
    left_annotation = ComplexHeatmap::rowAnnotation(Cluster = marker_of, col = list(Cluster = colors), show_annotation_name = FALSE, show_legend = FALSE)
  )
}

# The table of the stability section.
.pick_table <- function(picks) {
  same <- picks$params_i == .main_pick(picks)$params_i
  data.frame(
    Cutoff = ifelse(is.na(picks$cutoff), "none (highest score)", as.character(picks$cutoff)),
    PCs = picks$pcs_int,
    Resolution = picks$res_int,
    Score = sprintf("%.2f%s", picks$score, ifelse(picks$reached, "", " (cutoff not reached)")),
    Clusters = picks$n_clusters,
    Reproducible = picks$n_reproducible,
    Column = paste0("`", picks$column, "`"),
    Use = ifelse(picks$main, "main clusters, used in every later step", ifelse(same, "the same as the main clusters", "shown for comparison"))
  )
}

# How the picks are marked in the plots of the sweep: one row per combination.
.pick_marks <- function(picks) {
  text <- ifelse(is.na(picks$cutoff), "selected", paste0(picks$cutoff, ifelse(picks$main & nrow(picks) > 1L, " (main)", "")))
  by <- split(seq_len(nrow(picks)), factor(picks$params_i, levels = unique(picks$params_i)))
  data.frame(
    params_i = names(by),
    mark = vapply(by, function(i) paste(text[i], collapse = ", "), ""),
    use = ifelse(vapply(by, function(i) any(picks$main[i]), NA), "main cutoff", "other cutoff"),
    row.names = NULL
  )
}
