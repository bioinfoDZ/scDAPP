# Plots and sizes for the HTML reports. The main report and the reports of comparative_module() and
# subset_module() use the same functions here and the same sections in inst/rmd/*_section.Rmd, so
# that they show the same things.

# Path of a shared section, for the `child` option of a chunk.
.report_section <- function(name) {
  system.file("rmd", paste0(name, "_section.Rmd"), package = "scDAPP", mustWork = TRUE)
}

# Prints text of a shared section. The sections are written for the main report, where the groups are
# integrated clusters. cluster_word is what the groups are called in the report at hand.
.say <- function(text, cluster_word) {
  cat(gsub("integrated cluster(?=s?\\b)", cluster_word, text, perl = TRUE))   # not "integrated clustering"
}

# The DE test in words. An empty DE_test is described with the default test.
.de_test_phrase <- function(DE_test, Pseudobulk_mode) {
  test <- as.character(DE_test)
  if (length(test) != 1L || is.na(test) || !nzchar(test)) {
    test <- if (isTRUE(Pseudobulk_mode)) "EdgeR-LRT" else "wilcox"
  }
  if (isTRUE(Pseudobulk_mode)) {
    phrase <- switch(
      test,
      "EdgeR-LRT" = "a pseudobulk edgeR likelihood ratio test",
      "EdgeR-QLF" = "a pseudobulk edgeR quasi-likelihood F-test",
      "DESeq2" = "a pseudobulk DESeq2 Wald test",
      "Dream" = "a pseudobulk dream mixed-model test (variancePartition)",
      paste0("a pseudobulk ", test, " test")
    )
    paste0(phrase, " per cluster")
  } else if (identical(test, "wilcox")) {
    "the Wilcoxon rank-sum test (Seurat FindMarkers) per cluster"
  } else {
    paste0("the Seurat FindMarkers test (test.use = ", test, ") per cluster")
  }
}

# ---- drawings ----

# The finished drawing of a ggplot, to keep until the report is printed. A ggplot also keeps everything
# that existed where it was made, which can be a whole Seurat object. The drawing keeps only its shapes.
.finished_drawing <- function(p) {
  if (is.null(p)) return(NULL)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  shapes <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else ggplot2::ggplotGrob(p)
  structure(list(shapes = shapes), class = "scdapp_drawing")
}

# The same for every ggplot in a list, also in lists inside it. Anything else stays as it is.
.finished_drawings <- function(x) {
  if (inherits(x, "ggplot")) return(.finished_drawing(x))
  if (is.list(x) && !is.object(x)) for (i in seq_along(x)) if (!is.null(x[[i]])) x[[i]] <- .finished_drawings(x[[i]])
  x
}

#' @export
print.scdapp_drawing <- function(x, ...) {
  grid::grid.newpage()
  grid::grid.draw(x$shapes)
  invisible(x)
}

# ---- groups and sizes ----

# The groups of a metadata column that have cells, in the order that the DE module uses.
.group_levels <- function(x) {
  if (is.factor(x)) return(levels(x)[levels(x) %in% x])
  stringr::str_sort(unique(as.character(x[!is.na(x)])), numeric = TRUE)
}

# How a group is called in plots: bare cluster numbers get "cluster_" in front, and names of cell
# types stay as they are.
.group_name <- function(x) ifelse(grepl("^[0-9]+$", x), paste0("cluster_", x), x)
.group_heading <- function(x) sub("^cluster_", "Cluster_", .group_name(x))

# Figure sizes in inches. They grow with the number of samples, conditions and clusters.
.report_fig_sizes <- function(cell_metadata, clusters) {
  codes <- unique(as.character(cell_metadata$Code))
  n_samp <- length(codes)
  n_cond <- length(unique(as.character(cell_metadata$Condition)))
  split_nrow <- max(1L, as.integer(ceiling(n_cond / 2)))
  # The cells of twt_colored_heatmap() are at least 5.5 mm high and wide
  twt_rows <- max(80, 5.5 * length(clusters)) / 25.4
  twt_samples <- 5.5 * n_samp / 25.4
  list(
    umap = list(width = 8, height = 8),
    umap_split = list(
      width = min(16, max(10, 5 * min(2, n_cond) + 0.3 * n_samp)),
      height = min(16, max(8, 4.5 * split_nrow + 0.1 * n_samp))
    ),
    heatmap = list(width = 10, height = 10),
    ora = list(width = 8, height = 8),
    vln = list(width = 10, height = 8),
    alluvial = list(
      width = min(12, max(8, 0.35 * n_samp + 7)),
      height = min(12, max(6, 4 * split_nrow))
    ),
    alluvial_sample = list(width = 7, height = 5.5),
    twt = list(width = 7, height = max(6, twt_rows + 2)),
    # Sample names stand upright below this table, at about 11 letters to an inch
    twt_sample = list(
      width = max(7, twt_samples + 1.5),
      height = max(6, twt_rows + max(nchar(codes)) / 11 + 1)
    ),
    # Heatmaps with one column per sample
    comparison = list(width = min(14, max(7, 5 + 0.17 * n_samp)), height = 9)
  )
}

# ---- UMAPs ----

# The four UMAPs of the umap section.
.umap_plots <- function(obj, clusters, reduction, colors) {
  umap <- function(...) Seurat::DimPlot(obj, reduction = reduction, ...)
  framed <- ggplot2::theme(panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 1.1))
  list(
    condition = umap(group.by = "Condition", cols = colors$Condition),
    sample = umap(group.by = "Code", split.by = "Condition", ncol = 2) + framed,
    cluster = umap(group.by = clusters, label = TRUE, repel = TRUE),
    cluster_split = umap(group.by = clusters, label = TRUE, repel = TRUE, split.by = "Condition", ncol = 2) + framed
  )
}

# ---- differential expression ----

# DEG counts, heatmaps and dot plots of every comparison, for the de section. They are also written to
# differentialexpression_crosscondition/plots/<label>.pdf.
#   resolved: from .resolve_comparisons().
#   cluster_prefix: as given to de_across_conditions_module().
#   assay, slot: normalized expression for the heatmaps of cells. The dot plots show it in single-cell mode only.
#   thresholds: padj, lfc and min_pct, from crosscondition_de_threshold_defaults().
# A cluster that was not tested has NA in the counts, and its reason is in `untested`.
.de_report_plots <- function(obj, de_results, resolved, grouping_variable, cluster_prefix, assay, slot,
                             Pseudobulk_mode, thresholds, colors, outdir_int) {
  outdir <- file.path(outdir_int, "differentialexpression_crosscondition", "plots")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  groups <- .group_levels(obj@meta.data[[grouping_variable]])
  names(groups) <- if (isTRUE(cluster_prefix)) paste0("cluster_", groups) else groups
  expression <- Seurat::GetAssayData(obj, assay = assay, layer = slot)
  if (isTRUE(Pseudobulk_mode) && !"data" %in% SeuratObject::Layers(obj, assay = "RNA")) {
    obj <- Seurat::NormalizeData(obj, assay = "RNA", verbose = FALSE)   # for the dot plots
  }

  lapply(resolved$rows, function(row) {
    message(row$label)
    row$formula_text <- resolved$comps$formula[resolved$comps$label == row$label]
    view <- row$view
    by_cluster <- de_results_by_cluster(de_results, row$label)
    counts <- count_crosscondition_degs(
      by_cluster, thresholds$padj, thresholds$lfc, thresholds$min_pct, c0 = view$down, c1 = view$up
    )
    # Every cluster is listed, also those without DEGs
    all_counts <- data.frame(.group_name(names(groups)), 0, 0)
    colnames(all_counts) <- c("Cluster", view$down, view$up)
    at <- match(rownames(counts), names(groups))
    all_counts[at, 2] <- counts[, view$down]
    all_counts[at, 3] <- counts[, view$up]
    untested <- attr(de_results, "untested")
    untested <- untested[untested$label %in% row$label, c("cluster", "reason"), drop = FALSE]
    all_counts[match(untested$cluster, names(groups)), 2:3] <- NA
    untested$cluster <- .group_name(untested$cluster)
    tested_counts <- attr(de_results, "counts")   # none in single-cell mode
    n_used <- vapply(tested_counts[intersect(names(by_cluster), names(tested_counts))], function(x) ncol(x$rawcounts), 0L)
    n_all <- nrow(resolved$sample_metadata)
    n_used <- n_used[n_used < n_all]
    shown_counts <- all_counts
    if (view$two_sided) colnames(shown_counts)[2:3] <- paste0(c(view$down, view$up), "_high")

    with_degs <- rownames(.clusters_with_significant_degs(counts))
    plots <- list(
      deg_count_barplot = plot_crosscondition_deg_barplot(
        all_counts, c0 = view$down, c1 = view$up, cluster_levels = all_counts$Cluster, title = row$label
      ),
      numdegs_kable = shown_counts,
      untested = untested,
      fewer_samples = if (length(n_used)) paste0(.group_name(names(n_used)), " (", n_used, " of ", n_all, ")"),
      clusters = stats::setNames(lapply(with_degs, function(cluster) {
        degs <- filter_significant_de_results(by_cluster[[cluster]], thresholds$padj, thresholds$lfc, thresholds$min_pct)
        degs <- degs[order(degs$logFC, decreasing = TRUE), , drop = FALSE]
        degs <- .add_sample_counts(degs, de_results, cluster)
        .de_cluster_plots(
          obj, expression, degs, row, groups[[cluster]], .group_name(cluster), grouping_variable, assay, slot,
          Pseudobulk_mode, thresholds, resolved$sample_metadata, colors
        )
      }), .group_heading(with_degs))
    )
    .write_de_pdf(plots, file.path(outdir, paste0(row$label, ".pdf")))
    plots
  })
}

# One cluster of one comparison. degs: its significant genes, highest fold change first.
.de_cluster_plots <- function(obj, expression, degs, row, group, name, grouping_variable, assay, slot,
                              Pseudobulk_mode, thresholds, sample_metadata, colors) {
  view <- row$view
  genes <- select_top_crosscondition_deg_genes(degs, 10L, thresholds$padj, thresholds$lfc, thresholds$min_pct)$all
  # In pseudobulk mode, the RNA counts that were tested. In RISC's corrected values, a few cells can be so high
  # that the average of a sample points in the other direction.
  dots <- plot_crosscondition_deg_dotplot(
    obj, genes, samples = view$samples, c0 = view$down, c1 = view$up,
    assay = if (isTRUE(Pseudobulk_mode)) "RNA" else assay, slot = if (isTRUE(Pseudobulk_mode)) "data" else slot,
    title = paste0(row$label, ": ", name), cluster_id = group, grouping_variable = grouping_variable
  )

  # The cells of the samples that are compared, in the order of the groups
  md <- obj@meta.data
  md <- md[md[[grouping_variable]] %in% group & md$Code %in% view$samples$Code, , drop = FALSE]
  md$Group <- view$samples$group[match(md$Code, view$samples$Code)]
  md <- md[order(md$Group), , drop = FALSE]
  drawn <- md[.cells_to_draw(md$Group), , drop = FALSE]
  degs <- degs[degs$gene_symbol %in% rownames(expression), , drop = FALSE]
  values <- function(cells) as.matrix(expression[as.character(degs$gene_symbol), cells, drop = FALSE])
  title <- .wrap_title(c(row$label, .group_heading(name)), 50)

  by_sample <- NULL
  if (!isTRUE(Pseudobulk_mode)) {
    codes <- intersect(view$samples$Code, md$Code)
    means <- vapply(codes, function(code) Matrix::rowMeans(expression[as.character(degs$gene_symbol), rownames(md)[md$Code == code], drop = FALSE]), numeric(nrow(degs)))
    means <- matrix(means, nrow(degs), dimnames = list(NULL, codes))
    by_sample <- .deg_heatmap(
      means, degs, view$samples$group[match(codes, view$samples$Code)], paste0("Mean\n", assay, "\nValues"), title,
      show_column_names = TRUE
    )
  }
  list(
    cells = .deg_heatmap(values(rownames(drawn)), degs, drawn$Group, paste0(assay, "\nValues"), title),
    samples = by_sample,
    design = if (isTRUE(Pseudobulk_mode)) {
      plot_crosscondition_design_heatmaps(
        degs, sample_metadata, formula = row$formula_text, contrast = row$contrast,
        label = row$label, cluster = name, colors = colors
      )
    },
    dots = .finished_drawing(dots)
  )
}

# Genes x cells or samples, split by group and by the direction of change. NULL if there is nothing to draw.
.deg_heatmap <- function(mat, degs, group, name, title, show_column_names = FALSE) {
  if (!nrow(mat) || !ncol(mat)) return(NULL)
  rownames(mat) <- make.unique(as.character(degs$gene_symbol))
  mat <- .prepare_deg_heatmap_matrix(mat)
  scaled <- ncol(mat) >= 2L
  group <- droplevels(group)
  heatmap <- ComplexHeatmap::Heatmap(
    mat,
    name = if (scaled) paste0("Scaled\n", name) else name,
    col = if (scaled) .colors_around_zero(mat),
    show_column_names = show_column_names,
    column_names_max_height = grid::unit(20, "cm"),
    cluster_column_slices = FALSE, cluster_columns = FALSE,
    cluster_row_slices = FALSE, cluster_rows = FALSE,
    show_row_names = nrow(mat) <= 50,
    column_split = if (nlevels(group) > 1L) group,
    column_title_rot = .group_name_rot(group),
    row_split = factor(sign(degs$logFC), levels = c(1, -1)),
    border_gp = grid::gpar(col = "black", lwd = 1),
    raster_quality = 3   # used above 2,000 cells, where ComplexHeatmap draws an image
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  ComplexHeatmap::draw(heatmap, column_title = title, row_title = "Log Fold Change Sign")
}

.write_de_pdf <- function(plots, file) {
  grDevices::pdf(file, height = 9, width = 9)
  on.exit(grDevices::dev.off())
  print(plots$deg_count_barplot)
  for (one in plots$clusters) {
    for (p in list(one$cells, one$samples, one$design$all, one$design$top, one$dots)) if (!is.null(p)) print(p)
  }
}

# ---- label transfer ----

# Plots of the label_transfer section, for an object with a predictions assay and the groups in
# seurat_clusters, which are also its identities.
#   cluster_map: one row per cluster, with the columns cluster, score and label.
#   m_reference: marker genes of the reference. Without them, the two marker heatmaps are left out.
.label_transfer_plots <- function(obj, cluster_map, m_reference = NULL, plot_assay = NULL, title = "Integrated") {
  clusters <- levels(obj$seurat_clusters)
  obj$INT_celltype_cluster_prediction <- factor(
    cluster_map$label[match(obj$seurat_clusters, cluster_map$cluster)],
    levels = unique(cluster_map$label[!is.na(cluster_map$label)])
  )

  # Mean score of each cell type in each cluster, scaled to compare clusters. The last row is the maximum.
  scores <- utils::head(as.data.frame(Seurat::AverageExpression(obj, assays = "predictions", return.seurat = FALSE)), -1)
  scores <- as.matrix(scores[rowSums(scores) > 0, , drop = FALSE])
  # Seurat keeps the order of the clusters, and changes their names to g1 or CD4.T
  colnames(scores) <- .group_name(levels(droplevels(SeuratObject::Idents(obj))))
  if (ncol(scores) > 1L) scores <- t(scale(t(scores)))
  scores[!is.finite(scores)] <- 0
  breaks <- c(min(scores), mean(scores), max(scores))
  if (diff(range(scores)) == 0) breaks <- breaks + c(-1, 0, 1)
  score_heatmap <- ComplexHeatmap::Heatmap(
    scores,
    name = "Scaled\nmean prediction\nscores per cluster",
    column_title = title,
    rect_gp = grid::gpar(col = "white", lwd = 0.5),
    col = circlize::colorRamp2(breaks, c("blue", "white", "red"))
  )
  # The order of the cell types in the heatmap is used in the other plots
  suppressWarnings({
    tree <- ComplexHeatmap::row_dend(score_heatmap)
    cell_types <- rownames(scores)[ComplexHeatmap::row_order(score_heatmap)]
  })
  tree_plot <- ggdendro::ggdendrogram(rev(tree), rotate = TRUE) +
    ggplot2::scale_y_reverse(expand = c(0.05, 0)) +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.text.x = ggplot2::element_blank())
  dots <- Seurat::DotPlot(obj, assay = "predictions", features = rev(cell_types)) +
    ggplot2::coord_flip() +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(hjust = 0),
      axis.text.x = ggplot2::element_text(size = 5)
    ) +
    ggplot2::scale_color_gradient2(low = "blue", high = "red", mid = "grey") +
    ggplot2::xlab(label = "Cluster") +
    ggplot2::guides(color = ggplot2::guide_colorbar(title = "Scaled Average\nPrediction Score"))

  markers <- if (!is.null(m_reference)) .reference_marker_heatmaps(obj, m_reference, cell_types, plot_assay)
  labels <- obj@meta.data[, c("seurat_clusters", "top_celltype_thresholded")]
  of_cells <- Seurat::SetIdent(obj, value = "top_celltype_thresholded")
  scored <- obj
  Seurat::DefaultAssay(scored) <- "predictions"
  list(
    hm_ctscores = score_heatmap,
    dp_ctscores = patchwork::wrap_plots(list(tree_plot, dots), widths = c(0.3, 1)),
    hm_refmarkers = markers$cells,
    hm_refmarkers_avg = markers$clusters,
    d3_int = Seurat::DimPlot(obj, label = TRUE, repel = TRUE, group.by = "top_celltype_thresholded"),
    d4_int = Seurat::FeaturePlot(of_cells, label = TRUE, repel = TRUE, features = "top_celltype_call_seurat_score"),
    ap_int_celltypes = alluvialplot(labels),
    twt_int_celltypes = twt_colored_heatmap(labels),
    clustmaxdf = cluster_map,
    d5 = Seurat::DimPlot(obj, group.by = "INT_celltype_cluster_prediction", label = TRUE, repel = TRUE),
    ctplots_int = stats::setNames(
      lapply(cell_types, function(ct) list(vct = Seurat::VlnPlot(scored, ct, pt.size = 0.1))), cell_types
    )
  )
}

# Top 5 markers of each reference cell type, per cell and averaged per cluster.
.reference_marker_heatmaps <- function(obj, m_reference, cell_types, plot_assay) {
  clusters <- levels(obj$seurat_clusters)
  m <- m_reference[m_reference$avg_log2FC > 0, ]
  m$score <- (m$pct.1 - m$pct.2) * m$avg_log2FC
  # Seurat replaces underscores in the names of the predictions assay
  m$cluster <- as.factor(m$cluster)
  levels(m$cluster) <- gsub("_", "-", levels(m$cluster))
  m <- m[m$gene %in% rownames(obj) & m$cluster %in% cell_types, ]
  top <- as.data.frame(dplyr::top_n(dplyr::group_by(m, .data$cluster), n = 5, wt = .data$score))
  top$cluster <- factor(top$cluster, levels = cell_types)
  top <- top[order(top$cluster), ]

  obj <- Seurat::ScaleData(obj, assay = plot_assay, features = top$gene, verbose = FALSE)
  md <- obj@meta.data[order(obj$seurat_clusters), ]
  gem <- Seurat::GetAssayData(obj, assay = plot_assay, layer = "scale.data")
  gem <- gem[match(top$gene, rownames(gem)), rownames(md)]
  gem[gem > 5] <- 5
  gem[gem < -5] <- -5
  averages <- vapply(clusters, function(cl) rowMeans(gem[, md$seurat_clusters == cl, drop = FALSE]), numeric(nrow(gem)))
  rownames(averages) <- rownames(gem)

  cluster_colors <- stats::setNames(scales::hue_pal()(length(clusters)), clusters)
  present <- unique(top$cluster)
  type_colors <- stats::setNames(grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(length(present)), present)
  type_bar <- ComplexHeatmap::rowAnnotation(
    Celltype = stats::setNames(top$cluster, top$gene), col = list(Celltype = type_colors), show_annotation_name = FALSE
  )
  marker_heatmap <- function(mat, cluster, small, gap, top_annotation, ...) {
    ComplexHeatmap::Heatmap(
      mat,
      name = "Scaled\nExpression",
      row_names_gp = grid::gpar(fontsize = small),
      row_split = top$cluster, row_title_gp = grid::gpar(fontsize = small), row_title_rot = 0,
      row_gap = grid::unit(gap, "mm"), column_gap = grid::unit(gap, "mm"),
      column_split = cluster,
      cluster_columns = FALSE, cluster_rows = FALSE,
      top_annotation = top_annotation, left_annotation = type_bar,
      ...
    )
  }
  cluster_bar <- function(x, ...) ComplexHeatmap::HeatmapAnnotation(Cluster = x, col = list(Cluster = cluster_colors), ...)
  sorted <- stringr::str_sort(clusters, numeric = TRUE)
  list(
    cells = marker_heatmap(
      gem, md$seurat_clusters, 5, 0.8, cluster_bar(stats::setNames(md$seurat_clusters, rownames(md)), show_legend = FALSE),
      column_labels = rep("", ncol(gem)), column_title_rot = 45, column_title_gp = grid::gpar(fontsize = 7),
      use_raster = TRUE, raster_quality = 3   # one column per cell. Quality 1 merges neighboring cells
    ),
    clusters = marker_heatmap(
      averages, factor(sorted, levels = sorted), 6, 0.5, cluster_bar(factor(sorted, levels = sorted)),
      column_names_gp = grid::gpar(fontsize = 6), column_title_rot = 0, column_names_rot = 0, use_raster = FALSE
    )
  )
}
