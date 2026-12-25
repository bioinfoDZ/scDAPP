# Neighbourhood differential abundance (Milo)
#
# Graph and neighbourhoods are built once on the integrated clustering embedding.
# Each comps row is one contrast, with the same formula and weights as the DE tests.
# Gene expression is not used.

.milo_require <- function() {
  if (!requireNamespace("miloR", quietly = TRUE)) {
    stop(
      "miloR is required for milo_neighbourhood_da_module(). ",
      "Install it with BiocManager::install(\"miloR\").",
      call. = FALSE
    )
  }
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop(
      "SingleCellExperiment is required for milo_neighbourhood_da_module(). ",
      "It is installed with miloR.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.milo_file_stub <- function(label) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", as.character(label)[1])
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  if (!nzchar(x)) x <- "comparison"
  x
}

.milo_resolve_k <- function(milo_k, milo_k_max, n_samples, n_cells) {
  n_cap <- max(1L, as.integer(n_cells) - 1L)
  milo_k_max <- as.integer(milo_k_max)[1]
  if (length(milo_k_max) != 1L || is.na(milo_k_max) || milo_k_max < 1L) {
    stop("milo_k_max must be a positive integer.", call. = FALSE)
  }
  auto <- is.character(milo_k) && length(milo_k) == 1L &&
    tolower(trimws(milo_k)) == "auto"
  if (auto) {
    uncapped <- 5L * as.integer(n_samples)
    k <- min(uncapped, milo_k_max, n_cap)
    return(list(k = k, uncapped = uncapped, capped = unname(k < uncapped), auto = TRUE))
  }
  k <- suppressWarnings(as.integer(milo_k)[1])
  if (length(k) != 1L || is.na(k) || k < 1L) {
    stop("milo_k must be \"auto\" or a positive integer.", call. = FALSE)
  }
  if (k > n_cap) {
    stop(
      "milo_k (", k, ") must be smaller than the number of cells (", n_cells, ").",
      call. = FALSE
    )
  }
  list(k = k, uncapped = k, capped = FALSE, auto = FALSE)
}

# Share of cells sampled as the starting points of neighborhoods. miloR's guide suggests 0.1 below
# 30,000 cells, and 0.05 for larger datasets, which gives fewer tests and is faster.
.milo_prop <- function(n_cells) if (n_cells < 30000) 0.1 else 0.05

# Paired models gave wrong results in every miloR release up to 2.11.0. The fix has no version number of
# its own (MarioniLab/miloR#386, merged 15 December 2026), but it added this argument.
.milo_can_pair <- function() {
  "dispersion.method" %in% names(formals(miloR::fitGLMM))
}

.check_milo_pairing <- function(resolved) {
  paired <- Filter(function(row) length(row$random) > 0L, resolved$rows)
  if (!length(paired) || .milo_can_pair()) return(invisible())
  stop(
    "Milo can miss real changes in paired samples with this version of miloR (", utils::packageVersion("miloR"), "), and ",
    paste0("'", vapply(paired, `[[`, "", "label"), "'", collapse = ", "), " is paired. Install the fixed version with ",
    "remotes::install_github(\"MarioniLab/miloR@350cb64\"), or turn Milo off.",
    call. = FALSE
  )
}

# Whether the standalone modules run Milo. Decided first, because Milo runs last and an error there
# would lose the other results. NULL means "if it can": problems are then a warning.
.decide_milo <- function(run_milo, comps, sample_metadata, Pseudobulk_mode) {
  asked <- isTRUE(run_milo)
  if (is.null(run_milo)) run_milo <- isTRUE(Pseudobulk_mode)
  if (!isTRUE(run_milo)) return(FALSE)
  if (!isTRUE(Pseudobulk_mode)) {
    .warn("Milo is skipped when Pseudobulk_mode is FALSE.", call. = FALSE)
    return(FALSE)
  }
  problem <- tryCatch({
    .milo_require()
    .check_milo_pairing(.resolve_comparisons(comps, sample_metadata))
    NULL
  }, error = conditionMessage)
  if (is.null(problem)) return(TRUE)
  if (asked) stop(problem, call. = FALSE)
  .warn("Milo is skipped. ", problem, call. = FALSE)
  FALSE
}

# The weights written out for limma::makeContrasts(), such as ConditionB - ConditionA.
.milo_contrast_string <- function(weights, columns) {
  used <- which(abs(weights) > 1e-10)
  size <- abs(weights[used])
  terms <- paste0(ifelse(abs(size - 1) < 1e-10, "", paste0(format(size, digits = 15, trim = TRUE), "*")), columns[used])
  signs <- ifelse(weights[used] < 0, "-", "+")
  sub("^\\+ ", "", paste(signs, terms, collapse = " "))
}

# Paired Milo reports natural logs, and unpaired Milo reports log2 (MarioniLab/miloR#336). Measured on
# made-up counts with a known twofold change, rather than taken from the version, so that a later fix
# in miloR is not converted twice. Returns what one log2 unit is in the paired model's scale.
.milo_paired_unit <- function(milo) {
  samples <- data.frame(change = rep(0:1, 6), patient = factor(rep(1:6, each = 2)), row.names = paste0("s", 1:12))
  n <- nrow(miloR::nhoodCounts(milo))
  counts <- outer(seq_len(n), 1:12, function(i, j) round(100 + 15 * sin(7 * i + 3 * j)))
  counts[1, ] <- round((100 + 5 * sin(3 * (1:12))) * 2^samples$change)
  colnames(counts) <- rownames(samples)
  miloR::nhoodCounts(milo) <- methods::as(counts, "CsparseMatrix")
  known <- tryCatch(
    suppressWarnings(suppressMessages(miloR::testNhoods(
      milo, design = ~ change + (1 | patient), design.df = samples, fdr.weighting = "none", norm.method = "logMS",
      cell.sizes = stats::setNames(rep(1e4, 12), rownames(samples)), subset.nhoods = seq_len(min(20L, n)),
      reduced.dim = "PCA", force = TRUE
    )$logFC[1])),
    error = function(e) NA_real_
  )
  if (is.finite(known) && abs(known - 1) < abs(known - log(2))) 1 else log(2)
}

.milo_design_df <- function(sample_metadata, sample_ids) {
  md <- sample_metadata
  rownames(md) <- md$Code
  miss <- setdiff(sample_ids, rownames(md))
  if (length(miss)) {
    stop(
      "Neighbourhood counts include samples missing from sample_metadata$Code: ",
      paste(miss, collapse = ", "),
      call. = FALSE
    )
  }
  md[sample_ids, , drop = FALSE]
}

.milo_standardize_da <- function(da, cluster_col) {
  da <- as.data.frame(da, stringsAsFactors = FALSE)
  lfc_col <- grep("^logFC", colnames(da), value = TRUE)
  if (!length(lfc_col)) stop("Milo result is missing logFC.", call. = FALSE)
  if (!"SpatialFDR" %in% colnames(da)) {
    stop("Milo result is missing SpatialFDR.", call. = FALSE)
  }
  if (!"PValue" %in% colnames(da)) da$PValue <- NA_real_
  if (!"FDR" %in% colnames(da)) {
    da$FDR <- stats::p.adjust(da$PValue, method = "BH")
  }
  if (!"F" %in% colnames(da)) da$F <- NA_real_
  if (!"logCPM" %in% colnames(da)) da$logCPM <- NA_real_
  if (!"Nhood" %in% colnames(da)) da$Nhood <- seq_len(nrow(da))
  frac_col <- paste0(cluster_col, "_fraction")
  cluster <- if (cluster_col %in% colnames(da)) as.character(da[[cluster_col]]) else rep(NA_character_, nrow(da))
  fraction <- if (frac_col %in% colnames(da)) as.numeric(da[[frac_col]]) else rep(NA_real_, nrow(da))
  data.frame(
    Nhood = as.integer(da$Nhood),
    logFC = as.numeric(da[[lfc_col[1]]]),
    logCPM = as.numeric(da$logCPM),
    F = as.numeric(da$F),
    PValue = as.numeric(da$PValue),
    FDR = as.numeric(da$FDR),
    SpatialFDR = as.numeric(da$SpatialFDR),
    cluster = cluster,
    cluster_fraction = fraction,
    stringsAsFactors = FALSE
  )
}

.milo_lfc_color_scale <- function(aesthetics = "colour") {
  ggplot2::scale_color_gradient2(
    aesthetics = aesthetics,
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    na.value = "grey80",
    name = "Log fold change"
  )
}

.milo_ggsave <- function(plot, path) {
  ggplot2::ggsave(filename = path, plot = plot, width = 9, height = 7, units = "in")
  invisible(path)
}

.milo_save_heatmap <- function(ht, path) {
  grDevices::pdf(path, width = 11, height = 8)
  on.exit(grDevices::dev.off(), add = TRUE)
  ComplexHeatmap::draw(ht)
  invisible(path)
}

# Cells of each cluster in each neighbourhood (clusters x neighbourhoods), and the most frequent cluster of
# each neighbourhood with its share. The same as miloR::annotateNhoods(), for all of them at once.
.milo_nhood_clusters <- function(milo, grouping_variable) {
  clusters <- SummarizedExperiment::colData(milo)[[grouping_variable]]
  if (!is.factor(clusters)) clusters <- factor(clusters, levels = unique(clusters))
  known <- which(!is.na(clusters))
  cells <- Matrix::sparseMatrix(
    i = as.integer(clusters)[known], j = known, x = 1,
    dims = c(nlevels(clusters), length(clusters)), dimnames = list(levels(clusters), NULL)
  )
  counts <- as.matrix(cells %*% ((miloR::nhoods(milo) != 0) * 1))
  top <- max.col(t(counts), ties.method = "first")
  list(
    counts = counts,
    cluster = levels(clusters)[top],
    fraction = counts[cbind(top, seq_along(top))] / colSums(counts)
  )
}

# The same counts as a table, without the zeros.
.milo_overlap_long <- function(counts) {
  counts <- counts[sort(rownames(counts)), , drop = FALSE]
  at <- which(counts > 0, arr.ind = TRUE)
  data.frame(
    Nhood = unname(at[, 2]),
    cluster = rownames(counts)[at[, 1]],
    n_cells = as.integer(counts[at]),
    stringsAsFactors = FALSE
  )
}

.milo_top_labels <- function(milo, grouping_variable, nhood_ids) {
  if (!length(nhood_ids)) {
    return(data.frame(Cluster = character(), Nhood = character()))
  }
  nh <- miloR::nhoods(milo)
  cl <- as.character(SummarizedExperiment::colData(milo)[[grouping_variable]])
  parts <- vector("list", length(nhood_ids))
  for (i in seq_along(nhood_ids)) {
    j <- nhood_ids[i]
    cells_j <- which(nh[, j] != 0)
    if (!length(cells_j)) next
    parts[[i]] <- data.frame(
      Cluster = cl[cells_j],
      Nhood = as.character(j),
      stringsAsFactors = FALSE
    )
  }
  parts <- parts[lengths(parts) > 0]
  if (!length(parts)) {
    return(data.frame(Cluster = character(), Nhood = character()))
  }
  labelsdf <- do.call(rbind, parts)
  labelsdf$Nhood <- factor(labelsdf$Nhood, levels = as.character(nhood_ids))
  labelsdf$Cluster <- factor(
    labelsdf$Cluster,
    levels = .milo_cluster_level_order(labelsdf$Cluster)
  )
  labelsdf
}

# Numeric cluster ids sort as 1, 2, 3. Other labels sort alphabetically.
.milo_cluster_level_order <- function(x) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(x)
  num <- suppressWarnings(as.numeric(x))
  if (all(!is.na(num))) x[order(num)] else x[order(x)]
}

# ggplot builds some warnings only when drawn. Keep them in the console log.
.milo_muffle_to_log <- function(expr) {
  withCallingHandlers(
    force(expr),
    warning = function(w) {
      cat(conditionMessage(w), "\n", file = stderr())
      invokeRestart("muffleWarning")
    }
  )
}

.milo_cluster_summary <- function(da, spatial_fdr) {
  sig <- da[!is.na(da$SpatialFDR) & da$SpatialFDR < spatial_fdr, , drop = FALSE]
  clusters <- .milo_cluster_level_order(da$cluster)
  if (!length(clusters)) {
    return(data.frame(
      cluster = character(),
      n_significant = integer(),
      n_enriched = integer(),
      n_depleted = integer(),
      stringsAsFactors = FALSE
    ))
  }
  rows <- lapply(clusters, function(cl) {
    sub <- sig[sig$cluster == cl, , drop = FALSE]
    data.frame(
      cluster = cl,
      n_significant = nrow(sub),
      n_enriched = sum(sub$logFC > 0, na.rm = TRUE),
      n_depleted = sum(sub$logFC < 0, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.milo_call_test <- function(milo, design, design.df, model_contrasts, force) {
  args <- list(
    x = milo,
    design = design,
    design.df = design.df,
    fdr.weighting = "graph-overlap",
    norm.method = "TMM",
    robust = TRUE,
    reduced.dim = "PCA"
  )
  if (!is.null(model_contrasts)) args$model.contrasts <- model_contrasts
  if (isTRUE(force)) args$force <- TRUE
  do.call(miloR::testNhoods, args)
}

# Test one comparison. samples: the sample table, for the samples that have cells.
.milo_one_comparison <- function(milo, samples, row) {
  design <- stats::model.matrix(row$fixed, samples)
  weights <- .estimable_contrast(design, row$weights)
  if (is.null(weights)) stop("The samples that have cells cannot give this comparison.", call. = FALSE)
  design <- design[, names(weights), drop = FALSE]
  if (nrow(design) <= ncol(design)) {
    stop(
      "No residual degrees of freedom (", nrow(design), " samples, ", ncol(design),
      " coefficients). Milo needs biological replicates.",
      call. = FALSE
    )
  }
  unpaired <- function() {
    columns <- make.names(colnames(design), unique = TRUE)
    x <- `dimnames<-`(design, list(samples$Code, columns))
    contrast <- .milo_contrast_string(weights, columns)
    list(raw = .milo_call_test(milo, x, samples, contrast, force = FALSE), model_contrast = contrast)
  }
  if (!length(row$random)) return(c(unpaired(), pairing_status = "none", pairing_note = ""))

  # The paired model reports only its last coefficient, so write the same model with the comparison last
  pairing <- paste0("(1|", row$random, ")")
  paired <- tryCatch({
    x <- .design_with_contrast_last(design, weights)[, -1, drop = FALSE]
    colnames(x) <- paste0("z", seq_len(ncol(x)))
    model <- stats::as.formula(paste("~", paste(c(colnames(x), "(1|pairing)"), collapse = " + ")))
    table <- data.frame(x, pairing = droplevels(samples[[row$random]]), row.names = samples$Code)
    raw <- .milo_call_test(milo, model, table, model_contrasts = NULL, force = TRUE)
    raw$logFC <- raw$logFC / .milo_paired_unit(milo)
    raw
  }, error = function(e) e)
  if (inherits(paired, "error")) {
    note <- paste0("Milo's paired model failed (", conditionMessage(paired), "), so this comparison ignores ", pairing, ".")
    .warn(note, call. = FALSE)
    return(c(unpaired(), pairing_status = "fixed_fallback", pairing_note = note))
  }
  few <- nrow(samples) < 60L
  if (few) .warn("Milo's paired model has ", nrow(samples), " samples. Its estimates can be unstable below 60.", call. = FALSE)
  list(
    raw = paired, model_contrast = "paired", pairing_status = "glmm",
    pairing_note = paste0(
      "Samples are paired with ", pairing, " in Milo's negative-binomial mixed model.",
      if (few) " Its estimates can be unstable with fewer than 60 samples."
    )
  )
}

.milo_build_object <- function(sobjint, grouping_variable, cluster_reduction,
                               umap_reduction, d, k, seed) {
  if (!cluster_reduction %in% names(sobjint@reductions)) {
    stop(
      "Clustering reduction '", cluster_reduction, "' was not found. Available: ",
      paste(names(sobjint@reductions), collapse = ", "),
      call. = FALSE
    )
  }
  if (!umap_reduction %in% names(sobjint@reductions)) {
    stop(
      "UMAP reduction '", umap_reduction, "' was not found. Available: ",
      paste(names(sobjint@reductions), collapse = ", "),
      call. = FALSE
    )
  }
  cells <- colnames(sobjint)
  emb <- Seurat::Embeddings(sobjint, cluster_reduction)
  if (!all(cells %in% rownames(emb))) {
    stop("Clustering embedding is missing cells from the integrated object.", call. = FALSE)
  }
  d_req <- suppressWarnings(as.integer(d)[1])
  if (length(d_req) != 1L || is.na(d_req) || d_req < 1L) {
    d_use <- ncol(emb)
  } else {
    d_use <- min(d_req, ncol(emb))
  }
  if (d_use < 2L) {
    stop("Milo needs at least 2 embedding dimensions.", call. = FALSE)
  }
  if (k >= nrow(emb)) {
    stop("k must be smaller than the number of cells.", call. = FALSE)
  }
  pca <- as.matrix(emb[cells, seq_len(d_use), drop = FALSE])
  umap <- as.matrix(Seurat::Embeddings(sobjint, umap_reduction)[cells, , drop = FALSE])
  if (ncol(umap) > 2L) umap <- umap[, seq_len(2L), drop = FALSE]
  md <- as.data.frame(sobjint@meta.data[cells, , drop = FALSE])
  keep <- vapply(md, function(col) is.atomic(col) || is.factor(col), logical(1))
  md <- md[, keep, drop = FALSE]
  if (!grouping_variable %in% colnames(md)) {
    stop("Cluster column '", grouping_variable, "' is not in the integrated metadata.", call. = FALSE)
  }
  if (!"Code" %in% colnames(md)) {
    stop("Integrated metadata must include Code (sample id) for Milo.", call. = FALSE)
  }
  md$Code <- as.character(md$Code)
  rownames(md) <- cells

  dummy <- Matrix::Matrix(
    0, nrow = 1L, ncol = length(cells), sparse = TRUE,
    dimnames = list("milo_placeholder", cells)
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(logcounts = dummy, counts = dummy)
  )
  SingleCellExperiment::reducedDim(sce, "PCA") <- pca
  SingleCellExperiment::reducedDim(sce, "UMAP") <- umap
  SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(md, check.names = FALSE)

  set.seed(as.integer(seed)[1])
  milo <- miloR::Milo(sce)
  milo <- miloR::buildGraph(milo, k = k, d = d_use, reduced.dim = "PCA")
  prop <- .milo_prop(length(cells))
  milo <- miloR::makeNhoods(
    milo, prop = prop, k = k, d = d_use, refined = TRUE,
    reduced_dims = "PCA", refinement_scheme = "reduced_dim"
  )
  meta <- as.data.frame(SummarizedExperiment::colData(milo))
  rownames(meta) <- colnames(milo)
  milo <- miloR::countCells(milo, samples = "Code", meta.data = meta)
  # calcNhoodDistance() is not needed: the SpatialFDR here is weighted by the cells that neighbourhoods
  # share (graph-overlap), not by distances. It would take more than half of the time on large data.
  milo <- miloR::buildNhoodGraph(milo)
  list(milo = milo, d_use = d_use, prop = prop)
}

#' Neighbourhood differential abundance with Milo
#'
#' Builds a kNN graph on the integrated clustering embedding, defines overlapping
#' neighbourhoods, and tests sample-level neighbourhood counts with Milo's
#' edgeR quasi-likelihood model. One comps row is one contrast. The graph is
#' built once and reused for every comparison.
#'
#' Automatic \code{milo_k} is \code{min(5 * n_samples, milo_k_max, n_cells - 1)}.
#' An integer \code{milo_k} replaces that value. Neighbourhoods start from a
#' random 10% of the cells, or 5% from 30,000 cells on, as the miloR guide
#' suggests. Formulas with \code{(1|var)} are
#' fit with Milo's mixed model and \code{force = TRUE}, which needs a miloR with
#' the paired-model fix of December 2026. If that model errors, the fit is
#' repeated without \code{(1|var)} and a warning is issued. Log fold changes are
#' log2 for both kinds of model.
#'
#' @param sobjint Integrated Seurat object with \code{Code} and the cluster column.
#' @param comps Comparison table. See \code{preflight_comparisons()}.
#' @param sample_metadata Sample table with \code{Code}, \code{Condition}, and
#'   any covariates named in \code{comps$formula}.
#' @param outdir_int Integrated output directory. Results are written to
#'   \code{differential_abundance_Milo/} inside it.
#' @param grouping_variable Metadata column of integrated clusters.
#' @param cluster_reduction Name of the Seurat reduction used for clustering.
#' @param umap_reduction Name of the Seurat UMAP reduction.
#' @param d Number of embedding dimensions. Defaults to all columns of
#'   \code{cluster_reduction} when missing or non-numeric. Capped at the number
#'   of columns in that reduction.
#' @param milo_k \code{"auto"} or a positive integer.
#' @param milo_k_max Cap used when \code{milo_k = "auto"}. Default 100.
#' @param spatial_fdr SpatialFDR cutoff for significant neighbourhoods. Default 0.1.
#' @param n_report How many significant neighbourhoods to flag for the report
#'   (tables, alluvial, two-way heatmap). Default 20. Ranked by SpatialFDR,
#'   then absolute log fold change.
#' @param seed Random seed for neighbourhood sampling. Default 1.
#' @param group_label What the groups in \code{grouping_variable} are called on the
#'   axes of the plots.
#'
#' @return A list with \code{run_info}, \code{size_plot}, \code{nhood_counts},
#'   \code{overlap}, \code{outdir}, and \code{comparisons} (named by comps label).
#'   Each comparison has the full DA table, the top-report subset, cluster
#'   summary, plots, and \code{pairing_status} (\code{none}, \code{glmm}, or
#'   \code{fixed_fallback}).
#' @export
milo_neighbourhood_da_module <- function(
    sobjint,
    comps,
    sample_metadata,
    outdir_int,
    grouping_variable = "seurat_clusters",
    cluster_reduction,
    umap_reduction,
    d = NULL,
    milo_k = "auto",
    milo_k_max = 100L,
    spatial_fdr = 0.1,
    n_report = 20L,
    seed = 1L,
    group_label = "Integrated cluster"
) {
  .milo_require()
  if (missing(cluster_reduction) || missing(umap_reduction)) {
    stop("cluster_reduction and umap_reduction are required.", call. = FALSE)
  }
  resolved <- .resolve_comparisons(comps, sample_metadata)
  .check_pairing(resolved)
  .check_milo_pairing(resolved)
  comps <- resolved$comps
  sample_metadata <- resolved$sample_metadata

  sample_n <- table(as.character(sobjint$Code))
  n_samples <- length(sample_n)
  n_cells <- ncol(sobjint)
  if (n_samples < 1L || n_cells < 3L) {
    stop("Milo needs cells from at least one sample.", call. = FALSE)
  }
  k_info <- .milo_resolve_k(milo_k, milo_k_max, n_samples, n_cells)
  n_small <- sum(sample_n < 5L)
  if (n_small > 0L) {
    .warn(
      n_small, " sample(s) have fewer than 5 cells. ",
      "Neighbourhoods may contain fewer than 5 cells from those samples. ",
      "k is not reduced to the smallest sample.",
      call. = FALSE
    )
  }
  if (isTRUE(k_info$capped)) {
    .warn(
      "Automatic Milo k was capped at ", k_info$k,
      " (5 * n_samples = ", k_info$uncapped,
      ", milo_k_max = ", as.integer(milo_k_max), "). ",
      "Pass an integer milo_k to use a larger neighbourhood.",
      call. = FALSE
    )
  }

  built <- .milo_build_object(
    sobjint, grouping_variable, cluster_reduction, umap_reduction,
    d = d, k = k_info$k, seed = seed
  )
  milo <- built$milo
  outdir <- file.path(outdir_int, "differential_abundance_Milo")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  n_nhoods <- ncol(miloR::nhoods(milo))
  run_info <- data.frame(
    k = k_info$k,
    k_uncapped = k_info$uncapped,
    k_capped = k_info$capped,
    k_auto = k_info$auto,
    milo_k_max = as.integer(milo_k_max),
    d = built$d_use,
    prop = built$prop,
    n_cells = n_cells,
    n_samples = n_samples,
    n_nhoods = n_nhoods,
    n_samples_under_5_cells = n_small,
    spatial_fdr = spatial_fdr,
    n_report = as.integer(n_report),
    seed = as.integer(seed),
    stringsAsFactors = FALSE
  )
  utils::write.csv(run_info, file.path(outdir, "milo_run_info.csv"), row.names = FALSE)

  size_plot <- miloR::plotNhoodSizeHist(milo) +
    ggplot2::ggtitle(paste0("Neighborhood size (k = ", k_info$k, ", d = ", built$d_use, ")"))
  .milo_ggsave(size_plot, file.path(outdir, "nhood_size_histogram.pdf"))

  nhood_counts <- as.data.frame(as.matrix(miloR::nhoodCounts(milo)))
  nhood_counts <- cbind(Nhood = seq_len(nrow(nhood_counts)), nhood_counts)
  utils::write.csv(nhood_counts, file.path(outdir, "nhood_counts.csv"), row.names = FALSE)

  nhood_clusters <- .milo_nhood_clusters(milo, grouping_variable)
  overlap <- .milo_overlap_long(nhood_clusters$counts)
  utils::write.csv(overlap, file.path(outdir, "nhood_cluster_overlap.csv"), row.names = FALSE)

  counts_mat <- miloR::nhoodCounts(milo)
  lib_size <- Matrix::colSums(counts_mat)
  sample_ids <- names(lib_size)[lib_size > 0]
  if (!length(sample_ids)) {
    stop("Every sample has zero cells in the neighbourhood counts.", call. = FALSE)
  }

  comparisons <- setNames(vector("list", nrow(comps)), comps$label)
  for (i in seq_len(nrow(comps))) {
    lab <- comps$label[i]
    row <- resolved$rows[[i]]
    direction <- list(
      up = row$view$up, down = row$view$down, two_sided = row$view$two_sided,
      description = .describe_comparison(row)
    )
    message("Milo comparison: ", lab)
    stub <- .milo_file_stub(lab)
    comp_dir <- file.path(outdir, stub)
    dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)
    one <- tryCatch({
      fit <- .milo_one_comparison(milo, .milo_design_df(sample_metadata, sample_ids), row)
      raw <- as.data.frame(fit$raw, stringsAsFactors = FALSE)
      if ("Nhood" %in% colnames(raw)) {
        raw <- raw[order(as.integer(raw$Nhood)), , drop = FALSE]
        rownames(raw) <- NULL
      }
      raw[[grouping_variable]] <- nhood_clusters$cluster
      raw[[paste0(grouping_variable, "_fraction")]] <- nhood_clusters$fraction
      da <- .milo_standardize_da(raw, grouping_variable)
      sizes <- Matrix::colSums(miloR::nhoods(milo))
      da$n_cells <- as.integer(sizes[da$Nhood])
      da$significant <- !is.na(da$SpatialFDR) & da$SpatialFDR < spatial_fdr
      da$label <- lab
      da$formula <- comps$formula[i]
      da$contrast <- row$contrast
      da$model_contrast <- fit$model_contrast
      da$pairing_status <- fit$pairing_status
      da$c0 <- comps$c0[i]
      da$c1 <- comps$c1[i]
      da$up_label <- row$view$up
      da$down_label <- row$view$down

      sig <- da[da$significant, , drop = FALSE]
      if (nrow(sig)) {
        sig <- sig[order(sig$SpatialFDR, -abs(sig$logFC), sig$Nhood), , drop = FALSE]
      }
      n_keep <- min(as.integer(n_report), nrow(sig))
      da_top <- if (n_keep > 0L) sig[seq_len(n_keep), , drop = FALSE] else sig
      summary_df <- .milo_cluster_summary(da, spatial_fdr)

      # Milo's beeswarm drops rows with NA logFC, then mis-aligns positions.
      # Plot non-converged neighbourhoods as logFC 0 / not significant.
      da_plot <- da
      da_plot$logFC[is.na(da_plot$logFC)] <- 0
      da_plot$logCPM[is.na(da_plot$logCPM)] <- 0
      da_plot$SpatialFDR[is.na(da_plot$SpatialFDR)] <- 1
      da_plot$cluster[is.na(da_plot$cluster) | !nzchar(da_plot$cluster)] <- "unassigned"
      da_plot$cluster <- factor(
        da_plot$cluster,
        levels = .milo_cluster_level_order(da_plot$cluster)
      )
      lab_title <- .wrap_title(lab, 28)
      beeswarm <- tryCatch(
        miloR::plotDAbeeswarm(da_plot, group.by = "cluster", alpha = spatial_fdr) +
          .milo_lfc_color_scale() +
          ggplot2::labs(
            x = group_label,
            y = "Log fold change",
            title = lab_title
          ) +
          ggplot2::guides(
            color = ggplot2::guide_colorbar(title = "Log fold change")
          ),
        error = function(e) {
          .warn("Beeswarm failed for ", lab, ": ", conditionMessage(e), call. = FALSE)
          ggplot2::ggplot(
            da_plot,
            ggplot2::aes(x = logFC, y = cluster, color = logFC)
          ) +
            ggplot2::geom_jitter(width = 0, height = 0.15, alpha = 0.7) +
            .milo_lfc_color_scale() +
            ggplot2::labs(
              x = "Log fold change",
              y = group_label,
              title = lab_title
            ) +
            ggplot2::theme_classic()
        }
      )
      # Milo's own colors for this graph are the other way round: blue for an increase
      graph <- miloR::plotNhoodGraphDA(milo, da_plot, alpha = spatial_fdr) +
        .milo_lfc_color_scale("fill") +
        ggplot2::ggtitle(lab_title)
      ma <- miloR::plotNhoodMA(da_plot, alpha = spatial_fdr) +
        ggplot2::ggtitle(lab_title)

      labelsdf <- .milo_top_labels(milo, grouping_variable, da_top$Nhood)
      alluvial <- NULL
      twt <- NULL
      if (nrow(labelsdf) > 0L && length(unique(labelsdf$Nhood)) >= 1L) {
        alluvial <- alluvialplot(labelsdf) +
          ggplot2::ggtitle(paste0(lab_title, " (top neighborhoods)"))
        twt <- twt_colored_heatmap(labelsdf, title = paste0(lab_title, " (top neighborhoods)"))
      }

      utils::write.csv(da, file.path(comp_dir, "da_results.csv"), row.names = FALSE)
      utils::write.csv(da_top, file.path(comp_dir, "da_results_top.csv"), row.names = FALSE)
      utils::write.csv(summary_df, file.path(comp_dir, "cluster_summary.csv"), row.names = FALSE)
      utils::write.csv(labelsdf, file.path(comp_dir, "top_nhood_cell_overlap.csv"), row.names = FALSE)
      .milo_ggsave(beeswarm, file.path(comp_dir, "beeswarm.pdf"))
      .milo_ggsave(graph, file.path(comp_dir, "nhood_graph_da.pdf"))
      .milo_ggsave(ma, file.path(comp_dir, "ma_plot.pdf"))
      if (!is.null(alluvial)) {
        .milo_muffle_to_log(
          .milo_ggsave(alluvial, file.path(comp_dir, "alluvial_top.pdf"))
        )
      }
      if (!is.null(twt)) .milo_save_heatmap(twt, file.path(comp_dir, "twt_top.pdf"))

      c(direction, list(
        skipped = FALSE,
        skip_reason = NA_character_,
        label = lab,
        c0 = comps$c0[i],
        c1 = comps$c1[i],
        formula = comps$formula[i],
        contrast = row$contrast,
        model_contrast = fit$model_contrast,
        pairing_status = fit$pairing_status,
        pairing_note = fit$pairing_note,
        da = da,
        da_top = da_top,
        cluster_summary = summary_df,
        n_significant = nrow(sig),
        beeswarm = beeswarm,
        graph = graph,
        ma = ma,
        alluvial = alluvial,
        twt = twt,
        outdir = comp_dir
      ))
    }, error = function(e) {
      .warn("Skipping Milo comparison '", lab, "': ", conditionMessage(e), call. = FALSE)
      c(direction, list(
        skipped = TRUE,
        skip_reason = conditionMessage(e),
        label = lab,
        c0 = comps$c0[i],
        c1 = comps$c1[i],
        formula = comps$formula[i],
        contrast = comps$contrast[i],
        model_contrast = NA_character_,
        pairing_status = NA_character_,
        pairing_note = conditionMessage(e),
        da = NULL,
        da_top = NULL,
        cluster_summary = NULL,
        n_significant = NA_integer_,
        beeswarm = NULL,
        graph = NULL,
        ma = NULL,
        alluvial = NULL,
        twt = NULL,
        outdir = comp_dir
      ))
    })
    comparisons[[lab]] <- one
  }

  list(
    run_info = run_info,
    size_plot = size_plot,
    nhood_counts = nhood_counts,
    overlap = overlap,
    outdir = outdir,
    comparisons = comparisons,
    k = k_info$k,
    d = built$d_use
  )
}
