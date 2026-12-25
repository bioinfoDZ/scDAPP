# Subset an integrated object, recluster, and run comparative modules.
#
# RISC keeps the parent Integrated_RISC correction and reclusters a new PCA of
# that assay. Harmony, CCA, RPCA, and SCT re-integrate the subset. Auto PC or
# resolution on the RISC path bootstraps that frozen PCA. It does not call
# cluster_stability_sweep(), which re-integrates at every PC count.

.subset_require_columns <- function(df, cols, what) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing)) {
    stop(what, " is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(df)
}

.subset_standardize_sample_metadata <- function(sample_metadata, sample_column, condition_column) {
  md <- .as_input_table(sample_metadata, "sample_metadata")
  if (!"Code" %in% colnames(md)) {
    if (!sample_column %in% colnames(md)) {
      stop(
        "sample_metadata needs Code or a column named '", sample_column, "'.",
        call. = FALSE
      )
    }
    md$Code <- md[[sample_column]]
  }
  if (!"Condition" %in% colnames(md)) {
    if (!condition_column %in% colnames(md)) {
      stop(
        "sample_metadata needs Condition or a column named '", condition_column, "'.",
        call. = FALSE
      )
    }
    md$Condition <- md[[condition_column]]
  }
  .read_sample_metadata(md)
}

.subset_standardize_object_metadata <- function(obj, sample_column, condition_column) {
  md <- obj@meta.data
  if (!sample_column %in% colnames(md)) {
    stop("Object metadata has no sample column '", sample_column, "'.", call. = FALSE)
  }
  if (!condition_column %in% colnames(md)) {
    stop("Object metadata has no condition column '", condition_column, "'.", call. = FALSE)
  }
  obj$Code <- as.character(md[[sample_column]])
  obj$Condition <- as.character(md[[condition_column]])
  obj
}

.subset_select_cells <- function(obj, clusters, cells, cluster_column) {
  if (!is.null(cells) && !is.null(clusters)) {
    stop("Pass clusters or cells, not both.", call. = FALSE)
  }
  if (is.null(cells) && is.null(clusters)) {
    stop("Pass clusters or cells to keep.", call. = FALSE)
  }
  if (!is.null(cells)) {
    cells <- as.character(cells)
    if (!any(cells %in% colnames(obj))) {
      barcodes <- .supplied_barcodes(obj@meta.data)
      hit <- match(cells, barcodes)
      if (anyNA(hit)) {
        stop(
          sum(is.na(hit)), " of the cells are neither cell names nor barcodes of the object. Its cells have names such as ",
          colnames(obj)[1], ".",
          call. = FALSE
        )
      }
      # The same 10x barcode can occur in several samples.
      shared <- unique(cells[cells %in% barcodes[duplicated(barcodes)]])
      if (length(shared)) {
        stop(
          length(shared), " barcodes match more than one cell (for example ",
          shared[1], "). Pass cell names from colnames(sobjint) instead.",
          call. = FALSE
        )
      }
      cells <- colnames(obj)[hit]
    }
    missing <- setdiff(cells, colnames(obj))
    if (length(missing)) {
      stop(
        "Some cells are not in the object: ",
        paste(utils::head(missing, 5L), collapse = ", "),
        call. = FALSE
      )
    }
    return(unique(cells))
  }
  if (!cluster_column %in% colnames(obj@meta.data)) {
    stop("cluster_column not in metadata: ", cluster_column, call. = FALSE)
  }
  clusters <- as.character(clusters)
  have <- as.character(obj@meta.data[[cluster_column]])
  if (!any(have %in% clusters)) {
    stop("None of the requested clusters are in ", cluster_column, ".", call. = FALSE)
  }
  colnames(obj)[have %in% clusters]
}

.subset_parent_method <- function(obj, integration_method) {
  if (!is.null(integration_method) && nzchar(as.character(integration_method)[1])) {
    return(match.arg(as.character(integration_method)[1], integration_method_choices()))
  }
  stored <- obj@misc$scDAPP$integration_method
  if (is.null(stored) || !nzchar(as.character(stored)[1])) {
    stop(
      "Could not read integration_method from sobjint@misc$scDAPP. ",
      "Pass integration_method.",
      call. = FALSE
    )
  }
  match.arg(as.character(stored)[1], integration_method_choices())
}

.subset_filter_metadata <- function(obj, sample_metadata) {
  codes <- unique(as.character(obj$Code))
  md <- sample_metadata[as.character(sample_metadata$Code) %in% codes, , drop = FALSE]
  if (!nrow(md)) {
    stop("No sample_metadata rows match the subset Code values.", call. = FALSE)
  }
  missing_codes <- setdiff(codes, md$Code)
  if (length(missing_codes)) {
    stop(
      "sample_metadata is missing Code values present in the subset: ",
      paste(missing_codes, collapse = ", "),
      call. = FALSE
    )
  }
  # Older objects have no covariate columns, and may have lost the values of Condition
  md <- .set_metadata_levels(md)
  list(obj = .apply_sample_metadata(obj, md), sample_metadata = md)
}

# A comparison can lose its groups when samples drop out of the subset.
.subset_check_comps <- function(sample_metadata, comps, Pseudobulk_mode) {
  .resolve_comparisons(.as_input_table(comps, "comps"), sample_metadata, isTRUE(Pseudobulk_mode))$comps
}

.subset_pc_cap <- function(n_cells, n_features = NULL) {
  cap <- as.integer(n_cells)[1] - 1L
  if (!is.null(n_features)) cap <- min(cap, as.integer(n_features)[1] - 1L)
  cap
}

.subset_cap_pc_values <- function(pcs, cap) {
  pcs <- unique(as.integer(pcs))
  pcs <- sort(pcs[pcs >= 2L & pcs <= cap])
  if (!length(pcs)) {
    if (cap < 2L) {
      stop("Not enough cells or genes for PCA (cap ", cap, ").", call. = FALSE)
    }
    pcs <- cap
  }
  pcs
}

.subset_obj_by_stability_ids <- function(obj, ids) {
  ids <- as.character(ids)
  missing <- setdiff(ids, colnames(obj))
  if (length(missing)) {
    stop("Stability ids missing from cell names.", call. = FALSE)
  }
  obj[, ids, drop = FALSE]
}

.subset_reembed_prepare_pca <- function(obj, npcs) {
  if (!"Integrated_RISC" %in% Seurat::Assays(obj)) {
    stop("RISC subset re-embed needs an Integrated_RISC assay.", call. = FALSE)
  }
  # Vignette: variable genes, scale, and PCA all use the corrected assay.
  Seurat::DefaultAssay(obj) <- "Integrated_RISC"
  obj <- Seurat::FindVariableFeatures(obj, verbose = FALSE)
  feats <- Seurat::VariableFeatures(obj)
  if (length(feats) < 3L) {
    stop("Too few variable genes in Integrated_RISC.", call. = FALSE)
  }
  npcs <- min(
    as.integer(npcs)[1],
    .subset_pc_cap(ncol(obj), length(feats))
  )
  if (npcs < 2L) {
    stop("Subset has too few cells or genes for PCA.", call. = FALSE)
  }
  obj <- Seurat::ScaleData(obj, features = feats, verbose = FALSE)
  scale_feats <- rownames(Seurat::GetAssayData(
    obj, assay = "Integrated_RISC", layer = "scale.data"
  ))
  if (length(scale_feats) < 3L) {
    stop("ScaleData left too few Integrated_RISC features.", call. = FALSE)
  }
  npcs <- min(npcs, .subset_pc_cap(ncol(obj), length(scale_feats)))
  obj <- Seurat::RunPCA(
    obj,
    assay = "Integrated_RISC",
    features = scale_feats,
    npcs = npcs,
    verbose = FALSE,
    reduction.name = "pca"
  )
  obj
}

.subset_reembed_graph_cluster <- function(obj, pcs, res, cluster_name, run_umap = FALSE) {
  dims <- seq_len(as.integer(pcs)[1])
  have <- ncol(Seurat::Embeddings(obj, "pca"))
  if (max(dims) > have) {
    stop("PCA has ", have, " components; requested ", max(dims), ".", call. = FALSE)
  }
  k_use <- min(20L, ncol(obj) - 1L)
  if (k_use < 2L) {
    stop("Subset has too few cells to build a neighbor graph.", call. = FALSE)
  }
  obj <- Seurat::FindNeighbors(
    obj,
    reduction = "pca",
    dims = dims,
    k.param = k_use,
    graph.name = c("subset_nn", "subset_snn"),
    verbose = FALSE
  )
  obj <- Seurat::FindClusters(
    obj,
    graph.name = "subset_snn",
    resolution = as.numeric(res)[1],
    cluster.name = cluster_name,
    verbose = FALSE
  )
  if (!cluster_name %in% colnames(obj@meta.data)) {
    stop("FindClusters did not create column ", cluster_name, ".", call. = FALSE)
  }
  if (isTRUE(run_umap)) {
    obj <- Seurat::RunUMAP(
      obj,
      reduction = "pca",
      dims = dims,
      reduction.name = "umap",
      verbose = FALSE
    )
  }
  obj
}

.subset_reembed_cluster_df <- function(obj, pcs, res) {
  clustered <- .subset_reembed_graph_cluster(
    obj,
    pcs = pcs,
    res = res,
    cluster_name = "reembed_tmp",
    run_umap = FALSE
  )
  data.frame(
    barcode = colnames(clustered),
    cluster = as.character(clustered@meta.data$reembed_tmp),
    stringsAsFactors = FALSE
  )
}

.subset_reembed_backend <- function(obj, saving_algorithm = "qs2") {
  list(
    engine = "reembed",
    saving_algorithm = saving_algorithm,
    integrate_at_pcs = function(pcs) {
      have <- ncol(Seurat::Embeddings(obj, "pca"))
      if (as.integer(pcs)[1] > have) return(NULL)
      obj
    },
    cluster_at_integrated = function(pca_obj, pcs, res) {
      .subset_reembed_cluster_df(pca_obj, pcs, res)
    }
  )
}

.subset_reembed_bootstrap_worker <- function(
    repi,
    paramfield,
    path_obj,
    max_pcs,
    propcells.perrep,
    bootstrapresdir,
    verbose = FALSE,
    saving_algorithm = "qs2"
) {
  set_parallel_blas_threads()
  set.seed(repi)
  tryCatch({
    obj <- read_scdapp_object(path_obj, nthreads = 1L)
    sub_ids <- .stability_seurat_bootstrap_cells(obj, "Code", propcells.perrep)
    obj <- .subset_obj_by_stability_ids(obj, sub_ids)
    obj <- .subset_reembed_prepare_pca(obj, max_pcs)
    backend <- .subset_reembed_backend(obj, saving_algorithm = saving_algorithm)
    .stability_sweep_save_params(
      backend,
      paramfield,
      bootstrapresdir,
      filename_prefix = paste0("Bootstrap-", repi, "."),
      verbose = verbose
    )
  }, error = function(e) {
    .warn(
      "Bootstrap-", repi, " failed: ", conditionMessage(e),
      call. = FALSE
    )
  })
  invisible(NULL)
}

.subset_assign_cluster_labels <- function(obj, barcodes, clusters, cluster_name) {
  lab <- clusters[match(colnames(obj), barcodes)]
  if (anyNA(lab)) {
    stop("Reference clustering is missing subset cells.", call. = FALSE)
  }
  lab <- .remap_clusters_by_size(lab)
  obj@meta.data[[cluster_name]] <- lab
  obj$seurat_clusters <- lab
  Seurat::SetIdent(obj, value = lab)
}

.subset_reembed_stability_sweep <- function(
    obj,
    pcs_int,
    res_int,
    sweep_maxPCs,
    sweep_res,
    numreps,
    propcells.perrep,
    stability_workernum,
    outdir,
    verbose = TRUE,
    saving_algorithm = "qs2",
    stability_cutoffs = c(0.6, 0.75, 0.9),
    stability_main_cutoff = 0.75
) {
  .check_stability_dependencies()
  saving_algorithm <- normalize_saving_algorithm(saving_algorithm)
  n_ok <- sum(table(obj$Code) >= 2L)
  if (n_ok < 2L) {
    stop(
      "Auto PC/resolution needs at least two samples with >= 2 cells in the subset.",
      call. = FALSE
    )
  }

  cap <- .subset_pc_cap(ncol(obj))
  if (.is_auto_integration_param(pcs_int)) {
    sweep_maxPCs <- .subset_cap_pc_values(sweep_maxPCs, cap)
  } else {
    requested <- as.integer(pcs_int)[1]
    pcs_int <- .subset_cap_pc_values(requested, cap)[1]
    if (!identical(pcs_int, requested)) {
      .warn(
        "pcs_int ", requested, " exceeds the subset PCA cap ", cap,
        ". Using ", pcs_int, ".",
        call. = FALSE
      )
    }
  }

  paramfield <- .build_stability_paramfield(
    sweep_maxPCs,
    sweep_res,
    pcs_int = pcs_int,
    res_int = res_int
  )
  max_pcs <- max(.stability_pcs_values_from_paramfield(paramfield))

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  rawoutsdir <- file.path(outdir, "RawOuts")
  .stability_open_rawouts(rawoutsdir, list(
    cache_version = .resume_cache_version,
    cells = .resume_cells_key(list(obj@meta.data)),
    engine = "reembed",
    paramfield = paramfield,
    propcells.perrep = propcells.perrep
  ))
  globrefdir <- file.path(rawoutsdir, "GlobalReferenceClustering")
  bootstrapresdir <- file.path(rawoutsdir, "PerBootstrapClustering")

  if (verbose) message("Subset re-embed: PCA on frozen Integrated_RISC")
  obj_pca <- .subset_reembed_prepare_pca(obj, max_pcs)
  backend <- .subset_reembed_backend(obj_pca, saving_algorithm = saving_algorithm)
  .stability_sweep_save_params(
    backend,
    paramfield,
    globrefdir,
    verbose = verbose
  )

  path_obj <- scdapp_object_path(file.path(rawoutsdir, "TEMP_SUBSET"), saving_algorithm)
  write_scdapp_object(obj, path_obj, saving_algorithm = saving_algorithm, nthreads = 1L)

  reps <- seq_len(as.integer(numreps)[1])
  n_workers <- .stability_effective_workers(length(reps), stability_workernum)
  if (verbose) {
    message(
      "Subset re-embed bootstrap: ", length(reps),
      " replicates, ", n_workers, " workers"
    )
  }
  if (n_workers <= 1L) {
    for (repi in reps) {
      .subset_reembed_bootstrap_worker(
        repi,
        paramfield,
        path_obj,
        max_pcs,
        propcells.perrep,
        bootstrapresdir,
        verbose = verbose,
        saving_algorithm = saving_algorithm
      )
    }
  } else {
    cl <- .make_cluster(n_workers, outfile = "")
    doParallel::registerDoParallel(cl)
    .stability_cluster_register_workers(cl)
    parallel::clusterExport(
      cl,
      c(
        "paramfield", "path_obj", "max_pcs", "propcells.perrep",
        "bootstrapresdir", "verbose", "saving_algorithm"
      ),
      envir = environment()
    )
    foreach::foreach(
      repi = reps,
      .packages = .stability_foreach_packages(c("Seurat", "scDAPP")),
      .verbose = verbose
    ) %dopar% {
      scDAPP:::.subset_reembed_bootstrap_worker(
        repi,
        paramfield,
        path_obj,
        max_pcs,
        propcells.perrep,
        bootstrapresdir,
        verbose,
        saving_algorithm
      )
    }
    parallel::stopCluster(cl)
  }

  if (verbose) message("Scoring subset re-embed stability")
  fulloutlist <- .compute_stability_metrics(
    rawoutsdir,
    paramfield,
    length(reps),
    saving_algorithm = saving_algorithm,
    verbose = verbose,
    stability_workernum = stability_workernum
  )
  table_names <- c(
    "perparam_meanscores",
    "perbootstrap_perparam_scores",
    "perclust_jaccard_mean_acrossbootstraps",
    "perclust_jaccard_per_bootstrap_long"
  )
  for (nm in table_names) {
    utils::write.csv(
      fulloutlist[[nm]],
      file.path(outdir, paste0(nm, ".csv")),
      row.names = FALSE
    )
  }
  picks <- .stability_picks(
    fulloutlist$perparam_meanscores, fulloutlist$perclust_jaccard_mean_acrossbootstraps, stability_cutoffs, stability_main_cutoff
  )
  fulloutlist$picks <- picks
  .write_stability_picks(picks, outdir)
  main <- .main_pick(picks)
  ref <- read_scdapp_object(file.path(globrefdir, main$params_i), nthreads = 1L)
  .save_stability_reference(rawoutsdir, outdir, paramfield, saving_algorithm)

  plot_dir <- file.path(outdir, "plots")
  fulloutlist$plots <- tryCatch(
    integration_stability_plots_module(
      stability = fulloutlist,
      outdir = plot_dir,
      picks = picks,
      save = TRUE
    ),
    error = function(e) {
      .warn("Subset stability plots failed: ", conditionMessage(e), call. = FALSE)
      NULL
    }
  )
  if (dir.exists(rawoutsdir)) unlink(rawoutsdir, recursive = TRUE)

  list(
    obj_pca = obj_pca,
    pcs_int = main$pcs_int,
    res_int = main$res_int,
    picks = picks,
    selected_params_i = main$params_i,
    reference_labels = ref,
    stability = fulloutlist,
    stability_dir = outdir
  )
}

.subset_reembed_finish <- function(
    obj,
    pcs,
    res,
    cluster_name,
    reference_labels = NULL,
    pca_ready = FALSE
) {
  if (!isTRUE(pca_ready)) obj <- .subset_reembed_prepare_pca(obj, pcs)
  if (is.null(reference_labels)) {
    obj <- .subset_reembed_graph_cluster(
      obj,
      pcs = pcs,
      res = res,
      cluster_name = cluster_name,
      run_umap = FALSE
    )
    obj@meta.data[[cluster_name]] <- .remap_clusters_by_size(obj@meta.data[[cluster_name]])
    obj$seurat_clusters <- obj@meta.data[[cluster_name]]
    obj <- Seurat::SetIdent(obj, value = obj@meta.data[[cluster_name]])
  } else {
    obj <- .subset_assign_cluster_labels(
      obj,
      barcodes = reference_labels$barcode,
      clusters = reference_labels$cluster,
      cluster_name = cluster_name
    )
  }
  n_pca <- ncol(Seurat::Embeddings(obj, "pca"))
  dims <- seq_len(min(as.integer(pcs)[1], n_pca))
  n_neighbors <- min(30L, ncol(obj) - 1L)
  obj <- Seurat::RunUMAP(
    obj,
    reduction = "pca",
    dims = dims,
    n.neighbors = n_neighbors,
    reduction.name = "umap",
    verbose = FALSE
  )
  Seurat::DefaultAssay(obj) <- "Integrated_RISC"
  obj
}

.subset_rna_counts <- function(obj) {
  mat <- tryCatch(
    Seurat::GetAssayData(obj, assay = "RNA", layer = "counts"),
    error = function(e) NULL
  )
  if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
    stop("Subset re-integration needs RNA counts.", call. = FALSE)
  }
  mat
}

.subset_split_samples <- function(obj, sample_metadata) {
  codes <- as.character(sample_metadata$Code)
  # In objects of earlier versions, the cells have other names
  barcodes <- .supplied_barcodes(obj@meta.data)
  cell_names <- paste0(obj$Code, "_", barcodes)
  if (!identical(cell_names, colnames(obj))) {
    message("The cells get the names of this version of scDAPP. For example, ", colnames(obj)[1], " is now ", cell_names[1], ".")
    obj@meta.data[intersect(c("barcodes", .risc_cell_columns), colnames(obj@meta.data))] <- NULL
  }
  obj$Barcode <- cell_names
  obj$RawBarcode <- barcodes
  sobjlist <- lapply(codes, function(code) {
    cells <- colnames(obj)[as.character(obj$Code) == code]
    if (length(cells) < 2L) return(NULL)
    sub <- obj[, cells, drop = FALSE]
    counts <- .subset_rna_counts(sub)
    md <- sub@meta.data
    colnames(counts) <- rownames(md) <- md$Barcode
    Seurat::CreateSeuratObject(counts = counts, meta.data = md, assay = "RNA")
  })
  names(sobjlist) <- codes
  cell_names <- stats::setNames(cell_names, colnames(obj))
  sobjlist <- sobjlist[!vapply(sobjlist, is.null, logical(1))]
  md <- sample_metadata[as.character(sample_metadata$Code) %in% names(sobjlist), , drop = FALSE]
  if (nrow(md) < 2L) {
    stop(
      "Re-integration needs at least two samples with >= 2 cells in the subset.",
      call. = FALSE
    )
  }
  list(sobjlist = sobjlist, sample_metadata = md, cell_names = cell_names)
}

# The cell type scores of label transfer belong to the cells, so a new integration does not change them.
# cell_names: the new names, named with the old ones.
.keep_predictions <- function(obj, parent, cell_names) {
  if (!"predictions" %in% Seurat::Assays(parent)) return(obj)
  scores <- Seurat::GetAssayData(parent, assay = "predictions", layer = "data")
  colnames(scores) <- unname(cell_names[colnames(scores)])
  obj[["predictions"]] <- Seurat::CreateAssayObject(data = scores[, colnames(obj), drop = FALSE])
  obj
}

.subset_reintegrate_pc_grid <- function(obj, pcs_int, sweep_maxPCs) {
  min_cells <- min(as.integer(table(obj$Code)))
  cap <- .stability_cap_pcs(max(c(as.integer(sweep_maxPCs), 2L)), min_cells)
  if (.is_auto_integration_param(pcs_int)) {
    pcs <- .subset_cap_pc_values(sweep_maxPCs, cap)
    return(list(pcs_int = "auto", sweep_maxPCs = pcs, cap = cap))
  }
  requested <- as.integer(pcs_int)[1]
  used <- .subset_cap_pc_values(requested, .stability_cap_pcs(requested, min_cells))[1]
  if (!identical(used, requested)) {
    .warn(
      "pcs_int ", requested, " exceeds the smallest subset sample. Using ", used, ".",
      call. = FALSE
    )
  }
  list(pcs_int = used, sweep_maxPCs = used, cap = cap)
}

.subset_label_transfer_summary <- function(obj, cluster_column) {
  if (!"predictions" %in% Seurat::Assays(obj)) return(NULL)
  pred <- tryCatch(
    Seurat::GetAssayData(obj, assay = "predictions", layer = "data"),
    error = function(e) NULL
  )
  if (is.null(pred) || !ncol(pred)) return(NULL)
  drop <- tolower(rownames(pred)) %in% c("max", "prediction.score.max")
  if (any(drop)) pred <- pred[!drop, , drop = FALSE]
  if (!nrow(pred)) return(NULL)
  md <- obj@meta.data
  cl <- as.character(md[[cluster_column]])
  clusters <- if (is.factor(md[[cluster_column]])) levels(md[[cluster_column]]) else stringr::str_sort(unique(cl), numeric = TRUE)
  cells <- intersect(colnames(pred), rownames(md))
  if (!length(cells)) return(NULL)
  pred <- pred[, cells, drop = FALSE]
  cl <- cl[match(cells, rownames(md))]
  clusters <- intersect(clusters, cl)
  means <- sapply(clusters, function(cv) {
    Matrix::rowMeans(pred[, cl == cv, drop = FALSE])
  })
  if (is.null(dim(means))) {
    means <- matrix(means, ncol = 1L, dimnames = list(rownames(pred), clusters))
  }
  colnames(means) <- clusters
  top <- apply(means, 2, function(x) {
    data.frame(
      top_label = names(x)[which.max(x)],
      score = max(x),
      stringsAsFactors = FALSE
    )
  })
  top <- dplyr::bind_rows(top)
  top$cluster <- colnames(means)
  top$label <- top$top_label
  top$label[top$score < 0.3] <- NA_character_
  mid <- !is.na(top$score) & top$score >= 0.3 & top$score < 0.5
  top$label[mid] <- paste0(top$top_label[mid], "_putative")
  top <- top[, c("cluster", "top_label", "score", "label"), drop = FALSE]
  list(means = means, summary = top)
}

.subset_record_misc <- function(obj, info) {
  prev <- obj@misc$scDAPP
  if (is.null(prev)) prev <- list()
  prev$subset_module <- info
  obj@misc$scDAPP <- prev
  obj
}

#' Subset an integrated object, recluster, and run comparative analysis
#'
#' Keep selected clusters or cells from an integrated Seurat object, recluster
#' that subset, and run the cross-condition analyses on the new clusters.
#' Composition uses propeller when \code{Pseudobulk_mode} is \code{TRUE} and a
#' chi-square test otherwise. Differential expression uses \code{DE_test}.
#' Pathway GSEA runs by default. Milo runs when pseudobulk mode is on. ORA runs
#' only when \code{run_ora = TRUE}. If a \code{predictions} assay is present,
#' label-transfer scores are summarized on the new clusters. The marker genes of
#' the new clusters are written to \code{markergenes_subsetclusters/}. An HTML
#' report is written to \code{outdir} unless \code{render_html = FALSE}.
#'
#' Reclustering follows the parent integration method. RISC, by default, keeps
#' the existing \code{Integrated_RISC} assay and recomputes variable genes,
#' scaling, and PCA on that assay. Harmony, CCA, RPCA, and SCT re-integrate the
#' subset with \code{run_integration()}. \code{reintegrate = TRUE} re-integrates
#' a RISC subset as well. \code{pcs_int} or \code{res_int = "auto"} selects the
#' PC count and Louvain resolution by bootstrap, as in the main pipeline: the
#' comparisons use the clusters of \code{stability_main_cutoff}, and those of the
#' other \code{stability_cutoffs} are more columns of the object. To compare
#' conditions in them, pass their column to \code{comparative_module()}.
#'
#' @param sobjint Integrated Seurat object.
#' @param sample_metadata Sample table. \code{Code} and \code{Condition} are
#'   used when present. Otherwise \code{sample_column} and \code{condition_column}
#'   are copied onto those names.
#' @param comps Comparison table. See \code{preflight_comparisons()}.
#' @param outdir Output directory for the subset run and HTML report.
#' @param clusters Cluster ids to keep, matched to \code{cluster_column}.
#' @param cells Cell names to keep, from \code{colnames(sobjint)}. The supplied
#'   barcodes (\code{RawBarcode}) also work, unless one of them is in several
#'   samples. Do not pass with \code{clusters}.
#' @param cluster_column Metadata column used to interpret \code{clusters}.
#'   Default \code{"seurat_clusters"}.
#' @param sample_column Sample id column on the object. Default \code{"Code"}.
#' @param condition_column Condition column on the object. Default \code{"Condition"}.
#' @param integration_method Parent integration method. Default reads
#'   \code{sobjint@misc$scDAPP$integration_method}.
#' @param Pseudobulk_mode If \code{TRUE}, composition uses propeller, DE uses a
#'   pseudobulk test on \code{RNA}/\code{counts}, and Milo runs. If \code{FALSE},
#'   composition is a chi-square test and DE is a single-cell test on the
#'   integration method's normalized assay.
#' @param pcs_int PCs for the subset clustering, or \code{"auto"}.
#' @param res_int Louvain resolution, or \code{"auto"}.
#' @param reintegrate If \code{NULL} (default), RISC re-embeds and every other
#'   method re-integrates. \code{TRUE} re-integrates RISC as well.
#' @param species Species for \code{msigdbr} when \code{run_pathways = TRUE}.
#' @param run_pathways Run GSEA. Default \code{TRUE}.
#' @param run_ora Run ORA. Default \code{FALSE}.
#' @param run_milo Run Milo. Default is \code{Pseudobulk_mode}.
#' @param DE_test Differential expression test, passed to
#'   \code{de_across_conditions_module()}. \code{NULL} uses that module's
#'   default: \code{EdgeR-LRT} when \code{Pseudobulk_mode} is \code{TRUE},
#'   \code{wilcox} when \code{FALSE}. Pseudobulk choices are \code{EdgeR-LRT},
#'   \code{EdgeR-QLF}, \code{DESeq2}, and
#'   \code{Dream} (\code{Dream} requires \code{variancePartition} and a
#'   \code{(1|var)} term in \code{comps$formula}). Single-cell choices are any
#'   \code{test.use} value from \code{Seurat::FindMarkers} except \code{roc}.
#' @param crossconditionDE_padj_thres,crossconditionDE_lfc_thres,crossconditionDE_min.pct Cutoffs for calling
#'   DEGs. \code{NULL} uses \code{crosscondition_de_threshold_defaults()}.
#' @param crossconditionDE_min.cells Pseudobulk only: a sample is used in a subset
#'   cluster if it has at least this many of its cells. Default 10.
#' @param pathway_padj_thres Adjusted P value cutoff for GSEA and ORA. Default 0.1.
#' @param stability_numreps Bootstrap replicates when PC or resolution is \code{"auto"}.
#' @param stability_sweep_maxPCs PC grid for auto selection.
#' @param stability_sweep_res Resolution grid for auto selection.
#' @param stability_propcells.perrep Cell fraction per bootstrap replicate.
#' @param stability_cutoffs,stability_main_cutoff Stability scores between 0 and 1.
#'   For each, the setting with the most clusters that reaches it is used. See
#'   \code{auto_integration_cluster_params()}. \code{stability_cutoffs = NULL} uses
#'   the setting with the highest score.
#' @param workernum Workers for integration, DE, and pathways.
#' @param stability_workernum Workers across bootstrap replicates. \code{NULL} uses \code{workernum}.
#' @param render_html Write \code{subset_module_report.html} in \code{outdir}. It has the
#'   sections of the main pipeline report for the analyses that were run. If the
#'   report cannot be made, a warning is given and the results are still returned.
#' @param verbose Print progress.
#' @param saving_algorithm \code{"qs2"} or \code{"rds"}.
#' @param write_separate_tables Also write the results in separate files, one per
#'   comparison and subset cluster, with the file names and columns of scDAPP
#'   v1.3.1. See \code{comparative_module()}. Most users can set this to
#'   \code{FALSE}.
#' @return List with the subset object, new cluster column, stability results,
#'   marker genes, and comparative module results. \code{stability_cutoffs} has the
#'   cluster column of each cutoff.
#' @export
subset_module <- function(
    sobjint,
    sample_metadata,
    comps,
    outdir,
    clusters = NULL,
    cells = NULL,
    cluster_column = "seurat_clusters",
    sample_column = "Code",
    condition_column = "Condition",
    integration_method = NULL,
    Pseudobulk_mode = TRUE,
    pcs_int = "auto",
    res_int = "auto",
    reintegrate = NULL,
    species = "Homo sapiens",
    run_pathways = TRUE,
    run_ora = FALSE,
    run_milo = NULL,
    DE_test = NULL,
    stability_numreps = 50L,
    stability_sweep_maxPCs = c(5, 10, 15, 20, 25, 30),
    stability_sweep_res = seq(0.1, 1.5, by = 0.2),
    stability_propcells.perrep = 0.8,
    workernum = 1L,
    stability_workernum = NULL,
    render_html = TRUE,
    verbose = TRUE,
    saving_algorithm = "qs2",
    crossconditionDE_padj_thres = NULL,
    crossconditionDE_lfc_thres = NULL,
    crossconditionDE_min.pct = NULL,
    crossconditionDE_min.cells = 10L,
    pathway_padj_thres = 0.1,
    stability_cutoffs = c(0.6, 0.75, 0.9),
    stability_main_cutoff = 0.75,
    write_separate_tables = TRUE
) {
  .start_warning_log()
  .check_stability_cutoffs(stability_cutoffs, stability_main_cutoff)
  if (missing(sobjint)) stop("Provide an integrated Seurat object.", call. = FALSE)
  if (missing(outdir) || !nzchar(as.character(outdir)[1])) {
    stop("Provide outdir.", call. = FALSE)
  }
  saving_algorithm <- normalize_saving_algorithm(saving_algorithm)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  outdir <- normalizePath(outdir)
  cutoffs <- .module_cutoffs(
    Pseudobulk_mode, crossconditionDE_padj_thres, crossconditionDE_lfc_thres, crossconditionDE_min.pct,
    crossconditionDE_min.cells, pathway_padj_thres
  )
  workernum <- as.integer(workernum)[1]
  if (is.na(workernum) || workernum < 1L) workernum <- 1L
  stability_workernum <- resolve_stability_workernum(workernum, stability_workernum)

  method <- .subset_parent_method(sobjint, integration_method)
  is_risc_parent <- method %in% c("RISC", "RISC_Fast")
  if (is.null(reintegrate)) reintegrate <- !is_risc_parent
  reintegrate <- isTRUE(reintegrate)
  if (!reintegrate && !is_risc_parent) {
    stop(
      "reintegrate = FALSE is only supported for RISC, which stores Integrated_RISC.",
      call. = FALSE
    )
  }

  sample_metadata <- .subset_standardize_sample_metadata(
    sample_metadata, sample_column, condition_column
  )
  obj <- .subset_standardize_object_metadata(sobjint, sample_column, condition_column)
  if (
    !is.null(cluster_column) &&
    cluster_column %in% colnames(obj@meta.data)
  ) {
    obj@meta.data[[paste0("parent_", cluster_column)]] <- as.character(
      obj@meta.data[[cluster_column]]
    )
  }
  keep <- .subset_select_cells(obj, clusters, cells, cluster_column)
  obj <- obj[, keep, drop = FALSE]
  filtered <- .subset_filter_metadata(obj, sample_metadata)
  obj <- filtered$obj
  sample_metadata <- filtered$sample_metadata
  comps <- .subset_check_comps(sample_metadata, comps, Pseudobulk_mode)
  run_milo <- .decide_milo(run_milo, comps, sample_metadata, Pseudobulk_mode)
  if (verbose) {
    message(
      "Subset: ", ncol(obj), " cells, ",
      length(unique(as.character(obj$Code))), " samples, method ", method,
      if (reintegrate) " (re-integrate)" else " (re-embed Integrated_RISC)"
    )
  }

  stability <- NULL
  stability_dir <- NULL
  selected_params_i <- NULL
  picks <- NULL
  pcs_use <- pcs_int
  res_use <- res_int
  auto <- .integration_param_needs_auto(pcs_int, res_int)

  if (!reintegrate) {
    obj <- .forget_stability_cutoffs(obj)
    if (auto) {
      stability_dir <- file.path(outdir, "cluster_stability")
      swept <- .subset_reembed_stability_sweep(
        obj,
        pcs_int = pcs_int,
        res_int = res_int,
        sweep_maxPCs = stability_sweep_maxPCs,
        sweep_res = stability_sweep_res,
        numreps = stability_numreps,
        propcells.perrep = stability_propcells.perrep,
        stability_workernum = stability_workernum,
        outdir = stability_dir,
        verbose = verbose,
        saving_algorithm = saving_algorithm,
        stability_cutoffs = stability_cutoffs,
        stability_main_cutoff = stability_main_cutoff
      )
      pcs_use <- swept$pcs_int
      res_use <- swept$res_int
      stability <- swept$stability
      selected_params_i <- swept$selected_params_i
      cluster_col <- paste0("RISC_subset_npc", pcs_use, "_res", res_use)
      obj <- .subset_reembed_finish(
        swept$obj_pca,
        pcs = pcs_use,
        res = res_use,
        cluster_name = cluster_col,
        reference_labels = swept$reference_labels,
        pca_ready = TRUE
      )
      # Every number of PCs is the first PCs of one PCA here
      added <- .add_stability_clusters(
        obj, swept$picks, list(cluster_column_prefix = "RISC_subset", cluster_reduction = "pca", umap_reduction = "umap", engine = "Seurat"),
        stability_dir, saving_algorithm, one_embedding = TRUE
      )
      obj <- added$obj
      picks <- added$picks
    } else {
      pcs_use <- .subset_cap_pc_values(as.integer(pcs_int)[1], .subset_pc_cap(ncol(obj)))[1]
      res_use <- as.numeric(res_int)[1]
      cluster_col <- paste0("RISC_subset_npc", pcs_use, "_res", res_use)
      obj <- .subset_reembed_finish(
        obj,
        pcs = pcs_use,
        res = res_use,
        cluster_name = cluster_col
      )
    }
    cfg <- resolve_integration_config(method, pcs_use, res_use)
  } else {
    split <- .subset_split_samples(obj, sample_metadata)
    sample_metadata <- split$sample_metadata
    comps <- .subset_check_comps(sample_metadata, comps, Pseudobulk_mode)
    pc_grid <- .subset_reintegrate_pc_grid(obj, pcs_int, stability_sweep_maxPCs)
    outdir_int <- file.path(outdir, "reintegration")
    outdir_indi <- file.path(outdir, "individual")
    dir.create(outdir_indi, recursive = TRUE, showWarnings = FALSE)
    if (verbose) message("Re-integrating subset with ", method)
    prep <- prepare_integration_inputs(
      sobjlist = split$sobjlist,
      sample_metadata = sample_metadata,
      outdir_indi = outdir_indi,
      outdir_int = outdir_int,
      input_seurat_obj = TRUE,
      saving_algorithm = saving_algorithm,
      nthreads = workernum
    )
    stability_dir <- if (auto) file.path(outdir_int, "cluster_stability") else NULL
    int_res <- run_integration(
      integration_method = method,
      sample_metadata = sample_metadata,
      mdlist = prep$mdlist,
      tmpobjdir = prep$tmpobjdir,
      outdir_int = outdir_int,
      outdir_indi = outdir_indi,
      pcs_int = pc_grid$pcs_int,
      res_int = res_int,
      workernum = workernum,
      stability_workernum = stability_workernum,
      input_seurat_obj = TRUE,
      stability_outdir = stability_dir,
      stability_numreps = stability_numreps,
      stability_sweep_maxPCs = pc_grid$sweep_maxPCs,
      stability_sweep_res = stability_sweep_res,
      stability_propcells.perrep = stability_propcells.perrep,
      pipeline_outdir = outdir,
      saving_algorithm = saving_algorithm,
      stability_cutoffs = stability_cutoffs,
      stability_main_cutoff = stability_main_cutoff
    )
    obj <- .keep_predictions(int_res$sobjint, obj, split$cell_names)
    # Same colors as the object this subset came from
    obj@misc$scDAPP_colors <- .metadata_colors(sample_metadata, sobjint@misc$scDAPP_colors)
    cfg <- int_res$config
    cluster_col <- int_res$int_clust_lab
    pcs_use <- cfg$pcs_int
    res_use <- cfg$res_int
    stability <- int_res$stability
    selected_params_i <- int_res$auto_selection$selected_params_i
    picks <- int_res$auto_selection$picks
  }

  obj <- .subset_record_misc(obj, list(
    parent_method = method,
    reintegrate = reintegrate,
    embedding = if (reintegrate) "reintegrate" else "reembed",
    parent_cluster_column = cluster_column,
    clusters = if (is.null(clusters)) character() else as.character(clusters),
    pcs_int = pcs_use,
    res_int = res_use,
    cluster_column = cluster_col
  ))
  obj_dir <- file.path(outdir, "data_objects")
  dir.create(obj_dir, recursive = TRUE, showWarnings = FALSE)
  write_scdapp_object(
    obj,
    file.path(obj_dir, "subset_object"),
    saving_algorithm = saving_algorithm,
    nthreads = workernum
  )

  if (verbose) message("Cluster markers")
  Seurat::DefaultAssay(obj) <- cfg$plot_assay
  marker_file <- file.path(outdir, "markergenes_subsetclusters", "markers")
  # SCT was fitted per sample. Its counts must be brought to one depth first.
  by_depth <- if (inherits(obj[[cfg$plot_assay]], "SCTAssay") && length(levels(obj[[cfg$plot_assay]])) > 1L) {
    Seurat::PrepSCTFindMarkers(obj, assay = cfg$plot_assay, verbose = FALSE)
  } else {
    obj
  }
  markers <- .cluster_markers(by_depth, cluster_col, paste0(marker_file, "-npc", pcs_use, "-res", res_use, ".csv"))
  other_markers <- if (!is.null(picks)) .other_pick_markers(by_depth, picks, marker_file)
  rm(by_depth)

  label_transfer <- .subset_label_transfer_summary(obj, cluster_col)
  if (!is.null(label_transfer)) {
    utils::write.csv(
      label_transfer$summary,
      file.path(outdir, "label_transfer_by_subset_cluster.csv"),
      row.names = FALSE
    )
  }

  comparative <- .run_comparative_stack(
    obj = obj,
    sample_metadata = sample_metadata,
    comps = comps,
    outdir = outdir,
    grouping_variable = cluster_col,
    cluster_word = "subset cluster",
    cfg = cfg,
    Pseudobulk_mode = Pseudobulk_mode,
    DE_test = DE_test,
    cutoffs = cutoffs,
    species = species,
    run_pathways = run_pathways,
    run_ora = run_ora,
    run_milo = run_milo,
    milo_d = as.integer(pcs_use)[1],
    workernum = workernum,
    verbose = verbose,
    saving_algorithm = saving_algorithm,
    write_separate_tables = write_separate_tables
  )
  composition <- comparative$composition
  de_results <- comparative$de_results
  pathways <- comparative$pathways
  ora <- comparative$ora
  milo <- comparative$milo

  html_path <- NULL
  if (isTRUE(render_html)) {
    has_calls <- all(c("top_celltype_thresholded", "top_celltype_call_seurat_score") %in% colnames(obj@meta.data))
    html_path <- .render_module_report("subset_module_report", c(
      list(
        method = method,
        reintegrate = reintegrate,
        parent_cluster_column = cluster_column,
        clusters = as.character(clusters),
        pcs_int = pcs_use,
        res_int = res_use,
        cluster_column = cluster_col,
        stability_ran = !is.null(stability),
        marker_heatmap = .marker_average_heatmap(obj, markers, cluster_col, cfg$plot_assay),
        other_cutoffs = if (!is.null(picks)) {
          .other_pick_plots(obj, picks, stability$perclust_jaccard_mean_acrossbootstraps, other_markers, cfg$plot_assay)
        },
        object_file = scdapp_object_path(file.path(obj_dir, "subset_object"), saving_algorithm),
        label_transfer_plots = if (!is.null(label_transfer) && has_calls) .label_transfer_plots(obj, label_transfer$summary, title = "Subset")
      ),
      .module_report_data(
        obj, sample_metadata, comps, cluster_col,
        reduction = if (reintegrate) cfg$umap_reduction else "umap", cfg = cfg, Pseudobulk_mode = Pseudobulk_mode,
        DE_test = DE_test, results = comparative, outdir = outdir, cluster_word = "subset cluster", cutoffs = cutoffs
      ),
      if (!is.null(stability)) .module_stability_data(
        stability_dir, picks, method, pcs_use, res_use, stability_numreps, stability_propcells.perrep,
        pcs_auto = .is_auto_integration_param(pcs_int), res_auto = .is_auto_integration_param(res_int),
        risc_reference = if (reintegrate) int_res$selected_risc_reference,
        note = if (reintegrate) "" else paste0(
          "Here, the bootstrap replicates refit PCA on the Integrated_RISC assay of the parent object, without a new ",
          "integration. The number of PCs is the number of those PCA dimensions, not the parent's RISC setting.\n\n"
        )
      )
    ), outdir, verbose)
  }

  list(
    sobj = obj,
    cluster_column = cluster_col,
    integration_method = method,
    reintegrate = reintegrate,
    embedding = if (reintegrate) "reintegrate" else "reembed",
    pcs_int = pcs_use,
    res_int = res_use,
    stability = stability,
    stability_dir = stability_dir,
    selected_params_i = selected_params_i,
    stability_cutoffs = picks,
    markers = markers,
    composition = composition,
    de_results = de_results,
    pathways = pathways,
    ora = ora,
    milo = milo,
    label_transfer = label_transfer,
    html = html_path,
    outdir = outdir
  )
}
