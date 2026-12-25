# ---- Integration dispatcher and input prep ----

#' Run multi-sample integration (dispatcher)
#'
#' @param integration_method One of \code{integration_method_choices()}; default \code{"RISC"}.
#'   \code{"RISC_Fast"} runs the same RISC workflow with a vectorized embedding and
#'   OLS correction and without RISC's eigen adjustment.
#' @param sample_metadata data.frame with Sample, Condition, Code.
#' @param sobjlist Named list of per-sample Seurat objects (for prep), or NULL if using \code{tmpobjdir}.
#' @param mdlist Named list of metadata per sample; required for RISC.
#' @param tmpobjdir Path to saved per-sample objects (\code{Code.rds}).
#' @param datadir Cell Ranger folder; used only when \code{input_seurat_obj = FALSE} (h5 at prep).
#' @param outdir_int Integrated analysis output folder.
#' @param outdir_indi Individual-sample output folder.
#' @param pcs_int PCs for integration, or \code{"auto"} for stability-based selection.
#' @param res_int Louvain resolution, or \code{"auto"}.
#' @param risc_reference RISC reference: \code{"autoV2"} (default; product of InPlot cluster score, Stv, and inverse mean KS after a KS veto),
#'   \code{"auto"} / \code{"autoV1"} (legacy heuristic), a sample Code/Sample name,
#'   or \code{NULL} (same as \code{"autoV2"}).
#' @param RISC_louvain_neighbors Louvain neighbors (RISC only).
#' @param workernum Parallel workers for final RISC integration (\code{InPlot}, \code{scMultiIntegrate}).
#' @param stability_workernum Parallel workers for auto stability sweep; \code{NULL} uses \code{workernum}.
#' @param input_seurat_obj If \code{TRUE}, RISC counts come from \code{sobjlist} at prep (not datadir).
#' @param stability_outdir Output directory for stability sweep (default \code{outdir_int/cluster_stability}).
#' @param stability_numreps Bootstrap replicates when \code{pcs_int} or \code{res_int} is \code{"auto"}.
#' @param stability_sweep_maxPCs PC grid for auto \code{pcs_int}.
#' @param stability_sweep_res Resolution grid for auto \code{res_int}.
#' @param stability_propcells.perrep Cell fraction per bootstrap replicate.
#' @param stability_cutoffs,stability_main_cutoff Which combinations of the sweep are
#'   used, see \code{auto_integration_cluster_params()}. The main one is integrated
#'   and clustered. The clusters of the others are added as columns, with their
#'   embedding and UMAP if they use another number of PCs.
#' @param pipeline_outdir Pipeline root outdir for \code{.scdapp_resume/} (default: parent of \code{outdir_int}).
#' @return List with \code{sobjint}, \code{int_clust_lab}, \code{ip}, \code{config}.
#'   For RISC, also \code{refscore} (legacy auto named vector or NULL),
#'   \code{selected_risc_reference}, and \code{risc_reference_selection}.
#'   All three are \code{NULL} for Seurat methods.
#'   When auto tuning was used, includes \code{stability} and \code{auto_selection},
#'   whose \code{picks} has the cluster column and reductions of each cutoff.
#' @export
run_integration <- function(
    integration_method = "RISC",
    sample_metadata,
    sobjlist = NULL,
    mdlist = NULL,
    tmpobjdir = NULL,
    datadir = NULL,
    outdir_int,
    outdir_indi = NULL,
    pcs_int = 30L,
    res_int = 0.5,
    risc_reference = "autoV2",
    RISC_louvain_neighbors = 10L,
    workernum = 1L,
    stability_workernum = NULL,
    input_seurat_obj = FALSE,
    stability_outdir = NULL,
    stability_numreps = 50L,
    stability_sweep_maxPCs = c(5, 10, 15, 20, 25, 30, 40, 50),
    stability_sweep_res = seq(0.1, 1.5, by = 0.2),
    stability_propcells.perrep = 0.8,
    pipeline_outdir = NULL,
    saving_algorithm = "qs2",
    stability_cutoffs = c(0.6, 0.75, 0.9),
    stability_main_cutoff = 0.75
) {
  integration_method <- match.arg(integration_method, integration_method_choices())
  auto_requested <- .integration_param_needs_auto(pcs_int, res_int)
  if (auto_requested) .check_stability_cutoffs(stability_cutoffs, stability_main_cutoff)

  if (is.null(pipeline_outdir) || !nzchar(as.character(pipeline_outdir)[1])) {
    pipeline_outdir <- normalizePath(file.path(outdir_int, ".."), mustWork = FALSE)
  }

  if (is.null(stability_outdir)) {
    stability_outdir <- file.path(outdir_int, "cluster_stability")
  }

  cells <- if (!is.null(mdlist)) .resume_cells_key(mdlist)
  auto_result <- NULL
  if (auto_requested) {
    fp_stab <- .resume_fingerprint_stability(
      sample_metadata = sample_metadata,
      integration_method = integration_method,
      pcs_int = pcs_int,
      res_int = res_int,
      stability_numreps = stability_numreps,
      stability_sweep_maxPCs = stability_sweep_maxPCs,
      stability_sweep_res = stability_sweep_res,
      stability_propcells.perrep = stability_propcells.perrep,
      risc_reference = risc_reference,
      RISC_louvain_neighbors = RISC_louvain_neighbors,
      input_seurat_obj = input_seurat_obj,
      stability_outdir = stability_outdir,
      cells = cells
    )
    can_skip_stab <- .resume_can_load(
      "stability",
      pipeline_outdir,
      fp_stab,
      stability_outdir = stability_outdir,
      saving_algorithm = saving_algorithm
    )
    if (isTRUE(can_skip_stab)) {
      message(
        "Pipeline resume: loading completed stability sweep from ",
        stability_outdir
      )
      auto_result <- .resume_load_stability_auto_selection(stability_outdir, stability_cutoffs, stability_main_cutoff)
    } else {
      .resume_invalidate_from(pipeline_outdir, "stability", saving_algorithm)
      if (is.null(tmpobjdir) && !is.null(outdir_indi)) {
        tmpobjdir <- file.path(outdir_indi, ".tmp_Seurat_objects")
      }
      matlist_path <- scdapp_object_path(
        file.path(outdir_int, "data_objects", ".concatmatrix"),
        saving_algorithm
      )
      auto_result <- auto_integration_cluster_params(
        integration_method = integration_method,
        sample_metadata = sample_metadata,
        pcs_int = pcs_int,
        res_int = res_int,
        tmpobjdir = tmpobjdir,
        mdlist = mdlist,
        matlist_path = matlist_path,
        datadir = datadir,
        outdir = stability_outdir,
        numreps = stability_numreps,
        propcells.perrep = stability_propcells.perrep,
        sweep_maxPCs = stability_sweep_maxPCs,
        sweep_res = stability_sweep_res,
        workernum = workernum,
        stability_workernum = stability_workernum,
        risc_reference = risc_reference,
        RISC_louvain_neighbors = RISC_louvain_neighbors,
        input_seurat_obj = input_seurat_obj,
        verbose = TRUE,
        saving_algorithm = saving_algorithm,
        stability_cutoffs = stability_cutoffs,
        stability_main_cutoff = stability_main_cutoff
      )
      .resume_mark_ok(pipeline_outdir, "stability", fp_stab, saving_algorithm)
    }
    resolved <- resolve_integration_cluster_params(pcs_int, res_int, auto_result)
    pcs_int <- resolved$pcs_int
    res_int <- resolved$res_int
  }

  config <- resolve_integration_config(
    integration_method,
    pcs_int,
    res_int
  )
  check_integration_dependencies(config, pcs_int = pcs_int, res_int = res_int)

  outdir_int_objects <- file.path(outdir_int, "data_objects")
  dir.create(outdir_int_objects, recursive = TRUE, showWarnings = FALSE)

  fp_int <- .resume_fingerprint_integration(
    sample_metadata = sample_metadata,
    integration_method = integration_method,
    pcs_int = pcs_int,
    res_int = res_int,
    risc_reference = risc_reference,
    RISC_louvain_neighbors = RISC_louvain_neighbors,
    input_seurat_obj = input_seurat_obj,
    cells = cells
  )
  can_skip_int <- .resume_can_load(
    "integration",
    pipeline_outdir,
    fp_int,
    outdir_int = outdir_int,
    engine = config$engine,
    saving_algorithm = saving_algorithm
  )

  if (isTRUE(can_skip_int)) {
    message(
      "Pipeline resume: loading integrated objects from ",
      outdir_int_objects
    )
    meta <- read_scdapp_object(
      scdapp_object_path(file.path(outdir_int_objects, "integration_meta"), saving_algorithm),
      nthreads = workernum
    )
    sobjint <- read_scdapp_object(
      scdapp_object_path(file.path(outdir_int_objects, "Seurat-object_integrated"), saving_algorithm),
      nthreads = workernum
    )
    ip <- NULL
    ip_path <- scdapp_object_path(file.path(outdir_int_objects, "integration_InPlot"), saving_algorithm)
    if (file.exists(ip_path)) {
      ip <- read_scdapp_object(ip_path, nthreads = workernum)
    }
    if (is.null(ip)) {
      ip <- meta$ip
    }
    concat_stem <- file.path(outdir_int_objects, ".concatmatrix")
    if (file.exists(paste0(concat_stem, ".rds")) || file.exists(paste0(concat_stem, ".qs2"))) {
      message(
        "Pipeline resume: re-attaching RNA counts with per-sample barcode alignment."
      )
      prev_assay <- Seurat::DefaultAssay(sobjint)
      sobjint <- .append_concat_rna_assay(
        sobjint,
        outdir_int_objects,
        sample_metadata,
        saving_algorithm = saving_algorithm
      )
      if (prev_assay %in% Seurat::Assays(sobjint)) {
        Seurat::DefaultAssay(sobjint) <- prev_assay
      }
      write_scdapp_object(
        sobjint,
        file.path(outdir_int_objects, "Seurat-object_integrated"),
        saving_algorithm = saving_algorithm,
        nthreads = workernum
      )
    }
    res <- list(
      sobjint = sobjint,
      int_clust_lab = meta$int_clust_lab,
      ip = ip,
      refscore = meta$refscore,
      selected_risc_reference = meta$selected_risc_reference,
      risc_reference_selection = meta$risc_reference_selection,
      risc_reference_mode = meta$risc_reference_mode
    )
    if (!is.null(auto_result)) {
      # The cutoffs may have changed since the object was saved
      added <- .add_stability_clusters(res$sobjint, auto_result$picks, config, stability_outdir, saving_algorithm)
      res$sobjint <- added$obj
      auto_result$picks <- added$picks
      if (added$changed) {
        write_scdapp_object(
          added$obj, file.path(outdir_int_objects, "Seurat-object_integrated"), saving_algorithm = saving_algorithm, nthreads = workernum
        )
      }
    }
  } else {
    .resume_invalidate_from(pipeline_outdir, "integration", saving_algorithm)
    if (config$engine == "RISC") {
      if (is.null(mdlist)) {
        stop("mdlist is required for RISC integration.", call. = FALSE)
      }
      matlist_path <- scdapp_object_path(
        file.path(outdir_int, "data_objects", ".concatmatrix"),
        saving_algorithm
      )
      if (!file.exists(matlist_path) && !isTRUE(input_seurat_obj) && is.null(datadir)) {
        stop(
          "RISC requires prepare_integration_inputs() or datadir when input_seurat_obj is FALSE.",
          call. = FALSE
        )
      }
      res <- run_risc_integration(
        mdlist = mdlist,
        sample_metadata = sample_metadata,
        outdir_int = outdir_int,
        config = config,
        matlist_path = matlist_path,
        risc_reference = risc_reference,
        frozen_risc_reference = if (!is.null(auto_result)) {
          auto_result$selected_risc_reference
        } else {
          NULL
        },
        risc_reference_selection = if (!is.null(auto_result)) {
          auto_result$risc_reference_selection
        } else {
          NULL
        },
        workernum = workernum,
        RISC_louvain_neighbors = RISC_louvain_neighbors,
        saving_algorithm = saving_algorithm
      )
    } else {
      if (is.null(tmpobjdir)) {
        if (!is.null(outdir_indi)) {
          tmpobjdir <- file.path(outdir_indi, ".tmp_Seurat_objects")
        } else {
          stop("tmpobjdir or outdir_indi required for Seurat integration.", call. = FALSE)
        }
      }
      res <- run_seurat_integration(
        tmpobjdir = tmpobjdir,
        sample_metadata = sample_metadata,
        outdir_int = outdir_int,
        config = config,
        workernum = workernum,
        saving_algorithm = saving_algorithm
      )
    }
    if (!is.null(auto_result)) {
      added <- .add_stability_clusters(res$sobjint, auto_result$picks, config, stability_outdir, saving_algorithm)
      res$sobjint <- added$obj
      auto_result$picks <- added$picks
    }

    write_scdapp_object(
      res$sobjint,
      file.path(outdir_int_objects, "Seurat-object_integrated"),
      saving_algorithm = saving_algorithm,
      nthreads = workernum
    )
    if (!is.null(res$ip)) {
      write_scdapp_object(
        res$ip,
        file.path(outdir_int_objects, "integration_InPlot"),
        saving_algorithm = saving_algorithm,
        nthreads = workernum
      )
    }
    write_scdapp_object(
      list(
        int_clust_lab = res$int_clust_lab,
        ip = res$ip,
        refscore = res$refscore,
        selected_risc_reference = res$selected_risc_reference,
        risc_reference_selection = res$risc_reference_selection,
        risc_reference_mode = res$risc_reference_mode,
        pcs_int = as.integer(pcs_int)[1],
        res_int = as.numeric(res_int)[1]
      ),
      file.path(outdir_int_objects, "integration_meta"),
      saving_algorithm = saving_algorithm,
      nthreads = workernum
    )
    .resume_mark_ok(pipeline_outdir, "integration", fp_int, saving_algorithm)
  }

  out <- c(res, list(config = config))
  if (!is.null(auto_result)) {
    out$stability <- auto_result$stability
    out$auto_selection <- list(
      pcs_int = auto_result$pcs_int,
      res_int = auto_result$res_int,
      picks = auto_result$picks,
      selected_params_i = auto_result$selected_params_i,
      sweep_dir = auto_result$sweep_dir,
      selected_risc_reference = auto_result$selected_risc_reference
    )
  }
  out
}

#' Prepare integration inputs: annotate objects, save tmp, build concat matrix
#'
#' Call before \code{run_integration()} from the pipeline Rmd when \code{sobjlist} is in memory.
#'
#' @param sobjlist Seurat objects named with their \code{Code}, or the files of
#'   such objects, which are then read one at a time.
#' @param sample_metadata data.frame with Code, Sample, Condition.
#' @param outdir_indi Individual-sample output directory.
#' @param datadir Raw h5 root; required only when \code{input_seurat_obj = FALSE}.
#' @param outdir_int Integrated output directory.
#' @param input_seurat_obj Logical.
#' @return List with \code{mdlist}, \code{tmpobjdir}, and \code{matlist_path}.
#' @export
prepare_integration_inputs <- function(
    sobjlist,
    sample_metadata,
    outdir_indi,
    datadir = NULL,
    outdir_int,
    input_seurat_obj = FALSE,
    saving_algorithm = "qs2",
    nthreads = 1L
) {
  tmpobjdir <- file.path(outdir_indi, ".tmp_Seurat_objects")
  dir.create(tmpobjdir, recursive = TRUE, showWarnings = FALSE)

  outdir_int_objects <- file.path(outdir_int, "data_objects")
  dir.create(outdir_int_objects, recursive = TRUE, showWarnings = FALSE)
  matlist_path <- scdapp_object_path(
    file.path(outdir_int_objects, ".concatmatrix"),
    saving_algorithm
  )

  if (!isTRUE(input_seurat_obj) && (is.null(datadir) || !nzchar(datadir))) {
    stop("datadir is required when input_seurat_obj is FALSE.", call. = FALSE)
  }

  matlist <- list()
  mdlist <- lapply(sample_metadata$Code, function(code) {
    if (!code %in% names(sobjlist)) stop("No object for the sample ", code, ".", call. = FALSE)
    sobj <- if (is.character(sobjlist)) read_scdapp_object(sobjlist[[code]], nthreads = nthreads) else sobjlist[[code]]
    sobj <- .name_cells(sobj, sample_metadata[sample_metadata$Code == code, , drop = FALSE])
    if (isTRUE(input_seurat_obj)) matlist[[code]] <<- Seurat::GetAssayData(sobj, assay = "RNA", layer = "counts")
    write_scdapp_object(
      sobj,
      file.path(tmpobjdir, code),
      saving_algorithm = saving_algorithm,
      nthreads = nthreads
    )
    sobj@meta.data
  })
  names(mdlist) <- sample_metadata$Code
  .stop_if_shared_names(lapply(mdlist, rownames))

  matlist <- if (isTRUE(input_seurat_obj)) {
    .intersect_matlist_genes(matlist)
  } else {
    .build_matlist_from_h5_mdlist(mdlist, sample_metadata, datadir)
  }
  matlist_path <- write_scdapp_object(
    matlist,
    matlist_path,
    saving_algorithm = saving_algorithm,
    nthreads = nthreads
  )
  rm(matlist, sobjlist)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))

  list(mdlist = mdlist, tmpobjdir = tmpobjdir, matlist_path = matlist_path)
}

# ---- RISC integration ----

#' Run RISC scMultiIntegrate workflow and build Integrated_RISC Seurat object.
#'
#' @param mdlist Named list of per-sample metadata data.frames (rownames = cell names).
#' @param sample_metadata data.frame with Sample, Condition, Code.
#' @param outdir_int Integrated analysis output directory.
#' @param config List from \code{resolve_integration_config()}.
#' @param matlist_path Path to \code{.concatmatrix.rds} from \code{prepare_integration_inputs()}.
#' @param risc_reference Method keyword (\code{"autoV2"}, \code{"auto"}) or a
#'   sample Code/Sample name; \code{NULL} is the same as \code{"autoV2"}.
#' @param frozen_risc_reference Optional Code already chosen (stability sweep);
#'   when set, this sample is used and is not re-selected.
#' @param risc_reference_selection Optional list from \code{.risc_resolve_reference()}
#'   (reused for the report when the sweep already selected a reference).
#' @param workernum Parallel workers for \code{InPlot} and \code{scMultiIntegrate}.
#' @param RISC_louvain_neighbors Nearest neighbors for Louvain clustering.
#' @return List with \code{sobjint}, \code{int_clust_lab}, \code{ip} (InPlot patchwork),
#'   \code{refscore} (legacy auto named vector or NULL),
#'   \code{selected_risc_reference}, \code{risc_reference_selection},
#'   and \code{risc_reference_mode}.
#' @keywords internal
run_risc_integration <- function(
    mdlist,
    sample_metadata,
    outdir_int,
    config,
    matlist_path = NULL,
    risc_reference = "autoV2",
    frozen_risc_reference = NULL,
    risc_reference_selection = NULL,
    workernum = 1L,
    RISC_louvain_neighbors = 10L,
    saving_algorithm = "qs2"
) {
  outdir_int_objects <- file.path(outdir_int, "data_objects")
  dir.create(outdir_int_objects, recursive = TRUE, showWarnings = FALSE)

  if (is.null(matlist_path) || !nzchar(matlist_path)) {
    matlist_path <- scdapp_object_path(
      file.path(outdir_int_objects, ".concatmatrix"),
      saving_algorithm
    )
  }
  matlist_path <- find_scdapp_object(matlist_path, saving_algorithm)
  matlist <- read_scdapp_object(matlist_path, nthreads = workernum)

  joint_filt_genes <- .genes_in_cells(matlist, min_cells = 3L)

  risclist <- lapply(sample_metadata$Code, function(code) {
    .risc_sample(matlist[[code]][joint_filt_genes, , drop = FALSE], mdlist[[code]])
  })
  names(risclist) <- sample_metadata$Code

  rm(matlist, joint_filt_genes)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))

  process0 <- function(obj0) {
    obj0 <- RISC::scFilter(obj0, min.UMI = 0, max.UMI = Inf, min.gene = 0, min.cell = 0, is.filter = FALSE)
    obj0 <- RISC::scNormalize(obj0, ncore = 1)
    obj0 <- RISC::scDisperse(obj0)
    obj0
  }

  cl <- .make_cluster(workernum)
  doParallel::registerDoParallel(cl)
  risclist <- foreach::foreach(
    dat0 = risclist,
    .packages = c("RISC")
  ) %dopar% process0(dat0)
  parallel::stopCluster(cl)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))
  names(risclist) <- sample_metadata$Code

  var0 <- Reduce(intersect, lapply(risclist, function(x) x@rowdata$Symbol))

  ref_spec <- .parse_risc_reference_arg(risc_reference)
  use_autov2 <- identical(ref_spec$mode, "autoV2")

  if (!use_autov2) {
    grDevices::pdf(NULL)
    ip <- RISC::InPlot(risclist, var.gene = var0, Std.cut = 0.95, ncore = workernum)
    ip <- patchwork::wrap_plots(ip)
    grDevices::dev.off()
  }

  if (!is.null(frozen_risc_reference) && nzchar(as.character(frozen_risc_reference)[1])) {
    ref <- .risc_lookup_reference_index(
      sample_metadata,
      frozen_risc_reference,
      required = TRUE
    )
    selected_risc_reference <- as.character(sample_metadata$Code)[ref]
    if (is.null(risc_reference_selection)) {
      risc_reference_selection <- .risc_resolve_reference(
        risclist,
        sample_metadata,
        risc_reference = risc_reference,
        ncore = workernum,
        var.gene = var0,
        make_plot = use_autov2
      )
      risc_reference_selection$selected_code <- selected_risc_reference
      if (!is.null(risc_reference_selection$table) &&
          "Selected" %in% names(risc_reference_selection$table)) {
        risc_reference_selection$table$Selected <- ifelse(
          as.character(risc_reference_selection$table$Code) == selected_risc_reference,
          "*",
          ""
        )
      }
    } else if (use_autov2 && is.null(risc_reference_selection$plot)) {
      diag <- .risc_inplot_diagnostics(
        risclist,
        var.gene = var0,
        ncore = workernum,
        make_plot = TRUE
      )
      risc_reference_selection$plot <- diag$plot
      risc_reference_selection$panel <- diag$panel
    }
  } else {
    risc_reference_selection <- .risc_resolve_reference(
      risclist,
      sample_metadata,
      risc_reference = risc_reference,
      ncore = workernum,
      var.gene = var0,
      make_plot = use_autov2
    )
    selected_risc_reference <- risc_reference_selection$selected_code
    ref <- .risc_lookup_reference_index(
      sample_metadata,
      selected_risc_reference,
      required = TRUE
    )
  }

  if (use_autov2) {
    if (is.null(risc_reference_selection$plot)) {
      stop("autoV2 InPlot diagnostics did not return a plot.", call. = FALSE)
    }
    grDevices::pdf(NULL)
    ip <- patchwork::wrap_plots(risc_reference_selection$plot)
    grDevices::dev.off()
  }
  .risc_reference_selection_write(
    risc_reference_selection,
    outdir_int_objects,
    saving_algorithm = saving_algorithm,
    nthreads = workernum
  )
  refscore <- risc_reference_selection$refscore
  data0 <- .risc_put_reference_first(risclist, ref)
  rm(risclist)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))

  eigens <- config$pcs_int
  if (isTRUE(config$risc_fast)) {
    # Same RPCI embedding and OLS correction, vectorized; no eigen adjustment,
    # so cell.pls has exactly `eigens` real components.
    data0 <- .risc_fast_multi_integrate(
      data0,
      eigens = eigens,
      var.gene = var0,
      adjust = FALSE,
      add.Id = names(data0)
    )
  } else {
    data0 <- RISC::scMultiIntegrate(
      objects = data0,
      eigens = eigens,
      add.Id = names(data0),
      var.gene = var0,
      align = "OLS",
      npc = 50,
      adjust = TRUE,
      ncore = workernum
    )
  }
  rm(var0)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))

  data0 <- RISC::scUMAP(data0, npc = eigens, use = "PLS")
  if (isTRUE(config$risc_fast)) {
    data0 <- .risc_fast_cluster(data0, eigens, config$res_int, RISC_louvain_neighbors)
  } else {
    data0 <- RISC::scCluster(
      data0,
      slot = "cell.pls",
      method = "louvain",
      npc = eigens,
      res = config$res_int,
      neighbor = RISC_louvain_neighbors
    )
  }

  data0@coldata$Cluster <- .remap_clusters_by_size(data0@coldata$Cluster)

  write_scdapp_object(
    data0,
    file.path(outdir_int_objects, "RISC-object_integrated"),
    saving_algorithm = saving_algorithm,
    nthreads = workernum
  )

  mat <- do.call(cbind, data0@assay$logcount)
  md <- data0@coldata
  umap <- data0@DimReduction$cell.umap
  pca <- data0@DimReduction$cell.pls

  md <- md[setdiff(colnames(md), .risc_cell_columns)]
  int_clust_lab <- .integration_cluster_column(config)
  colnames(md)[colnames(md) == "Cluster"] <- int_clust_lab

  risc_assay <- config$integrated_assay
  sobjint <- Seurat::CreateSeuratObject(
    counts = Seurat::CreateAssayObject(data = mat),
    assay = risc_assay,
    project = "Integrated",
    meta.data = md
  )
  sobjint[["umap"]] <- Seurat::CreateDimReducObject(umap, assay = risc_assay, key = "UMAP_")
  sobjint[["pca"]] <- Seurat::CreateDimReducObject(pca, assay = risc_assay, key = "PCA_")

  rm(umap, pca, mat, md, data0)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))

  sobjint <- .append_concat_rna_assay(
    sobjint,
    outdir_int_objects,
    sample_metadata,
    saving_algorithm = saving_algorithm
  )
  sobjint <- .finalize_sobjint_clusters(sobjint, config, int_clust_lab)

  sobjint <- .apply_sample_metadata(sobjint, sample_metadata)

  list(
    sobjint = sobjint,
    int_clust_lab = int_clust_lab,
    ip = ip,
    refscore = refscore,
    selected_risc_reference = selected_risc_reference,
    risc_reference_selection = risc_reference_selection,
    risc_reference_mode = risc_reference_selection$mode
  )
}

# ---- Seurat v5 integration ----

#' Join Seurat v5 split RNA layers before merge/split integration workflow.
#' @keywords internal
.join_assay_layers_if_needed <- function(obj, assay_name) {
  if (!assay_name %in% Seurat::Assays(obj)) {
    return(obj)
  }
  # v3 Assay objects list counts and data from Layers() but have no JoinLayers method.
  if (!inherits(obj[[assay_name]], "Assay5")) {
    return(obj)
  }
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    return(obj)
  }
  layers <- tryCatch(
    as.character(SeuratObject::Layers(obj, assay = assay_name)),
    error = function(e) character(0)
  )
  if (length(layers) > 1L) {
    obj <- SeuratObject::JoinLayers(obj, assay = assay_name)
  }
  obj
}

#' Map integration_method string to Seurat::IntegrateLayers function.
#' @keywords internal
.get_integrate_layers_fn <- function(method_name) {
  switch(
    method_name,
    CCAIntegration = Seurat::CCAIntegration,
    RPCAIntegration = Seurat::RPCAIntegration,
    HarmonyIntegration = Seurat::HarmonyIntegration,
    stop("Unknown IntegrateLayers method: ", method_name, call. = FALSE)
  )
}

#' SCTransform merged object with split RNA layers for SCT IntegrateLayers path.
#' @keywords internal
.sctransform_merged_split_rna <- function(obj) {
  if (requireNamespace("glmGamPoi", quietly = TRUE)) {
    suppressWarnings(Seurat::SCTransform(obj, assay = "RNA", verbose = FALSE, vst.flavor = "v2", method = "glmGamPoi"))
  } else {
    suppressWarnings(Seurat::SCTransform(obj, assay = "RNA", verbose = FALSE, vst.flavor = "v2"))
  }
}

#' Merge per-sample RDS from tmpobjdir into one object for Seurat integration.
#' @keywords internal
.seurat_merge_from_tmpobjdir <- function(tmpobjdir, sample_metadata, saving_algorithm = "qs2") {
  codes <- sample_metadata$Code
  sobjlist <- .read_sobjlist_from_dir(tmpobjdir, codes, saving_algorithm)
  obj <- if (length(sobjlist) == 1L) {
    sobjlist[[1]]
  } else {
    merge(x = sobjlist[[1]], y = sobjlist[-1])
  }
  rm(sobjlist)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))
  obj$Code <- factor(obj$Code, levels = sample_metadata$Code)
  if (requireNamespace("SeuratObject", quietly = TRUE) && "RNA" %in% Seurat::Assays(obj)) {
    obj <- .join_assay_layers_if_needed(obj, "RNA")
  }
  obj
}

#' Split RNA assay by sample Code and cap PCs by smallest layer cell count.
#' @return list(obj, split_by, npcs, dims)
#' @keywords internal
.seurat_prepare_split_pcs <- function(obj, npcs) {
  split_by <- obj$Code
  min_layer_cells <- min(as.integer(table(split_by)))
  npcs <- .stability_cap_pcs(npcs, min_layer_cells)
  dims <- seq_len(npcs)
  obj[["RNA"]] <- split(obj[["RNA"]], f = split_by)
  list(obj = obj, split_by = split_by, npcs = npcs, dims = dims)
}

#' Run normalization, PCA, and IntegrateLayers at npcs without clustering.
#' @keywords internal
.seurat_integrate_layers_at_pcs <- function(obj, config, npcs) {
  prep <- .seurat_prepare_split_pcs(obj, npcs)
  obj <- prep$obj
  npcs <- prep$npcs
  dims <- prep$dims
  integrate_fn <- .get_integrate_layers_fn(config$integrate_layers_method)

  if (config$normalization_method == "SCT") {
    obj <- .sctransform_merged_split_rna(obj)
    obj <- Seurat::RunPCA(obj, assay = "SCT", npcs = npcs, verbose = FALSE)
  } else {
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, verbose = FALSE)
    obj <- Seurat::RunPCA(obj, npcs = npcs, verbose = FALSE)
  }
  # Not through do.call(): that puts the whole object into the call, and with SCT Seurat turns the calls
  # into text, which takes minutes to hours.
  Seurat::IntegrateLayers(
    object = obj,
    method = integrate_fn,
    normalization.method = if (config$normalization_method == "SCT") "SCT" else "LogNormalize",
    orig.reduction = "pca",
    new.reduction = config$cluster_reduction,
    dims = dims,
    k.filter = 200L,
    verbose = FALSE
  )
}

#' Louvain cluster and UMAP on batch-corrected reduction after IntegrateLayers.
#' @keywords internal
.seurat_cluster_umap_on_reduction <- function(
    obj,
    config,
    npcs,
    res_int,
    cluster_name = NULL
) {
  emb_dims <- tryCatch(
    seq_len(min(
      npcs,
      ncol(Seurat::Embeddings(obj, config$cluster_reduction))
    )),
    error = function(e) seq_len(npcs)
  )
  obj <- Seurat::FindNeighbors(
    obj,
    reduction = config$cluster_reduction,
    dims = emb_dims,
    verbose = FALSE
  )
  if (is.null(cluster_name)) {
    cluster_name <- .integration_cluster_column(config)
  }
  obj <- Seurat::FindClusters(
    obj,
    resolution = res_int,
    cluster.name = cluster_name,
    verbose = FALSE
  )
  obj@meta.data[[cluster_name]] <- .remap_clusters_by_size(obj@meta.data[[cluster_name]])
  obj <- Seurat::RunUMAP(
    obj,
    reduction = config$cluster_reduction,
    dims = emb_dims,
    reduction.name = config$umap_reduction,
    verbose = FALSE
  )
  list(obj = obj, int_clust_lab = cluster_name, emb_dims = emb_dims)
}

#' Stability sweep path: full IntegrateLayers + cluster at one PC/res grid point.
#' @keywords internal
.seurat_stability_integrate_cluster_at <- function(sobj_merged, config, pcs_int, res_int) {
  obj <- .seurat_integrate_layers_at_pcs(sobj_merged, config, pcs_int)
  .seurat_stability_cluster_at(obj, config, pcs_int, res_int)
}

#' Stability sweep: re-cluster an already-integrated object at one grid point.
#' @keywords internal
.seurat_stability_cluster_at <- function(obj, config, maxdim, res) {
  dims <- seq_len(as.integer(maxdim)[1])
  params_i <- paste0("PCs_1-", maxdim, ".res_", res)
  cluster_name <- .stability_sweep_cluster_name(params_i)
  obj <- Seurat::FindNeighbors(
    obj,
    reduction = config$cluster_reduction,
    dims = dims,
    verbose = FALSE
  )
  obj <- Seurat::FindClusters(
    obj,
    resolution = res,
    cluster.name = cluster_name,
    verbose = FALSE
  )
  .stability_extract_cluster_df(obj@meta.data, params_i)
}
#' Run Seurat v5 IntegrateLayers integration and attach RNA counts for pseudobulk DE.
#'
#' @param tmpobjdir Directory with per-sample .rds objects (Code.rds).
#' @param sample_metadata data.frame with Code, Condition, Sample.
#' @param outdir_int Integrated output directory.
#' @param config List from \code{resolve_integration_config()}.
#' @param workernum Not used for Seurat integration (reserved).
#' @return List with \code{sobjint}, \code{int_clust_lab}, \code{ip} NULL.
#' @keywords internal
run_seurat_integration <- function(
    tmpobjdir,
    sample_metadata,
    outdir_int,
    config,
    workernum = 1L,
    saving_algorithm = "qs2"
) {
  outdir_int_objects <- file.path(outdir_int, "data_objects")
  dir.create(outdir_int_objects, recursive = TRUE, showWarnings = FALSE)

  obj <- .seurat_merge_from_tmpobjdir(tmpobjdir, sample_metadata, saving_algorithm)
  npcs <- as.integer(config$pcs_int)[1]
  obj <- .seurat_integrate_layers_at_pcs(obj, config, npcs)
  clust <- .seurat_cluster_umap_on_reduction(
    obj,
    config,
    npcs,
    config$res_int
  )
  obj <- clust$obj
  int_clust_lab <- clust$int_clust_lab

  if (requireNamespace("SeuratObject", quietly = TRUE) && "RNA" %in% Seurat::Assays(obj)) {
    obj <- .join_assay_layers_if_needed(obj, "RNA")
  }

  sobjint <- obj
  rm(obj)
  invisible(gc(full = TRUE, reset = FALSE, verbose = FALSE))

  concat_stem <- file.path(outdir_int_objects, ".concatmatrix")
  if (file.exists(paste0(concat_stem, ".rds")) || file.exists(paste0(concat_stem, ".qs2"))) {
    sobjint <- .append_concat_rna_assay(
      sobjint,
      outdir_int_objects,
      sample_metadata,
      saving_algorithm = saving_algorithm
    )
  }

  sobjint <- .finalize_sobjint_clusters(sobjint, config, int_clust_lab)
  sobjint <- .apply_sample_metadata(sobjint, sample_metadata)

  list(
    sobjint = sobjint,
    int_clust_lab = int_clust_lab,
    ip = NULL,
    refscore = NULL,
    selected_risc_reference = NULL,
    risc_reference_selection = NULL,
    risc_reference_mode = NULL
  )
}
