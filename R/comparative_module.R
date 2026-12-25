# Run composition, DE, pathways, optional ORA, and optional Milo.
# Shared by comparative_module() and subset_module().
# cluster_word: what the groups are called in the report, such as "subset cluster".
# cutoffs: from .module_cutoffs().

.run_comparative_stack <- function(
    obj,
    sample_metadata,
    comps,
    outdir,
    grouping_variable,
    cluster_word,
    cfg,
    Pseudobulk_mode,
    DE_test = NULL,
    cutoffs = .module_cutoffs(Pseudobulk_mode),
    species = "Homo sapiens",
    run_pathways = TRUE,
    run_ora = FALSE,
    run_milo = FALSE,
    milo_d = NULL,
    workernum = 1L,
    verbose = TRUE,
    saving_algorithm = "qs2",
    write_separate_tables = TRUE
) {
  if (verbose) message("Composition")
  comp_test <- if (isTRUE(Pseudobulk_mode)) "propeller" else "chisq"
  composition <- compositional_analysis_module(
    sobjint = obj,
    comps = comps,
    sample_metadata = sample_metadata,
    outdir_int = outdir,
    grouping_variable = grouping_variable,
    compositional_test = comp_test,
    write_separate_tables = write_separate_tables
  )

  if (verbose) message("Differential expression")
  if (isTRUE(Pseudobulk_mode)) {
    de_assay <- cfg$de_pseudobulk_assay
    de_slot <- cfg$de_pseudobulk_slot
  } else {
    de_assay <- cfg$de_wilcox_assay
    de_slot <- cfg$de_wilcox_slot
  }
  de_results <- de_across_conditions_module(
    sobjint = obj,
    sample_metadata = sample_metadata,
    comps = comps,
    grouping_variable = grouping_variable,
    Pseudobulk_mode = Pseudobulk_mode,
    DE_test = if (!is.null(DE_test)) DE_test else if (isTRUE(Pseudobulk_mode)) "EdgeR-LRT" else "wilcox",
    outdir_int = outdir,
    assay = de_assay,
    slot = de_slot,
    cluster_prefix = FALSE,
    crossconditionDE_padj_thres = cutoffs$padj,
    crossconditionDE_lfc_thres = cutoffs$lfc,
    crossconditionDE_min.pct = cutoffs$min_pct,
    workernum = workernum,
    crossconditionDE_min.cells = cutoffs$min_cells,
    write_separate_tables = write_separate_tables
  )

  pathways <- NULL
  if (isTRUE(run_pathways)) {
    if (is.null(species) || !nzchar(as.character(species)[1])) {
      stop("species is required when run_pathways = TRUE.", call. = FALSE)
    }
    if (!is.data.frame(de_results) || !nrow(de_results)) {
      .warn("Skipping pathways because DE returned no genes.", call. = FALSE)
    } else {
      if (verbose) message("Pathways")
      pathway_sets <- preppathways_pathwayanalysis_crosscondition_module(
        species = species,
        outdir_int = outdir,
        nthreads = workernum,
        saving_algorithm = saving_algorithm
      )
      pathways <- pathwayanalysis_crosscondition_module(
        de_results = de_results,
        pathways = pathway_sets,
        sample_metadata = sample_metadata,
        comps = comps,
        pathway_padj_thres = cutoffs$pathway_padj,
        workernum = workernum,
        outdir_int = outdir,
        saving_algorithm = saving_algorithm,
        nthreads = workernum,
        write_separate_tables = write_separate_tables
      )
    }
  }

  ora <- NULL
  if (isTRUE(run_ora)) {
    if (is.null(pathways) && isTRUE(run_pathways)) {
      .warn("Skipping ORA because pathway preparation did not run.", call. = FALSE)
    } else {
      if (verbose) message("ORA")
      if (!exists("pathway_sets", inherits = FALSE)) {
        pathway_sets <- preppathways_pathwayanalysis_crosscondition_module(
          species = species,
          outdir_int = outdir,
          nthreads = workernum,
          saving_algorithm = saving_algorithm
        )
      }
      ora <- ORA_crosscondition_module(
        de_results = de_results,
        pathways = pathway_sets,
        sample_metadata = sample_metadata,
        comps = comps,
        crossconditionDE_padj_thres = cutoffs$padj,
        crossconditionDE_lfc_thres = cutoffs$lfc,
        crossconditionDE_min.pct = cutoffs$min_pct,
        pathway_padj_thres = cutoffs$pathway_padj,
        workernum = workernum,
        outdir_int = outdir,
        saving_algorithm = saving_algorithm,
        write_separate_tables = write_separate_tables
      )
    }
  }

  milo <- NULL
  if (isTRUE(run_milo)) {
    if (verbose) message("Milo")
    milo <- milo_neighbourhood_da_module(
      sobjint = obj,
      comps = comps,
      sample_metadata = sample_metadata,
      outdir_int = outdir,
      grouping_variable = grouping_variable,
      cluster_reduction = cfg$cluster_reduction,
      umap_reduction = cfg$umap_reduction,
      d = milo_d,
      group_label = sub("^(.)", "\\U\\1", cluster_word, perl = TRUE)
    )
  }

  list(
    composition = composition,
    de_results = de_results,
    pathways = pathways,
    ora = ora,
    milo = milo
  )
}

# The cutoffs of a module, with the defaults of the mode for those that are NULL.
.module_cutoffs <- function(Pseudobulk_mode, padj = NULL, lfc = NULL, min_pct = NULL, min_cells = 10L, pathway_padj = 0.1) {
  c(
    crosscondition_de_threshold_defaults(Pseudobulk_mode, padj = padj, lfc = lfc, min_pct = min_pct),
    list(min_cells = min_cells, pathway_padj = pathway_padj)
  )
}

# Number of PCs that the clusters of an object were made with, for Milo: as recorded by subset_module() or the
# pipeline. For older objects it is in the name of the cluster column, such as RISC_Louvain_npc30_res0.5.
# NA if it is not known.
.integration_pcs <- function(obj) {
  recorded <- c(obj@misc$scDAPP$subset_module$pcs_int, obj@misc$scDAPP$pcs_int)
  if (length(recorded)) return(as.integer(recorded[1]))
  columns <- grep("^(RISC_Louvain|Integrated_.*)_npc[0-9]+_res[0-9.]+$", colnames(obj@meta.data), value = TRUE)
  pcs <- unique(as.integer(sub("^.*_npc([0-9]+)_res.*$", "\\1", columns)))
  if (length(pcs) == 1L) pcs else NA_integer_
}

#' Compare conditions within an existing grouping
#'
#' Run composition, differential expression, pathway GSEA, and optional Milo on
#' an integrated Seurat object, without subsetting or reclustering. Cells are
#' stratified by \code{grouping_variable}, for example a metadata column of
#' called cell types.
#'
#' Composition uses propeller when \code{Pseudobulk_mode} is \code{TRUE} and a
#' chi-square test otherwise. Differential expression uses \code{DE_test}.
#' Pathway GSEA runs by default. Milo runs when pseudobulk mode is on. ORA runs
#' only when \code{run_ora = TRUE}. An HTML report is written to \code{outdir}
#' unless \code{render_html = FALSE}.
#'
#' Assay, slot, and Milo reductions follow the parent integration method, read
#' from \code{sobjint@misc$scDAPP$integration_method} unless
#' \code{integration_method} is passed. Milo uses the PCs that the clusters of the
#' object were made with, see \code{pcs_int}. When \code{grouping_variable} has the
#' clusters of one of the \code{stability_cutoffs} of the pipeline, Milo and the
#' report use the embedding and UMAP of those clusters.
#'
#' @param sobjint Integrated Seurat object.
#' @param sample_metadata Sample table. \code{Code} and \code{Condition} are
#'   used when present. Otherwise \code{sample_column} and \code{condition_column}
#'   are copied onto those names.
#' @param comps Comparison table. See \code{preflight_comparisons()}.
#' @param outdir Output directory for the comparative run and HTML report.
#' @param grouping_variable Metadata column that defines the groups, such as
#'   called cell types. Results are computed within each level of this column.
#'   Cells without a value are left out.
#' @param sample_column Sample id column on the object. Default \code{"Code"}.
#' @param condition_column Condition column on the object. Default \code{"Condition"}.
#' @param integration_method Parent integration method. Default reads
#'   \code{sobjint@misc$scDAPP$integration_method}.
#' @param Pseudobulk_mode If \code{TRUE}, composition uses propeller, DE uses a
#'   pseudobulk test on \code{RNA}/\code{counts}, and Milo runs. If \code{FALSE},
#'   composition is a chi-square test and DE is a single-cell test on the
#'   integration method's normalized assay.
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
#' @param crossconditionDE_min.cells Pseudobulk only: a sample is used in a group
#'   of cells if it has at least this many of them. Default 10.
#' @param pathway_padj_thres Adjusted P value cutoff for GSEA and ORA. Default 0.1.
#' @param pcs_int Number of PCs for Milo. \code{NULL} uses the number that the
#'   clusters of the object were made with. The pipeline records it in
#'   \code{sobjint@misc$scDAPP}, and in older objects it is part of the name of
#'   the cluster column.
#' @param workernum Workers for DE and pathways.
#' @param render_html Write \code{comparative_module_report.html} in \code{outdir}. It has the
#'   sections of the main pipeline report for the analyses that were run. If the
#'   report cannot be made, a warning is given and the results are still returned.
#' @param verbose Print progress.
#' @param saving_algorithm \code{"qs2"} or \code{"rds"}.
#' @param write_separate_tables Also write the results in separate files, one per
#'   comparison and group of cells, with the file names and columns of scDAPP
#'   v1.3.1. The joined tables, which are always written, have all of it. The
#'   separate files are kept for scripts made for v1.3.1. Most users can set this
#'   to \code{FALSE}.
#' @return List with the object used, \code{grouping_variable}, comparative
#'   module results, the HTML path, and \code{outdir}.
#' @export
comparative_module <- function(
    sobjint,
    sample_metadata,
    comps,
    outdir,
    grouping_variable,
    sample_column = "Code",
    condition_column = "Condition",
    integration_method = NULL,
    Pseudobulk_mode = TRUE,
    species = "Homo sapiens",
    run_pathways = TRUE,
    run_ora = FALSE,
    run_milo = NULL,
    DE_test = NULL,
    workernum = 1L,
    render_html = TRUE,
    verbose = TRUE,
    saving_algorithm = "qs2",
    crossconditionDE_padj_thres = NULL,
    crossconditionDE_lfc_thres = NULL,
    crossconditionDE_min.pct = NULL,
    crossconditionDE_min.cells = 10L,
    pathway_padj_thres = 0.1,
    pcs_int = NULL,
    write_separate_tables = TRUE
) {
  .start_warning_log()
  if (missing(sobjint)) stop("Provide an integrated Seurat object.", call. = FALSE)
  if (missing(outdir) || !nzchar(as.character(outdir)[1])) {
    stop("Provide outdir.", call. = FALSE)
  }
  if (missing(grouping_variable)) {
    stop(
      "Provide grouping_variable, a metadata column such as called cell types.",
      call. = FALSE
    )
  }
  grouping_variable <- as.character(grouping_variable)[1]
  if (!nzchar(grouping_variable)) {
    stop(
      "Provide grouping_variable, a metadata column such as called cell types.",
      call. = FALSE
    )
  }

  saving_algorithm <- normalize_saving_algorithm(saving_algorithm)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  outdir <- normalizePath(outdir)
  workernum <- as.integer(workernum)[1]
  if (is.na(workernum) || workernum < 1L) workernum <- 1L

  method <- .subset_parent_method(sobjint, integration_method)

  sample_metadata <- .subset_standardize_sample_metadata(
    sample_metadata, sample_column, condition_column
  )
  obj <- .subset_standardize_object_metadata(sobjint, sample_column, condition_column)
  if (!grouping_variable %in% colnames(obj@meta.data)) {
    stop("grouping_variable not in metadata: ", grouping_variable, call. = FALSE)
  }
  group <- as.character(obj@meta.data[[grouping_variable]])
  no_group <- is.na(group) | !nzchar(group)
  if (all(no_group)) stop("No cell has a value in ", grouping_variable, ".", call. = FALSE)
  if (any(no_group)) {
    .warn(
      format(sum(no_group), big.mark = ","), " of ", format(length(no_group), big.mark = ","),
      " cells have no value in ", grouping_variable, " and are left out."
    )
    obj <- obj[, !no_group]
  }
  filtered <- .subset_filter_metadata(obj, sample_metadata)
  obj <- filtered$obj
  sample_metadata <- filtered$sample_metadata
  comps <- .subset_check_comps(sample_metadata, comps, Pseudobulk_mode)
  run_milo <- .decide_milo(run_milo, comps, sample_metadata, Pseudobulk_mode)
  cfg <- resolve_integration_config(method)
  # The clusters of another stability cutoff have their own embedding and UMAP
  pick <- .pick_of_column(obj, grouping_variable)
  if (!is.null(pick)) {
    cfg$cluster_reduction <- pick$cluster_reduction
    cfg$umap_reduction <- pick$umap_reduction
    if (is.null(pcs_int)) pcs_int <- pick$pcs_int
  }
  cutoffs <- .module_cutoffs(
    Pseudobulk_mode, crossconditionDE_padj_thres, crossconditionDE_lfc_thres, crossconditionDE_min.pct,
    crossconditionDE_min.cells, pathway_padj_thres
  )
  if (is.null(pcs_int)) pcs_int <- .integration_pcs(obj)
  if (isTRUE(run_milo) && is.na(pcs_int)) {
    .warn(
      "The object does not say how many PCs its clusters were made with, so Milo uses all ",
      ncol(Seurat::Embeddings(obj, cfg$cluster_reduction)), " dimensions of ", cfg$cluster_reduction, ". Set pcs_int to change this."
    )
  }
  if (verbose) {
    message(
      "Comparative analysis: ", ncol(obj), " cells, ",
      length(unique(as.character(obj$Code))), " samples, grouped by ",
      grouping_variable, ", method ", method
    )
  }

  comparative <- .run_comparative_stack(
    obj = obj,
    sample_metadata = sample_metadata,
    comps = comps,
    outdir = outdir,
    grouping_variable = grouping_variable,
    cluster_word = "cell group",
    cfg = cfg,
    Pseudobulk_mode = Pseudobulk_mode,
    DE_test = DE_test,
    cutoffs = cutoffs,
    species = species,
    run_pathways = run_pathways,
    run_ora = run_ora,
    run_milo = run_milo,
    milo_d = pcs_int,
    workernum = workernum,
    verbose = verbose,
    saving_algorithm = saving_algorithm,
    write_separate_tables = write_separate_tables
  )

  html_path <- NULL
  if (isTRUE(render_html)) {
    html_path <- .render_module_report("comparative_module_report", c(
      list(method = method, grouping_variable = grouping_variable),
      .module_report_data(
        obj, sample_metadata, comps, grouping_variable,
        reduction = cfg$umap_reduction, cfg = cfg, Pseudobulk_mode = Pseudobulk_mode, DE_test = DE_test,
        results = comparative, outdir = outdir, cluster_word = "cell group", cutoffs = cutoffs
      )
    ), outdir, verbose)
  }

  list(
    sobj = obj,
    grouping_variable = grouping_variable,
    composition = comparative$composition,
    de_results = comparative$de_results,
    pathways = comparative$pathways,
    ora = comparative$ora,
    milo = comparative$milo,
    html = html_path,
    outdir = outdir
  )
}
