# Pipeline resume: fingerprints, markers, and durable stage caches
# Layout under {outdir}/.scdapp_resume/

.resume_root <- function(outdir) {
  file.path(outdir, ".scdapp_resume")
}

.resume_marker_path <- function(outdir, stage) {
  file.path(.resume_root(outdir), paste0(stage, ".ok"))
}

.resume_fingerprint_path <- function(outdir, saving_algorithm = "qs2") {
  scdapp_object_path(
    file.path(.resume_root(outdir), "fingerprints"),
    saving_algorithm
  )
}

.resume_samples_dir <- function(outdir) {
  file.path(.resume_root(outdir), "samples")
}

.resume_qc_report_path <- function(outdir, saving_algorithm = "qs2") {
  scdapp_object_path(
    file.path(.resume_root(outdir), "qc_report_state"),
    saving_algorithm
  )
}

.resume_stages <- c("samples", "stability", "integration")

# Raise this when a change alters what a saved stage holds, so that stages saved before it are made again.
# 2: cell ids of the RISC sweep, clusters of inputs with a Cluster column, default assay of hashed inputs.
# 3: cells are named <Code>_<barcode>, and the sweep keeps the clusters and embeddings of the full data.
.resume_cache_version <- 3L

.resume_downstream_stages <- function(stage) {
  idx <- match(stage, .resume_stages)
  if (is.na(idx)) {
    stop("Unknown resume stage: ", stage, call. = FALSE)
  }
  .resume_stages[seq.int(idx, length(.resume_stages))]
}

#' Canonical digest of a named list for fingerprinting.
#' @keywords internal
.resume_digest <- function(x) {
  payload <- .resume_canonicalize(x)
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(payload, algo = "xxhash64"))
  }
  raw <- serialize(payload, connection = NULL, xdr = TRUE)
  # Stable enough fallback without Suggests packages
  sprintf(
    "s%x_l%d",
    sum(as.numeric(raw)) %% (2^31 - 1),
    length(raw)
  )
}

#' @keywords internal
.resume_canonicalize <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  if (is.data.frame(x)) {
    x <- as.list(x)
  }
  if (is.list(x) && !is.data.frame(x)) {
    nms <- names(x)
    if (is.null(nms)) {
      return(lapply(x, .resume_canonicalize))
    }
    nms <- sort(nms)
    out <- lapply(nms, function(nm) .resume_canonicalize(x[[nm]]))
    names(out) <- nms
    return(out)
  }
  if (is.factor(x)) {
    return(as.character(x))
  }
  if (is.atomic(x)) {
    if (is.numeric(x)) {
      return(as.numeric(x))
    }
    return(as.character(x))
  }
  as.character(x)
}

# A hash of the cells and their counts. Saved clusterings and integrations are only used for the same cells.
# mdlist: a list of cell metadata, such as one data frame per sample.
.resume_cells_key <- function(mdlist) {
  .resume_digest(lapply(unname(mdlist), function(md) list(cells = rownames(md), counts = md$nCount_RNA)))
}

# Size and a hash of the first and last megabyte of each input file, to notice new data at the same path.
# The date is left out, because copying a file or refreshing it on a cluster changes it.
.resume_files_key <- function(files) {
  piece <- tempfile()
  on.exit(unlink(piece))
  vapply(unname(files), function(f) {
    size <- file.size(f)
    con <- file(f, "rb", raw = FALSE)
    ends <- readBin(con, "raw", 1e6)
    if (size > 1e6) {
      seek(con, max(1e6, size - 1e6))
      ends <- c(ends, readBin(con, "raw", 1e6))
    }
    close(con)
    writeBin(ends, piece)
    paste(format(size, scientific = FALSE), tools::md5sum(piece))
  }, character(1))
}

#' Sample metadata columns used in fingerprints.
#' @keywords internal
.resume_sample_key <- function(sample_metadata) {
  need <- c("Sample", "Code", "Condition")
  miss <- setdiff(need, colnames(sample_metadata))
  if (length(miss)) {
    stop(
      "sample_metadata missing columns for resume fingerprint: ",
      paste(miss, collapse = ", "),
      call. = FALSE
    )
  }
  df <- sample_metadata[, need, drop = FALSE]
  df[order(as.character(df$Code)), , drop = FALSE]
}

#' @keywords internal
.resume_fingerprint_samples <- function(
    sample_metadata,
    datadir,
    input_seurat_obj,
    min_num_UMI,
    min_num_Feature,
    max_perc_mito,
    max_perc_hemoglobin,
    autofilter_complexity,
    autofilter_mito,
    autofilter_nUMI,
    autofilter_medianabsolutedev_threshold,
    autofilter_loess_negative_residual_threshold,
    doubletFinder,
    cluster_unfiltered,
    pcs_indi,
    res_indi,
    use_labeltransfer,
    refdatapath = NULL,
    m_reference = NULL,
    input_files = NULL
) {
  .resume_digest(list(
    stage = "samples",
    cache_version = .resume_cache_version,
    input_files = if (is.null(input_files)) NA_character_ else .resume_files_key(input_files),
    samples = .resume_sample_key(sample_metadata),
    datadir = as.character(datadir),
    input_seurat_obj = isTRUE(input_seurat_obj),
    min_num_UMI = min_num_UMI,
    min_num_Feature = min_num_Feature,
    max_perc_mito = max_perc_mito,
    max_perc_hemoglobin = max_perc_hemoglobin,
    autofilter_complexity = autofilter_complexity,
    autofilter_mito = autofilter_mito,
    autofilter_nUMI = autofilter_nUMI,
    autofilter_medianabsolutedev_threshold = autofilter_medianabsolutedev_threshold,
    autofilter_loess_negative_residual_threshold = autofilter_loess_negative_residual_threshold,
    doubletFinder = isTRUE(doubletFinder),
    cluster_unfiltered = isTRUE(cluster_unfiltered),
    pcs_indi = pcs_indi,
    res_indi = res_indi,
    use_labeltransfer = isTRUE(use_labeltransfer),
    refdatapath = if (isTRUE(use_labeltransfer)) as.character(refdatapath) else NA_character_,
    m_reference = if (isTRUE(use_labeltransfer)) as.character(m_reference) else NA_character_
  ))
}

#' Attach the autoV2 product-rule key to a resume fingerprint.
#'
#' Older lexicographic autoV2 caches then miss. Manual and legacy
#' \code{"auto"} fingerprints are left unchanged.
#'
#' @keywords internal
.resume_fingerprint_with_autov2_rule <- function(payload, risc_reference) {
  if (identical(.parse_risc_reference_arg(risc_reference)$mode, "autoV2")) {
    payload$risc_autov2_rule <- "product"
  }
  payload
}

#' @keywords internal
.resume_fingerprint_stability <- function(
    sample_metadata,
    integration_method,
    pcs_int,
    res_int,
    stability_numreps,
    stability_sweep_maxPCs,
    stability_sweep_res,
    stability_propcells.perrep,
    risc_reference,
    RISC_louvain_neighbors,
    input_seurat_obj,
    stability_outdir = NULL,
    cells = NULL
) {
  .resume_digest(.resume_fingerprint_with_autov2_rule(list(
    stage = "stability",
    cache_version = .resume_cache_version,
    cells = if (is.null(cells)) NA_character_ else cells,
    samples = .resume_sample_key(sample_metadata),
    integration_method = as.character(integration_method),
    pcs_int = as.character(pcs_int),
    res_int = as.character(res_int),
    stability_numreps = as.integer(stability_numreps)[1],
    stability_sweep_maxPCs = as.numeric(stability_sweep_maxPCs),
    stability_sweep_res = as.numeric(stability_sweep_res),
    stability_propcells.perrep = as.numeric(stability_propcells.perrep)[1],
    risc_reference = .risc_reference_fingerprint_value(risc_reference),
    RISC_louvain_neighbors = as.integer(RISC_louvain_neighbors)[1],
    input_seurat_obj = isTRUE(input_seurat_obj),
    stability_outdir = if (is.null(stability_outdir)) NA_character_ else as.character(stability_outdir)
  ), risc_reference))
}

#' @keywords internal
.resume_fingerprint_integration <- function(
    sample_metadata,
    integration_method,
    pcs_int,
    res_int,
    risc_reference,
    RISC_louvain_neighbors,
    input_seurat_obj,
    cells = NULL
) {
  .resume_digest(.resume_fingerprint_with_autov2_rule(list(
    stage = "integration",
    cache_version = .resume_cache_version,
    cells = if (is.null(cells)) NA_character_ else cells,
    samples = .resume_sample_key(sample_metadata),
    integration_method = as.character(integration_method),
    pcs_int = as.integer(pcs_int)[1],
    res_int = as.numeric(res_int)[1],
    risc_reference = .risc_reference_fingerprint_value(risc_reference),
    RISC_louvain_neighbors = as.integer(RISC_louvain_neighbors)[1],
    input_seurat_obj = isTRUE(input_seurat_obj)
  ), risc_reference))
}

#' @keywords internal
.resume_read_fingerprints <- function(outdir, saving_algorithm = "qs2") {
  fp <- .resume_fingerprint_path(outdir, saving_algorithm)
  if (!file.exists(fp)) {
    return(list())
  }
  tryCatch(read_scdapp_object(fp), error = function(e) list())
}

#' @keywords internal
.resume_write_fingerprints <- function(outdir, fingerprints, saving_algorithm = "qs2") {
  dir.create(.resume_root(outdir), recursive = TRUE, showWarnings = FALSE)
  write_scdapp_object(
    fingerprints,
    .resume_fingerprint_path(outdir, saving_algorithm),
    saving_algorithm = saving_algorithm,
    nthreads = 1L
  )
}

#' Clear success markers from a stage through integration.
#' @keywords internal
.resume_invalidate_from <- function(outdir, stage, saving_algorithm = "qs2") {
  for (st in .resume_downstream_stages(stage)) {
    mk <- .resume_marker_path(outdir, st)
    if (file.exists(mk)) {
      unlink(mk)
    }
  }
  fps <- .resume_read_fingerprints(outdir, saving_algorithm)
  for (st in .resume_downstream_stages(stage)) {
    fps[[st]] <- NULL
  }
  .resume_write_fingerprints(outdir, fps, saving_algorithm)
  invisible(TRUE)
}

#' @keywords internal
.resume_mark_ok <- function(outdir, stage, fingerprint, saving_algorithm = "qs2") {
  dir.create(.resume_root(outdir), recursive = TRUE, showWarnings = FALSE)
  mk <- .resume_marker_path(outdir, stage)
  writeLines(fingerprint, mk)
  fps <- .resume_read_fingerprints(outdir, saving_algorithm)
  fps[[stage]] <- fingerprint
  fps[["made_with"]][[stage]] <- as.character(utils::packageVersion("scDAPP"))
  .resume_write_fingerprints(outdir, fps, saving_algorithm)
  invisible(TRUE)
}

#' Required stability CSV basenames for a completed sweep.
#' @keywords internal
.resume_stability_csv_names <- function() {
  c(
    "perparam_meanscores.csv",
    "perbootstrap_perparam_scores.csv",
    "perclust_jaccard_mean_acrossbootstraps.csv"
  )
}

#' @keywords internal
.resume_stability_csvs_ok <- function(stability_outdir) {
  if (is.null(stability_outdir) || !dir.exists(stability_outdir)) {
    return(FALSE)
  }
  files <- file.path(stability_outdir, .resume_stability_csv_names())
  all(file.exists(files)) && any(.has_stability_reference(stability_outdir, "qs2"), .has_stability_reference(stability_outdir, "RDS"))
}

#' @keywords internal
.resume_samples_artifacts_ok <- function(outdir, sample_codes, saving_algorithm = "qs2") {
  sdir <- .resume_samples_dir(outdir)
  if (!dir.exists(sdir)) {
    return(FALSE)
  }
  if (!file.exists(.resume_qc_report_path(outdir, saving_algorithm))) {
    return(FALSE)
  }
  all(file.exists(.object_files(sdir, sample_codes, saving_algorithm)))
}

#' @keywords internal
.resume_integration_artifacts_ok <- function(
    outdir_int,
    engine = "RISC",
    saving_algorithm = "qs2"
) {
  objdir <- file.path(outdir_int, "data_objects")
  seu <- scdapp_object_path(file.path(objdir, "Seurat-object_integrated"), saving_algorithm)
  if (!file.exists(seu)) {
    return(FALSE)
  }
  if (identical(engine, "RISC")) {
    risc <- scdapp_object_path(file.path(objdir, "RISC-object_integrated"), saving_algorithm)
    if (!file.exists(risc)) {
      return(FALSE)
    }
  }
  meta <- scdapp_object_path(file.path(objdir, "integration_meta"), saving_algorithm)
  file.exists(meta)
}

#' Whether a stage can be loaded from cache.
#' @keywords internal
.resume_can_load <- function(
    stage,
    outdir,
    fingerprint,
    sample_codes = NULL,
    stability_outdir = NULL,
    outdir_int = NULL,
    engine = "RISC",
    saving_algorithm = "qs2"
) {
  mk <- .resume_marker_path(outdir, stage)
  if (!file.exists(mk)) {
    return(FALSE)
  }
  saved <- tryCatch(readLines(mk, warn = FALSE)[1], error = function(e) NA_character_)
  if (is.na(saved) || !identical(saved, fingerprint)) {
    return(FALSE)
  }
  fps <- .resume_read_fingerprints(outdir, saving_algorithm)
  if (!identical(fps[[stage]], fingerprint)) {
    return(FALSE)
  }
  made_with <- fps[["made_with"]][[stage]]
  now <- as.character(utils::packageVersion("scDAPP"))
  if (!is.null(made_with) && !identical(made_with, now)) {
    message("Pipeline resume: the saved ", stage, " stage was made with scDAPP ", made_with, ", and this is ", now, ".")
  }
  if (identical(stage, "samples")) {
    return(.resume_samples_artifacts_ok(outdir, sample_codes, saving_algorithm))
  }
  if (identical(stage, "stability")) {
    return(.resume_stability_csvs_ok(stability_outdir))
  }
  if (identical(stage, "integration")) {
    return(.resume_integration_artifacts_ok(
      outdir_int,
      engine = engine,
      saving_algorithm = saving_algorithm
    ))
  }
  FALSE
}

#' Keep the per-sample Seurat objects and the filtering results, and mark the samples stage as done.
#' @param sample_files Files of the processed samples, named with their Codes. They are moved.
#' @return The new files.
#' @keywords internal
.resume_save_samples <- function(
    outdir,
    sample_files,
    aflist,
    mdlist,
    fingerprint,
    saving_algorithm = "qs2",
    nthreads = 1L
) {
  sdir <- .resume_samples_dir(outdir)
  dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
  saved <- .object_files(sdir, names(sample_files), saving_algorithm)
  # Moved, not written again. That fails between two disks, so then they are copied.
  for (code in names(sample_files)) {
    if (!suppressWarnings(file.rename(sample_files[[code]], saved[[code]]))) {
      if (!file.copy(sample_files[[code]], saved[[code]], overwrite = TRUE)) {
        stop("Could not save the processed sample ", code, " in ", sdir, ".", call. = FALSE)
      }
      unlink(sample_files[[code]])
    }
  }
  write_scdapp_object(
    list(aflist = aflist, mdlist = mdlist),
    .resume_qc_report_path(outdir, saving_algorithm),
    saving_algorithm = saving_algorithm,
    nthreads = nthreads
  )
  .resume_invalidate_from(outdir, "stability", saving_algorithm)
  .resume_mark_ok(outdir, "samples", fingerprint, saving_algorithm)
  message("Pipeline resume: saved samples cache under ", .resume_root(outdir))
  saved
}

# The filtering results of the samples, without the Seurat objects.
.resume_load_qc <- function(outdir, saving_algorithm = "qs2", nthreads = 1L) {
  read_scdapp_object(.resume_qc_report_path(outdir, saving_algorithm), nthreads = nthreads)
}

#' Rebuild auto_selection from a completed stability_outdir.
#'
#' The cutoffs are not part of the fingerprint of the sweep, so they can be
#' changed without another one.
#' @keywords internal
.resume_load_stability_auto_selection <- function(
    stability_outdir,
    stability_cutoffs = c(0.6, 0.75, 0.9),
    stability_main_cutoff = 0.75
) {
  tables <- .load_stability_tables(stability_dir = stability_outdir)
  picks <- .stability_picks(
    tables$perparam_meanscores, tables$perclust_jaccard_mean_acrossbootstraps, stability_cutoffs, stability_main_cutoff
  )
  .write_stability_picks(picks, stability_outdir)
  main <- .main_pick(picks)
  sel <- .risc_reference_selection_read(stability_outdir)
  list(
    pcs_int = main$pcs_int,
    res_int = main$res_int,
    picks = picks,
    selected_params_i = main$params_i,
    sweep_dir = stability_outdir,
    stability = tables,
    selected_risc_reference = if (!is.null(sel)) sel$selected_code else NULL,
    risc_reference_selection = sel
  )
}

#' Copy resume sample RDS into tmpobjdir for update_indi_objects / Seurat int.
#' @keywords internal
.resume_restore_tmpobjdir <- function(
    outdir,
    tmpobjdir,
    sample_codes,
    saving_algorithm = "qs2"
) {
  sdir <- .resume_samples_dir(outdir)
  dir.create(tmpobjdir, recursive = TRUE, showWarnings = FALSE)
  for (code in sample_codes) {
    src <- scdapp_object_path(file.path(sdir, code), saving_algorithm)
    dst <- scdapp_object_path(file.path(tmpobjdir, code), saving_algorithm)
    if (!file.exists(src)) {
      stop("Missing resume sample object: ", src, call. = FALSE)
    }
    file.copy(src, dst, overwrite = TRUE)
  }
  invisible(tmpobjdir)
}
