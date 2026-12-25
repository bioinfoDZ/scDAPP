# HTML reports of comparative_module() and subset_module(). They are made of the same sections as the
# main report (inst/rmd/*_section.Rmd), which read the objects below by name.

# results: from .run_comparative_stack(). reduction: the UMAP to draw.
# cluster_word: what the groups are called in the text, where the main report says "integrated cluster".
.module_report_data <- function(obj, sample_metadata, comps, grouping_variable, reduction, cfg,
                                Pseudobulk_mode, DE_test, results, outdir, cluster_word, cutoffs) {
  Pseudobulk_mode <- isTRUE(Pseudobulk_mode)
  resolved <- .resolve_comparisons(comps, sample_metadata, Pseudobulk_mode)
  colors <- .metadata_colors(resolved$sample_metadata, obj@misc$scDAPP_colors)
  thresholds <- cutoffs[c("padj", "lfc", "min_pct")]
  umap_plots <- tryCatch(.umap_plots(obj, grouping_variable, reduction, colors), error = function(e) {
    .warn("The report has no UMAPs: ", conditionMessage(e), call. = FALSE)
    NULL
  })
  list(
    cluster_word = cluster_word,
    n_cells = ncol(obj),
    n_samples = nrow(resolved$sample_metadata),
    int_fig = .report_fig_sizes(obj@meta.data, .group_levels(obj@meta.data[[grouping_variable]])),
    Pseudobulk_mode = Pseudobulk_mode,
    sample_metadata = resolved$sample_metadata,
    metadata_colors = colors,
    comps = resolved$comps,
    comparisons = resolved$rows,
    comparison_table = .comparison_table(resolved),
    umap_plots = umap_plots,
    composition_results = results$composition$composition_results,
    composition_plots = results$composition$composition_plots,
    globalcomposition = results$composition$globalcomposition,
    run_MILO = !is.null(results$milo),
    milo_res = results$milo,
    milo_error = NULL,
    milo_spatial_fdr = results$milo$run_info$spatial_fdr,
    de_results = results$de_results,
    de_th = thresholds,
    de_min_cells = cutoffs$min_cells,
    de_test_phrase = .de_test_phrase(DE_test, Pseudobulk_mode),
    de_plot_assay = cfg$de_wilcox_assay,
    DEplots_comps = .de_report_plots(
      obj, results$de_results, resolved, grouping_variable,
      cluster_prefix = FALSE, assay = cfg$de_wilcox_assay, slot = cfg$de_wilcox_slot,
      Pseudobulk_mode = Pseudobulk_mode, thresholds = thresholds, colors = colors, outdir_int = outdir
    ),
    pathway_results = results$pathways$pathway_results,
    ora_results = results$ora,
    not_run = c(
      if (is.null(results$milo)) "Milo",
      if (is.null(results$pathways)) "pathway analysis",
      if (is.null(results$ora)) "ORA"
    )
  )
}

# The objects of the stability section, from the tables that the sweep saved.
.module_stability_data <- function(stability_dir, selected_params_i, method, pcs_int, res_int, numreps,
                                   propcells, pcs_auto, res_auto, risc_reference = NULL, note = "") {
  stab_mod <- integration_stability_plots_module(
    stability_dir = stability_dir, selected_params_i = selected_params_i, label_top_k = 10L, save = FALSE
  )
  tested <- lapply(.load_stability_tables(stability_dir = stability_dir)$perparam_meanscores$params_i, .parse_stability_param_id)
  list(
    stab_mod = stab_mod,
    stab_dims = stab_mod$plot_dims,
    int_config = resolve_integration_config(method),
    int_auto_selection = list(pcs_int = pcs_int, res_int = res_int, sweep_dir = stability_dir),
    selected_risc_reference = risc_reference,
    stability_numreps = numreps,
    stability_propcells.perrep = propcells,
    stability_sweep_maxPCs = vapply(tested, `[[`, 1L, "pcs_int"),
    stability_sweep_res = vapply(tested, `[[`, 1, "res_int"),
    .pcs_int_auto = pcs_auto,
    .res_int_auto = res_auto,
    stability_note = note
  )
}

# Returns the path of the HTML file. The results took much longer than the report, so a problem in the
# report is a warning, and the caller still gets its results. `data` is a promise: it is first used
# inside tryCatch(), so this also covers problems while the plots are made.
.render_module_report <- function(name, data, outdir, verbose) {
  if (verbose) message("Making the HTML report")
  parts <- file.path(outdir, ".knit")
  on.exit(unlink(parts, recursive = TRUE))
  tryCatch({
    rmarkdown::render(
      input = system.file("rmd", paste0(name, ".Rmd"), package = "scDAPP", mustWork = TRUE),
      output_file = paste0(name, ".html"),
      output_dir = outdir,
      intermediates_dir = parts,
      envir = list2env(data, new.env(parent = globalenv())),
      quiet = !isTRUE(verbose)
    )
    file.path(outdir, paste0(name, ".html"))
  }, error = function(e) {
    .warn("The HTML report could not be made: ", conditionMessage(e), ". The results are returned and saved in ", outdir, ".", call. = FALSE)
    NULL
  })
}
