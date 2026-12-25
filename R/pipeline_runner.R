# https://r-pkgs.org/whole-game.html

#' Test installation of pipeline packages
#'
#' Attaches dependencies via [attach_scDAPP_pipeline_libraries()] (including RISC)
#' and returns a data frame of package versions. Use
#' [attach_scDAPP_pipeline_libraries()] directly in scripts and the Rmd when you
#' only need to load libraries without printing versions.
#'
#' @return A `data.frame` with columns `pkg` and `vers`.
#' @export
#'
#' @examples
#' \dontrun{
#' scDAPP::r_package_test()
#' }
r_package_test <- function() {
  pkg_names <- .pipeline_version_check_pkgs()

  packages <- data.frame(pkg = pkg_names, stringsAsFactors = FALSE)

  packages$vers <- vapply(
    packages$pkg,
    function(pkg) {
      tryCatch(
        as.character(utils::packageVersion(pkg)),
        error = function(cond) {
          warning('package "', pkg, '" not detected!!', call. = FALSE)
          NA_character_
        }
      )
    },
    character(1)
  )

  scDAPP::attach_scDAPP_pipeline_libraries(load_risc = TRUE, quietly = TRUE)

  packages
}



#' scRNA-seq analysis, integration, and comparative DE pipeline
#'
#' This will run a pipeline of Seurat individual sample analysis, RISC integration, and comparative DE. Multiple conditions (A vs B vs C) are supported. Also, pseudobulk DE or Wilcox are available for comparative DE. Finally, there is an option to use label transfer with a reference single-cell RNAseq dataset.
#'
#' @param datadir string, path to folder containing Cellranger output folders for each sample
#' @param outdir string, path to output folder, will be created if doesn't already exist.
#'   Re-runs into the same folder may resume QC, stability auto-tuning, and integration
#'   from `{outdir}/.scdapp_resume/` when fingerprints match (see Documentation/Usage.md).
#'   Comparative DE always re-runs. Delete `.scdapp_resume/` or use a new outdir to force full recompute.
#' @param use_labeltransfer T/F, whether to use labeltransfer for cell type prediction, default = F
#' @param refdatapath string, path to a Seurat object .rds file for labe latransfer, pre-processed with `Seurat::SCTransform()`, with a column called "Celltype" in its meta.data. Ignored if `use_labeltransfer` = F.
#' @param m_reference string, path to .rds file containing output of `Seurat::FindAllMarkers` run on the reference object specified above. Ignored if `use_labeltransfer` = F
#' @param sample_metadata data frame, or path to a .csv file, containing at least two columns: "Sample", matching exactly the sample names in `datadir`, and "Condition", giving the experiment status of that sample, such as WT or KO, Case vs Control, etc. Optionally, can provide a third column "Code" giving a nickname for each sample; this is set to "Sample_Condition" for each sample if not.
#' @param comps data frame, or path to a .csv file, with columns c0 (reference), c1 (test), and optional formula, contrast, label. A blank label is filled from the row and is not used in the model. Duplicate labels stop preflight. Legacy c2 is accepted as alias for c0. Multiple comparisons are supported.
#' @param risc_reference string; RISC reference sample. Default `"autoV2"` ranks samples by the product of InPlot cluster score, Stv, and inverse mean KS after a KS outlier veto. Use `"auto"` (alias `"autoV1"`) for the legacy size-weighted cluster-variance heuristic. Set to a sample `Code` or `Sample` name to force that reference (used for both the PC/res stability sweep and the final integration). `NULL` is the same as `"autoV2"`. RISC integration only.
#' @param min_num_UMI numeric, default is 500, if no filter is desired set to -Inf
#' @param min_num_Feature numeric, default is 200, if no filter is desired set to -Inf
#' @param max_perc_mito numeric, default is 25, if no filter is desired set to Inf
#' @param max_perc_hemoglobin numeric, default is 25, if no filter is desired set to Inf
#' @param autofilter_complexity T/F, default T, whether to filter cells with lower than expected number of genes given number of UMIs
#' @param autofilter_mito T/F, default T, whether to filter cells with higher than normal mito content
#' @param autofilter_nUMI T/F, default T, whether to filter cells with lower than normal UMI content
#' @param autofilter_medianabsolutedev_threshold numeric, default is 3, threshold for median abs deviation thresholding, ie cutoffs set to `median +/- mad * threshold`
#' @param autofilter_loess_negative_residual_threshold numeric, cutoff for loess residuals applied in complexity filtering, default is -5, if you set it high (ie any higher than -2) you will probably remove many good cells.
#' @param doubletFinder T/F, default is T, whether to filter doublets with `DoubletFinder`
#' @param cluster_unfiltered logical, default FALSE. If TRUE, run SCT and Louvain clustering
#'   on the full unfiltered matrix before autofilter (for cluster-level QC diagnostics).
#' @param pcs_indi integer, default = 30; number of PCs to use in individual sample processing / clustering
#' @param res_indi numeric, default = 0.5; Louvain resolution for individual sample clustering
#' @param pcs_int integer or `"auto"`, default = 30; number of PCs for integrated clustering, or automatic selection via bootstrap cluster stability
#' @param res_int numeric or `"auto"`, default = 0.5; Louvain resolution for integrated clustering, or `"auto"` (see `auto_integration_cluster_params()`)
#' @param stability_outdir optional path for stability sweep outputs when `pcs_int` or `res_int` is `"auto"` (default: `outdir/integrated_analysis/cluster_stability`)
#' @param stability_numreps bootstrap replicates for auto tuning (default 50)
#' @param stability_sweep_maxPCs PC grid when `pcs_int = "auto"`
#' @param stability_sweep_res resolution grid when `res_int = "auto"`
#' @param stability_propcells.perrep cell fraction per bootstrap replicate (default 0.8)
#' @param stability_cutoffs numbers between 0 and 1, default `c(0.6, 0.75, 0.9)`; stability scores for auto tuning. For each, the combination of PCs and resolution with the most reproducible clusters is taken among those that reach it. The clusters of all cutoffs are in the integrated object and in the report. `NULL` takes the combination with the highest score, which usually has only a few large clusters. Cutoffs can be changed in a rerun without another sweep.
#' @param stability_main_cutoff the one of `stability_cutoffs` whose clusters are used for markers, composition, Milo, DE, pathways and ORA; default 0.75. For the clusters of another cutoff, use [comparative_module()] afterwards.
#' @param RISC_louvain_neighbors integer, default = 10; number of nearest neighbors to consider during clustering; see `RISC::scCluster()` or `scDAPP::scCluster_louvain_res()` where implementation of this is unchanged
#' @param integration_method character; sample integration backend. One of `RISC` (default), `RISC_Fast` (RISC with a vectorized embedding and OLS correction and no eigen adjustment; much faster stability sweeps, results differ from `RISC` above 10 PCs), or Seurat v5 `IntegrateLayers` methods (`CCAIntegration`, `RPCAIntegration`, `CCAIntegration_SCT`, `RPCAIntegration_SCT`, `HarmonyIntegration`). See `integration_method_choices()`.
#' @param Pseudobulk_mode T/F. Sets the cross-conditional analysis mode. TRUE uses pseudobulk EdgeR (or Dream) for DE testing and propeller for compositional analysis. FALSE uses single-cell wilcox test within Seurat for DE testing and 2-prop Z test within the `prop.test()` function for compositional analysis.
#' @param DE_test a string, default is 'EdgeR-LRT' when Pseudobulk_mode is set to True, or 'wilcox' when Pseudobulk_mode is False. Can be "EdgeR-LRT", "EdgeR-QLF", "DESeq2", or "Dream" for pseudobulk (Dream requires Bioconductor `variancePartition` and a `(1|var)` term in `comps$formula`, e.g. `~ Condition + (1|Patient)`), or any of the tests supported by the "test.use" argument in the FindMarkers function in Seurat; see `?Seurat::FindMarkers` for more. Note the Seurat "roc" test is not included, and some additional packages like DESeq2 may require installation.
#' @param crossconditionDE_padj_thres numeric, numeric; adjusted p value threshold for significant DE genes in cross condition DE; if `Pseudobulk_mode` is set to T default is 0.1; if `Pseudobulk_mode` is F default is 0.05
#' @param crossconditionDE_lfc_thres numeric, absolute value of LFC threshold for significant DE genes in cross condition DE; if `Pseudobulk_mode` is T default is 0 (no minimum LFC); if `Pseudobulk_mode` is F default is 0.25
#' @param crossconditionDE_min.pct numeric, minimum expression fraction for DEG counting and ORA (`pct.1` if up, `pct.2` if down); if `Pseudobulk_mode` is T default is 0.1; if F default is 0. Pass `NULL` to use mode defaults via `crosscondition_de_threshold_defaults()`.
#' @param crossconditionDE_min.cells integer, for pseudobulk only; a sample is used in the DE test of a cluster if it has at least this many cells there. Default is 10. With 1, every sample with cells is used.
#' @param pathway_padj_thres numeric, threshold for significant DE pathways via GSEA test; default is 0.1
#' @param species string, for example 'Homo sapiens' or 'Mus musculus', default = 'Homo sapiens'; this is for pathway analysis, see `msigdbr::msigdbr_species()`
#' @param msigdbr_cache_dir optional string, directory for cached MSigDB pathway tables prepared by `preppathways_pathwayanalysis_crosscondition_module()`. When NULL, uses `XDG_CACHE_HOME/scDAPP` if set, else `tools::R_user_dir("scDAPP", "cache")`. Falls back to a subfolder of the pipeline output directory with a warning if those locations are not writable.
#' @param workernum integer, workers for final RISC integration (`InPlot`, `scMultiIntegrate`) and Dream pseudobulk DE (`BiocParallel`), default = 1.
#' @param stability_workernum integer or NULL; parallel workers for auto stability sweep (NULL uses workernum)
#' @param run_ORA T/F, default is F. Whether to run OverRepresentation Analysis (ORA) using fisher exact tests as implemented in `clusterProfiler::enricher()`. clusterProfiler must be installed for this. Will save table outputs.
#' @param run_MILO T/F, default FALSE. When TRUE and \code{Pseudobulk_mode} is TRUE, run neighbourhood differential abundance with Milo after compositional analysis. Requires the Bioconductor package \code{miloR}. Skipped with a warning when \code{Pseudobulk_mode} is FALSE.
#' @param milo_k \code{"auto"} (default) or a positive integer. \code{"auto"} uses \code{min(5 * n_samples, milo_k_max, n_cells - 1)}.
#' @param milo_k_max positive integer, default 100. Cap used only when \code{milo_k = "auto"}.
#' @param milo_spatial_fdr numeric, default 0.1. A neighborhood is significant when its SpatialFDR is below this cutoff.
#' @param run_msigdb_celltype_ora T/F, default is TRUE. Whether to run ORA of cluster markers against MSigDB cell-type signature gene sets on individual and integrated marker tables. clusterProfiler must be installed.
#' @param msigdb_celltype_ora_marker_padj_thres numeric, adjusted p-value cutoff for cluster marker genes included in MSigDB cell-type ORA (default 0.05).
#' @param msigdb_celltype_ora_top_markers integer, max markers per cluster after padj filter, ranked by score (default 100).
#' @param input_seurat_obj T/F. If true, will read in Seurat objects from `datadir` with names matching the sample column of `sample_metadata`. Files may be `.rds` or `.qs2` (`Sample1.rds` or `Sample1.qs2`). Useful for data with some preprocessing or hashed data input.
#' @param saving_algorithm \code{"qs2"} (default) or \code{"RDS"}. Format used when the pipeline writes R objects. \code{qs2} is faster for large Seurat objects. Inputs are read from whichever extension is on the file.
#' @param write_separate_tables T/F, default is TRUE. The results of all comparisons are always written to joined tables: DE, GSEA, ORA, composition, and the cluster markers of the samples. With TRUE, they are also written to separate files, one per comparison and cluster (or per sample), with the file names and columns of scDAPP v1.3.1. The separate files have nothing that is not in the joined tables. They are kept for scripts made for v1.3.1. Most users can set this to FALSE.
#' @param title string, title of HTML report. Default is "10X analysis - clustering and integration".
#' @param author string, name of authors which will be shown on HTML report. We recommend passing a comma separated string. Default is "Alexander Ferrena, Deyou Zheng".
#' @param pseudobulk_metadata FOR BACKWARDS COMPATIBILITY ONLY. Will be set to `sample_metadata`. string, path to a .csv file containing at least two columns: "Sample", matching exactly the sample names in `datadir`, and "Condition", giving the experiment status of that sample, such as WT or KO, Case vs Control, etc. Optionally, can provide a third column "Code" giving a nickname for each sample; this is set to "Sample_Condition" for each sample if not.
#' @param de.test.use FOR BACKWARDS COMPATIBILITY ONLY. String, will set `Pseudobulk_mode` to TRUE if "pseudobulk_edgeR" is passed, or will set `Pseudobulk_mode` to FALSE if "wilcox" is passed.
#'
#' @return The warnings of the pipeline as text, invisibly. They are also at the end of the report.
#' @export
#'
#' @examples
#' \dontrun{
#' # `sample_metadata` is a string path to a .csv file
#' # that looks like this, with "samples" matching
#' # the Spaceranger output folder names in `datadir`
#'
#' #sample_metadata.csv file
#' Sample,Condition
#' SampleXYZ1,Control
#' SampleXYZ2,Control
#' SampleABC1,KO1
#' SampleABC2,KO1
#' SampleJKL1,KO2
#' SampleJKL2,KO2
#'
#' # Optionally, can provide a third column
#' # to `sample_metadata` csv file like below:
#'
#' #sample_metadata.csv file with optional Code column
#' Sample,Condition,Code
#' SampleXYZ1,Control,Control1
#' SampleXYZ2,Control,Control2
#' SampleABC1,KO1,KO1_1
#' SampleABC2,KO1,KO1_2
#' SampleJKL1,KO2,KO2_1
#' SampleJKL2,KO2,KO2_1
#'
#'
#' `comps` leads to a .csv file that looks like this:
#'
#' #comps.csv file
#' c1,c2
#' KO1,Control
#' KO2,Control
#' KO1,K2
#'
#'
#' # Run pipeline like so:
#'
#' scRNAseq_pipeline_runner(datadir = 'path/to/cellranger/output/folder',
#'                outdir = 'path/to/output/folder',
#'                sample_metadata = 'path/to/sample_metadata.csv'
#'                comps = 'path/to/comps.csv',
#'                Pseudobulk_mode = T
#'                )
#'
#'
#' # Or with options, like so:
#'
#' scRNAseq_pipeline_runner(datadir = 'path/to/cellranger/output/folder',
#'                outdir = 'path/to/output/folder',
#'                sample_metadata = 'path/to/sample_metadata.csv'
#'                comps = 'path/to/comps.csv',
#'                Pseudobulk_mode = T,
#'                use_labeltransfer = T,
#'                refdatapath = 'path/to/referenceSeuratObject.rds',
#'                m_reference = 'path/to/reference_FindAllMarkers.rds',
#'                species = 'Mus musculus',
#'                risc_reference = 'SampleXYZ1',
#'                workernum = 4
#'                )
#'
#'
#' }
scRNAseq_pipeline_runner <- function(  datadir,
                                       outdir,
                                       use_labeltransfer,
                                       refdatapath,
                                       m_reference,
                                       
                                       sample_metadata,
                                       comps,
                                       
                                       Pseudobulk_mode,
                                       
                                       risc_reference,
                                       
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
                                       pcs_int,
                                       res_int,
                                       stability_outdir,
                                       stability_numreps,
                                       stability_sweep_maxPCs,
                                       stability_sweep_res,
                                       stability_propcells.perrep,
                                       stability_cutoffs,
                                       stability_main_cutoff,
                                       RISC_louvain_neighbors,
                                       integration_method,
                                       
                                       DE_test,
                                       crossconditionDE_padj_thres,
                                       crossconditionDE_lfc_thres,
                                       crossconditionDE_min.pct,
                                       crossconditionDE_min.cells,
                                       pathway_padj_thres,
                                       species,
                                       msigdbr_cache_dir,
                                       workernum,
                                       stability_workernum,
                                       run_ORA,
                                       run_MILO,
                                       milo_k,
                                       milo_k_max,
                                       milo_spatial_fdr,
                                       run_msigdb_celltype_ora,
                                       msigdb_celltype_ora_marker_padj_thres,
                                       msigdb_celltype_ora_top_markers,
                                       
                                       input_seurat_obj,
                                       saving_algorithm,
                                       write_separate_tables,
                                       
                                       title,
                                       author,
                                       
                                       de.test.use,
                                       pseudobulk_metadata
){
  
  
  message('\n\nBegin pipeline\n\n')

  scDAPP::set_parallel_blas_threads()
  
  
  ### note: make sure to all params to here and to the rmd params section
  if(!missing(pseudobulk_metadata) & missing(sample_metadata) ){sample_metadata <- pseudobulk_metadata}
  if(!missing(de.test.use) & missing(Pseudobulk_mode) ){Pseudobulk_mode <- ifelse(de.test.use == 'pseudobulk_edgeR', yes= T, no = F) }
  
  if(missing(datadir)){datadir = NULL}
  if(missing(outdir)){outdir = NULL}
  if(missing(use_labeltransfer)){use_labeltransfer = FALSE}
  if(missing(refdatapath)){ refdatapath = NULL}
  if(missing(m_reference)){m_reference = NULL}
  # if(missing(SeuratLabelTransfer.normalization.method)){SeuratLabelTransfer.normalization.method = 'auto'}
  # SeuratLabelTransfer.normalization.method  string, either "auto", "SCT", or "LogNormalize". Default is "auto". This is passed to `Seurat::FindTransferAnchors()`. "SCT" is ideal; "auto" searches for "SCT" assay in reference and uses if detected. "LogNormalize" can be used if SCT is not possible, for example if raw counts are hard to get for a published dataset.
  
  
  
  if(missing(sample_metadata)){ sample_metadata = NULL}
  if(missing(comps)){ comps = NULL}
  
  if(missing(risc_reference)){ risc_reference =  "autoV2"}
  
  if(missing(min_num_UMI)){ min_num_UMI =  500}
  if(missing(min_num_Feature)){ min_num_Feature =  200}
  if(missing(max_perc_mito)){ max_perc_mito =  25}
  if(missing(max_perc_hemoglobin)){ max_perc_hemoglobin =  25}
  if(missing(autofilter_complexity)){ autofilter_complexity =  TRUE}
  if(missing(autofilter_mito)){ autofilter_mito =  TRUE}
  if(missing(autofilter_nUMI)){ autofilter_nUMI =  TRUE}
  if(missing(autofilter_medianabsolutedev_threshold)){ autofilter_medianabsolutedev_threshold =  3}
  if(missing(autofilter_loess_negative_residual_threshold)){ autofilter_loess_negative_residual_threshold =  -5}
  if(missing(doubletFinder)){ doubletFinder =  TRUE}
  if(missing(cluster_unfiltered)){ cluster_unfiltered = FALSE}
  
  
  if(missing(pcs_indi)){pcs_indi =  30}
  if(missing(res_indi)){res_indi = 0.5}
  if(missing(pcs_int)){ pcs_int = 30}
  if(missing(res_int)){ res_int = 0.5}
  if(missing(stability_outdir)){ stability_outdir <- NULL}
  if(missing(stability_numreps)){ stability_numreps <- 50L}
  if(missing(stability_sweep_maxPCs)){
    stability_sweep_maxPCs <- c(5, 10, 15, 20, 25, 30, 40, 50)
  }
  if(missing(stability_sweep_res)){ stability_sweep_res <- seq(0.1, 1.5, by = 0.2)}
  if(missing(stability_propcells.perrep)){ stability_propcells.perrep <- 0.8}
  if(missing(stability_cutoffs)){ stability_cutoffs <- c(0.6, 0.75, 0.9)}
  if(missing(stability_main_cutoff)){ stability_main_cutoff <- 0.75}
  .check_stability_cutoffs(stability_cutoffs, stability_main_cutoff)
  if(missing(RISC_louvain_neighbors)){ RISC_louvain_neighbors = 10}
  if(missing(integration_method)){ integration_method = "RISC"}
  integration_method <- match.arg(integration_method, scDAPP::integration_method_choices())
  
  
  if(missing(DE_test)){
    if(Pseudobulk_mode == T){DE_test = 'EdgeR-LRT'}
    if(Pseudobulk_mode == F){DE_test = 'wilcox'}
  }
  if(missing(crossconditionDE_padj_thres)){ crossconditionDE_padj_thres = NULL}
  if(missing(crossconditionDE_lfc_thres)){ crossconditionDE_lfc_thres = NULL}
  if(missing(crossconditionDE_min.pct)){ crossconditionDE_min.pct = NULL}
  if(missing(crossconditionDE_min.cells)){ crossconditionDE_min.cells = 10}
  if(missing(pathway_padj_thres)){ pathway_padj_thres = 0.1}
  if(missing(species)){ species = 'Homo sapiens'}
  if(missing(msigdbr_cache_dir)){ msigdbr_cache_dir = NULL}
  if(missing(workernum)){ workernum = 1}
  if(missing(stability_workernum)){ stability_workernum <- NULL}
  if(missing(run_ORA)){ run_ORA = F }
  if(missing(run_MILO)){ run_MILO = FALSE }
  if(missing(milo_k)){ milo_k = "auto" }
  if(missing(milo_k_max)){ milo_k_max = 100L }
  if(missing(milo_spatial_fdr)){ milo_spatial_fdr = 0.1 }
  if(missing(run_msigdb_celltype_ora)){ run_msigdb_celltype_ora = TRUE }
  if(missing(msigdb_celltype_ora_marker_padj_thres)){ msigdb_celltype_ora_marker_padj_thres = 0.05 }
  if(missing(msigdb_celltype_ora_top_markers)){ msigdb_celltype_ora_top_markers = 100L }
  
  if(missing(input_seurat_obj)){ input_seurat_obj = FALSE}
  if(missing(saving_algorithm)){ saving_algorithm = "qs2"}
  saving_algorithm <- normalize_saving_algorithm(saving_algorithm)
  if(missing(write_separate_tables)){ write_separate_tables = TRUE}
  
  if(missing(title)){title = 'scDAPP Report'}
  if(missing(author)){author = 'Pipeline prepared by Alexander Ferrena, Deyou Zheng, and colleagues'}
  
  
  

  
  
  
  #### write some exceptions

  if (is.null(sample_metadata)) {
    stop("Please set sample_metadata, a data frame or a path to a csv file with Sample and Condition columns.", call. = FALSE)
  }
  if (is.null(comps)) {
    stop("Please set comps, a data frame or a path to a csv file that lists the comparisons to make.", call. = FALSE)
  }
  if (is.null(datadir)) stop("Please set datadir, the folder with the input of each sample.", call. = FALSE)
  if (is.null(outdir)) stop("Please set outdir, the folder for the output.", call. = FALSE)

  # The report is made from inside outdir, where a relative path would point somewhere else
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  outdir <- .absolute_path(outdir)
  datadir <- .absolute_path(datadir)
  sample_metadata <- .absolute_path(sample_metadata)
  comps <- .absolute_path(comps)
  refdatapath <- .absolute_path(refdatapath)
  m_reference <- .absolute_path(m_reference)
  stability_outdir <- .absolute_path(stability_outdir)
  msigdbr_cache_dir <- .absolute_path(msigdbr_cache_dir)

  # DE_test allow-list and required packages (same helper as preflight_comparisons())
  .check_de_test_and_packages(DE_test, Pseudobulk_mode)

  # Paired formulas (1|var) must match DE_test
  if (isTRUE(Pseudobulk_mode)) {
    .validate_comps_de_formulas(.as_input_table(comps, "comps"), DE_test)
  }
  
  
  #if using run_ORA make sure clusterProfiler is installed
  if(run_ORA == T){
    if(!('clusterProfiler' %in% rownames(installed.packages()))){
      stop('run_ORA is set to T. Please install clusterProfiler first')
    }
  }

  if (isTRUE(run_MILO)) {
    if (!requireNamespace("miloR", quietly = TRUE)) {
      stop(
        'run_MILO is TRUE. Please install miloR first ',
        '(BiocManager::install("miloR")).',
        call. = FALSE
      )
    }
    if (!isTRUE(Pseudobulk_mode)) {
      warning(
        "run_MILO is TRUE but Pseudobulk_mode is FALSE. ",
        "Milo needs biological replicates and will be skipped.",
        call. = FALSE
      )
    }
  }

  if(run_msigdb_celltype_ora == TRUE){
    if(!('clusterProfiler' %in% rownames(installed.packages()))){
      stop('run_msigdb_celltype_ora is set to TRUE. Please install clusterProfiler first')
    }
  }

  # Integration method packages (harmony, mclust for auto, RISC) before knitting
  int_config_pre <- scDAPP::resolve_integration_config(
    integration_method,
    pcs_int,
    res_int
  )
  scDAPP::check_integration_dependencies(
    int_config_pre,
    pcs_int = pcs_int,
    res_int = res_int
  )
  
  ####
  
  
  
  #locate the pipeline file
  rmdfile <- system.file("rmd", "scRNAseq_clustering_integration.Rmd", package = "scDAPP")
  
  message('Found rmd file at:\n',
          rmdfile,
          '\n\n')
  
  ## update 2025.03.18; try copying the rmd file to outdir first and rendering there
  # this is to make things work nicely with singularity
  # tmp_rmd <- tempfile(tmpdir = outdir, fileext = ".Rmd")
  tmp_rmd <- paste0(outdir, '/', basename(rmdfile))

  message('Placing runnable copy of .rmd file in outdir:\n',
          tmp_rmd,
          '\n\n')
  file.copy(rmdfile, tmp_rmd, overwrite = TRUE)
  
  # Print each warning when it happens. By default R waits until the end, and then shows at most 50
  if (getOption("warn") == 0) {
    old_warn <- options(warn = 1)
    on.exit(options(old_warn), add = TRUE)
  }
  
  
  
  rmarkdown::render(tmp_rmd,
                    params=list(
                      datadir = datadir,
                      outdir = outdir,
                      use_labeltransfer = use_labeltransfer,
                      refdatapath = refdatapath,
                      m_reference = m_reference,
                      
                      sample_metadata = sample_metadata,
                      comps = comps,
                      
                      risc_reference = risc_reference,
                      
                      min_num_UMI = min_num_UMI,
                      min_num_Feature = min_num_Feature,
                      max_perc_mito = max_perc_mito,
                      max_perc_hemoglobin = max_perc_hemoglobin,
                      autofilter_complexity = autofilter_complexity,
                      autofilter_mito = autofilter_mito,
                      autofilter_nUMI = autofilter_nUMI,
                      autofilter_medianabsolutedev_threshold = autofilter_medianabsolutedev_threshold,
                      autofilter_loess_negative_residual_threshold = autofilter_loess_negative_residual_threshold,
                      doubletFinder = doubletFinder,
                      cluster_unfiltered = cluster_unfiltered,
                      
                      pcs_indi = pcs_indi,
                      res_indi = res_indi,
                      pcs_int = pcs_int,
                      res_int = res_int,
                      stability_outdir = stability_outdir,
                      stability_numreps = stability_numreps,
                      stability_sweep_maxPCs = stability_sweep_maxPCs,
                      stability_sweep_res = stability_sweep_res,
                      stability_propcells.perrep = stability_propcells.perrep,
                      stability_cutoffs = stability_cutoffs,
                      stability_main_cutoff = stability_main_cutoff,
                      RISC_louvain_neighbors = RISC_louvain_neighbors,
                      integration_method = integration_method,
                      
                      Pseudobulk_mode = Pseudobulk_mode,
                      DE_test = DE_test,
                      crossconditionDE_padj_thres = crossconditionDE_padj_thres,
                      crossconditionDE_lfc_thres = crossconditionDE_lfc_thres,
                      crossconditionDE_min.pct = crossconditionDE_min.pct,
                      crossconditionDE_min.cells = crossconditionDE_min.cells,
                      pathway_padj_thres = pathway_padj_thres,
                      species = species,
                      msigdbr_cache_dir = msigdbr_cache_dir,
                      workernum = workernum,
                      stability_workernum = stability_workernum,
                      run_ORA = run_ORA,
                      run_MILO = run_MILO,
                      milo_k = milo_k,
                      milo_k_max = milo_k_max,
                      milo_spatial_fdr = milo_spatial_fdr,
                      run_msigdb_celltype_ora = run_msigdb_celltype_ora,
                      msigdb_celltype_ora_marker_padj_thres = msigdb_celltype_ora_marker_padj_thres,
                      msigdb_celltype_ora_top_markers = msigdb_celltype_ora_top_markers,
                      
                      input_seurat_obj = input_seurat_obj,
                      saving_algorithm = saving_algorithm,
                      write_separate_tables = write_separate_tables,
                      
                      title = title,
                      author = author
                    ),
                    
                    #this line ensures html prints to outdir folder
                    output_dir = outdir,
                    
                    #update 2025.03.18 below lines will hopefully write tmp files to outdir to help with singularity read-only restrictions
                    intermediates_dir = outdir,
                    knit_root_dir = outdir,
                    # memprint does rm(list=ls()) in the knit environment. A fresh
                    # env keeps that from deleting runner locals such as tmp_rmd.
                    envir = new.env(parent = globalenv())
                    
  )

  # Apptainer/singularity needs the copy during render; drop it after success
  if (file.exists(tmp_rmd)) {
    unlink(tmp_rmd)
  }
  
  
  
  message('\n\nPipeline completed!\n\n')
  
  invisible(.recorded_warnings())
  
  
}






