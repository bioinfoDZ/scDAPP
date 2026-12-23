# Full pipeline run on the 8-sample COVID fixture, for before/after comparison.
#
#   R_LIBS=<library with the scDAPP version to test> \
#     Rscript tests/compare/run_full_pipeline.R <outdir> [comps.csv or inputs.R] [DE_test]
#
# inputs.R defines sample_metadata and comps as data frames, and may set run_MILO.
# SCDAPP_INTEGRATION (default RISC), SCDAPP_WORKERS (default 6) and SCDAPP_PADJ (the DEG cutoff) can be
# set in the environment. SCDAPP_PADJ=0 gives a report without any DEGs.
#
# Whichever scDAPP is first on the library path is used, and R_LIBS also reaches the
# parallel workers. PCs and resolution are fixed, because the comparison code does not
# touch the stability sweep. Copy a finished output folder first to reuse its
# integration: the pipeline resumes it and only redoes the comparisons.

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Give an output folder.", call. = FALSE)
root <- Sys.getenv("SCDAPP_PKG_ROOT", unset = getwd())
data <- file.path(root, "tests", "private", "TEST_DATA")
outdir <- args[1]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir)

suppressPackageStartupMessages(library(scDAPP))
cat("scDAPP from:", find.package("scDAPP"), "\n")
scDAPP::attach_scDAPP_pipeline_libraries(load_risc = Sys.getenv("SCDAPP_INTEGRATION", "RISC") == "RISC", quietly = TRUE)

DE_test <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "EdgeR-LRT"
sample_metadata <- file.path(data, "interaction_min8_GeneSymbols", "sample_metadata.csv")
run_MILO <- TRUE
if (length(args) >= 2 && grepl("\\.R$", args[2])) {
  source(args[2])
} else if (length(args) >= 2 && nzchar(args[2])) {
  comps <- args[2]
} else {
  comps <- file.path(outdir, "comps.csv")
  utils::write.csv(data.frame(
    c0 = "COVID_MILD", c1 = "COVID_SEV",
    formula = c("~ Condition", "~ Condition + Batch", "~ Condition * Batch", "~ Condition * Batch"),
    contrast = c("", "", "", "ConditionCOVID_SEV:BatchJa005E"),
    label = c("SEV_vs_MILD", "SEV_vs_MILD_batch_adj", "SEV_vs_MILD_in_Ja001E", "SEV_x_Batch")
  ), comps, row.names = FALSE)
}
ref <- file.path(data, "scDAPP_example_data", "TestCovidDataset", "labeltransferref")

started <- Sys.time()
res <- tryCatch({
  scDAPP::scRNAseq_pipeline_runner(
    datadir = file.path(data, "COVID_MostSamples_500Cells_GeneSymbols", "datadir"),
    outdir = outdir, sample_metadata = sample_metadata, comps = comps, input_seurat_obj = TRUE,
    use_labeltransfer = TRUE,
    refdatapath = file.path(ref, "LabelTransferRef_SCTnormalized.rds"),
    m_reference = file.path(ref, "LabelTransferRefMarkers.rds"),
    pcs_int = 30, res_int = 0.5, integration_method = Sys.getenv("SCDAPP_INTEGRATION", "RISC"),
    Pseudobulk_mode = !DE_test %in% c("wilcox", "wilcox_limma", "t", "MAST", "LR"),
    DE_test = DE_test, crossconditionDE_padj_thres = if (nzchar(Sys.getenv("SCDAPP_PADJ"))) as.numeric(Sys.getenv("SCDAPP_PADJ")),
    species = "Homo sapiens", workernum = as.integer(Sys.getenv("SCDAPP_WORKERS", "6")),
    run_ORA = TRUE, run_MILO = run_MILO, title = "scDAPP test run", author = "test"
  )
  "ok"
}, error = function(e) paste("ERROR:", conditionMessage(e)))
cat("\nStatus:", res, "\nMinutes:", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), "\n")
if (!identical(res, "ok")) quit(status = 1L)
