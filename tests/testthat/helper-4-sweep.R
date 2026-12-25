# Four samples with three clear cell types, and a small stability sweep of their integration

sweep_metadata <- function() sim_metadata(Condition = c("WT", "KO"), n = 2)

# One Seurat object per sample. The column truth has the cell types.
sweep_samples <- function(md = sweep_metadata()) {
  whole <- sim_object(md, function(row) c(A = 2 * (row$Condition == "KO")), cells = 120); set.seed(1)
  counts <- Seurat::GetAssayData(whole, assay = "RNA", layer = "counts"); boost <- as.integer(whole$seurat_clusters); g <- rownames(counts)
  for (k in 1:3) { at <- which(boost == k); counts[g[80 + 10 * k + 1:10], at] <- counts[g[80 + 10 * k + 1:10], at] * 6 + 5 }
  lapply(stats::setNames(nm = md$Code), function(code) { m <- counts[, whole$Code == code]; colnames(m) <- paste0("c", seq_len(ncol(m))); o <- Seurat::CreateSeuratObject(m); o$truth <- boost[whole$Code == code]; o })
}

# What run_integration() returns, with everything written to d
run_sweep <- function(parts, d, method = "RISC_Fast", cutoffs = c(0.3, 0.6), main = 0.6, pcs_int = "auto", res_int = "auto", md = sweep_metadata()) quiet({
  prep <- prepare_integration_inputs(parts, md, file.path(d, "indi"), outdir_int = file.path(d, "int"), input_seurat_obj = TRUE)
  run_integration(method, md, mdlist = prep$mdlist, tmpobjdir = prep$tmpobjdir, outdir_int = file.path(d, "int"), pcs_int = pcs_int, res_int = res_int, stability_numreps = 3, stability_sweep_maxPCs = c(4, 8), stability_sweep_res = c(0.1, 1.5),
    risc_reference = "s1", input_seurat_obj = TRUE, pipeline_outdir = d, stability_cutoffs = cutoffs, stability_main_cutoff = main)
})

# Main clusters from 4 PCs and others from 8, whatever the scores are. For local_mocked_bindings(.stability_picks = ).
real_picks <- scDAPP:::.stability_picks
fixed_picks <- function(scores, jaccard, cutoffs, main) {
  out <- do.call(rbind, lapply(c("PCs_1-8.res_1.5", "PCs_1-4.res_0.1"), function(p) real_picks(scores[scores$params_i == p, ], jaccard, 0.01)))
  out$cutoff <- sort(cutoffs); out$main <- c(FALSE, TRUE); out
}
