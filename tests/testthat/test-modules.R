# The standalone module on a small object, from tables to report

md <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 3)
md$Treatment <- factor(md$Treatment, levels = c("Vehicle", "Drug")); md$Batch <- rep(c("b1", "b2", "b1"), 4)
obj <- sim_object(md, function(row) c(A = 2 * (row$Condition == "Drug_KO")), cells = 45)
comps <- data.frame(formula = "~ Treatment * Genotype", contrast = c("Drug - Vehicle + Drug:KO", "Drug:KO"), label = c("drug_KO", "interaction"))
run <- function(...) quiet(comparative_module(obj, md, comps, out_dir(), "seurat_clusters", integration_method = "HarmonyIntegration", run_pathways = FALSE, run_milo = FALSE, verbose = FALSE, ...))

test_that("comparative_module() takes data frames, contrasts and formulas without Condition", {
  out <- run()
  expect_setequal(unique(out$de_results$label), comps$label)
  expect_equal(unique(out$de_results$up_label), c("Drug", "Up"))
  expect_equal(levels(out$sobj$Treatment), c("Vehicle", "Drug")); expect_true("Batch" %in% names(out$sobj@meta.data))
  html <- paste(readLines(out$html, warn = FALSE), collapse = " ")
  expect_match(html, "Drug vs Vehicle, in Genotype = KO"); expect_match(html, "\\(Up / Down\\)")
})

test_that("columns can have other names, and single-cell mode still works", {
  other <- obj; other$arm <- other$Condition; other$id <- as.character(other$Code); other$Condition <- NULL; other$Code <- NULL
  table <- setNames(md[c("Code", "Condition")], c("id", "arm"))
  out <- quiet(comparative_module(other, table, data.frame(c0 = "Vehicle_KO", c1 = "Drug_KO"), out_dir(), "seurat_clusters", sample_column = "id", condition_column = "arm",
    integration_method = "HarmonyIntegration", Pseudobulk_mode = FALSE, run_pathways = FALSE, render_html = FALSE, verbose = FALSE))
  expect_equal(unique(out$de_results$label), "Drug_KO_vs_Vehicle_KO")
  a <- out$de_results[out$de_results$gene_symbol %in% sim_sets()$A, ]; expect_gt(mean(a$avg_log2FC %||% a$logFC), 1)
})

test_that("ORA runs in the standalone module without thresholds", {
  de <- run(render_html = FALSE)$de_results
  ora <- quiet(ORA_crosscondition_module(de, sim_pathways(), md, comps, pwaycats = "SIM", workernum = 1, outdir_int = out_dir()))
  expect_true(all(c("Drug", "Up") %in% ora$Direction[ora$ID == "A"]))
})

test_that("cells without a group are left out and counted, and a slash in a name is no problem for the files", {
  o <- obj; o$type <- c("NK/T", "B", NA)[as.integer(o$seurat_clusters)]; n <- sum(is.na(o$type)); d <- out_dir(); one <- comps[1, ]
  local_mocked_bindings(preppathways_pathwayanalysis_crosscondition_module = function(...) sim_pathways(), .package = "scDAPP")
  r <- quiet(comparative_module(o, md, one, d, "type", integration_method = "HarmonyIntegration", run_pathways = FALSE, run_milo = FALSE, render_html = FALSE, verbose = FALSE))
  expect_equal(ncol(r$sobj), ncol(o) - n); expect_match(attr(r, "warnings"), "cells have no value in type", all = FALSE); expect_setequal(unique(r$de_results$cluster), c("B", "NK/T"))
  ora <- quiet(ORA_crosscondition_module(r$de_results, sim_pathways(), md, one, pwaycats = "SIM", workernum = 1, outdir_int = d)); expect_true("NK/T" %in% ora$cluster); expect_true(length(list.files(d, "significantpathways_NK_T.csv", recursive = TRUE)) == 1)
  # the background is the genes that were tested: 160 at most, whatever else the pathways contain
  more <- rbind(sim_pathways(), transform(sim_pathways(), gs_name = "elsewhere", gene_symbol = paste0("other", seq_len(nrow(sim_pathways()))))); again <- quiet(ORA_crosscondition_module(r$de_results, more, md, one, pwaycats = "SIM", workernum = 1, outdir_int = d)); expect_equal(again$BgRatio, ora$BgRatio)
})

test_that("the cutoffs of the modules are used in every step", {
  base <- run(render_html = FALSE); d <- out_dir(); r <- quiet(comparative_module(obj, md, comps, d, "seurat_clusters", integration_method = "HarmonyIntegration", run_pathways = FALSE, run_milo = FALSE, verbose = FALSE, crossconditionDE_padj_thres = 1e-6, crossconditionDE_lfc_thres = 1, crossconditionDE_min.cells = 12))
  n <- function(x, ...) nrow(filter_significant_de_results(x$de_results, ...)); expect_lt(n(r, 1e-6, 1, 0.1), n(base, 0.1, 0, 0.1)); expect_true(length(list.files(d, "padj1e-06_lfc1", recursive = TRUE)) == 1); expect_match(paste(readLines(r$html, warn = FALSE), collapse = " "), "fewer than 12 cells")
})

test_that("Milo in comparative_module() uses the PCs of the clusters", {
  skip_if_not_installed("miloR"); o <- obj; o$RISC_Louvain_npc3_res0.5 <- o$seurat_clusters; one <- comps[1, ]; milo <- function(...) quiet(comparative_module(o, md, one, out_dir(), "seurat_clusters", integration_method = "RISC", run_pathways = FALSE, render_html = FALSE, verbose = FALSE, ...))
  o[["Integrated_RISC"]] <- Seurat::CreateAssayObject(data = Seurat::GetAssayData(o, assay = "RNA", layer = "data")); expect_equal(milo()$milo$d, 3); expect_equal(milo(pcs_int = 2)$milo$d, 2)
  o$RISC_Louvain_npc3_res0.5 <- NULL; r <- milo(); expect_equal(r$milo$d, 4); expect_match(attr(r, "warnings"), "does not say how many PCs", all = FALSE)
})
