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
