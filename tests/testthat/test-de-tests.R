# Which DE tests exist, and how DESeq2 behaves now that it shares edgeR's design and contrasts

md <- sim_metadata(Condition = c("WT", "KO"), n = 4)
obj <- sim_object(md, effect = function(row) if (row$Condition == "KO") c(A = 1.5, B = -1.5) else c(A = 0))
comps <- data.frame(c0 = "WT", c1 = "KO")
set_counts <- function(obj, change) {
  m <- as.matrix(SeuratObject::LayerData(obj, assay = "RNA", layer = "counts"))
  SeuratObject::LayerData(obj, assay = "RNA", layer = "counts") <- methods::as(change(m), "dgCMatrix")
  obj
}

test_that("removed tests name their replacements", {
  expect_error(run_de(obj, md, comps, "EdgeR"), "removed. Use 'EdgeR-LRT' or 'EdgeR-QLF'")
  expect_error(run_de(obj, md, comps, "DESeq2-LRT"), "removed. Use 'DESeq2'")
  expect_error(preflight_comparisons(md, comps, DE_test = "DESeq2-LRT"), "removed")
  expect_error(run_de(obj, md, comps, "limma"), "must be one of")
})

test_that("DESeq2 and edgeR agree, and DESeq2 reports one FDR", {
  a <- run_de(obj, md, comps, "EdgeR-LRT"); dir <- out_dir(); b <- run_de(obj, md, comps, "DESeq2", outdir_int = dir)
  m <- match(paste(a$cluster, a$gene_symbol), paste(b$cluster, b$gene_symbol))
  expect_gt(cor(a$logFC, b$logFC[m]), 0.99)
  expect_false("qvalue_bonferroni" %in% names(b))
  csv <- read.csv(list.files(dir, "_all.csv$", recursive = TRUE, full.names = TRUE))
  expect_equal(csv$padj, b$FDR)
})

test_that("a gene without a p-value stays in the table and out of the ranking", {
  spike <- set_counts(obj, function(m) { one <- which(obj$Code == "s2" & obj$seurat_clusters == "1"); m["g100", one] <- 4000; m })
  de <- run_de(spike, md, comps, "DESeq2")
  row <- de[de$cluster == "cluster_1" & de$gene_symbol == "g100", ]
  expect_true(is.na(row$PValue) && is.na(row$FDR) && is.na(row$weight))
  expect_false("g100" %in% filter_significant_de_results(de[de$cluster == "cluster_1", ], 0.1, 0, 0)$gene_symbol)
  gsea <- quiet(pathwayanalysis_crosscondition_module(de, sim_pathways(), md, comps, 0.05, "SIM", 1L, out_dir()))$pathway_results
  expect_setequal(gsea$pathway[gsea$cluster == "cluster_1"], c("A", "B"))
})

test_that("a sparse cluster, where every gene has a zero, still gets DESeq2 results", {
  sparse <- set_counts(obj, function(m) {
    for (i in seq_along(md$Code)) m[seq(i, nrow(m), by = 8), obj$Code == md$Code[i] & obj$seurat_clusters == "3"] <- 0
    m
  })
  de <- run_de(sparse, md, comps, "DESeq2")
  expect_true("cluster_3" %in% de$cluster)
  lfc <- set_lfc(de[de$cluster == "cluster_3", ])
  expect_equal(sign(lfc$logFC[match(c("A", "B"), lfc$set)]), c(1, -1))
})

test_that("DESeq2-style contrasts stop and show the new form", {
  for (test in c("DESeq2", "EdgeR-LRT")) {
    expect_error(run_de(obj, md, transform(comps, contrast = "Condition;KO;WT"), test), "Write 'ConditionKO - ConditionWT'", fixed = TRUE)
    expect_error(run_de(obj, md, transform(comps, contrast = "name=ConditionKO.Batchb2"), test), "Write 'ConditionKO:Batchb2'", fixed = TRUE)
  }
})
