# As test-clusters.R, for the paired test. One gene at a time is slow, so fewer clusters. Most genes
# must stay unchanged, because TMM assumes that.
genes <- unlist(sim_sets()[c("A", "B", paste0("other", 1:5))])
paired <- transform(cl_comps, formula = paste(formula, "+ (1|Batch)"))

test_that("Dream gives the known answer without Condition in the formula, and both ways of writing it agree", {
  obj <- cl_object(); obj <- obj[genes, obj$seurat_clusters == "1"]; obj$seurat_clusters <- droplevels(obj$seurat_clusters)
  de <- run_de(obj, cl_md, paired, "Dream")
  expect_equal(sort(unique(de$label)), sort(paired$label))
  expect_truth(de)
  same_results(de, "interaction", "interaction_C"); same_results(de, "drug_KO", "drug_KO_C")
})

test_that("Dream works around a missing group, and skips a missing combination", {
  obj <- cl_object()[genes, ]; obj <- obj[, obj$seurat_clusters != "1"]; obj$seurat_clusters <- droplevels(obj$seurat_clusters)
  gaps <- drop_cells(drop_cells(obj, cl_codes("Vehicle_WT"), "2"), cl_codes("Drug_KO"), "3")
  de <- run_de(gaps, cl_md, paired[c(1, 7), ], "Dream")
  # ~ Condition can lose a group; ~ Treatment * Genotype cannot lose a combination
  expect_equal(unique(de[c("label", "cluster")]), data.frame(label = "drug_KO_C", cluster = "cluster_2"), check.attributes = FALSE)
  expect_truth(de)
  expect_match(attr(de, "warnings"), "every combination of groups", all = FALSE)
})

test_that("genes that do not change stay near zero when others change a lot, as in edgeR", {
  # One gene in seven goes up eightfold in KO, so much of each KO sample's total is those genes. Dream
  # needs TMM library sizes for this. With totals alone, every unchanged gene came out down and significant.
  md <- sim_metadata(Condition = c("WT", "KO"), n = 4); md$Patient <- rep(paste0("P", 1:4), 2)
  obj <- sim_object(md, function(row) c(A = 3 * (row$Condition == "KO")), cells = 90)
  obj <- obj[genes, obj$seurat_clusters == "1"]; obj$seurat_clusters <- droplevels(obj$seurat_clusters)
  comps <- data.frame(c0 = "WT", c1 = "KO"); up <- sim_sets()$A
  dream <- run_de(obj, md, transform(comps, formula = "~ Condition + (1|Patient)"), "Dream"); edger <- run_de(obj, md, comps, "EdgeR-LRT")
  middle <- function(de) median(de$logFC[!de$gene_symbol %in% up]); called <- function(de) mean(de$FDR[!de$gene_symbol %in% up] < 0.1)
  expect_lt(abs(middle(dream)), 0.2); expect_lt(abs(middle(dream) - middle(edger)), 0.05)
  expect_lt(called(dream), called(edger) + 0.1)
  expect_lt(abs(mean(dream$logFC[dream$gene_symbol %in% up]) - 3), 0.3)
})

test_that("the workers of Dream do not get a copy of the report", {
  # knitr keeps the environment of the report in options(), and BiocParallel sends options() to every worker by default
  old <- options(rlang_trace_top_env = local({ big <- numeric(5e6); environment() })); on.exit(options(old))   # 38 MB
  received <- function(p) max(unlist(BiocParallel::bplapply(1:2, `environment<-`(function(i) length(serialize(options(), NULL)), globalenv()), BPPARAM = p)))
  expect_lt(received(scDAPP:::.dream_bpparam(2L)), 1e6); expect_gt(received(BiocParallel::SnowParam(2)), 3e7)
  expect_s4_class(scDAPP:::.dream_bpparam(1L), "SerialParam")
})
