# As test-clusters.R, for the paired test. One gene at a time is slow, so fewer genes and clusters.
genes <- unlist(sim_sets()[c("A", "B", "other1", "other2")])
paired <- transform(cl_comps, formula = paste(formula, "+ (1|Batch)"))

test_that("Dream gives the known answer without Condition in the formula, and both ways of writing it agree", {
  obj <- cl_object(); obj <- obj[genes, obj$seurat_clusters == "1"]; obj$seurat_clusters <- droplevels(obj$seurat_clusters)
  de <- run_de(obj, cl_md, paired, "Dream")
  expect_equal(sort(unique(de$label)), sort(paired$label))
  expect_truth(de, centered = TRUE)
  same_results(de, "interaction", "interaction_C"); same_results(de, "drug_KO", "drug_KO_C")
})

test_that("Dream works around a missing group, and skips a missing combination", {
  obj <- cl_object()[genes, ]; obj <- obj[, obj$seurat_clusters != "1"]; obj$seurat_clusters <- droplevels(obj$seurat_clusters)
  gaps <- drop_cells(drop_cells(obj, cl_codes("Vehicle_WT"), "2"), cl_codes("Drug_KO"), "3")
  de <- run_de(gaps, cl_md, paired[c(1, 7), ], "Dream")
  # ~ Condition can lose a group; ~ Treatment * Genotype cannot lose a combination
  expect_equal(unique(de[c("label", "cluster")]), data.frame(label = "drug_KO_C", cluster = "cluster_2"), check.attributes = FALSE)
  expect_truth(de, centered = TRUE)
  expect_match(attr(de, "warnings"), "every combination of groups", all = FALSE)
})
