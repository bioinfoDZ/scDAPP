# Clusters that lack some groups, and formulas without Condition. See helper-3-clusters.R.
md <- cl_md; obj <- cl_object(); comps <- cl_comps

for (test in c("EdgeR-LRT", "EdgeR-QLF", "DESeq2")) test_that(paste(test, "gives the known answer without Condition in the formula, and both ways of writing it agree"), {
  de <- run_de(obj, md, comps, test)
  expect_equal(sort(unique(de$label)), sort(comps$label))
  expect_truth(de)
  same_results(de, "interaction", "interaction_C")
  same_results(de, "drug_KO", "drug_KO_C")
})

for (test in c("EdgeR-LRT", "EdgeR-QLF", "DESeq2")) test_that(paste(test, "keeps what a cluster can answer when a group is missing"), {
  # Cluster 2 has no baseline group, cluster 3 has no Drug_KO
  gaps <- drop_cells(drop_cells(obj, cl_codes("Vehicle_WT"), "2"), cl_codes("Drug_KO"), "3")
  de <- run_de(gaps, md, comps, test)
  has <- tapply(de$cluster, de$label, unique, simplify = FALSE)
  expect_setequal(has$drug_WT, c("cluster_1", "cluster_3")); expect_setequal(has$drug_KO, c("cluster_1", "cluster_2")); expect_setequal(has$drug_KO_C, c("cluster_1", "cluster_2"))
  expect_equal(has$interaction, "cluster_1"); expect_equal(has$interaction_C, "cluster_1"); expect_setequal(has$KO_in_vehicle, c("cluster_1", "cluster_3"))
  expect_truth(de)
  expect_match(attr(de, "warnings"), "'interaction' has no results for cluster_2: fewer than two samples in Vehicle_WT", all = FALSE)
})

test_that("two samples are needed in the groups compared, not overall", {
  few <- drop_cells(obj, cl_codes("Drug_WT")[1:2], "1")   # one Drug_WT sample is left, and three Drug_KO
  de <- run_de(few, md, comps[1:2, ])
  expect_setequal(de$cluster[de$label == "drug_WT"], c("cluster_2", "cluster_3"))
  expect_true("cluster_1" %in% de$cluster[de$label == "KO_in_vehicle"])
  expect_match(attr(de, "warnings"), "'drug_WT' has no results for cluster_1: fewer than two samples in Drug", all = FALSE)
})

test_that("one cluster is enough", {
  one <- obj[, obj$seurat_clusters == "1"]; one$seurat_clusters <- droplevels(one$seurat_clusters)
  expect_truth(run_de(one, md, comps))
})

test_that("a contrast of a number, and one of a covariate", {
  d <- md; d$Age <- rep(c(30, 45, 60), 4); aged <- sim_object(d, function(row) c(C = (row$Age - 45) / 10))
  de <- run_de(aged, d, data.frame(formula = c("~ Condition + Age", "~ Condition + Batch"), contrast = c("Age", "b2 - b1"), label = c("age", "batch")))
  lfc <- set_lfc(de, "C"); expect_equal(lfc$logFC[lfc$label == "age"], rep(0.1, 3), tolerance = 0.15)
  expect_equal(unique(de[c("label", "up_label", "down_label")]), data.frame(label = c("age", "batch"), up_label = c("Up", "b2"), down_label = c("Down", "b1")), check.attributes = FALSE)
})

test_that("the expression filter: each side on two-sided rows, any one group otherwise", {
  de <- run_de(obj, md, comps)
  two <- de[de$label == "drug_KO", ]; ud <- de[de$label == "interaction", ]
  expect_true(all(is.na(ud$pct.1) & is.na(ud$pct.2))); expect_false(anyNA(two$pct.1))
  gene <- "g5"; cells <- obj$seurat_clusters == "1"; on <- SeuratObject::LayerData(obj, "counts", assay = "RNA")[gene, ] > 0
  by_group <- tapply(on[cells], obj$Condition[cells], mean)
  row <- function(d) d[d$gene_symbol == gene & d$cluster == "cluster_1", ]
  expect_equal(row(ud)$pct.max, max(by_group)); expect_equal(row(two)$pct.1, by_group[["Drug_KO"]]); expect_equal(row(two)$pct.2, by_group[["Vehicle_KO"]])
  expect_equal(row(de[de$label == "drug_WT", ])$pct.1, by_group[["Drug_WT"]])
  toy <- data.frame(FDR = 0.01, logFC = c(1, 1, -1, -1, 1, -1, 0), pct.1 = c(0.5, 0.05, 0.5, 0.5, NA, NA, 0.5), pct.2 = c(0, 0.5, 0.05, 0.5, NA, NA, 0.5), pct.max = c(0.5, 0.5, 0.5, 0.5, 0.2, 0.05, 0.5))
  expect_equal(scDAPP:::.significant_de_index(toy, 0.1, 0, 0.1), c(TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(scDAPP:::.significant_de_index(toy[1:4, -5], 0.1, 0, 0.1), c(TRUE, FALSE, FALSE, TRUE))   # a table from before pct.max
})
