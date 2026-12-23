test_that("directions do not depend on the order of the formula", {
  a <- run_de(dir_object(), dir_md, transform(dir_comps, formula = "~ Condition + Batch", label = c("x", "y", "z")))
  b <- run_de(dir_object(), dir_md, transform(dir_comps, formula = "~ Batch + Condition", label = c("x", "y", "z")))
  key <- function(d) d[order(d$label, d$cluster, d$gene_symbol), c("logFC", "PValue")]
  expect_equal(unname(as.matrix(key(a))), unname(as.matrix(key(b))), tolerance = 1e-6)
})

test_that("composition directions", {
  more <- sim_object(dir_md, share = function(row) if (row$Condition == "KO") c(3, 1, 1) else c(1, 1, 1), cells = 100)
  res <- quiet(compositional_analysis_module(more, dir_comps, dir_md, out_dir(), "seurat_clusters", "propeller"))$composition_results
  one <- res[res$cluster == "1", ]
  expect_equal(sign(one$Tstatistic[match(c("KO_vs_WT", "KO_vs_HET", "HET_vs_KO"), one$label)]), c(1, 1, -1))
  ko <- one[one$label == "KO_vs_WT", ]
  expect_equal(c(ko$PropMean_c1, ko$PropMean_c0), c(0.6, 1 / 3), tolerance = 0.05)
})
