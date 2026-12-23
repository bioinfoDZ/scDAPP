# Positive always means "higher on the + side", in every step and for every test.
# Truth: KO raises set A and lowers set B. HET raises set C. WT is the baseline.

md <- sim_metadata(Condition = c("WT", "HET", "KO"), n = 4)
md$Batch <- rep(c("b1", "b2"), 6)
md$Patient <- rep(paste0("P", 1:4), 3)
truth <- list(WT = c(A = 0, B = 0, C = 0), HET = c(A = 0, B = 0, C = 1.5), KO = c(A = 1.5, B = -1.5, C = 0))
obj <- sim_object(md, effect = function(row) truth[[row$Condition]])
comps <- data.frame(c0 = c("WT", "HET", "KO"), c1 = c("KO", "KO", "HET"))   # the last row is the second one reversed

expected <- function(label) {
  p <- strsplit(sub("__.*", "", label), "_vs_")[[1]]
  truth[[p[1]]] - truth[[p[2]]]
}
check_directions <- function(test, comps) {
  de <- run_de(obj, md, comps, test)
  lfc <- set_lfc(de)
  expect_setequal(unique(lfc$label), normalize_comps(comps)$label)
  for (i in seq_len(nrow(lfc))) {
    want <- expected(lfc$label[i])[[lfc$set[i]]]
    expect_lt(abs(lfc$logFC[i] - want), if (test == "wilcox") 1.1 else 0.6)
    if (want != 0) expect_equal(sign(lfc$logFC[i]), sign(want))
  }
  # Each comparison starts its own workers, so the other tests check one row that has both directions
  if (test != "EdgeR-LRT") { comps <- comps[1, ]; de <- de[de$label == normalize_comps(comps)$label, ] }
  dir <- out_dir()
  gsea <- quiet(pathwayanalysis_crosscondition_module(de, sim_pathways(), md, comps, 0.05, "SIM", 1L, dir))$pathway_results
  ora <- quiet(ORA_crosscondition_module(de, sim_pathways(), md, comps, 0.1, 0, 0.1, 0.05, "SIM", 1L, dir))
  for (lab in unique(de$label)) {
    want <- expected(lab); want <- want[want != 0]
    g <- gsea[gsea$label == lab & gsea$pathway %in% names(want), ]
    expect_gt(nrow(g), 0)
    expect_equal(sign(g$NES), sign(unname(want[g$pathway])))
    o <- ora[ora$label == lab & ora$ID %in% names(want), ]
    expect_gt(nrow(o), 0)
    side <- strsplit(sub("__.*", "", lab), "_vs_")[[1]]
    expect_equal(o$Direction, unname(ifelse(want[o$ID] > 0, side[1], side[2])))
  }
}

for (test in c("EdgeR-LRT", "EdgeR-QLF", "DESeq2", "wilcox")) test_that(paste(test, "directions"), check_directions(test, comps))
test_that("Dream directions", check_directions("Dream", transform(comps, formula = "~ Condition + (1|Patient)")))
test_that("directions do not depend on the order of the formula", {
  a <- run_de(obj, md, transform(comps, formula = "~ Condition + Batch", label = c("x", "y", "z")))
  b <- run_de(obj, md, transform(comps, formula = "~ Batch + Condition", label = c("x", "y", "z")))
  key <- function(d) d[order(d$label, d$cluster, d$gene_symbol), c("logFC", "PValue")]
  expect_equal(key(a), key(b), tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("composition directions", {
  more <- sim_object(md, share = function(row) if (row$Condition == "KO") c(3, 1, 1) else c(1, 1, 1), cells = 100)
  res <- quiet(compositional_analysis_module(more, comps, md, out_dir(), "seurat_clusters", "propeller"))$composition_results
  one <- res[res$cluster == "1", ]
  expect_equal(sign(one$Tstatistic[match(c("KO_vs_WT", "KO_vs_HET", "HET_vs_KO"), one$label)]), c(1, 1, -1))
  ko <- one[one$label == "KO_vs_WT", ]
  expect_equal(c(ko$PropMean_c1, ko$PropMean_c0), c(0.6, 1 / 3), tolerance = 0.02)
})
