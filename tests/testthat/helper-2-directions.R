# Shared by the test-directions-*.R files, which are split so that they can run side by side.
# Positive always means "higher on the + side", in every step and for every test.
# Truth: KO raises set A and lowers set B. HET raises set C. WT is the baseline.

dir_md <- sim_metadata(Condition = c("WT", "HET", "KO"), n = 4)
dir_md$Batch <- rep(c("b1", "b2"), 6)
dir_md$Patient <- rep(paste0("P", 1:4), 3)
dir_truth <- list(WT = c(A = 0, B = 0, C = 0), HET = c(A = 0, B = 0, C = 1.5), KO = c(A = 1.5, B = -1.5, C = 0))
dir_object <- function() sim_object(dir_md, effect = function(row) dir_truth[[row$Condition]])
dir_comps <- data.frame(c0 = c("WT", "HET", "KO"), c1 = c("KO", "KO", "HET"))   # the last row is the second one reversed

expected <- function(label) {
  p <- strsplit(sub("__.*", "", label), "_vs_")[[1]]
  dir_truth[[p[1]]] - dir_truth[[p[2]]]
}
check_directions <- function(test, comps = dir_comps) {
  md <- dir_md; obj <- dir_object()
  de <- run_de(obj, md, comps, test)
  lfc <- set_lfc(de)
  expect_setequal(unique(lfc$label), normalize_comps(comps, dir_md)$label)
  for (i in seq_len(nrow(lfc))) {
    want <- expected(lfc$label[i])[[lfc$set[i]]]
    expect_lt(abs(lfc$logFC[i] - want), if (test == "wilcox") 1.1 else 0.6)
    if (want != 0) expect_equal(sign(lfc$logFC[i]), sign(want))
  }
  # Each comparison starts its own workers, so the other tests check one row that has both directions
  if (test != "EdgeR-LRT") { comps <- comps[1, ]; de <- de[de$label == normalize_comps(comps, dir_md)$label, ] }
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
