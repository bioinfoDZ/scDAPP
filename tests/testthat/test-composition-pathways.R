# Composition, GSEA and ORA on comparisons of any kind

md <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 3); md$Patient <- rep(paste0("P", 1:3), 4)
# The drug grows cluster 1 in KO only: 1/3 to 0.6
share <- function(row) c(if (row$Condition == "Drug_KO") 3 else 1, 1, 1)
effect <- function(row) c(A = 2 * (row$Condition == "Drug_KO"), B = -2 * (row$Condition == "Drug_KO"))
obj <- sim_object(md, effect, share, cells = 150)
TG <- "~ Treatment * Genotype"
comps <- data.frame(formula = c(TG, TG, TG, TG, "~ Condition", "~ Treatment + Genotype"),
                    contrast = c("Drug - Vehicle", "Drug - Vehicle + Drug:KO", "Drug:KO", "KO - WT", "(Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)", "KO - WT"),
                    label = c("drug_WT", "drug_KO", "interaction", "KO_in_vehicle", "interaction_C", "KO"))
comp <- quiet(compositional_analysis_module(obj, comps, md, out_dir(), "seurat_clusters", "propeller"))
one <- comp$composition_results[comp$composition_results$cluster == "1", ]; one <- one[match(comps$label, one$label), ]

test_that("propeller means come from the samples that are compared", {
  expect_equal(one$PropMean_c1, c(1 / 3, 0.6, NA, 1 / 3, NA, (1 / 3 + 0.6) / 2), tolerance = 0.12)
  expect_equal(one$PropMean_c0, c(1 / 3, 1 / 3, NA, 1 / 3, NA, 1 / 3), tolerance = 0.12)
  expect_equal(one$PropRatio, one$PropMean_c1 / one$PropMean_c0)
  expect_equal(one$up_label, c("Drug", "Drug", "Up", "KO", "Up", "KO"))
  expect_gt(one$Tstatistic[2], 3); expect_gt(one$Tstatistic[3], 2); expect_lt(one$P.Value[2], 0.01); expect_gt(one$P.Value[1], 0.01)
  expect_equal(one$P.Value[3], one$P.Value[5])
})

test_that("clusters are ordered by ratio, or by t-statistic without two sides", {
  r <- comp$composition_results; expect_false(is.unsorted(-r$PropRatio[r$label == "drug_KO"])); expect_false(is.unsorted(-r$Tstatistic[r$label == "interaction"]))
})

test_that("composition heatmaps show the compared samples, with a bar that fits", {
  h <- comp$composition_plots
  expect_setequal(colnames(h$drug_KO@matrix), md$Code[md$Genotype == "KO"]); expect_equal(ncol(h$interaction@matrix), 12); expect_equal(ncol(h$KO@matrix), 12)
  expect_equal(names(h$drug_KO@right_annotation@anno_list), "Proportions"); expect_equal(names(h$interaction@right_annotation@anno_list), "t-statistic")
  for (p in h) expect_silent({ pdf(NULL); ComplexHeatmap::draw(p); dev.off() })
})

test_that("paired propeller runs on every kind of contrast, and a missing group skips only its rows", {
  res <- quiet(compositional_analysis_module(obj, transform(comps, formula = paste(formula, "+ (1|Patient)")), md, out_dir(), "seurat_clusters", "propeller"))$composition_results
  expect_setequal(unique(res$label), comps$label)
  gone <- obj[, !obj$Code %in% md$Code[md$Condition == "Drug_KO"]]
  part <- quiet(compositional_analysis_module(gone, comps, md, out_dir(), "seurat_clusters", "propeller"))
  expect_setequal(unique(part$composition_results$label), c("drug_WT", "KO_in_vehicle", "KO"))
  expect_match(attr(part, "warnings"), "'interaction': no samples left in Drug_KO", all = FALSE)
})

test_that("GSEA and ORA name the directions, and use the samples of the comparison", {
  use <- comps[c(2, 3), ]
  de <- run_de(obj, md, use)
  gsea <- quiet(pathwayanalysis_crosscondition_module(de, sim_pathways(), md, pwaycats = "SIM", outdir_int = out_dir(), pathway_padj_thres = 0.05))$pathway_results
  ora <- quiet(ORA_crosscondition_module(de, sim_pathways(), md, pwaycats = "SIM", outdir_int = out_dir(), pathway_padj_thres = 0.05))
  for (lab in use$label) {
    g <- gsea[gsea$label == lab & gsea$pathway %in% c("A", "B"), ]; expect_equal(sign(g$NES), ifelse(g$pathway == "A", 1, -1))
    o <- ora[ora$label == lab & ora$ID %in% c("A", "B"), ]; expect_gt(nrow(o), 0)
    names <- if (lab == "drug_KO") c("Drug", "Vehicle") else c("Up", "Down"); expect_equal(o$Direction, ifelse(o$ID == "A", names[1], names[2]))
  }
  figs <- pathway_comparison_figures(gsea, "interaction", de, md)
  heat <- figs$heatmaps$SIM[[1]]$heatmap; expect_equal(ncol(heat@matrix), 12); expect_true("Condition" %in% names(heat@top_annotation@anno_list))
  legacy <- pathway_comparison_figures(gsea, "interaction", legacy = TRUE)$summary$SIM; expect_equal(names(legacy), c("Up", "Down"))
  # a table made before the directions had names, with an old DESeq2-style contrast
  old <- transform(de[de$label == "drug_KO", setdiff(names(de), c("up_label", "down_label", "pct.max"))], c0 = "Vehicle_KO", c1 = "Drug_KO", formula = "~ Condition", contrast = "Condition;Drug_KO;Vehicle_KO")
  expect_equal(scDAPP:::.comparisons_in(old)$up_label, "Drug_KO")
  view <- scDAPP:::.view_from_table(scDAPP:::.comparisons_in(old), md); expect_setequal(view$samples$Code, md$Code[md$Genotype == "KO"])
})

test_that("no PDF of pathway plots is without pages, also in single-cell mode, which has no sample heatmaps", {
  pages <- function(de, padj = 0.05) {
    dir <- out_dir(); quiet(pathwayanalysis_crosscondition_module(de, sim_pathways(), md, pwaycats = "SIM", outdir_int = dir, pathway_padj_thres = padj))
    f <- list.files(dir, "\\.pdf$", recursive = TRUE, full.names = TRUE)
    n <- vapply(f, function(x) sum(grepl("/Type /Page ", readLines(x, warn = FALSE), fixed = TRUE, useBytes = TRUE)), 1L, USE.NAMES = FALSE); stats::setNames(n, sub("\\.pdf$", "", basename(f)))
  }
  two <- data.frame(c0 = "Vehicle_KO", c1 = "Drug_KO")
  bulk <- pages(run_de(obj, md, two)); expect_setequal(names(bulk), c("SummaryDotPlots", "LeadingEdgeMeanHeatmaps")); expect_true(all(bulk > 0))
  cells <- pages(run_de(obj, md, two, "wilcox")); expect_named(cells, "SummaryDotPlots"); expect_gt(cells, 0)
  expect_length(pages(run_de(obj, md, two), padj = 0), 0)   # nothing enriched
})
