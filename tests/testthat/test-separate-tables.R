# write_separate_tables: the files of scDAPP v1.3.1, next to the joined tables
# The expected columns are those that v1.3.1 itself wrote for such an object (checked on 2026-12-24)

md <- sim_metadata(Condition = c("WT", "KO", "OE"), n = 3); obj <- sim_object(md, function(row) c(A = 2.5 * (row$Condition == "KO"), B = 1.5 * (row$Condition == "OE")), cells = 120)
comps <- data.frame(c0 = "WT", c1 = c("KO", "OE")); sets <- sim_sets()
pathways <- do.call(rbind, lapply(names(sets), function(s) data.frame(gs_cat = "H", gs_subcat = "HALLMARK", gs_name = s, gene_symbol = sets[[s]])))
csv <- function(d) sort(list.files(d, "[.]csv$", recursive = TRUE)); rd <- function(...) read.csv(file.path(...), check.names = FALSE); de_dir <- "differentialexpression_crosscondition"; ora_dir <- "overrepresentation_pathway_analysis"; gsea_dir <- "pathwayanalysis_crosscondition"; comp_dir <- "compositional_proportion_analysis"
stats_of <- list(`EdgeR-LRT` = c("logFC", "logCPM", "LR", "PValue", "FDR"), DESeq2 = c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"))
shares <- c("pct.1", "pct.2", "pct.diff", "weight")

for (test in names(stats_of)) test_that(paste("pseudobulk DE has a table per comparison and cluster, with the counts of the compared samples:", test), {
  if (test == "DESeq2") skip_if_not_installed("DESeq2"); d <- out_dir(); de <- run_de(obj, md, comps, test, outdir_int = d); dir <- file.path(d, de_dir)
  expect_setequal(grep("^crosscondition_DE", csv(dir), value = TRUE, invert = TRUE), c(outer(c("KO_vs_WT", "OE_vs_WT"), c("/cluster_1.csv", "/cluster_2.csv", "/cluster_3.csv", "_numDEGs_summary.csv"), paste0)))
  x <- rd(dir, "OE_vs_WT/cluster_2.csv"); used <- md$Code[md$Condition %in% c("WT", "OE")]; expect_equal(names(x), c("gene_symbol", stats_of[[test]], shares, paste0("normcounts_", used), paste0("rawcounts_", used)))
  all <- rd(dir, grep("_all.csv", csv(dir), value = TRUE)); expect_equal(x, `rownames<-`(all[all$label == "OE_vs_WT" & all$cluster == "cluster_2", names(x)], NULL))
  n <- rd(dir, "KO_vs_WT_numDEGs_summary.csv"); expect_equal(names(n), c("", "Cluster", "KO", "WT")); s <- rd(dir, grep("^cross.*numDEGs", csv(dir), value = TRUE)); s <- s[s$label == "KO_vs_WT", ]; expect_equal(n[-1], data.frame(Cluster = s$cluster, KO = s$n_up, WT = s$n_down)); expect_gte(min(n$KO), 15)
})

test_that("single-cell DE has the columns of FindMarkers()", {
  d <- out_dir(); run_de(obj, md, comps[1, ], "wilcox", outdir_int = d); expect_equal(names(rd(d, de_dir, "KO_vs_WT/cluster_1.csv")), c("gene_symbol", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "pct.diff", "weight"))
})

test_that("tables of an earlier run in the folder go away, other files stay", {
  d <- out_dir(); old <- file.path(d, de_dir, "KO_vs_WT"); dir.create(old, recursive = TRUE); for (f in c("cluster_9.csv", "9.csv", "my_genes.csv", "cluster_9_notes.csv")) writeLines("x", file.path(old, f))
  run_de(obj, md, comps[1, ], outdir_int = d, write_separate_tables = FALSE); expect_length(list.files(old), 4)   # nothing is written or removed
  run_de(obj, md, comps[1, ], outdir_int = d); expect_setequal(list.files(old), c("cluster_1.csv", "cluster_2.csv", "cluster_3.csv", "my_genes.csv", "cluster_9_notes.csv"))
})

test_that("the joined tables have everything, and are the same without the separate files", {
  skip_if_not_installed("clusterProfiler"); run <- function(d, ...) quiet({
    de <- run_de(obj, md, comps, outdir_int = d, ...); pathwayanalysis_crosscondition_module(de, pathways, md, pathway_padj_thres = 0.1, workernum = 1, outdir_int = d, ...); ORA_crosscondition_module(de, pathways, md, pathway_padj_thres = 0.1, workernum = 1, outdir_int = d, ...)
    for (test in c("propeller", "chisq")) { compositional_analysis_module(obj, comps, md, d, "seurat_clusters", test, ...); file.rename(file.path(d, comp_dir, "composition_results.csv"), file.path(d, comp_dir, paste0(test, ".csv"))) }
  })
  a <- out_dir(); b <- out_dir(); run(a); run(b, write_separate_tables = FALSE); expect_length(grep("_vs_", csv(b), value = TRUE), 0); expect_length(setdiff(csv(b), csv(a)), 0); for (f in csv(b)) expect_identical(readLines(file.path(a, f)), readLines(file.path(b, f)), label = f)
  gsea <- rd(a, gsea_dir, "pathway_results.csv"); x <- rd(a, gsea_dir, "KO_vs_WT/HALLMARK/cluster_1/pathwaytable.csv"); expect_equal(names(x), c("pathway", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge")); expect_equal(x, `rownames<-`(gsea[gsea$label == "KO_vs_WT" & gsea$cluster == "cluster_1", names(x)], NULL))
  ora <- rd(a, ora_dir, "ora_results.csv"); x <- rd(a, ora_dir, "KO_vs_WT/HALLMARK/significantpathways_cluster_1.csv"); expect_true(all(c("ID", "GeneRatio", "p.adjust", "geneID", "Count", "Direction") %in% names(x))); x$qvalue <- as.numeric(x$qvalue); expect_equal(x, `rownames<-`(ora[ora$label == "KO_vs_WT" & ora$cluster == "cluster_1", names(x)], NULL)); expect_equal(length(grep("significantpathways", csv(a))), nrow(unique(ora[c("label", "cluster", "pathway_category")])))
  # composition: v1.3.1's columns, also when the model has more than the two groups
  x <- rd(a, comp_dir, "Propellertest/KO_vs_WT/CompositionAnalysis.csv")[-1]; expect_equal(names(x), c("BaselineProp.clusters", "BaselineProp.Freq", "PropMean.KO", "PropMean.WT", "PropRatio", "Tstatistic", "P.Value", "FDR")); j <- rd(a, comp_dir, "propeller.csv"); j <- j[j$label == "KO_vs_WT", ]
  expect_equal(unname(as.list(x[-1])), unname(as.list(j[c("BaselineProp", "PropMean_c1", "PropMean_c0", "PropRatio", "Tstatistic", "P.Value", "FDR")]))); two <- obj$Condition != "OE"; expect_equal(x$BaselineProp.Freq, as.numeric(prop.table(table(obj$seurat_clusters[two]))[as.character(j$cluster)]))
  x <- rd(a, comp_dir, "2PropZtest/KO_vs_WT/CompositionAnalysis.csv")[-1]; expect_equal(names(x), c("cluster", "c1prop", "c2prop", "asin_ratio", "difference", "p", "FDR")); j <- rd(a, comp_dir, "chisq.csv"); j <- j[j$label == "KO_vs_WT", ]; expect_equal(x$c2prop, j$PropMean_c0); expect_equal(x$p, j$P.Value); expect_equal(j$BaselineProp, as.numeric(prop.table(table(obj$seurat_clusters[two]))[as.character(j$cluster)]))
})

test_that("a comparison without two sides gets its tables too", {
  md4 <- sim_metadata(Genotype = c("WT", "KO"), Drug = c("no", "yes"), n = 2); o4 <- sim_object(md4, function(row) c(A = 2 * (row$Condition == "KO_yes")), cells = 90); d <- out_dir()
  run_de(o4, md4, data.frame(contrast = "(KO_yes - KO_no) - (WT_yes - WT_no)", label = "interaction"), outdir_int = d); quiet(compositional_analysis_module(o4, data.frame(contrast = "(KO_yes - KO_no) - (WT_yes - WT_no)", label = "interaction"), md4, d, "seurat_clusters", "propeller"))
  x <- rd(d, de_dir, "interaction/cluster_1.csv"); expect_equal(sum(startsWith(names(x), "rawcounts_")), 8); expect_equal(names(rd(d, de_dir, "interaction_numDEGs_summary.csv"))[2], "Cluster"); expect_equal(names(rd(d, comp_dir, "Propellertest/interaction/CompositionAnalysis.csv"))[2:3], c("BaselineProp.clusters", "BaselineProp.Freq"))
})

test_that("the markers of the samples are found again in a resumed run, with or without separate files", {
  read <- scDAPP:::.read_sample_markers; d <- out_dir(); m <- list(`01` = data.frame(p_val = c(1e-5, 0.01), cluster = 0:1, gene = c("a", "b")), `1` = data.frame(p_val = 0.02, cluster = 0L, gene = "c"))
  expect_equal(lengths(read(d, c("01", "1"))), c(`01` = 0L, `1` = 0L)); for (s in names(m)) write.csv(m[[s]], file.path(d, paste0(s, "_clustermarkers.csv")), quote = FALSE, row.names = FALSE); expect_equal(read(d, c("01", "1")), m)
  d <- out_dir(); write.csv(dplyr::bind_rows(m, .id = "Sample"), file.path(d, "all_samples_clustermarkers.csv"), quote = FALSE, row.names = FALSE); expect_equal(read(d, c("01", "1")), m); expect_equal(nrow(read(d, "other")$other), 0)
})
