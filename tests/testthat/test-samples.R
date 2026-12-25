# Steps that run once per sample: doublets, QC plots, and SCT data in single-cell DE

test_that("a DoubletFinder failure is kept for the report, and QC plots do not hold the object", {
  skip_if_not_installed("DoubletFinder"); set.seed(1); g <- c("MT-CO1", paste0("g", 1:400)); m <- matrix(rnbinom(length(g) * 300, mu = rep(rlnorm(length(g), 0.5, 1), 300), size = 3), length(g), dimnames = list(g, paste0("X", 1:300)))
  o <- quiet(add_per_sample_qc_metadata(Seurat::CreateSeuratObject(methods::as(m, "dgCMatrix")))); o$orig.ident <- "s1"
  local_mocked_bindings(doubletfinderwrapper = function(...) stop("no doublets today"), .prefilter_cluster_seurat = function(sobj, ...) sobj, .package = "scDAPP"); d <- out_dir()
  r <- quiet(per_sample_qc_module(o, "s1", 0, 0, 100, 100, TRUE, TRUE, TRUE, 3, -5, doubletFinder = TRUE, qctmp_path = file.path(d, "s1.qs2"), qc_pdf_path = file.path(d, "s1.pdf")))
  expect_equal(r$af$doubletfinder_error, "no doublets today"); expect_match(attr(r, "warnings"), "DoubletFinder failed for s1, so no doublets were removed", all = FALSE); expect_false("DoubletFinder_doublet" %in% r$af$filtersummary$FilterReason)
  expect_s3_class(r$af$vln_umi, "scdapp_drawing"); expect_s3_class(r$af$globalfilter.libsize$plot, "scdapp_drawing"); expect_lt(length(serialize(r$af, NULL)), 5e6)
})

test_that("single-cell DE works on SCT data of several samples", {
  md <- sim_metadata(Condition = c("WT", "KO"), n = 2); o <- sim_object(md, function(row) c(A = 2 * (row$Condition == "KO")), cells = 90)
  parts <- quiet(lapply(Seurat::SplitObject(o, "Code"), function(x) { x <- Seurat::CreateSeuratObject(Seurat::GetAssayData(x, assay = "RNA", layer = "counts"), meta.data = x@meta.data); Seurat::SCTransform(x, verbose = FALSE, min_cells = 1) })); attr(parts, "warnings") <- NULL
  s <- quiet(merge(parts[[1]], parts[-1])); s$Code <- factor(s$Code, levels = md$Code); expect_gt(length(levels(s[["SCT"]])), 1)
  de <- quiet(de_across_conditions_module(s, md, data.frame(c0 = "WT", c1 = "KO"), "seurat_clusters", FALSE, "wilcox", assay = "SCT", slot = "data", cluster_prefix = TRUE))
  expect_setequal(de$cluster, paste0("cluster_", 1:3)); expect_equal(nrow(attr(de, "untested")), 0); up <- de[de$gene_symbol %in% sim_sets()$A, ]; expect_gt(mean(up$logFC), 0.5)
})
