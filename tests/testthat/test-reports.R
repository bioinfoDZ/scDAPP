# The module reports are made of the sections of the main report, and stored plots do not keep Seurat objects

md <- sim_metadata(Condition = c("WT", "KO"), n = 3)
obj <- sim_object(md, function(row) c(A = 2 * (row$Condition == "KO"), B = -2 * (row$Condition == "KO")), cells = 60)
obj$celltype <- factor(c("CD4 T", "NK", "B")[as.integer(obj$seurat_clusters)]); obj[["umap.harmony"]] <- obj[["umap"]]; obj[["harmony"]] <- obj[["pca"]]
comps <- data.frame(c0 = "WT", c1 = "KO", label = "KO_vs_WT")
report_of <- function(...) { out <- quiet(comparative_module(obj, md, comps, out_dir(), integration_method = "HarmonyIntegration", run_pathways = FALSE, verbose = FALSE, ...)); list(out = out, html = paste(readLines(out$html, warn = FALSE), collapse = "\n")) }
headings <- function(html) trimws(gsub("<[^>]+>|^[0-9.]+", "", gsub("<span class=\"header-section-number\">[^<]*</span>", "", regmatches(html, gregexpr("<h[1-6][^>]*>.*?</h[1-6]>", html, perl = TRUE))[[1]])))

test_that("the comparative report has every plot of the main report's sections", {
  skip_if_not_installed("miloR")
  r <- report_of(grouping_variable = "celltype"); h <- headings(r$html)
  expect_true(all(c("UMAP colored by condition", "UMAP colored by cell groups", "Differential abundance compositional analysis across conditions",
    "Neighborhood size", "Beeswarm of neighborhood log fold changes", "Neighborhood graph on the integrated UMAP", "MA plot", "Significant neighborhoods",
    "Diverging barplot of DEG counts per cluster", "CD4 T", "Pseudobulk heatmap annotated by the model formula", "Top DEG DotPlot by sample (Code)") %in% h))
  expect_false(grepl("integrated clusters?\\b", r$html, ignore.case = TRUE)); expect_match(r$html, "Not part of this run: pathway analysis, ORA")
  expect_true(file.exists(file.path(r$out$outdir, "differentialexpression_crosscondition/plots/KO_vs_WT.pdf"))); expect_false(dir.exists(file.path(r$out$outdir, ".knit")))
})

test_that("single-cell mode shows the heatmap of sample means instead of the pseudobulk heatmap, and no Milo", {
  h <- headings(report_of(grouping_variable = "seurat_clusters", Pseudobulk_mode = FALSE)$html)
  expect_true(any(grepl("plotted after averaging RNA values", h))); expect_true("Cluster_1" %in% h); expect_false(any(grepl("Pseudobulk heatmap|Neighborhood", h)))
})

test_that("both reports and the main report take every section from the same files", {
  used <- function(f) unique(regmatches(x <- paste(readLines(system.file("rmd", f, package = "scDAPP")), collapse = "\n"), gregexpr("(?<=report_section\\(\")[a-z_]+", x, perl = TRUE))[[1]])
  main <- used("scRNAseq_clustering_integration.Rmd")
  expect_setequal(main, c("stability", "umap", "label_transfer", "other_cutoffs", "composition", "milo", "de", "pathway", "ora", "warnings"))
  expect_setequal(used("subset_module_report.Rmd"), c(main, "markers"))   # the main report has more on markers than this section
  expect_setequal(used("comparative_module_report.Rmd"), setdiff(main, c("stability", "label_transfer", "other_cutoffs")))
  for (s in main) expect_true(file.exists(scDAPP:::.report_section(s)))
})

test_that("a finished drawing looks the same as its ggplot, without the Seurat object", {
  p <- quiet(plot_crosscondition_deg_dotplot(obj, paste0("g", 1:10), c0 = "WT", c1 = "KO", assay = "RNA", title = "Dots")); attr(p, "warnings") <- NULL; d <- scDAPP:::.finished_drawing(p)
  size <- function(x) length(serialize(x, NULL)); expect_lt(size(d), size(p) / 5); expect_null(scDAPP:::.finished_drawing(NULL))
  draw <- function(x) { f <- tempfile(fileext = ".png"); grDevices::png(f, 700, 900, res = 100); print(x); grDevices::dev.off(); png::readPNG(f) }
  expect_lt(mean(abs(draw(p) - draw(d))), 0.01)
  de <- quiet(de_across_conditions_module(obj, md, comps, "celltype", TRUE, assay = "RNA", slot = "counts", cluster_prefix = FALSE)); attr(de, "warnings") <- NULL
  plots <- quiet(scDAPP:::.de_report_plots(obj, de, scDAPP:::.resolve_comparisons(comps, md), "celltype", FALSE, "RNA", "data", TRUE, crosscondition_de_threshold_defaults(TRUE), scDAPP:::.metadata_colors(scDAPP:::.read_sample_metadata(md)), out_dir()))
  expect_s3_class(plots$KO_vs_WT$clusters$NK$dots, "scdapp_drawing"); expect_equal(plots$KO_vs_WT$numdegs_kable$Cluster, levels(obj$celltype))
})

test_that("a comparison without any result still has its table and bar plot", {
  none <- data.frame(label = character(), cluster = character(), gene_symbol = character(), logFC = numeric(), FDR = numeric(), pct.1 = numeric(), pct.2 = numeric())
  p <- quiet(scDAPP:::.de_report_plots(obj, none, scDAPP:::.resolve_comparisons(comps, md), "seurat_clusters", TRUE, "RNA", "data", TRUE, crosscondition_de_threshold_defaults(TRUE), NULL, out_dir()))
  expect_equal(p$KO_vs_WT$numdegs_kable, data.frame(Cluster = paste0("cluster_", 1:3), WT_high = 0, KO_high = 0)); expect_length(p$KO_vs_WT$clusters, 0)
})

test_that("a problem in the report does not lose the results", {
  local_mocked_bindings(.de_report_plots = function(...) stop("no plots today"), .package = "scDAPP")
  out <- quiet(comparative_module(obj, md, comps, out_dir(), "celltype", integration_method = "HarmonyIntegration", run_pathways = FALSE, run_milo = FALSE, verbose = FALSE))
  expect_null(out$html); expect_gt(nrow(out$de_results), 0); expect_match(paste(attr(out, "warnings"), collapse = " "), "The HTML report could not be made: no plots today")
})

test_that("the stability table calls the clusters what the reports call them", {
  cells <- paste0("cell", 1:60); size <- c(10, 30, 20)                       # raw names 0, 1, 2; the largest is 1
  ref <- data.frame(barcode = cells, cluster = rep(c("0", "1", "2"), size))
  boot <- ref; boot$cluster[1:5] <- "9"                                      # half of the smallest cluster is lost
  m <- scDAPP:::.stability_metrics_one_param("PCs_1-5.res_0.3", ref, list("Bootstrap-1.PCs_1-5.res_0.3" = boot))$perclust_jaccard_mean
  expect_equal(stats::setNames(m$perclust_jaccard_mean, m$cluster), c("1" = 1, "2" = 1, "3" = 0.5))
  expect_equal(as.character(scDAPP:::.remap_clusters_by_size(ref$cluster))[c(1, 11, 41)], c("3", "1", "2"))
})

test_that("warnings keep the signs of a path in the report", {
  md <- scDAPP:::.warnings_as_list(c("No file in /x/com~apple~Docs/a_b*c", "two\n  lines")); expect_equal(md, c("* No file in /x/com\\~apple\\~Docs/a_b\\*c\n", "* two lines\n"))
  f <- tempfile(fileext = ".md"); writeLines(md, f); html <- paste(system2(rmarkdown::pandoc_exec(), c("-f", "markdown", "-t", "html", shQuote(f)), stdout = TRUE), collapse = " "); expect_match(html, "/x/com~apple~Docs/a_b*c", fixed = TRUE); expect_false(grepl("<sub>|<em>", html))
})
