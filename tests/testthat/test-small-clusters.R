# Clusters with few cells: which samples are used, and what is said about clusters that are not tested

md <- sim_metadata(Condition = c("WT", "KO"), n = 3); comps <- data.frame(c0 = "WT", c1 = "KO", label = "KO_vs_WT")
obj <- sim_object(md, function(row) c(A = 2 * (row$Condition == "KO")), cells = 90, seed = 3)
# cluster 2: sample s1 has 4 cells; cluster 3: only s4 has cells of KO
drop <- unlist(list(tail(which(obj$Code == "s1" & obj$seurat_clusters == 2), -4), which(obj$Code %in% c("s5", "s6") & obj$seurat_clusters == 3))); obj <- obj[, -drop]

test_that("a sample with few cells in a cluster is left out there, and only there", {
  de <- run_de(obj, md, comps); used <- lapply(attr(de, "counts"), function(x) colnames(x$rawcounts))
  expect_equal(used$cluster_1, md$Code); expect_equal(used$cluster_2, setdiff(md$Code, "s1"))
  all <- run_de(obj, md, comps, crossconditionDE_min.cells = 1); expect_equal(colnames(attr(all, "counts")$cluster_2$rawcounts), md$Code)
  same <- function(x) { x <- x[x$cluster == "cluster_1", ]; x <- x[order(x$gene_symbol), ]; lapply(stats::setNames(names(x), names(x)), function(v) x[[v]]) }; expect_equal(same(de), same(all))
})

test_that("a cluster is not tested when too few samples are left for the formula", {
  md <- sim_metadata(Condition = c("WT", "KO"), n = 4); md$Age <- c(41, 66, 52, 38, 70, 59, 47, 63); age <- data.frame(formula = "~ Condition + Age", contrast = "Age", label = "age")
  o <- sim_object(md, cells = 90, seed = 4); few <- function(codes) o[, -unlist(lapply(codes, function(s) tail(which(o$Code == s & o$seurat_clusters == 2), -4)))]
  one_df <- few(c("s1", "s2", "s5", "s6")); de <- run_de(one_df, md, age); why <- attr(de, "untested"); expect_equal(why$cluster, "cluster_2"); expect_match(why$reason, "too few samples are left")
  expect_setequal(run_de(one_df, md, age, crossconditionDE_min.cells = 1)$cluster, paste0("cluster_", 1:3))
  de <- run_de(few(c("s1", "s5", "s6")), md, age); expect_setequal(de$cluster, paste0("cluster_", 1:3))   # 5 samples, 3 coefficients
  p <- quiet(scDAPP:::.de_report_plots(o, de, scDAPP:::.resolve_comparisons(age, md), "seurat_clusters", TRUE, "RNA", "data", TRUE, crosscondition_de_threshold_defaults(TRUE), NULL, out_dir()))$age; expect_equal(p$fewer_samples, "cluster_2 (5 of 8)")
  # One degree of freedom from the start: the design of the study decides
  small <- md[c(1, 2, 5, 6), ]; expect_setequal(run_de(o[, o$Code %in% small$Code], small, age)$cluster, paste0("cluster_", 1:3))
})

test_that("counts and shares of expressing cells are those of the cells", {
  de <- run_de(obj, md, comps); m <- Seurat::GetAssayData(obj, assay = "RNA", layer = "counts"); at <- function(s, k) which(obj$Code %in% s & obj$seurat_clusters == k)
  x <- attr(de, "counts")$cluster_2$rawcounts; for (s in colnames(x)) expect_equal(x[, s], Matrix::rowSums(m[rownames(x), at(s, 2)]))
  one <- de[de$cluster == "cluster_2", ]; expect_equal(one$pct.1, unname(Matrix::rowMeans(m[one$gene_symbol, at(paste0("s", 4:6), 2)] > 0))); expect_equal(one$pct.2, unname(Matrix::rowMeans(m[one$gene_symbol, at(paste0("s", 1:3), 2)] > 0)))
})

test_that("a cluster that was not tested is not shown as a cluster without DEGs", {
  d <- out_dir(); de <- run_de(obj, md, comps, outdir_int = d); why <- attr(de, "untested"); expect_equal(why$cluster, "cluster_3"); expect_match(why$reason, "fewer than two samples in KO with at least 10 cells")
  s <- read.csv(list.files(d, "^crosscondition_DE.*numDEGs_summary", recursive = TRUE, full.names = TRUE)); expect_equal(is.na(s$n_up), c(FALSE, FALSE, TRUE)); expect_equal(nzchar(s$not_tested) & !is.na(s$not_tested), c(FALSE, FALSE, TRUE))
  p <- quiet(scDAPP:::.de_report_plots(obj, de, scDAPP:::.resolve_comparisons(comps, md), "seurat_clusters", TRUE, "RNA", "data", TRUE, crosscondition_de_threshold_defaults(TRUE), NULL, out_dir()))$KO_vs_WT
  expect_equal(is.na(p$numdegs_kable$KO_high), c(FALSE, FALSE, TRUE)); expect_equal(p$untested$cluster, "cluster_3"); expect_true("  not tested" %in% unlist(lapply(ggplot2::ggplot_build(p$deg_count_barplot)$data, `[[`, "label")))
})

test_that("the files have the counts of each sample as columns, and NA where a sample was not used", {
  d <- out_dir(); de <- run_de(obj, md, comps, outdir_int = d); x <- read.csv(list.files(d, "_all.csv", recursive = TRUE, full.names = TRUE)); expect_equal(nrow(x), nrow(de))
  expect_true(all(paste0(rep(c("rawcounts_", "normcounts_"), each = 6), md$Code) %in% names(x))); expect_true(all(is.na(x$rawcounts_s1[x$cluster == "cluster_2"]))); expect_false(anyNA(x$rawcounts_s1[x$cluster == "cluster_1"]))
  expect_false(any(grepl("counts_", names(de)))); expect_equal(x$rawcounts_s4[1:5], unname(attr(de, "counts")$cluster_1$rawcounts[x$gene_symbol[1:5], "s4"]))
})

test_that("single-cell mode names the group without enough cells, and works with one cluster", {
  one <- obj[, obj$seurat_clusters != 3 | obj$Condition == "WT"]; de <- run_de(one, md, comps, "wilcox"); expect_match(attr(de, "untested")$reason, "fewer than 5 cells in KO")
  one <- obj[, obj$seurat_clusters == 1]; one$seurat_clusters <- droplevels(one$seurat_clusters)
  r <- quiet(comparative_module(one, md, comps, out_dir(), "seurat_clusters", integration_method = "HarmonyIntegration", Pseudobulk_mode = FALSE, run_pathways = FALSE, verbose = FALSE)); expect_true(file.exists(r$html))
})

test_that("single-cell composition gives the plain ratio and Benjamini-Hochberg FDR", {
  r <- quiet(compositional_analysis_module(obj, comps, md, out_dir(), "seurat_clusters", "chisq"))$composition_results
  n <- table(obj$seurat_clusters, obj$Condition); p <- sweep(n, 2, colSums(n), "/"); expect_equal(r$PropRatio, unname(p[r$cluster, "KO"] / p[r$cluster, "WT"])); expect_equal(r$FDR, p.adjust(r$P.Value, "BH"))
})

test_that("weights keep their sign when every gene on one side has p = 0", {
  s <- c(a = Inf, b = Inf, c = -3, d = -5); w <- quiet(fix_underflow(s, c(a = 1, b = 2, c = -1, d = -2))); attr(w, "warnings") <- NULL; expect_true(all(w[c("a", "b")] > 0)); expect_gt(w["b"], w["a"]); expect_equal(w[c("c", "d")], s[c("c", "d")])
  w <- quiet(fix_underflow(c(x = 2, y = -Inf, z = -Inf), c(x = 1, y = -1, z = -3))); expect_true(all(w[c("y", "z")] < 0)); expect_lt(w["z"], w["y"])
})
