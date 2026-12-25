# What an integrated object has of the clusters of each cutoff
md <- sweep_metadata(); parts <- sweep_samples(md)

for (method in c("RISC_Fast", "HarmonyIntegration")) test_that(paste("the object has the clusters of every cutoff, with what they were made from:", method), {
  if (method == "RISC_Fast") skip_if_not_installed("RISC") else skip_if_not_installed("harmony")
  local_mocked_bindings(.stability_picks = fixed_picks, .package = "scDAPP"); d <- out_dir(); r <- run_sweep(parts, d, method); o <- r$sobjint; p <- r$auto_selection$picks
  expect_true(all(p$column %in% names(o@meta.data))); expect_identical(o$seurat_clusters, stats::setNames(o@meta.data[[p$column[2]]], colnames(o))); expect_identical(as.character(SeuratObject::Idents(o)), as.character(o$seurat_clusters)); expect_identical(o@misc$scDAPP$stability_cutoffs, p)
  expect_false(p$cluster_reduction[1] == p$cluster_reduction[2]); for (k in 1:2) { expect_identical(rownames(Seurat::Embeddings(o, p$cluster_reduction[k])), colnames(o)); expect_equal(ncol(Seurat::Embeddings(o, p$umap_reduction[k])), 2) }
  expect_equal(ncol(Seurat::Embeddings(o, p$cluster_reduction[1])), 8); expect_equal(nlevels(o@meta.data[[p$column[1]]]), p$n_clusters[1]); expect_false(anyDuplicated(vapply(o@reductions, Seurat::Key, "")) > 0)
  # the clusters, embedding and UMAP are those of a run with these settings
  alone <- run_sweep(parts, out_dir(), method, pcs_int = 8, res_int = 1.5)$sobjint[, colnames(o)]; expect_equal(as.character(alone$seurat_clusters), as.character(o@meta.data[[p$column[1]]])); gap <- function(a, b) max(abs(dist(a) - dist(b))); cfg <- r$config
  expect_lt(gap(Seurat::Embeddings(alone, cfg$cluster_reduction)[, 1:8], Seurat::Embeddings(o, p$cluster_reduction[1])), 1e-6); expect_equal(unname(Seurat::Embeddings(alone, cfg$umap_reduction)), unname(Seurat::Embeddings(o, p$umap_reduction[1])), tolerance = 0.2)
  if (method != "RISC_Fast") return()
  # other cutoffs in a rerun: no new sweep or integration, and columns that are not used any more go away
  saved <- file.path(d, "int", "cluster_stability"); time <- file.mtime(file.path(saved, "perparam_meanscores.csv")); only_main <- function(...) { x <- fixed_picks(...); x[1, names(x) != "cutoff" & names(x) != "main"] <- x[2, names(x) != "cutoff" & names(x) != "main"]; x }
  local_mocked_bindings(.stability_picks = only_main, run_risc_integration = function(...) stop("integrated again"), cluster_stability_sweep = function(...) stop("swept again"), .package = "scDAPP")
  again <- run_sweep(parts, d, method, cutoffs = c(0.5, 0.6)); o2 <- again$sobjint; p2 <- again$auto_selection$picks; expect_equal(p2$cutoff, c(0.5, 0.6)); expect_equal(file.mtime(file.path(saved, "perparam_meanscores.csv")), time); expect_equal(grep("RISC_Louvain", names(o2@meta.data), value = TRUE), p$column[2]); expect_equal(read.csv(file.path(saved, "stability_cutoffs.csv"))$cutoff, c(0.5, 0.6))
  on_disk <- read_scdapp_object(file.path(d, "int", "data_objects", "Seurat-object_integrated")); expect_setequal(names(on_disk@reductions), c("pca", "umap"))
  # comparative_module() uses the embedding and UMAP of the clusters it is given
  skip_if_not_installed("miloR"); m <- quiet(comparative_module(o, md, data.frame(c0 = "WT", c1 = "KO"), out_dir(), p$column[1], run_pathways = FALSE, render_html = FALSE, verbose = FALSE)); expect_equal(m$milo$d, 8)
})
