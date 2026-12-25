# Subsets have clusters of every cutoff too. Here, they have the same PCs, resolutions and names as those of the parent.
md <- sweep_metadata(); parts <- sweep_samples(md)

test_that("subset_module() has the clusters of every cutoff, none of them its parent's, and writes markers and a report", {
  skip_if_not_installed("RISC"); local_mocked_bindings(.stability_picks = fixed_picks, .package = "scDAPP"); o <- run_sweep(parts, out_dir())$sobjint
  o[["predictions"]] <- Seurat::CreateAssayObject(data = methods::as(rbind(T = (o$truth == 1) * 0.9, B = (o$truth != 1) * 0.8, max = 0.9) |> `colnames<-`(colnames(o)), "CsparseMatrix")); keep <- colnames(o)[o$truth != 3]
  run <- function(d, ...) quiet(subset_module(o, md, data.frame(c0 = "WT", c1 = "KO"), d, cells = keep, pcs_int = "auto", res_int = "auto", stability_numreps = 2, stability_sweep_maxPCs = c(4, 8), stability_sweep_res = c(0.1, 1.5), stability_cutoffs = c(0.2, 0.3), stability_main_cutoff = 0.3, run_pathways = FALSE, run_milo = FALSE, verbose = FALSE, ...))
  swept <- function(d, p) read_scdapp_object(file.path(d, "cluster_stability", "reference", "clusters"))[[p]]; umap <- function(x, name) unname(Seurat::Embeddings(x, name)[keep, ]); s <- function(x) as.matrix(Seurat::GetAssayData(x, assay = "predictions", layer = "data"))
  expect_true(all(c("umap", "umap_npc8") %in% names(o@reductions))); d <- out_dir(); r <- run(d); p <- r$stability_cutoffs; x <- r$sobj
  expect_equal(p$column, c("RISC_subset_npc8_res1.5", "RISC_subset_npc4_res0.1")); expect_equal(p$umap_reduction, c("umap_npc8", "umap")); expect_equal(unique(p$cluster_reduction), "pca"); expect_equal(r$cluster_column, p$column[2]); expect_identical(x@misc$scDAPP$stability_cutoffs, p)
  for (k in 1:2) expect_equal(as.integer(x@meta.data[keep, p$column[k]]), swept(d, p$params_i[k])[match(keep, rownames(read_scdapp_object(file.path(d, "cluster_stability/reference/clusters"))))])
  expect_gt(max(abs(umap(x, "umap_npc8") - umap(o, "umap_npc8"))), 0.1); expect_false("pca_npc8" %in% names(x@reductions)); parents <- o@misc$scDAPP$stability_cutoffs$column; expect_equal(x@meta.data[keep, parents], o@meta.data[keep, parents], ignore_attr = TRUE)   # the parent's clusters are still there
  files <- list.files(file.path(d, "markergenes_subsetclusters")); expect_setequal(files, c("markers-npc4-res0.1.csv", "markers-npc8-res1.5.csv")); expect_true("score" %in% names(r$markers)); html <- paste(readLines(r$html, warn = FALSE), collapse = " ")
  for (text in c("Clusters at other stability cutoffs", "Cutoff 0.2:", "Marker genes of the subset clusters", "stability_main_cutoff", p$column[1], "Cell type score")) expect_match(html, text, fixed = TRUE)
  # with a new integration: its own clusters although the parent has a column of that name, and the cell type scores stay with their cells
  again <- run(out_dir(), reintegrate = TRUE, render_html = FALSE); p <- again$stability_cutoffs; expect_equal(p$column, parents); all <- read_scdapp_object(file.path(again$stability_dir, "reference/clusters"))
  for (k in 1:2) expect_equal(as.integer(again$sobj@meta.data[keep, p$column[k]]), all[keep, p$params_i[k]]); expect_gt(max(abs(umap(again$sobj, "umap_npc8") - umap(o, "umap_npc8"))), 0.1); expect_equal(s(again$sobj), s(o)[, colnames(again$sobj)]); expect_false(is.null(again$label_transfer))
})
