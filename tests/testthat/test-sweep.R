# Scores of the stability sweep

make <- function(d, params, reps, ref, boot) { quiet(scDAPP:::.stability_open_rawouts(d, "x")); for (p in params) { write_scdapp_object(ref, file.path(d, "GlobalReferenceClustering", p)); for (i in reps) write_scdapp_object(boot, file.path(d, "PerBootstrapClustering", paste0("Bootstrap-", i, ".", p))) } }
set.seed(1); ref <- data.frame(barcode = paste0("s_c", 1:300), cluster = as.character(sample(0:4, 300, TRUE, prob = 5:1))); boot <- ref[sort(sample(300, 240)), ]; at <- sample(240, 50); boot$cluster[at] <- as.character(sample(0:4, 50, TRUE))

test_that("the scores follow their definition", {
  m <- scDAPP:::.stability_metrics_one_param("PCs_1-5.res_0.3", ref, list("Bootstrap-1.PCs_1-5.res_0.3" = boot)); same <- ref[match(boot$barcode, ref$barcode), ]
  expect_equal(m$parammeandf$ARI_mean, mclust::adjustedRandIndex(same$cluster, boot$cluster))
  jaccard <- vapply(unique(ref$cluster), function(k) { a <- boot$barcode[same$cluster == k]; sets <- split(boot$barcode, boot$cluster); best <- sets[[which.max(lengths(lapply(sets, intersect, a)))]]; length(intersect(a, best)) / length(union(a, best)) }, 0)
  new <- as.character(scDAPP:::.remap_clusters_by_size(ref$cluster))[match(names(jaccard), ref$cluster)]; expect_equal(m$perclust_jaccard_mean$perclust_jaccard_mean[match(new, m$perclust_jaccard_mean$cluster)], unname(jaccard)); expect_equal(m$parammeandf$Jaccard_mean_of_clustermeans, mean(jaccard))
})

test_that("failed bootstraps and combinations are reported", {
  d <- file.path(out_dir(), "RawOuts"); make(d, "PCs_1-5.res_0.3", 1:2, ref, boot); r <- quiet(scDAPP:::.compute_stability_metrics(d, c("PCs_1-5.res_0.3", "PCs_1-9.res_0.3"), 3))
  expect_equal(r$perparam_meanscores$params_i, "PCs_1-5.res_0.3"); expect_equal(nrow(r$perbootstrap_perparam_scores), 2); w <- attr(r, "warnings"); expect_match(w, "no result for PCs_1-9.res_0.3", all = FALSE); expect_match(w, "2 to 2 of 3 were scored", all = FALSE)
  unlink(file.path(d, "PerBootstrapClustering"), recursive = TRUE); expect_error(scDAPP:::.compute_stability_metrics(d, "PCs_1-5.res_0.3", 3), "No bootstrap clustering"); expect_error(scDAPP:::.compute_stability_metrics(d, "PCs_1-9.res_0.3", 3), "All reference clusterings")
})

test_that("cells with the same barcode in two samples stay apart", {
  md <- data.frame(Code = c("a", "b"), scBarcode = "AAAC-1", Barcode = c("Set1_AAAC-1", "Set2_AAAC-1")); expect_equal(scDAPP:::.risc_stability_cell_ids(md), c("a_AAAC-1", "b_AAAC-1"))
})

test_that("RISC_Fast finds the neighbors of RISC", {
  skip_if_not_installed("BiocNeighbors"); set.seed(2); x <- matrix(rnorm(3000), 300); g <- scDAPP:::.risc_fast_knn_graph(x, 10); n <- FNN::get.knn(x, 10)
  old <- igraph::simplify(igraph::set_edge_attr(igraph::graph_from_data_frame(data.frame(rep(1:300, 10), as.vector(n$nn.index)), directed = FALSE), "weight", value = 1 / (1 + as.vector(n$nn.dist))))
  expect_true(igraph::identical_graphs(igraph::set_vertex_attr(old, "name", value = NULL) |> igraph::delete_vertex_attr("name"), g, attrs = FALSE)); expect_equal(sort(igraph::E(old)$weight), sort(igraph::E(g)$weight))
})
