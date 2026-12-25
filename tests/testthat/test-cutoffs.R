# Which clusterings of a stability sweep are used, and what the objects and reports have of them

scores <- function(...) { x <- data.frame(...); x$ARI_mean <- x$Jaccard_mean_of_clustermeans <- x$score; x }
grid <- scores(params_i = paste0("PCs_1-", c(10, 10, 20, 20, 30), ".res_", c(0.1, 0.9, 0.5, 0.9, 0.1)), nClust_Ref = c(4, 14, 9, 11, 1), score = c(0.97, 0.62, 0.88, 0.78, 1))
# In the second combination, 6 of the 14 clusters are not found again
jaccard <- do.call(rbind, Map(function(p, n, weak) data.frame(cparams_i = p, cluster = seq_len(n), perclust_jaccard_mean = rep(c(0.3, 0.95), c(weak, n - weak))), grid$params_i, grid$nClust_Ref, c(0, 6, 0, 1, 0)))
picks <- function(...) scDAPP:::.stability_picks(grid, jaccard, ...)

test_that("each cutoff takes the most reproducible clusters among the combinations that reach it", {
  p <- picks(c(0.9, 0.6, 0.75), 0.75); expect_equal(p$cutoff, c(0.6, 0.75, 0.9)); expect_equal(p$main, c(FALSE, TRUE, FALSE)); expect_true(all(p$reached))
  expect_equal(p$n_clusters, c(11, 11, 4)); expect_equal(p$n_reproducible, c(10, 10, 4))   # 14 clusters, of which 8 count, lose against 11 with 10
  expect_equal(c(p$pcs_int[2], p$res_int[2]), c(20, 0.9)); expect_equal(scDAPP:::.main_pick(p)$params_i, "PCs_1-20.res_0.9"); expect_equal(scDAPP:::.other_picks(p)$params_i, "PCs_1-10.res_0.1")
  same <- transform(grid, nClust_Ref = 5); j <- jaccard[jaccard$cluster <= 5, ]; j$perclust_jaccard_mean <- 1; j <- unique(rbind(j, expand.grid(cparams_i = grid$params_i, cluster = 1:5, perclust_jaccard_mean = 1)))
  expect_equal(scDAPP:::.stability_picks(same, j, 0.6)$score, 1)   # with equal numbers, the higher score
})

test_that("without cutoffs the highest score is used, but never a single cluster", {
  p <- picks(NULL); expect_equal(nrow(p), 1); expect_equal(p$params_i, "PCs_1-10.res_0.1"); expect_true(p$main)
  expect_equal(scDAPP:::.stability_picks(grid[5, ], jaccard, NULL)$n_clusters, 1)   # unless there is nothing else
})

test_that("a cutoff that no combination reaches uses the best one, and says so", {
  low <- transform(grid[1:4, ], ARI_mean = score - 0.3, Jaccard_mean_of_clustermeans = score - 0.3); expect_warning(p <- scDAPP:::.stability_picks(low, jaccard, c(0.5, 0.75), 0.75), "reaches the main cutoff of 0.75. The best one is used, with a score of 0.67")
  expect_equal(p$reached, c(TRUE, FALSE)); expect_equal(p$params_i[2], "PCs_1-10.res_0.1"); expect_no_warning(scDAPP:::.stability_picks(low, jaccard, c(0.5, 0.75), 0.5))
})

test_that("settings that make no sense stop before the run", {
  ok <- scDAPP:::.check_stability_cutoffs; expect_equal(ok(0.8, 0.75)$main, 0.8); expect_equal(ok(c(0.9, 0.6, 0.6), 0.9), list(cutoffs = c(0.6, 0.9), main = 0.9)); expect_null(ok(NULL, 0.75)$cutoffs)
  expect_error(ok(c(0.6, 0.9), 0.75), "stability_main_cutoff is 0.75, which is not one of stability_cutoffs \\(0.6, 0.9\\)"); for (bad in list(c(0.6, 75), "high", c(0.6, NA), 0)) expect_error(ok(bad, 0.6), "between 0 and 1")
  expect_error(quiet(scRNAseq_pipeline_runner(datadir = "x", outdir = out_dir(), Pseudobulk_mode = TRUE, stability_cutoffs = c(0.5, 0.7))), "stability_main_cutoff is 0.75")
})
