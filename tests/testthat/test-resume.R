# Saved work is used again only for the same cells, data and settings

test_that("an unfinished sweep is used again only with the same cells and settings", {
  d <- file.path(out_dir(), "RawOuts"); open <- function(...) quiet(scDAPP:::.stability_open_rawouts(d, list(...))); f <- file.path(d, "GlobalReferenceClustering", "x.qs2")
  expect_false(isTRUE(as.vector(open(propcells = 0.8, cells = "a")))); file.create(f)
  expect_true(as.vector(open(propcells = 0.8, cells = "a"))); expect_true(file.exists(f))
  expect_false(as.vector(open(propcells = 0.3, cells = "a"))); expect_false(file.exists(f))
  file.create(f); unlink(file.path(d, "settings.txt")); open(propcells = 0.3, cells = "a"); expect_false(file.exists(f))   # from before settings were saved
})

test_that("the integration of other cells is not used", {
  md <- data.frame(Sample = c("a", "b"), Code = c("a", "b"), Condition = c("x", "y")); one <- function(cells) scDAPP:::.resume_fingerprint_integration(md, "HarmonyIntegration", 10, 0.5, NULL, 10, TRUE, cells = scDAPP:::.resume_cells_key(cells))
  x <- list(a = data.frame(nCount_RNA = 1:3, row.names = letters[1:3])); expect_equal(one(x), one(x)); expect_false(one(x) == one(lapply(x, function(d) d[1:2, , drop = FALSE]))); expect_false(one(x) == one(lapply(x, function(d) d + 1)))
})

test_that("new data at the same path is noticed, and a new date is not", {
  f <- tempfile(); key <- function() scDAPP:::.resume_files_key(f); saveRDS(1:10, f); a <- key(); Sys.setFileTime(f, Sys.time() + 1000); expect_equal(key(), a); saveRDS(2:11, f); expect_false(key() == a)
  big <- as.raw(rep(1:250, 12000)); writeBin(big, f); a <- key(); big[length(big)] <- as.raw(9); writeBin(big, f); expect_false(key() == a)
})

test_that("every saved sample is needed, not only the first", {
  d <- out_dir(); s <- scDAPP:::.resume_samples_dir(d); dir.create(s, recursive = TRUE); files <- scDAPP:::.object_files(s, c("a", "b")); file.create(files["a"], scDAPP:::.resume_qc_report_path(d))
  expect_false(scDAPP:::.resume_samples_artifacts_ok(d, c("a", "b"))); file.create(files["b"]); expect_true(scDAPP:::.resume_samples_artifacts_ok(d, c("a", "b")))
})

test_that("an object that is integrated again records only the new integration", {
  o <- sim_object(sim_metadata(Condition = c("WT", "KO"), n = 1), cells = 30); put <- function(o, m, pcs) scDAPP:::.attach_integration_misc(o, list(method = m, cluster_reduction = "pca", normalization_method = "RNA", pcs_int = pcs, res_int = 0.5))
  o <- put(o, "RISC", 30); o@misc$scDAPP$subset_module <- list(pcs_int = 5); expect_equal(scDAPP:::.integration_pcs(o), 5L)
  o <- put(o, "HarmonyIntegration", 12); expect_equal(o@misc$scDAPP$integration_method, "HarmonyIntegration"); expect_false(any(duplicated(names(o@misc$scDAPP)))); expect_equal(scDAPP:::.integration_pcs(o), 12L)
  o@misc <- list(); expect_true(is.na(scDAPP:::.integration_pcs(o))); o$RISC_Louvain_npc25_res0.3 <- 1; o$RISC_subset_npc5_res0.3 <- 1; expect_equal(scDAPP:::.integration_pcs(o), 25L)
})

test_that("parallel workers do not take a port that another program answers on", {
  s <- serverSocket(11434L); on.exit(close(s)); set.seed(2); a <- runif(1); set.seed(2); expect_false(scDAPP:::.free_port() == 11434L); expect_equal(runif(1), a)
  f <- scDAPP:::.free_port; body(f)[[2]] <- quote(first <- 434); expect_equal(f(), 11435L)
})

test_that("genes are counted over all samples without joining them", {
  set.seed(3); m <- lapply(1:3, function(i) Matrix::rsparsematrix(40, 10 * i, 0.03, rand.x = function(n) rpois(n, 2) + 1, dimnames = list(paste0("g", 1:40), paste0("c", seq_len(10 * i))))); joined <- do.call(cbind, m)
  expect_equal(scDAPP:::.genes_in_cells(m, 3), rownames(joined)[Matrix::rowSums(joined != 0) >= 3]); expect_error(scDAPP:::.genes_in_cells(list(m[[1]], m[[2]][40:1, ]), 3), "same genes in the same order")
})
