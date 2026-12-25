# Input tables, formulas and input files are checked before anything runs

csv <- function(...) { f <- tempfile(fileext = ".csv"); writeLines(c(...), f); f }
md <- data.frame(Sample = paste0("s", 1:4), Condition = rep(c("WT", "KO"), each = 2))
ok <- data.frame(c0 = "WT", c1 = "KO")

test_that("a CSV column of only T and F stays text, and numbers stay numbers", {
  x <- scDAPP:::.read_user_csv(csv("Sample,Condition,Age,Batch,Id", "s1,T,41,1,001", "s2,F,38.5,2,002"))
  expect_equal(x$Condition, c("T", "F")); expect_equal(x$Age, c(41, 38.5)); expect_equal(x$Batch, 1:2); expect_equal(x$Id, c("001", "002"))
  tn <- csv("Sample,Condition", "s1,N", "s2,N", "s3,T", "s4,T")
  p <- quiet(preflight_comparisons(tn, csv("c0,c1", "N,T"))); expect_equal(p$label, "T_vs_N")
  expect_error(quiet(preflight_comparisons(tn, data.frame(c0 = "N", c1 = TRUE))), "The column c1 of comps is TRUE and FALSE")
})

test_that("tables that would fail or mislead later stop at once", {
  expect_error(quiet(preflight_comparisons(transform(md, Sample = c("s1", "s1", "s3", "s4"), Code = letters[1:4]), ok)), "cannot repeat: s1")
  expect_error(quiet(preflight_comparisons(transform(md, Code = c("a", "", "c", "d")), ok)), "no Code: s2")
  expect_error(quiet(preflight_comparisons(transform(md, Code = c("a", "b/2", "c", "d")), ok)), "cannot contain")
  expect_error(quiet(preflight_comparisons(md, transform(ok, label = strrep("x", 300)))), "at most 200 characters")
})

test_that("a formula can hold columns and usual functions, and no other code", {
  f <- tempfile(); evil <- paste0("~ Condition + I(file.create('", f, "'))")
  expect_error(quiet(preflight_comparisons(md, transform(ok, formula = evil))), "cannot use file.create"); expect_false(file.exists(f))
  expect_error(scDAPP:::.parse_comp_formula("~ Condition + base::system('ls')"), "cannot use")
  for (good in c("~ Condition + (1|Patient)", "~ Condition * Batch", "~ poly(Age, 2) + I(Age^2) + log2(Dose)", "Condition")) expect_s3_class(scDAPP:::.parse_comp_formula(good), "formula")
})

test_that("each sample has one input file, and only its gene expression is used", {
  skip_if_not_installed("hdf5r"); d <- out_dir(); for (s in c("a", "b/x", "b/y")) dir.create(file.path(d, s), recursive = TRUE)
  file <- function(s) file.path(d, s, "filtered_feature_bc_matrix.h5"); for (s in c("b/x", "b/y")) file.create(file(s))
  h <- hdf5r::H5File$new(file("a"), "w"); g <- h$create_group("matrix"); m <- methods::as(Matrix::Matrix(matrix(c(1, 0, 2, 3, 0, 5, 7, 0), 4, dimnames = list(c("G1", "G2", "G3", "Ab1"), c("AA-1", "CC-1"))), sparse = TRUE), "CsparseMatrix")
  g[["barcodes"]] <- colnames(m); g[["data"]] <- as.integer(m@x); g[["indices"]] <- m@i; g[["indptr"]] <- m@p; g[["shape"]] <- dim(m); x <- g$create_group("features")
  x[["id"]] <- x[["name"]] <- rownames(m); x[["feature_type"]] <- c(rep("Gene Expression", 3), "Antibody Capture"); x[["genome"]] <- rep("G", 4); h$close_all()
  expect_equal(unname(scDAPP:::.sample_input_files(d, c(A = "a"), FALSE)), file("a"))
  expect_error(scDAPP:::.sample_input_files(d, c(B = "b"), FALSE), "there are 2"); expect_error(scDAPP:::.sample_input_files(d, c(C = "c"), FALSE), "there is none")
  counts <- quiet(scDAPP:::.read_h5_counts(file("a"))); expect_equal(rownames(counts), c("G1", "G2", "G3")); expect_equal(unname(Matrix::colSums(counts)), c(3, 12))
})

test_that("the default assay of the input does not change the QC values, and the phase is computed", {
  set.seed(1); g <- c(Seurat::cc.genes.updated.2019$s.genes, Seurat::cc.genes.updated.2019$g2m.genes, "MT-CO1", paste0("g", 1:3000))
  o <- Seurat::CreateSeuratObject(Matrix::Matrix(matrix(rpois(length(g) * 60, 3), length(g), dimnames = list(g, paste0("c", 1:60))), sparse = TRUE)); h <- o
  h[["HTO"]] <- Seurat::CreateAssayObject(matrix(rpois(120, 50), 2, dimnames = list(c("h1", "h2"), colnames(o)))); Seurat::DefaultAssay(h) <- "HTO"
  set.seed(4); before <- .Random.seed; a <- quiet(add_per_sample_qc_metadata(o)); expect_identical(.Random.seed, before)
  b <- quiet(add_per_sample_qc_metadata(h)); expect_gt(mean(b$percent.mito), 0); expect_equal(a$percent.mito, b$percent.mito); expect_true(all(a$Phase %in% c("G1", "S", "G2M")))
})

test_that("input columns that the integration writes itself are kept under another name", {
  o <- sim_object(sim_metadata(Condition = c("WT", "KO"), n = 1)[1, ], cells = 30); o$Cluster <- "mine"; o$scBarcode <- "old"
  x <- quiet(scDAPP:::.annotate_sobj_for_integration(o, data.frame(Code = "c1", Sample = "s1", Condition = "WT")))@meta.data
  expect_equal(unique(x$input_Cluster), "mine"); expect_equal(unique(x$input_scBarcode), "old"); expect_false(any(c("Cluster", "scBarcode") %in% names(x))); expect_equal(x$Barcode, rownames(x))
})
